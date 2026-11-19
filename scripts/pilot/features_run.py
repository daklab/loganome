"""Pilot features for one run: Logan unitigs vs reads (coverage, splice-site usage, poly(A) sites),
plus the size of a compact per-run intermediate.

usage: features_run.py <pilot_dir> <species_dir_name> <acc> <out_dir>
"""
import json
import sys
import tempfile
from pathlib import Path

import polars as pl

from loganome import features as F
from loganome import pilot as P

pilot_dir, sp, acc, out_dir = Path(sys.argv[1]), sys.argv[2], sys.argv[3], Path(sys.argv[4])
ref, d = pilot_dir / sp / "ref", pilot_dir / sp / acc
out_dir.mkdir(parents=True, exist_ok=True)
star_bam = d / "star" / "Aligned.sortedByCoord.out.bam"
m = {"species": sp, "acc": acc}

# Logan unitigs: minimap2 for >= 100 bp, STAR for shorter
ka = P.load_ka(d / "logan" / "unitigs.ka.tsv")
long_ids = set(ka.filter(pl.col("len") >= 100)["id"].to_list())
J, B, _ = (x.filter(pl.col("id").is_in(long_ids)) for x in P.parse_logan_bam(d / "logan" / "unitigs.bam", ka))
Js, Bs, _ = P.parse_logan_bam(d / "logan" / "unitigs.short.bam", ka)
J, B = pl.concat([J, Js]), pl.concat([B, Bs])
lj = P.junction_table(J)
kad = dict(zip(ka["id"].to_list(), ka["ka"].to_list()))
clips_l = pl.concat([F.polya_clips(d / "logan" / "unitigs.bam", kad, keep_ids=long_ids),
                     F.polya_clips(d / "logan" / "unitigs.short.bam", kad)])

# compact per-run intermediate (enough to recompute every feature without the unitigs)
inter = d / "intermediate"
inter.mkdir(exist_ok=True)
seq_idx = pl.col("id").str.split("_").list.last().cast(pl.Int32)
B.select("chrom", pl.col("start").cast(pl.Int32), pl.col("end").cast(pl.Int32), pl.col("ka").cast(pl.Float32),
         seq_idx.alias("seq")).sort("chrom", "start").write_parquet(inter / "blocks.parquet", compression="zstd")
lj.write_parquet(inter / "junctions.parquet", compression="zstd")
clips_l.write_parquet(inter / "polya_clips.parquet", compression="zstd")
m["intermediate_bytes"] = sum(p.stat().st_size for p in inter.glob("*.parquet"))
m["unitigs_fa_zst_bytes"] = next((d / "logan").glob("*.unitigs.fa.zst")).stat().st_size

with tempfile.TemporaryDirectory(dir=d) as tmp:
    tmp = Path(tmp)
    # reads: unique-read blocks and coverage
    F.read_unique_blocks_bed(star_bam, tmp / "read_blocks.bed")
    F._run(f"module load samtools/1.21 bedtools/2.31.0-GCC-12.3.0 >/dev/null 2>&1; "
           f"samtools view -b -q 255 {star_bam} | bedtools genomecov -bg -split -ibam stdin > {tmp}/reads.bg")
    read_bg = pl.read_csv(tmp / "reads.bg", separator="\t", has_header=False,
                          schema={"chrom": pl.Utf8, "start": pl.Int64, "end": pl.Int64, "cov": pl.Float64})
    B.select("chrom", "start", "end", "ka").sort("chrom", "start").write_csv(
        tmp / "logan_blocks.bed", separator="\t", include_header=False)

    # splice-site usage at sites with >= 5 unique reads of junction support
    reads_sj = P.read_star_sj(d / "star" / "SJ.out.tab")
    sites_r = F.site_table(reads_sj, "uniq").filter(pl.col("J") >= 5)
    ssu_r = F.ssu(sites_r, F.spanning_weight(sites_r, tmp / "read_blocks.bed", weighted=False))
    sites_l = sites_r.select("chrom", "pos", "side").join(F.site_table(lj, "w"), on=["chrom", "pos", "side"],
                                                          how="left").with_columns(pl.col("J").fill_null(0.0))
    ssu_l = F.ssu(sites_l, F.spanning_weight(sites_r, tmp / "logan_blocks.bed", weighted=True))
    m |= F.ssu_metrics(ssu_r, ssu_l)
    ssu_r.join(ssu_l.select("chrom", "pos", "side", pl.col("J").alias("J_logan"), pl.col("U").alias("U_logan"),
                            pl.col("ssu").alias("ssu_logan")), on=["chrom", "pos", "side"]) \
         .write_parquet(d / "ssu.parquet")

    # poly(A) sites
    clips_r = F.polya_clips(star_bam, None, min_mapq=255)
    ends = F.annotated_3p_ends(pl.read_parquet(ref / "exons.parquet"))
    m |= F.polya_metrics(F.polya_sites(clips_l, 2.0), F.polya_sites(clips_r, 2.0), ends)

    # coverage over expressed genes (>= 10 TPM in reads)
    expr = pl.read_parquet(pilot_dir / "gene_expression.parquet").filter(
        (pl.col("acc") == acc) & (pl.col("kind") == "unitigs") & (pl.col("tpm_reads") >= 10)).select("gene_id")
    ge = pl.read_csv(ref / "gene_exons.bed", separator="\t", has_header=False,
                     schema={"chrom": pl.Utf8, "start": pl.Int64, "end": pl.Int64, "gene_id": pl.Utf8})
    genes = ge.group_by("gene_id").agg(pl.col("chrom").first(), pl.col("start").min(), pl.col("end").max()) \
              .join(expr, on="gene_id")
    sizes = dict(l.split("\t")[:2] for l in open(ref / "genome.fa.fai"))
    sizes = {k: int(v) for k, v in sizes.items()}
    cm, pg = F.coverage_metrics(B, read_bg, sizes, genes)
    m |= cm
    pg.write_parquet(d / "coverage_shape.parquet")

json.dump(m, open(out_dir / f"{acc}.json", "w"), indent=1, default=float)
print(m)
