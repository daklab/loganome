"""Compare Logan contig/unitig alignments against read alignments (STAR) for one run.

Coordinates: introns are 0-based half-open [start, end) on the reference, matching
STAR SJ.out.tab (col2 - 1, col3).
"""
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import polars as pl
import pysam
from scipy.stats import pearsonr, spearmanr

READ_BINS = [(1, 2), (3, 9), (10, 99), (100, None)]
_REF_ADVANCE = {0, 2, 3, 7, 8}  # M D N = X


def load_ka(tsv: str | Path) -> pl.DataFrame:
    return pl.read_csv(tsv, separator="\t", schema={"id": pl.Utf8, "ka": pl.Float64, "len": pl.Int64})


def parse_logan_bam(bam: str | Path, ka: pl.DataFrame, min_mapq: int = 5):
    """Primary alignments -> (junctions, aligned blocks, per-sequence mapping table)."""
    kad = dict(zip(ka["id"].to_list(), ka["ka"].to_list()))
    junc, blocks, mapped = [], [], []
    with pysam.AlignmentFile(str(bam)) as f:
        for r in f.fetch(until_eof=True):
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            w = kad.get(r.query_name, 0.0)
            mapped.append((r.query_name, r.mapping_quality))
            if r.mapping_quality < min_mapq:
                continue
            chrom, pos = r.reference_name, r.reference_start
            bstart = pos
            for op, n in r.cigartuples:
                if op == 3:
                    junc.append((chrom, pos, pos + n, r.query_name, w))
                    blocks.append((chrom, bstart, pos, r.query_name, w))
                    pos += n
                    bstart = pos
                elif op in _REF_ADVANCE:
                    pos += n
            blocks.append((chrom, bstart, pos, r.query_name, w))
    J = pl.DataFrame(junc, orient="row", schema=["chrom", "start", "end", "id", "ka"])
    B = pl.DataFrame(blocks, orient="row", schema=["chrom", "start", "end", "id", "ka"])
    M = pl.DataFrame(mapped, orient="row", schema=["id", "mapq"])
    return J, B, M


def junction_table(J: pl.DataFrame) -> pl.DataFrame:
    """Collapse per-sequence junctions: weight = summed ka, n_seq = supporting sequences."""
    return J.group_by("chrom", "start", "end").agg(pl.col("ka").sum().alias("w"), pl.len().alias("n_seq"))


def read_star_sj(path: str | Path) -> pl.DataFrame:
    df = pl.read_csv(path, separator="\t", has_header=False,
                     schema={"chrom": pl.Utf8, "s1": pl.Int64, "e1": pl.Int64, "strand": pl.Int64,
                             "motif": pl.Int64, "annot": pl.Int64, "uniq": pl.Int64, "multi": pl.Int64,
                             "overhang": pl.Int64})
    return df.select("chrom", (pl.col("s1") - 1).alias("start"), pl.col("e1").alias("end"),
                     "annot", "uniq", "multi")


def junction_metrics(logan: pl.DataFrame, reads: pl.DataFrame, annot: pl.DataFrame) -> dict:
    """Recall of read junctions by read-support bin; precision of Logan junctions."""
    out = {}
    key = ["chrom", "start", "end"]
    rj = reads.filter(pl.col("uniq") >= 1).join(logan.select(*key, "w"), on=key, how="left")
    for lo, hi in READ_BINS:
        sel = rj.filter((pl.col("uniq") >= lo) & ((pl.col("uniq") <= hi) if hi else True))
        lab = f"{lo}-{hi}" if hi else f">={lo}"
        out[f"recall_reads_{lab}"] = sel["w"].is_not_null().mean()
        out[f"n_read_junc_{lab}"] = sel.height
    lj = logan.join(reads.select(*key, "uniq", "multi"), on=key, how="left") \
              .join(annot.select(*key).unique().with_columns(pl.lit(True).alias("is_annot")), on=key, how="left")
    out["n_logan_junc"] = lj.height
    out["precision_any_read"] = ((lj["uniq"].fill_null(0) + lj["multi"].fill_null(0)) > 0).mean()
    out["frac_logan_annotated"] = lj["is_annot"].fill_null(False).mean()
    # precision restricted to junctions supported by >=2 sequences or weight >=5
    strong = lj.filter(pl.col("w") >= 5)
    out["n_logan_junc_w5"] = strong.height
    out["precision_w5"] = ((strong["uniq"].fill_null(0) + strong["multi"].fill_null(0)) > 0).mean()
    return out


def cassette_events(reads: pl.DataFrame, min_each: int = 3, min_total: int = 10,
                    psi_range=(0.1, 0.9)) -> pl.DataFrame:
    """Cassette exons from read junctions: skip (s,e) with inclusion (s,b) and (c,e), s<b<c<e."""
    j = reads.filter(pl.col("uniq") >= min_each).select("chrom", "start", "end", "uniq")
    skip = j.rename({"start": "s", "end": "e", "uniq": "n_skip"})
    j1 = j.rename({"start": "s", "end": "b", "uniq": "n_i1"})
    j2 = j.rename({"start": "c", "end": "e", "uniq": "n_i2"})
    ev = (skip.join(j1, on=["chrom", "s"]).filter(pl.col("b") < pl.col("e"))
              .join(j2, on=["chrom", "e"]).filter((pl.col("c") > pl.col("b")) & (pl.col("c") < pl.col("e"))))
    ev = ev.with_columns(((pl.col("n_i1") + pl.col("n_i2")) / 2).alias("inc"))
    ev = ev.with_columns((pl.col("inc") / (pl.col("inc") + pl.col("n_skip"))).alias("psi_reads"))
    return ev.filter((pl.col("inc") + pl.col("n_skip") >= min_total)
                     & pl.col("psi_reads").is_between(*psi_range)).unique(["chrom", "s", "b", "c", "e"])


def cassette_recovery(ev: pl.DataFrame, logan: pl.DataFrame) -> tuple[dict, pl.DataFrame]:
    lw = logan.select("chrom", "start", "end", "w")
    e = (ev.join(lw.rename({"start": "s", "end": "e", "w": "w_skip"}), on=["chrom", "s", "e"], how="left")
           .join(lw.rename({"start": "s", "end": "b", "w": "w_i1"}), on=["chrom", "s", "b"], how="left")
           .join(lw.rename({"start": "c", "end": "e", "w": "w_i2"}), on=["chrom", "c", "e"], how="left"))
    has_skip = e["w_skip"].is_not_null()
    has_inc = e["w_i1"].is_not_null() & e["w_i2"].is_not_null()
    e = e.with_columns(
        (((pl.col("w_i1") + pl.col("w_i2")) / 2) /
         (((pl.col("w_i1") + pl.col("w_i2")) / 2) + pl.col("w_skip"))).alias("psi_logan"))
    both = e.filter(has_skip & has_inc)
    out = {"n_cassette": e.height,
           "cassette_both_forms": (has_skip & has_inc).mean(),
           "cassette_inclusion_only": (~has_skip & has_inc).mean(),
           "cassette_skip_only": (has_skip & ~has_inc).mean(),
           "cassette_neither_complete": (~has_skip & ~has_inc).mean(),
           "psi_spearman": spearmanr(both["psi_reads"], both["psi_logan"]).statistic if both.height > 5 else np.nan}
    return out, e


def gene_signal_logan(B: pl.DataFrame, gene_exons_bed: str | Path) -> pl.DataFrame:
    """Per gene: sum over aligned blocks of ka x exonic overlap bp (bedtools intersect)."""
    with tempfile.TemporaryDirectory() as d:
        bed = Path(d) / "blocks.bed"
        B.sort("chrom", "start").write_csv(bed, separator="\t", include_header=False)
        res = subprocess.run(
            f"bash -lc 'module load bedtools/2.31.0-GCC-12.3.0 >/dev/null 2>&1; "
            f"bedtools intersect -a {bed} -b {gene_exons_bed} -wo'",
            shell=True, capture_output=True, text=True, check=True).stdout
    if not res:
        return pl.DataFrame(schema={"gene_id": pl.Utf8, "logan_cov": pl.Float64})
    df = pl.read_csv(res.encode(), separator="\t", has_header=False,
                     schema={"chrom": pl.Utf8, "start": pl.Int64, "end": pl.Int64, "id": pl.Utf8,
                             "ka": pl.Float64, "gchrom": pl.Utf8, "gstart": pl.Int64, "gend": pl.Int64,
                             "gene_id": pl.Utf8, "overlap": pl.Int64})
    return df.group_by("gene_id").agg((pl.col("ka") * pl.col("overlap")).sum().alias("logan_cov"))


def expression_metrics(reads_per_gene: str | Path, logan_gene: pl.DataFrame,
                       gene_exons_bed: str | Path) -> tuple[dict, pl.DataFrame]:
    ge = pl.read_csv(gene_exons_bed, separator="\t", has_header=False,
                     schema={"chrom": pl.Utf8, "start": pl.Int64, "end": pl.Int64, "gene_id": pl.Utf8})
    glen = ge.group_by("gene_id").agg((pl.col("end") - pl.col("start")).sum().alias("exlen"))
    rc = pl.read_csv(reads_per_gene, separator="\t", has_header=False, skip_rows=4,
                     schema={"gene_id": pl.Utf8, "unstranded": pl.Int64, "fwd": pl.Int64, "rev": pl.Int64})
    df = (glen.join(rc, on="gene_id", how="left").join(logan_gene, on="gene_id", how="left")
          .fill_null(0)
          .with_columns((pl.col("unstranded") / pl.col("exlen")).alias("rpk"),
                        (pl.col("logan_cov") / pl.col("exlen")).alias("lpk")))
    df = df.with_columns((pl.col("rpk") / pl.col("rpk").sum() * 1e6).alias("tpm_reads"),
                         (pl.col("lpk") / pl.col("lpk").sum() * 1e6).alias("tpm_logan"))
    expr = df.filter(pl.col("unstranded") >= 10)
    out = {"n_genes_reads10": expr.height,
           "spearman_tpm": spearmanr(expr["tpm_reads"], expr["tpm_logan"]).statistic,
           "pearson_log_tpm": pearsonr(np.log1p(expr["tpm_reads"]), np.log1p(expr["tpm_logan"])).statistic}
    for t in (1, 10, 100):
        s = df.filter(pl.col("tpm_reads") >= t)
        out[f"detect_tpm{t}"] = (s["tpm_logan"] > 0).mean()
    out["logan_genes_without_reads"] = df.filter((pl.col("tpm_logan") > 0) & (pl.col("unstranded") == 0)).height
    return out, df
