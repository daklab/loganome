"""Pilot analysis: Logan contigs and unitigs vs raw-read (STAR) alignments, per run.

usage: analyze.py <pilot_dir> <runs_tsv> <out_dir>
"""
import sys
from pathlib import Path

import polars as pl

from loganome import pilot as P

pilot_dir, runs_tsv, out_dir = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
out_dir.mkdir(parents=True, exist_ok=True)
runs = pl.read_csv(runs_tsv, separator="\t")
SP = {"Drosophila melanogaster": "dmel", "Danio rerio": "drer"}

rows, cas_all, expr_all = [], [], []
for r in runs.iter_rows(named=True):
    sp, acc = SP[r["organism"]], r["acc"]
    ref, d = pilot_dir / sp / "ref", pilot_dir / sp / acc
    if not (d / "star" / "ReadsPerGene.out.tab").exists():
        print("skip (not finished)", acc)
        continue
    annot = pl.read_parquet(ref / "introns.parquet")
    reads_sj = P.read_star_sj(d / "star" / "SJ.out.tab")
    events = P.cassette_events(reads_sj)
    star_log = dict(l.strip().split(" |\t") for l in open(d / "star" / "Log.final.out") if " |\t" in l)
    for kind in ("contigs", "unitigs"):
        ka = P.load_ka(d / "logan" / f"{kind}.ka.tsv")
        # minimap2 splice:hq for sequences >= 100 bp, STAR for shorter ones
        long_ids = ka.filter(pl.col("len") >= 100).select("id")
        J, B, M = (x.join(long_ids, on="id") for x in P.parse_logan_bam(d / "logan" / f"{kind}.bam", ka))
        if (d / "logan" / f"{kind}.short.bam").exists():
            Js, Bs, Ms = P.parse_logan_bam(d / "logan" / f"{kind}.short.bam", ka)
            J, B, M = pl.concat([J, Js]), pl.concat([B, Bs]), pl.concat([M, Ms])
        lj = P.junction_table(J)
        lj.write_parquet(d / "logan" / f"{kind}.junctions.parquet")
        m = {"species": sp, "acc": acc, "tissue": r["tissue"], "kind": kind,
             "n_seq": ka.height, "seq_bp": ka["len"].sum(), "median_len": ka["len"].median(),
             "min_ka": ka["ka"].min(), "frac_seq_mapped": M.height / ka.height,
             "frac_bp_mapped": ka.join(M, on="id")["len"].sum() / ka["len"].sum(),
             "frac_mapped_mapq5": M.filter(pl.col("mapq") >= 5).height / ka.height,
             "frac_kabp_mapped_mapq5": (ka.join(M.filter(pl.col("mapq") >= 5), on="id")
                                        .select(pl.col("ka") * pl.col("len")).sum().item()
                                        / ka.select(pl.col("ka") * pl.col("len")).sum().item()),
             "frac_seq_lt100": (ka["len"] < 100).mean(),
             "read_pairs_M": int(star_log["Number of input reads"]) / 1e6,
             "star_unique_pct": star_log["Uniquely mapped reads %"]}
        m |= P.junction_metrics(lj, reads_sj, annot)
        cm, ce = P.cassette_recovery(events, lj)
        m |= cm
        cas_all.append(ce.with_columns(pl.lit(acc).alias("acc"), pl.lit(kind).alias("kind")))
        em, edf = P.expression_metrics(d / "star" / "ReadsPerGene.out.tab",
                                       P.gene_signal_logan(B, ref / "gene_exons.bed"), ref / "gene_exons.bed")
        m |= em
        expr_all.append(edf.with_columns(pl.lit(acc).alias("acc"), pl.lit(kind).alias("kind")))
        rows.append(m)
        print(acc, kind, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in m.items()})

metrics = pl.DataFrame(rows)
metrics.write_csv(out_dir / "pilot_metrics.tsv", separator="\t")
pl.concat(cas_all, how="diagonal_relaxed").write_parquet(pilot_dir / "cassette_events.parquet")
pl.concat(expr_all, how="diagonal_relaxed").write_parquet(pilot_dir / "gene_expression.parquet")
