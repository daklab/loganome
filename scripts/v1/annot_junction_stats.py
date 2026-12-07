"""Per-run junction statistics that are robust to alignment artifacts, for one species.

STAR alignments of short unitigs (<100 bp) without annotation produce many spurious long junctions
with 8-16 bp anchors. They inflate total junction weight and counts, so ratios such as the annotated
fraction mostly measure artifact load. This computes signal-based quantities per run:
  n_annot: annotated introns detected; n_annot_w5: with weight >= 5; junc_w_annot: their summed weight;
  junc_w_long_novel: weight of junctions > 50 kb with neither end at an annotated splice site (artifact load).
Annotated introns are taken from all transcripts in the Ensembl annotation.
usage: annot_junction_stats.py <production_name> [threads] [memory]
Output: data/v1/agg/<prod>/runs_annot_junc.parquet
"""
import sys
from pathlib import Path

import polars as pl

from loganome import aggregate as A
from loganome import junction_qc as J

prod = sys.argv[1]
threads = int(sys.argv[2]) if len(sys.argv) > 2 else 8
mem = sys.argv[3] if len(sys.argv) > 3 else "40GB"
D = Path("data/v1")
files = sorted(str(p) for p in (D / "out" / prod).glob("b*/junctions.parquet"))
intr = J.annotated_introns(pl.read_parquet(D / "ref" / prod / "exons.parquet"))
sites = pl.concat([intr.select("chrom", pl.col("start").alias("pos")), intr.select("chrom", pl.col("end").alias("pos"))]).unique()
con = A.connect(Path("/scratch") / f"annotj_{prod}", threads, mem)
con.register("intr", intr.to_arrow())
con.register("sites", sites.to_arrow())
out = D / "agg" / prod / "runs_annot_junc.parquet"
con.execute(f"""COPY (
    WITH j AS (SELECT acc, chrom, start, "end", w FROM read_parquet({files})),
    a AS (SELECT j.acc, count(*) AS n_annot, count(*) FILTER (WHERE j.w >= 5) AS n_annot_w5, sum(j.w) AS junc_w_annot
          FROM j SEMI JOIN intr USING (chrom, start, "end") GROUP BY 1),
    l AS (SELECT j.acc, sum(j.w) AS junc_w_long_novel FROM j
          ANTI JOIN sites s1 ON s1.chrom = j.chrom AND s1.pos = j.start
          ANTI JOIN sites s2 ON s2.chrom = j.chrom AND s2.pos = j."end"
          WHERE j."end" - j.start > 50000 GROUP BY 1)
    SELECT coalesce(a.acc, l.acc) AS acc, coalesce(n_annot, 0) AS n_annot, coalesce(n_annot_w5, 0) AS n_annot_w5,
           coalesce(junc_w_annot, 0) AS junc_w_annot, coalesce(junc_w_long_novel, 0) AS junc_w_long_novel
    FROM a FULL JOIN l USING (acc)) TO '{out}' (FORMAT parquet)""")
print(prod, pl.read_parquet(out).height, "runs")
