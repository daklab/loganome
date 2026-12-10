"""Per-run gene junction sums for the recount3 species (homo_sapiens, mus_musculus), using the same definition as the
Loganome aggregation (aggregate.gene_junction_sums), so expression is comparable with the Logan species.
usage: recount_gene_sums.py <prod>   Output: data/v1/agg/<prod>/gene_sums.parquet (+ annotated fraction in runs.parquet)
"""
import sys
from pathlib import Path

import polars as pl

from loganome import aggregate as A

prod = sys.argv[1]
D = Path("data/v1")
files = sorted((D / "out" / prod).glob("b*/junctions.parquet"))
con = A.connect(Path(f"/scratch/{Path.home().name}_loganome_rgs/{prod}"), threads=16, memory="100GB")
exons = pl.read_parquet(D / "ref" / prod / "exons.parquet")
annot = A.gene_junction_sums(con, files, exons, D / "agg" / prod / "gene_sums.parquet")
runs = pl.read_parquet(D / "agg" / prod / "runs.parquet")
runs = runs.drop([c for c in ("junc_w_total", "frac_junc_w_annotated") if c in runs.columns]).join(annot, on="acc", how="left")
runs.write_parquet(D / "agg" / prod / "runs.parquet")
print(prod, runs.height, "runs; median annotated junction fraction", round(float(runs["frac_junc_w_annotated"].median()), 3))
