"""Per-run annotated-junction statistics for one species (aggregate.annotated_junction_stats).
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
files = sorted((D / "out" / prod).glob("b*/junctions.parquet"))
con = A.connect(Path("/scratch") / f"annotj_{prod}", threads, mem)
r = A.annotated_junction_stats(con, files, J.annotated_introns(pl.read_parquet(D / "ref" / prod / "exons.parquet")),
                               D / "agg" / prod / "runs_annot_junc.parquet")
print(prod, r.height, "runs")
