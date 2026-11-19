"""Extract per-run metadata columns from the Logan accession table to parquet."""
import sys
import time

from loganome.sra import extract_runs

src, dst = sys.argv[1], sys.argv[2]
t = time.time()
extract_runs(src, dst, threads=8)
print(f"done in {time.time() - t:.0f}s")
