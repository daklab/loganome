"""Validate finished v1 batches; move bad ones aside and print task ids to rerun (bad + never finished).

A batch is good when its QC table has exactly one row per downloaded run of its run list.
usage: check_batches.py [--move]   (prints task ids not done or bad; --move relocates bad outputs)
"""
import shutil
import sys
from pathlib import Path

import polars as pl

D = Path("data/v1")
move = "--move" in sys.argv
m = pl.read_csv(D / "manifest.tsv", separator="\t")
bad_dir = D / "bad"  # on GPFS: moving to node or VM /scratch filled local disks
sup_f = D / "superseded_tasks.txt"
superseded = {int(x) for x in sup_f.read_text().split()} if sup_f.exists() else set()
rerun, n_good, n_bad = [], 0, 0
for task, prod, batch, runs_file in m.filter(~pl.col("task").is_in(list(superseded))).select(
        "task", "prod", "batch", "runs_file").iter_rows():
    out = D / "out" / prod / f"b{batch:05d}"
    if not (out / "DONE").exists():
        rerun.append(task)
        continue
    runs = set(Path(runs_file).read_text().split())
    missing = set((out / "missing.txt").read_text().split()) if (out / "missing.txt").exists() else set()
    qc = set(pl.read_parquet(out / "qc.parquet", columns=["acc"])["acc"].to_list())
    if qc == runs - missing:
        n_good += 1
        continue
    n_bad += 1
    rerun.append(task)
    if move:
        bad_dir.mkdir(exist_ok=True)
        shutil.move(str(out), str(bad_dir / f"{prod}_b{batch:05d}"))
print(f"good {n_good}, bad {n_bad}, not done {len(rerun) - n_bad}", file=sys.stderr)
print(",".join(map(str, rerun)))
