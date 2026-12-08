"""Assemble and upload each species' genome-browser release as soon as all its coverage tasks are done.
usage: browser_release_driver.py   (loops until every species is released; state in data/v1/browser_release/<prod>/UPLOADED)"""
import subprocess
import time
from pathlib import Path

import polars as pl

D = Path("data/v1")
tasks = pl.read_csv(D / "browser" / "tasks.tsv", separator="\t")
todo = list(tasks.group_by("prod", maintain_order=True).agg(pl.col("task")).iter_rows())
while todo:
    left = []
    for prod, ts in todo:
        cov = D / "browser" / prod / "cov"
        done = all((cov / f"task_{t}.parquet").exists() for t in ts)
        rel = D / "browser_release" / prod
        if not done:
            left.append((prod, ts))
            continue
        if not (rel / "UPLOADED").exists():
            t0 = time.time()
            r = subprocess.run(["bash", "-lc", f"~/venv/loganrna/bin/python scripts/v1/browser_assemble.py {prod} && "
                                f"~/venv/loganrna/bin/python scripts/v1/upload_hf.py browser {prod}"], capture_output=True, text=True)
            if r.returncode == 0:
                (rel / "UPLOADED").touch()
                print(f"{prod} released in {time.time() - t0:.0f}s", flush=True)
            else:
                print(f"{prod} FAILED\n{r.stderr[-3000:]}", flush=True)
    todo = left
    if todo:
        print(f"{time.strftime('%H:%M')} waiting on {len(todo)} species", flush=True)
        time.sleep(600)
print("all released", flush=True)
