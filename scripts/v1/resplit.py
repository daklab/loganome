"""Supersede v1 batches that are oversized (>100 GB of unitigs) or contain runs from excluded BioProjects;
re-split their remaining runs into new batches of <=100 runs and <=30 GB, appended to the manifest.

usage: resplit.py <task ids to supersede, comma separated>
"""
import sys
from pathlib import Path

import duckdb
import polars as pl

D = Path("data/v1")
MAX_RUNS, MAX_GB = 100, 30.0
tasks = [int(x) for x in sys.argv[1].split(",") if x]
m = pl.read_csv(D / "manifest.tsv", separator="\t")
keep = set(pl.read_parquet("results/loganome_v1_runs.parquet")["acc"].to_list())  # excludes dropped projects
gb = dict(duckdb.sql("SELECT accession, unitigs_after_compression_bytes / 1e9 FROM "
                     "'data/logan_stats/logan-seqstats-contigs-v1.2.parquet'").fetchall())
next_batch = {p: 10000 + len(list((D / "batches" / p).glob("b1????.txt"))) for p in m["prod"].unique()}
new, n_task = [], m["task"].max() + 1
for t, prod, rf in m.filter(pl.col("task").is_in(tasks)).select("task", "prod", "runs_file").iter_rows():
    accs = [a for a in Path(rf).read_text().split() if a in keep]
    cur, cur_gb = [], 0.0
    for a in sorted(accs, key=lambda x: -gb.get(x, 0.0)) + [None]:
        g = gb.get(a, 0.0) if a else 0.0
        if cur and (a is None or len(cur) == MAX_RUNS or cur_gb + g > MAX_GB):
            b = next_batch[prod]; next_batch[prod] += 1
            f = D / "batches" / prod / f"b{b:05d}.txt"
            f.write_text("\n".join(cur) + "\n")
            new.append((n_task, prod, b, str(f.resolve()), len(cur))); n_task += 1
            cur, cur_gb = [], 0.0
        if a:
            cur.append(a); cur_gb += g
new_df = pl.DataFrame(new, orient="row", schema=m.schema)
pl.concat([m, new_df]).write_csv(D / "manifest.tsv", separator="\t")
with open(D / "superseded_tasks.txt", "a") as f:
    f.write("\n".join(map(str, tasks)) + "\n")
print(f"superseded {len(tasks)} tasks; {new_df.height} new tasks {new_df['task'].min()}-{new_df['task'].max()}, "
      f"{new_df['n_runs'].sum()} runs")
