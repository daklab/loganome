"""v1 progress and observed throughput."""
import time
from pathlib import Path

import duckdb
import polars as pl

m = pl.read_csv('data/v1/manifest.tsv', separator='\t')
sup = {int(x) for x in open('data/v1/superseded_tasks.txt').read().split()}
bg = dict(pl.read_csv('data/v1/batch_gb.tsv', separator='\t').select('task', 'gb').iter_rows())
done = rem_n = runs_done = 0; rem_gb = done_gb = 0.0; rows = []
for t, p, b, n in m.filter(~pl.col('task').is_in(list(sup))).select('task', 'prod', 'batch', 'n_runs').iter_rows():
    o = Path('data/v1/out') / p / f'b{b:05d}'
    g = bg.get(t, 0.0) or 0.0
    if (o / 'DONE').exists():
        done += 1; done_gb += g; runs_done += n; rows.append(((o / 'DONE').stat().st_mtime, g))
    else:
        rem_n += 1; rem_gb += g
now = time.time(); df = pl.DataFrame(rows, orient='row', schema=['t', 'gb'])
print(f'done {done}/{m.height - len(sup)} batches ({runs_done:,} runs); unitig TB done {done_gb/1e3:.1f}, remaining {rem_gb/1e3:.1f}')
for h in (6, 12, 24, 48):
    s = df.filter(pl.col('t') > now - h * 3600); r = s['gb'].sum() / 1e3 * 24 / h
    print(f'last {h}h: {s.height} batches, {r:.1f} TB/day -> {rem_gb/1e3/max(r, 1e-9):.1f} days left')
