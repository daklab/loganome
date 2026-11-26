#!/bin/bash
# Re-split not-done batches over 40 GB that are not running (24 h timeouts), then requeue all not-done batches.
set -euo pipefail
REPO=/gpfs/commons/home/daknowles/projects/loganRNA; cd $REPO
export TMPDIR=$REPO/data/v1/tmp
RUN=$(mktemp); for j in $(cat data/v1/batch_jobids); do { squeue -h -r -j $j -t R -o %i 2>/dev/null || true; } | awk -F_ '{print $2}'; done | sort -u > $RUN
PEND=$(mktemp); for j in $(cat data/v1/batch_jobids); do { squeue -h -r -j $j -t PD -o %i 2>/dev/null || true; }; done > $PEND
BIG=$(~/venv/loganrna/bin/python - "$RUN" <<'PY'
import sys, polars as pl
from pathlib import Path
m = pl.read_csv('data/v1/manifest.tsv', separator='\t')
sup = {int(x) for x in open('data/v1/superseded_tasks.txt').read().split()}
bg = dict(pl.read_csv('data/v1/batch_gb.tsv', separator='\t').select('task', 'gb').iter_rows())
run = {int(x) for x in open(sys.argv[1]).read().split()}
big = [t for t, p, b in m.filter(~pl.col('task').is_in(list(sup))).select('task', 'prod', 'batch').iter_rows()
       if not (Path('data/v1/out') / p / f'b{b:05d}' / 'DONE').exists() and t not in run and bg.get(t, 0) > 40]
print(','.join(map(str, big)))
PY
)
echo "re-split: $(echo $BIG | tr ',' '\n' | grep -c . || true) batches"
if [ -n "$BIG" ]; then
  # cancel any of them still pending
  for t in $(echo $BIG | tr ',' ' '); do grep "_${t}$" $PEND || true; done | xargs -r scancel
  ~/venv/loganrna/bin/python scripts/v1/resplit.py "$BIG"
  ~/venv/loganrna/bin/python - <<'PY'
import polars as pl, duckdb
m = pl.read_csv('data/v1/manifest.tsv', separator='\t'); bg = pl.read_csv('data/v1/batch_gb.tsv', separator='\t')
miss = m.filter(~pl.col('task').is_in(bg['task'].to_list()))
gb = {k: (v or 0.0) for k, v in duckdb.sql("select accession, unitigs_after_compression_bytes/1e9 from "
                                          "'data/logan_stats/logan-seqstats-contigs-v1.2.parquet'").fetchall()}
add = pl.DataFrame([(t, p, sum(gb.get(a, 0.0) for a in open(rf).read().split()))
                    for t, p, rf in miss.select('task', 'prod', 'runs_file').iter_rows()], orient='row', schema=bg.schema)
pl.concat([bg, add]).write_csv('data/v1/batch_gb.tsv', separator='\t'); print('batch_gb added', add.height)
PY
fi
bash scripts/v1/requeue.sh
