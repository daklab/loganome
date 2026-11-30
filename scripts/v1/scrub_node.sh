#!/bin/bash
# Free node-local scratch from failed v1 batches right away: delete leftovers that cannot be salvaged
# (alignment unfinished, or output already published) and the large DuckDB/figwig files of salvageable
# ones (salvage recomputes them). Batches running on this node are left alone.
# With PURGE=1, every leftover directory not belonging to a running batch is removed.
set -uo pipefail
REPO=/gpfs/commons/home/daknowles/projects/loganRNA
RUN=$(mktemp); $REPO/scripts/v1/running_here.sh > $RUN
# safety: if called from a batch (SELF_NAME set), it must see itself running; otherwise squeue answered
# incompletely and nothing is deleted (a failed squeue once let a purge remove live batches)
if [ -n "${SELF_NAME:-}" ] && ! grep -qx "$SELF_NAME" $RUN; then echo "running list incomplete; not purging"; exit 0; fi
df -h /scratch | tail -1
for T in /scratch/${USER}_loganome_v1/*/; do
  [ -d "$T" ] || continue; T=${T%/}; name=$(basename $T)
  grep -qx "$name" $RUN && { echo "running $name"; continue; }
  [ -n "$(find "$T" -mmin -180 -print -quit 2>/dev/null)" ] && { echo "recently modified $name"; continue; }
  PROD=${name%_b*}; BATCH=${name##*_b}
  OUT=$REPO/data/v1/out/$PROD/b$(printf %05d $BATCH 2>/dev/null)
  if [ "${PURGE:-0}" = 1 ] || [ -f "$OUT/DONE" ] || ! grep -q "^star" $T/timing_sh.tsv 2>/dev/null || [ ! -s $T/accs_ok.txt ]; then
    rm -rf "$T"; echo "removed $name"
  else
    rm -rf $T/batch.duckdb $T/batch.duckdb.wal $T/duck_tmp $T/coverage.fw $T/long.fa $T/short.fa $T/fa $T/dl
    echo "kept alignments for salvage $name ($(du -sh $T | cut -f1))"
  fi
done
df -h /scratch | tail -1
