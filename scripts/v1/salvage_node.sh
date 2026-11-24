#!/bin/bash
# Salvage leftover batch directories in this node's /scratch: if alignment finished, rerun only the
# processing step and publish outputs; then remove the directory. usage: salvage_node.sh
# Batches running on this node (checked at start) are left untouched.
set -uo pipefail
REPO=/gpfs/commons/home/daknowles/projects/loganRNA
$REPO/scripts/v1/scrub_node.sh   # free what can be freed before the slower processing
SKIP=$(mktemp); $REPO/scripts/v1/running_here.sh > $SKIP
for T in /scratch/${USER}_loganome_v1/*/; do
  T=${T%/}; name=$(basename $T)
  grep -qx "$name" "$SKIP" && { echo "skip running $name"; continue; }
  PROD=${name%_b*}; BATCH=${name##*_b}
  [[ "$BATCH" =~ ^[0-9]+$ ]] || { echo "unknown $name"; continue; }
  OUT=$REPO/data/v1/out/$PROD/b$(printf %05d $BATCH); REF=$REPO/data/v1/ref/$PROD
  if [ ! -f "$OUT/DONE" ] && grep -q "^star" $T/timing_sh.tsv 2>/dev/null && [ -s $T/accs_ok.txt ]; then
    rm -rf $T/batch.duckdb $T/batch.duckdb.wal $T/duck_tmp $T/coverage.fw
    if ~/venv/loganrna/bin/python $REPO/scripts/v1/process_batch.py "$T" "$REF" "$OUT"; then
      echo -e "process\t0" >> $T/timing_sh.tsv  # processing re-run by salvage; time not recorded
      (cd $T && cp junctions.parquet qc.parquet coverage.fw timing_py.tsv timing_sh.tsv download_bytes.txt star_Log.final.out minimap2.log "$OUT"/ && { [ -f missing.txt ] && cp missing.txt "$OUT"/; true; } && touch "$OUT/DONE") \
        && echo "salvaged $name" || echo "copy failed $name"
    else echo "process failed $name"; fi
  else echo "not salvageable $name"; fi
  rm -rf "$T"
done
df -h /scratch | tail -1
