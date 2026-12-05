#!/bin/bash
# Aggregate species from a list, one at a time; a lock directory per species prevents duplicate work
# between workers (dev-partition sruns and the CPU array). usage: agg_worker.sh <species_list> [index]
REPO=/gpfs/commons/home/daknowles/projects/loganRNA; cd $REPO
LIST=$1
if [ -n "${2:-}" ]; then SPECIES=$(sed -n "$(( $2 + 1 ))p" "$LIST"); else SPECIES=$(cat "$LIST"); fi
for PROD in $SPECIES; do
  [ -f data/v1/agg/$PROD/DONE ] && continue
  mkdir data/v1/agg/locks/$PROD 2>/dev/null || continue
  TMP=/scratch/${USER}_loganome_agg/$PROD
  echo "$(date) $(hostname) start $PROD"
  if ~/venv/loganrna/bin/python scripts/v1/aggregate_species.py "$PROD" "$TMP"; then echo "$(date) done $PROD"
  else echo "$(date) FAILED $PROD"; touch data/v1/agg/locks/$PROD/FAILED; fi
  rm -rf "${TMP:?}"   # DuckDB spill files on node-local scratch
done
