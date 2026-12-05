#!/bin/bash
# Aggregate one species (line SLURM_ARRAY_TASK_ID+1 of the species list). usage: run_aggregate.sh <species_list>
set -euo pipefail
REPO=/gpfs/commons/home/daknowles/projects/loganRNA; cd $REPO
PROD=$(sed -n "$(( SLURM_ARRAY_TASK_ID + 1 ))p" "$1")
TMP=/scratch/${USER}_loganome_agg/$PROD
trap 'rm -rf "${TMP:?}"' EXIT   # DuckDB spill files on node-local scratch
~/venv/loganrna/bin/python scripts/v1/aggregate_species.py "$PROD" "$TMP"
