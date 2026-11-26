#!/bin/bash
# Validate finished batches, then submit every batch that is neither done nor queued.
set -euo pipefail
REPO=/gpfs/commons/home/daknowles/projects/loganRNA; cd $REPO; export TMPDIR=$REPO/data/v1/tmp
Q=$(mktemp); for j in $(cat data/v1/batch_jobids); do { squeue -h -r -j $j -o %i 2>/dev/null || true; } | awk -F_ '{print $2}'; done | sort -u > $Q
R=$(~/venv/loganrna/bin/python scripts/v1/check_batches.py --move | tr ',' '\n' | { grep -v -x -f $Q || true; } | ~/venv/loganrna/bin/python scripts/v1/ranges.py)
[ -z "$R" ] && { echo "nothing to requeue"; exit 0; }
echo "requeue spec: $R" | cut -c1-200
J=$(sbatch --parsable -J v1_batch --array="${R}%55" --exclude=$(sinfo -p cpu -N -h -o %N | sort -u | grep '^ne1dc6' | paste -sd,) -c 8 --mem 64G -t 24:00:00 -o logs/v1/batch_%a_%A.out scripts/v1/run_batch.sh)
echo "$(cat data/v1/batch_jobids) $J" > data/v1/batch_jobids; echo "submitted $J"
