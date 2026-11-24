#!/bin/bash
# Print <prod>_b<batch> names of v1 batches currently running on this node.
REPO=/gpfs/commons/home/daknowles/projects/loganRNA
H=$(hostname -s)
squeue -h -u $USER -n v1_batch -t R -o "%i %N" | awk -v h=$H '$2==h {split($1,a,"_"); print a[2]}' \
  | awk -F'\t' 'NR==FNR{r[$1]=1; next} FNR>1 && ($1 in r){print $2"_b"$3}' - $REPO/data/v1/manifest.tsv
