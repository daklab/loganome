#!/bin/bash
# STAR index without annotation, for the annotation-free comparison. usage: build_star_noannot.sh <refdir> <SAindexNbases>
set -euo pipefail
REF=$1; NB=$2
module load STAR/2.7.11b-GCC-13.2.0
mkdir -p "$REF/star_noannot"
STAR --runMode genomeGenerate --runThreadN 16 --genomeDir "$REF/star_noannot" --genomeFastaFiles "$REF/genome.fa" \
     --genomeSAindexNbases "$NB" --outFileNamePrefix "$REF/star_noannot/"
echo "noannot ref done"
