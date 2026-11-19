#!/bin/bash
# Align Logan sequences shorter than 100 bp (which minimap2 splice mode cannot place) with STAR as
# single-end reads. usage: align_short.sh <refdir> <outdir>
set -euo pipefail
REF=$1; OUT=$2
module load STAR/2.7.11b-GCC-13.2.0 samtools/1.21
cd "$OUT/logan"
for kind in contigs unitigs; do
  [ -s $kind.short.bam ] && continue
  zstd -dc *.$kind.fa.zst | awk '/^>/{h=$1; next} length($0)<100 {print h; print $0}' > $kind.short.fa
  mkdir -p star_$kind
  STAR --runThreadN 16 --genomeDir "$REF/star" --readFilesIn $kind.short.fa --outSAMtype BAM Unsorted \
       --outSAMunmapped None --outFileNamePrefix star_$kind/ --outSAMattributes NH HI AS nM
  mv star_$kind/Aligned.out.bam $kind.short.bam
  S=/scratch/${USER}_loganome_pilot/$(basename "$OUT"); mkdir -p "$S"; mv $kind.short.fa "$S"/
done
echo "short done"
