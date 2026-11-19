#!/bin/bash
# Annotation-free alignment of reads (STAR, no GTF) and Logan contigs/unitigs (minimap2 without --junc-bed
# for >=100 bp, STAR without GTF for <100 bp). usage: run_noannot.sh <acc> <refdir> <sampledir>
set -euo pipefail
ACC=$1; REF=$2; D=$3
module load STAR/2.7.11b-GCC-13.2.0 minimap2/2.29 samtools/1.21 sratoolkit/3.2.1
N=$D/noannot; mkdir -p "$N"/{star_reads,star_short} && cd "$N"
for kind in contigs unitigs; do
  f=$D/logan/$ACC.$kind.fa.zst
  if [ ! -s $kind.bam ]; then
    zstd -dc "$f" | awk '/^>/{h=$1; next} length($0)>=100 {print h; print $0}' \
      | minimap2 -ax splice:hq --secondary=no -t 16 "$REF/genome.mmi" - | samtools view -b -o $kind.bam -
  fi
  if [ ! -s $kind.short.bam ]; then
    zstd -dc "$f" | awk '/^>/{h=$1; next} length($0)<100 {print h; print $0}' > $kind.short.fa
    STAR --runThreadN 16 --genomeDir "$REF/star_noannot" --readFilesIn $kind.short.fa --outSAMtype BAM Unsorted \
         --outSAMunmapped None --outFileNamePrefix star_short/${kind}_ --outSAMattributes NH HI AS nM
    mv star_short/${kind}_Aligned.out.bam $kind.short.bam
    S=/scratch/${USER}_loganome_pilot/$ACC; mkdir -p "$S"; mv $kind.short.fa "$S"/
  fi
done
if [ ! -s star_reads/SJ.out.tab ]; then
  TMP=/scratch/${USER}_loganome_pilot/$ACC; mkdir -p "$TMP"
  [ -s "$TMP/${ACC}_1.fastq" ] || { prefetch -q --max-size 100G -O "$TMP" "$ACC"; fasterq-dump -q --split-3 -e 16 -t "$TMP/tmp" -O "$TMP" "$TMP/$ACC"; }
  STAR --runThreadN 16 --genomeDir "$REF/star_noannot" --readFilesIn "$TMP/${ACC}_1.fastq" "$TMP/${ACC}_2.fastq" \
       --outSAMtype None --outFileNamePrefix star_reads/
fi
echo "noannot done"
