#!/bin/bash
# Pilot sample: align Logan contigs + unitigs (minimap2 splice:hq) and raw reads (STAR) for one run.
# usage: run_sample.sh <acc> <refdir> <outdir>
set -euo pipefail
ACC=$1; REF=$2; OUT=$3
module load STAR/2.7.11b-GCC-13.2.0 minimap2/2.29 samtools/1.21 sratoolkit/3.2.1 awscli
mkdir -p "$OUT"/{logan,star} && cd "$OUT"
for kind in contigs unitigs; do
  f=logan/$ACC.$kind.fa.zst
  [ -s "$f" ] || aws s3 cp --no-sign-request --quiet "s3://logan-pub/${kind:0:1}/$ACC/$ACC.$kind.fa.zst" "$f"
  # per-sequence k-mer abundance and length
  [ -s logan/$kind.ka.tsv ] || zstd -dc "$f" | awk 'BEGIN{OFS="\t"; print "id","ka","len"} /^>/{id=substr($1,2); split($2,a,":"); ka=a[3]; next} {print id, ka, length($0)}' > logan/$kind.ka.tsv
  if [ ! -s logan/$kind.bam ]; then
    zstd -dc "$f" | minimap2 -ax splice:hq --junc-bed "$REF/genes.bed12" --secondary=no -t 16 "$REF/genome.mmi" - \
      | samtools sort -@ 4 -m 2G -o logan/$kind.bam -
    samtools index logan/$kind.bam
  fi
done
if [ ! -s star/ReadsPerGene.out.tab ]; then
  TMP=/scratch/${USER}_loganome_pilot/$ACC; mkdir -p "$TMP"
  prefetch -q --max-size 100G -O "$TMP" "$ACC"
  fasterq-dump -q --split-3 -e 16 -t "$TMP/tmp" -O "$TMP" "$TMP/$ACC"
  STAR --runThreadN 16 --genomeDir "$REF/star" --readFilesIn "$TMP/${ACC}_1.fastq" "$TMP/${ACC}_2.fastq" \
       --outSAMtype BAM SortedByCoordinate --limitBAMsortRAM 30000000000 --quantMode GeneCounts \
       --outFileNamePrefix star/
  samtools index star/Aligned.sortedByCoord.out.bam
fi
echo "sample done"
