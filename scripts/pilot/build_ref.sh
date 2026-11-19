#!/bin/bash
# Build reference for the pilot: genome FASTA, GTF-derived tables, STAR and minimap2 indices.
# usage: build_ref.sh <refdir> <fasta_url> <gtf_url> <star_SAindexNbases>
set -euo pipefail
REF=$1; FA_URL=$2; GTF_URL=$3; NB=$4

module load STAR/2.7.11b-GCC-13.2.0 minimap2/2.29 samtools/1.21
mkdir -p "$REF" && cd "$REF"
[ -s genome.fa ] || { curl -sS "$FA_URL" | gunzip -c > genome.fa; samtools faidx genome.fa; }
[ -s genes.gtf.gz ] || curl -sS -o genes.gtf.gz "$GTF_URL"
~/venv/loganrna/bin/python - <<'PY'
from loganome import annotation as A
ex = A.read_exons("genes.gtf.gz")
ex.write_parquet("exons.parquet")
A.write_bed12(ex, "genes.bed12")
A.introns(ex).write_parquet("introns.parquet")
A.collapsed_gene_exons(ex).write_csv("gene_exons.bed", separator="\t", include_header=False)
PY
[ -s genes.gtf ] || gunzip -c genes.gtf.gz > genes.gtf
[ -s genome.mmi ] || minimap2 -x splice:hq -t 16 -d genome.mmi genome.fa
if [ ! -s star/SA ]; then
  mkdir -p star
  STAR --runMode genomeGenerate --runThreadN 16 --genomeDir star --genomeFastaFiles genome.fa \
       --sjdbGTFfile genes.gtf --sjdbOverhang 149 --genomeSAindexNbases "$NB" \
       --outFileNamePrefix star/
fi
echo "ref done"
