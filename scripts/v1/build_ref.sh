#!/bin/bash
# Loganome v1 reference for one species: genome FASTA, GTF-derived tables, minimap2 splice index and
# annotation-free STAR index. usage: build_ref.sh <task_id>  (row of results/loganome_v1_species.tsv)
set -euo pipefail
REPO=/gpfs/commons/home/daknowles/projects/loganRNA
ROW=$(( ${1:-$SLURM_ARRAY_TASK_ID} + 2 ))
IFS=$'\t' read -r PROD FA_URL GTF_URL < <(awk -F'\t' -v r=$ROW 'NR==1{for(i=1;i<=NF;i++) c[$i]=i} NR==r{print $c["ensembl_production_name"]"\t"$c["fasta_url"]"\t"$c["gtf_url"]}' $REPO/results/loganome_v1_species.tsv)
REF=$REPO/data/v1/ref/$PROD
[ -f "$REF/DONE" ] && { echo "already built $PROD"; exit 0; }
module load STAR/2.7.11b-GCC-13.2.0 minimap2/2.29 samtools/1.21
mkdir -p "$REF" && cd "$REF"
echo "$PROD $FA_URL $GTF_URL"
[ -s genome.fa.fai ] || { curl -sS --retry 5 "$FA_URL" | gunzip -c > genome.fa; samtools faidx genome.fa; }
[ -s genes.gtf.gz ] || curl -sS --retry 5 -o genes.gtf.gz "$GTF_URL"
[ -s exons.parquet ] || ~/venv/loganrna/bin/python - <<'PY'
from loganome import annotation as A
ex = A.read_exons("genes.gtf.gz")
ex.write_parquet("exons.parquet")
A.write_bed12(ex, "genes.bed12")
A.collapsed_gene_exons(ex).write_csv("gene_exons.bed", separator="\t", include_header=False)
PY
[ -s genome.mmi ] || minimap2 -x splice:hq -t 8 -d genome.mmi genome.fa
if [ ! -s star_noannot/SA ]; then
  read G N < <(awk '{g+=$2; n++} END{print g, n}' genome.fa.fai)
  NB=$(awk -v g=$G 'BEGIN{v=int(log(g)/log(2)/2-1); print (v<14?v:14)}')
  BITS=$(awk -v g=$G -v n=$N 'BEGIN{v=int(log(g/n)/log(2)); print (v<18?v:18)}')
  mkdir -p star_noannot
  STAR --runMode genomeGenerate --runThreadN 8 --genomeDir star_noannot --genomeFastaFiles genome.fa \
       --genomeSAindexNbases $NB --genomeChrBinNbits $BITS --limitGenomeGenerateRAM 64000000000 \
       --outFileNamePrefix star_noannot/
fi
touch DONE
echo "ref done $PROD"
