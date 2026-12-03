#!/bin/bash
# Loganome v1: process one batch (<=100 runs of one species). usage: run_batch.sh [task_id]
set -euo pipefail
REPO=/gpfs/commons/home/daknowles/projects/loganRNA
TASK=${1:-${SLURM_ARRAY_TASK_OFFSET:-0}}
TASK=$(( TASK + ${SLURM_ARRAY_TASK_ID:-0} ))
IFS=$'\t' read -r _ PROD BATCH RUNS NRUNS < <(awk -F'\t' -v t=$TASK 'NR>1 && $1==t' $REPO/data/v1/manifest.tsv)
REF=$REPO/data/v1/ref/$PROD
OUT=$REPO/data/v1/out/$PROD/b$(printf %05d $BATCH)
if [ -n "${TEST_RUNS:-}" ]; then RUNS=$TEST_RUNS; NRUNS=$(wc -l < $RUNS); OUT=$REPO/data/v1/test/$PROD; BATCH=test; fi
[ -f "$OUT/DONE" ] && { echo "done already $PROD $BATCH"; exit 0; }
[ -f "$REF/DONE" ] || { echo "reference not ready: $PROD"; exit 1; }
module load minimap2/2.29 samtools/1.21 bedtools/2.31.0-GCC-12.3.0 awscli
# STAR is loaded only in a subshell: its GCC 13.2 / HTSlib 1.19 libraries break samtools 1.21, and
# the GCC 12.3 libraries of bedtools break STAR
# remove stale leftovers of earlier batches on this node (batches still running here are kept)
PURGE=1 SELF_NAME="${PROD}_b$BATCH" $REPO/scripts/v1/scrub_node.sh > /dev/null 2>&1 || true
TMP=/scratch/${USER}_loganome_v1/${PROD}_b$BATCH
rm -rf "$TMP"; mkdir -p "$TMP"/{dl,ka,fa} "$OUT"
cd "$TMP"
# on failure keep the logs but free node-local scratch (failed batches otherwise filled /scratch)
cleanup() { rc=$?; if [ $rc -ne 0 ]; then mkdir -p "$OUT/failed_logs"; cp -f "$TMP"/*.log "$TMP"/*.err "$TMP"/timing_sh.tsv "$OUT/failed_logs/" 2>/dev/null; cd /; rm -rf "$TMP"; fi; }
trap cleanup EXIT
T=$(date +%s); stamp() { echo -e "$1\t$(( $(date +%s) - T ))" >> timing_sh.tsv; T=$(date +%s); }
echo "task $TASK $PROD batch $BATCH ($NRUNS runs) on $(hostname)"

# 0. space guard: peak scratch use is ~4.5x the batch's compressed unitig size; fail before downloading
#    if this node lacks it (node scratch ranges from 447 GB to 2.3 TB); the batch is requeued later
NEED_GB=$(awk -F'\t' -v t=$TASK 'NR>1 && $1==t {printf "%d", 4.5*$3+20}' $REPO/data/v1/batch_gb.tsv)
FREE_GB=$(df -BG --output=avail /scratch | tail -1 | tr -dc 0-9)
if [ -n "$NEED_GB" ] && [ "$FREE_GB" -lt "$NEED_GB" ]; then echo "insufficient scratch: need ${NEED_GB}G, free ${FREE_GB}G"; exit 3; fi

# 1. download unitigs (8 parallel streams)
# up to 3 attempts per run; a run is "missing" only if absent from the bucket, any other failure fails the batch
# a file that downloads but stays corrupt (some Logan files are damaged at source) is recorded and skipped
fetch() {
  local corrupt=0
  for i in 1 2 3; do
    if aws s3 cp --no-sign-request --quiet s3://logan-pub/u/$1/$1.unitigs.fa.zst dl/; then
      # aws sets mtime to the S3 object's date; a nightly scratch cleanup deletes files that look old
      touch "dl/$1.unitigs.fa.zst"
      zstd -tq "dl/$1.unitigs.fa.zst" 2>/dev/null && return 0
      rm -f "dl/${1:?}.unitigs.fa.zst"; corrupt=1
    fi
    sleep $((20 * i))
  done
  [ $corrupt = 1 ] && { echo $1 >> corrupt.txt; echo $1 >> missing.txt; return 0; }
  if aws s3 ls --no-sign-request s3://logan-pub/u/$1/$1.unitigs.fa.zst > /dev/null 2>&1; then echo $1 >> dl_failed.txt; else echo $1 >> missing.txt; fi
}
export -f fetch
cat "$RUNS" | xargs -P 8 -I{} bash -c 'fetch {}'
[ -s dl_failed.txt ] && { echo "download failed for $(wc -l < dl_failed.txt) runs present in the bucket"; exit 5; }
N_EXP=$(grep -c . "$RUNS"); N_MISS=$( [ -f missing.txt ] && wc -l < missing.txt || echo 0 ); N_GOT=$(ls dl/*.unitigs.fa.zst 2>/dev/null | wc -l)
[ "$N_GOT" -eq $(( N_EXP - N_MISS )) ] || { echo "downloaded $N_GOT of $N_EXP runs ($N_MISS missing)"; exit 5; }
stamp download
du -sb dl | cut -f1 > download_bytes.txt

# 2. per-run ka/length tables; split sequences at 100 bp
split_one() {  # per-run ka/length table and length split of one unitig file
  set -o pipefail
  a=$(basename $1 .unitigs.fa.zst)
  # ids are rewritten as <acc>_<index>: some Logan files name unitigs by bare index, which would not
  # identify the run and would collide between runs of a batch. Records whose header lacks exactly one
  # numeric ka:f: field (garbled headers occur in a few Logan files) are skipped.
  zstd -dc $1 | awk -v A=$a -v K=ka/$a.tsv -v L=fa/$a.long.fa -v S=fa/$a.short.fa \
    '/^>/{id=substr($1,2); sub(/^.*_/, "", id); id=A"_"id; ka=""; if (gsub(/ka:f:/, "&") == 1 && match($0, /ka:f:[0-9.eE+-]+/)) ka=substr($0, RSTART+5, RLENGTH-5); next} ka=="" {next} {n=length($0); print id"\t"ka"\t"n > K; if(n>=100) print ">"id"\n"$0 > L; else print ">"id"\n"$0 > S}' \
    && echo $a > fa/$a.ok
}
export -f split_one
ls dl/*.unitigs.fa.zst | xargs -P 8 -I{} bash -c 'split_one {}'
cat fa/*.ok > accs_ok.txt
N_DL=$(ls dl/*.unitigs.fa.zst | wc -l); N_OK=$(wc -l < accs_ok.txt)
[ "$N_DL" -eq "$N_OK" ] || { echo "split lost runs: $N_OK of $N_DL"; exit 4; }
find fa -name "*.long.fa" -exec cat {} + > long.fa; find fa -name "*.short.fa" -exec cat {} + > short.fa
rm -rf fa dl  # node-local temporaries
stamp split

# 3. align: minimap2 splice:hq for >=100 bp, STAR (annotation-free) for <100 bp; primary, MAPQ>=5
minimap2 -ax splice:hq --secondary=no -t 8 "$REF/genome.mmi" long.fa 2> minimap2.log \
  | samtools view -u -F 0x904 -q 5 - | bedtools bamtobed -bed12 -i stdin | zstd -1 -T2 -q -o long.bed12.zst
rm -f long.fa  # free scratch as soon as each intermediate is consumed
stamp minimap2
( module load STAR/2.7.11b-GCC-13.2.0 >/dev/null 2>&1
  STAR --runThreadN 8 --genomeDir "$REF/star_noannot" --readFilesIn short.fa --outSAMtype BAM Unsorted \
     --outStd BAM_Unsorted --outSAMunmapped None --outTmpDir "$TMP/star_tmp" --outFileNamePrefix star_ 2> star.err ) \
  | samtools view -u -F 0x904 -q 5 - | bedtools bamtobed -bed12 -i stdin | zstd -1 -T2 -q -o short.bed12.zst
rm -f short.fa
stamp star

# 4. junctions, QC, coverage figwig (verified by reading back)
~/venv/loganrna/bin/python $REPO/scripts/v1/process_batch.py "$TMP" "$REF" "$OUT"
stamp process

cp junctions.parquet qc.parquet coverage.fw timing_py.tsv timing_sh.tsv download_bytes.txt star_Log.final.out minimap2.log "$OUT"/
[ -f missing.txt ] && cp missing.txt "$OUT"/
[ -f corrupt.txt ] && cp corrupt.txt "$OUT"/
touch "$OUT/DONE"
cd /; rm -rf "$TMP"   # node-local download/alignment cache for this batch
echo "batch done"
