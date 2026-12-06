#!/usr/bin/env bash
# A8: find the mHapSuite stat options behind the submitted CCLE output.
# Reruns mHapSuite 2.1 stat on one CCLE lung mHap file over the GREATv4 promoters with
# several option sets; code/A8/compare_stat.py then compares each with the submitted file
# data/raw/ccle_expression/methylation_CCLE_LUNG/<sample>.txt.
# Usage (from scripts/): bash code/A8/stat_variants.sh <sample> <mhap.gz> <outdir>
set -eo pipefail
SAMPLE=${1:?sample}
MHAP=${2:?mhap.gz}
OUT=${3:?outdir}
JAR=${JAR:?set JAR to mHapSuite-2.1-jar-with-dependencies.jar}
CPG=${CPG:?set CPG to hg19_CpG.gz}              # hg19 CpG positions distributed with mHapSuite
BED=data/ref/GREATv4.genes.promoter_UD1000.hg19.bed
mkdir -p "$OUT"

declare -A OPTS=(
  [default]=""
  [k4Plus4]="-k4Plus 4"
  [cutReads]="-cutReads"
  [cutReads_k4Plus4]="-cutReads -k4Plus 4"
)
for v in default k4Plus4 cutReads cutReads_k4Plus4; do
  echo "[$(date '+%F %T')] $SAMPLE $v: stat ${OPTS[$v]}"
  # shellcheck disable=SC2086
  java -Xmx8g -jar "$JAR" stat -metrics MM MCR CHALM -mhapPath "$MHAP" -cpgPath "$CPG" \
    -bedPath "$BED" ${OPTS[$v]} -outputFile "$OUT/${SAMPLE}.${v}.tsv" > "$OUT/${SAMPLE}.${v}.log" 2>&1
done
echo "[$(date '+%F %T')] done"
