#!/bin/bash
# mHapSuite 2.1 stat of the submitted CCLE analysis (inputs of Figure 4): one output table per
# cell line over the GREATv4 promoters. As submitted, except that the two local paths are now
# taken from the environment variables MHAPSUITE_JAR and MHAP_DIR.
set -uo pipefail

# ===== Configuration =====
JAR="${MHAPSUITE_JAR:?set MHAPSUITE_JAR to mHapSuite-2.1-jar-with-dependencies.jar}"
MHAP_DIR="${MHAP_DIR:?set MHAP_DIR to the directory of the CCLE lung <SRX>.mhap.gz files}"
CPG_PATH="meta/hg19_CpG.gz"
BED_PATH="meta/GREATv4.genes.promoter_UD1000.hg19.bed"
OUT_DIR="methylation_CCLE_LUNG"
LOG_DIR="logs"
SAMPLE_LIST="sample.txt"   # Only process samples listed here (first column)
JOBS=8                     # Number of parallel jobs
# =========================

mkdir -p "$OUT_DIR" "$LOG_DIR"

# Make sure the sample list exists
if [ ! -f "$SAMPLE_LIST" ]; then
    echo "Sample list '$SAMPLE_LIST' not found."
    exit 1
fi

# Read sample names from the first column of the list (skip empty lines)
mapfile -t samples < <(awk 'NF>0 {print $1}' "$SAMPLE_LIST")
total=${#samples[@]}
echo "Found $total samples in $SAMPLE_LIST"

if [ "$total" -eq 0 ]; then
    echo "No samples found in $SAMPLE_LIST."
    exit 1
fi

# Worker: process a single sample
process_sample() {
    local sample="$1"
    local mhap="$MHAP_DIR/${sample}.mhap.gz"
    local out="$OUT_DIR/${sample}.txt"

    # Skip if the input .mhap.gz is missing
    if [ ! -f "$mhap" ]; then
        echo "[SKIP] $sample : .mhap.gz not found ($mhap)"
        return 0
    fi

    # Skip if already done (resume support)
    if [ -s "$out" ]; then
        echo "[SKIP] $sample : output already exists"
        return 0
    fi

    echo "[RUN ] $sample ..."
    if java -jar "$JAR" \
        stat \
        -metrics MM MCR CHALM \
        -mhapPath "$mhap" \
        -cpgPath "$CPG_PATH" \
        -bedPath "$BED_PATH" \
        -outputFile "$out" \
        -k4Plus 4 \
        > "$LOG_DIR/${sample}.log" 2>&1; then
        echo "[DONE] $sample -> $out"
    else
        echo "[FAIL] $sample : see $LOG_DIR/${sample}.log"
        rm -f "$out"   # Remove partial output so it can be retried later
        return 1
    fi
}

# Export so xargs-spawned subshells can use the function and variables
export -f process_sample
export JAR MHAP_DIR CPG_PATH BED_PATH OUT_DIR LOG_DIR

# Run JOBS samples in parallel
printf '%s\n' "${samples[@]}" \
    | xargs -P "$JOBS" -I {} bash -c 'process_sample "$@"' _ {}

echo "All done! Results in $OUT_DIR/, logs in $LOG_DIR/"
