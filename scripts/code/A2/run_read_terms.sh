#!/usr/bin/env bash
# A2: read-level terms (code/A2/atlas_read_terms.py) for the 82 merged cell-type mHap files of
# Figure 3, several files in parallel.
# Usage (from scripts/):
#   MHAP_DIR=<directory of the merged <group>_hg38.mhap.gz files> CPG=<hg38_CpG.gz> \
#     TABIX=<tabix> bash code/A2/run_read_terms.sh [jobs]
# Output: results/A2_atlas/terms/<group>.tsv.gz; logs in results/A2_atlas/terms_logs/.
set -euo pipefail
cd "$(dirname "$0")/../.."
JOBS=${1:-8}
export MHAP_DIR=${MHAP_DIR:?set MHAP_DIR to the directory of the merged atlas mHap files}
export CPG=${CPG:?set CPG to the hg38 CpG position file hg38_CpG.gz}
export TABIX=${TABIX:-tabix}
export PYTHON=${PYTHON:-python}
mkdir -p results/A2_atlas/terms results/A2_atlas/terms_logs
one() {
  b=$(basename "$1" _hg38.mhap.gz)
  if "$PYTHON" code/A2/atlas_read_terms.py "$1" data/ref/atlas_promoters_TSS500_hg38.tsv "$CPG" "$TABIX" \
       "results/A2_atlas/terms/$b.tsv.gz" > "results/A2_atlas/terms_logs/$b.log" 2>&1; then
    echo "$b ok"
  else
    echo "$b FAILED"
  fi
}
export -f one
ls "$MHAP_DIR"/*_hg38.mhap.gz | xargs -P "$JOBS" -I{} bash -c 'one "$1"' _ {}
echo ALL_DONE
