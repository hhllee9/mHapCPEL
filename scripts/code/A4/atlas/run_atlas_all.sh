#!/usr/bin/env bash
# A4: the eleven empirical metrics at the Figure 3 promoters (code/A4/atlas/atlas_metric_table.py) for the 82
# merged cell-type mHap files of the WGBS atlas, several files in parallel, then their correlations
# (atlas_corr_summary.py) and Supplementary Figure S3.2.
# Usage (from scripts/, env cpel):
#   MHAP_DIR=<directory of the merged <group>_hg38.mhap.gz files> CPG=<hg38_CpG.gz> \
#     TABIX=<tabix> bash code/A4/atlas/run_atlas_all.sh [jobs]
# Output: results/A4_readpair/atlas/metrics/<group>.tsv.gz, results/A4_readpair/atlas/*.csv and
# results/A4_readpair/figures/FigS3.2.pdf; logs in results/A4_readpair/atlas/logs/.
set -euo pipefail
cd "$(dirname "$0")/../../.."
JOBS=${1:-8}
export MHAP_DIR=${MHAP_DIR:?set MHAP_DIR to the directory of the merged atlas mHap files}
export CPG=${CPG:?set CPG to the hg38 CpG position file hg38_CpG.gz}
export TABIX=${TABIX:-tabix}
export PYTHON=${PYTHON:-python}
A=results/A4_readpair/atlas
mkdir -p $A/metrics $A/logs results/A4_readpair/figures
one() {
  b=$(basename "$1" _hg38.mhap.gz)
  [ -s "$A/metrics/$b.tsv.gz" ] && { echo "$b skip"; return; }
  if "$PYTHON" code/A4/atlas/atlas_metric_table.py "$1" data/ref/atlas_promoters_TSS500_hg38.tsv "$CPG" "$TABIX" \
       "$A/metrics/$b.tmp.tsv.gz" > "$A/logs/$b.log" 2>&1; then
    mv "$A/metrics/$b.tmp.tsv.gz" "$A/metrics/$b.tsv.gz"; echo "$b ok"
  else
    echo "$b FAILED"
  fi
}
export -f one
export A
ls "$MHAP_DIR"/*_hg38.mhap.gz | xargs -P "$JOBS" -I{} bash -c 'one "$1"' _ {}
"$PYTHON" code/A4/atlas/atlas_corr_summary.py $A/metrics $A
"$PYTHON" code/A4/figure_S3_2.py $A results/A4_readpair/figures/FigS3.2.pdf
echo ALL_DONE
