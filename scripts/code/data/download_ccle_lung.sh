#!/usr/bin/env bash
# Download the lung cancer cell line mHap files (CCLE RRBS) from Zenodo
# (record 20719439, doi:10.5281/zenodo.20719439) and verify their MD5 checksums.
# Usage (from scripts/): bash code/data/download_ccle_lung.sh [outdir]
set -euo pipefail
cd "$(dirname "$0")/../.."
OUT=${1:-data/raw/ccle_lung_zenodo20719439}
mkdir -p "$OUT"
cd "$OUT"
cat > md5sums.txt <<'EOF'
dda205c462b469f242ba4dcaa1c9fcfb  sample.txt
67d8944c0fc5d7cacd32a50d8f131dc0  SCLC_mhap.tar.gz
f85e2b516dc7e6d15c113c74cea0da96  NSCLC_mhap.tar.gz
EOF
for f in sample.txt SCLC_mhap.tar.gz NSCLC_mhap.tar.gz; do
  echo "[$(date '+%F %T')] downloading $f"
  wget -c --tries=20 --waitretry=30 --timeout=120 -nv -O "$f" \
    "https://zenodo.org/api/records/20719439/files/$f/content"
done
echo "[$(date '+%F %T')] checking MD5"
md5sum -c md5sums.txt
echo "[$(date '+%F %T')] done"
