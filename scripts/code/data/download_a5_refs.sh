#!/usr/bin/env bash
# Download the reference files of Supplementary S.4 (code/A5/promoter_annotation.R and
# mcr_only_enrichment.R) into data/ref/ and verify their MD5 checksums:
#   - CpG islands, UCSC table cpgIslandExt (hg19)
#   - MSigDB 2024.1 gene sets: Hallmark, C2 CGP, C3 TFT (GTRD), C8
#   - ChIP-Atlas target genes (hg19, peak within 1 kb of the TSS) of ASCL1, NEUROD1 and POU2F3
# The paper used the files downloaded on 2026-12-08. ChIP-Atlas regenerates its target gene files
# when it adds experiments, so a later download may give other checksums and other target lists;
# the experiments used are listed in the README (section on Supplementary S.4).
# Usage (from scripts/): bash code/data/download_a5_refs.sh
set -euo pipefail
cd "$(dirname "$0")/../.."
mkdir -p data/ref/msigdb_2024.1 data/ref/chipatlas_hg19_target_1kb
cd data/ref

get() {  # url, output file
  echo "[$(date '+%F %T')] downloading $2"
  wget -c --tries=20 --waitretry=30 --timeout=120 -nv -O "$2" "$1"
}

get https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/cpgIslandExt.txt.gz cpgIslandExt.hg19.txt.gz
for f in h.all c2.cgp c3.tft.gtrd c8.all; do
  get "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs/$f.v2024.1.Hs.symbols.gmt" \
      "msigdb_2024.1/$f.v2024.1.Hs.symbols.gmt"
done
for tf in ASCL1 NEUROD1 POU2F3; do
  get "https://chip-atlas.dbcls.jp/data/hg19/target/$tf.1.tsv" "chipatlas_hg19_target_1kb/$tf.1.tsv"
done

echo "[$(date '+%F %T')] checking MD5"
md5sum -c <<'EOF'
514970f448960f34fd66689f904a3f7f  cpgIslandExt.hg19.txt.gz
d3606c325b9862bf3ea7991c2c2bf7d7  msigdb_2024.1/h.all.v2024.1.Hs.symbols.gmt
bf14b16e093e8488c726c30c5f7b08b5  msigdb_2024.1/c2.cgp.v2024.1.Hs.symbols.gmt
d2a85306a314df9974ad569c54c292c3  msigdb_2024.1/c3.tft.gtrd.v2024.1.Hs.symbols.gmt
14847c9af0a9c2df62043a279dcb4552  msigdb_2024.1/c8.all.v2024.1.Hs.symbols.gmt
EOF
md5sum -c <<'EOF' || echo "WARNING: the ChIP-Atlas files differ from those of 2026-12-08 (see the header of this script)"
889e18266bc9be84285846b124995a38  chipatlas_hg19_target_1kb/ASCL1.1.tsv
11a22af4b3f88e7ee9456f41b1bea8c7  chipatlas_hg19_target_1kb/NEUROD1.1.tsv
d966b4787de5526ff810693b33c9e3f0  chipatlas_hg19_target_1kb/POU2F3.1.tsv
EOF
echo "[$(date '+%F %T')] done"
