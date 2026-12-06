"""mHapSuite 2.1 stat per promoter for the WGBS atlas analysis of Figure 3, as submitted.

The regions (TSS - 500 to TSS + 499 of the GREATv4 genes) and the mHapSuite options are unchanged;
the input paths, fixed in the submitted version, are now given on the command line.

Usage: python get_meth.py <GREATv4.genes.hg38.tsv> <directory of merged *_hg38.mhap.gz> \
           <hg38_CpG.gz> <mHapSuite-2.1-jar-with-dependencies.jar>
Output: <sample>/result/<symbol>_tmp.tsv in the working directory.
"""
import pandas as pd
import subprocess
import os
import glob
import sys

# Parameters
tsv_file, mhap_dir, cpg_file, jar = sys.argv[1:5]

# Read the TSV
df = pd.read_csv(tsv_file, sep="\t")

# Build the region column
df['start'] = df['POS'] - 500
df['end'] = df['POS'] + 499
df['region'] = df['CHROM'] + ':' + df['start'].astype(str) + '-' + df['end'].astype(str)

# Find all mhap files
mhap_files = glob.glob(os.path.join(mhap_dir, "*.mhap.gz"))

for mhap_file in mhap_files:
    # Sample name (path and suffix removed)
    base = os.path.basename(mhap_file)
    sample_name = base.replace("_hg38.mhap.gz", "")

    print(f"\n=== Processing sample: {sample_name} ===")

    # One output directory per sample
    output_dir = f"{sample_name}/result"
    os.makedirs(output_dir, exist_ok=True)

    for idx, row in df.iterrows():
        region = row['region']
        symbol = row['Symbol']

        print(f"Processing {sample_name} - {symbol}: {region}")

        tmp_file = os.path.join(output_dir, f"{symbol}_tmp.tsv")

        cmd = [
            "java", "-jar", jar,
            "stat",
            "-metrics", "CHALM MCR",
            "-mhapPath", mhap_file,
            "-cpgPath", cpg_file,
            "-region", region,
            "-outputFile", tmp_file,
            "-k4Plus", "4"
        ]

        subprocess.run(cmd)
