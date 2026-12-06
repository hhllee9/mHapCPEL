# Analysis scripts of the revision

Scripts for the analyses added or redone in the revision of "Unified quantification of DNA
methylation haplotype metrics under a discrete probability distribution model"
(Bioinformatics Advances). The mHapCPEL software itself is in `../src`.

Run every command from this folder (`scripts/`). Inputs go to `data/raw/` and outputs to
`results/`; of these, only the small inputs of the CCLE analysis in `data/raw/ccle_expression/`
are tracked. The folder names follow the items of the response to the reviewers (A1
simulations, A2 WGBS atlas, A5 CCLE cell lines, A7 implementation tests, A8 mHapSuite options).

| Paper | Scripts |
|---|---|
| Supplementary S.1 and S.2 (seeded simulations), Figure 2, Supplementary Figures S1.1 to S1.3 and S2.1, Supplementary Table S3 | `code/sim/` |
| Figure 3, Section 3.3, Supplementary S.5 and Figure S5.1 (CHALM versus MML + MCR in the WGBS atlas) | `code/A2/`, `code/atlas_submitted/get_meth.py` |
| Figure 4, Supplementary S.4, Supplementary Tables S4 and S5 (lung cancer cell lines of the CCLE) | `code/A5/`, `code/CCLE_submitted/cmd_mHapSuite_CCLE_lung.sh` |
| mHapSuite options behind the CCLE promoter metrics | `code/A8/` |
| Tests of the mHapCPEL implementation against the equations of the paper | `code/tests/` |

## Layout

```
code/
  MHAPCPEL_COMMIT      mHapCPEL commit used for every result (905ffea)
  patches/             mHapCPEL_qfdrp_per_pair.patch: the change from 905ffea to e1bafc9 (qFDRP)
  sim/                 seeded Monte Carlo simulations (Supplementary S.1 and S.2)
    make_settings.py     writes settings_A1.tsv (scenarios of Supplementary Table S1 x designs)
    settings_A1.tsv      the 60 settings that were run
    run_sim.py           one setting, parallel over replicates
    run_all.sh           every setting (restartable: finished settings are skipped)
    bench_A1.sh          8 replicates of 4 settings on 4 workers
    check_bench.py       replicates 0 to 7 of the full runs versus bench_A1.sh
    recompute_qfdrp.py   per-pair qFDRP and its tests for finished runs (exact seed replay)
    summarize_A1.py      rejection rates with Monte Carlo standard errors, power tables
    figure2_A1.py        Figure 2
    supp_figures_A1.py   Supplementary Figures S1.1 to S1.3 and S2.1
    make_table_S3.py     Supplementary Table S3 (spreadsheet; needs openpyxl)
  A2/                  WGBS atlas (Figure 3)
    atlas_read_terms.py  read-level counts behind MML, MCR and CHALM for one merged mHap file
    run_read_terms.sh    atlas_read_terms.py over the 82 merged files, in parallel
    atlas_decomposition.R  six PCCs of Figure 3 with paired tests; departure of CHALM from
                         MML + MCR split into a read-weighting and a read-filter term
    figure3b_s5.R        Figure 3 (A and B) and Supplementary Figure S5.1
  atlas_submitted/
    get_meth.py          mHapSuite stat per promoter for Figure 3, as submitted
  A5/                  CCLE lung cancer cell lines (Figure 4)
    reproduce_submitted.R  reruns the submitted analysis and checks it against its results
    decompose_chalm.R    NSCLC versus SCLC differences of MML, MCR and MML + MCR; expression links
    figure_decomposition.R draft figure and tables of the decomposition
    figure4a_tests_reads.R Figure 4A: paired tests with exact P values; reads left out of CHALM
    figure4.R            Figure 4 (A to D); needs the three scripts above
    mcr_only_robustness.R  Supplementary Table S5: MCR-only promoters under stricter definitions
                         of an unchanged MML
  CCLE_submitted/
    cmd_mHapSuite_CCLE_lung.sh  mHapSuite stat per cell line, as submitted
  A8/
    stat_variants.sh     reruns mHapSuite stat on one CCLE mHap file with several option sets
    compare_stat.py      compares a rerun with the submitted output, column by column
    overlap_check.py     how stat counts reads that extend beyond a region (with and without -cutReads)
    spillover.py         share of promoter CpG calls that lie outside the promoter
  tests/
    cpel_audit_lib.py    reference implementations by enumeration of all 2^N methylation states
    test_cpel_audit.py   pytest suite for mHapCPEL
    mhapsuite_audit.py   mHapSuite stat versus the empirical formulas of Supplementary Table S2
    fdrp_definitions.py  FDRP and qFDRP: original, Supplementary S.3 and mHapCPEL versions
    make_audit_report.py
  data/
    download_ccle_lung.sh  lung cancer cell line mHap files from Zenodo, MD5 checked
data/ref/
  GREATv4.genes.promoter_UD1000.hg19.bed  GREATv4 promoters, TSS +/- 1 kb, hg19 (Figure 4)
  GREATv4.genes.hg38.tsv                  GREATv4 gene TSS, hg38
  atlas_promoters_TSS500_hg38.tsv         the 18,774 promoters of Figure 3 (TSS - 500 to TSS + 499, hg38)
env/
  environment.yml      Python environment of the simulations and tests (conda, Python 3.10)
```

## Setup

```bash
conda env create -f env/environment.yml      # creates the environment "cpel"
conda activate cpel
git clone https://github.com/hhllee9/mHapCPEL.git code/mHapCPEL
git -C code/mHapCPEL checkout 905ffea4a0e6743ab24b0ac396270b552c9f5bdc
git clone https://github.com/hhllee9/mHapCPEL.git code/mHapCPEL_qfdrp
git -C code/mHapCPEL_qfdrp checkout e1bafc9f9a7599358f73d30d6b67ebf014856fc7
```

All analyses use mHapCPEL at commit 905ffea. Commit e1bafc9 changes only the empirical qFDRP,
which now gives every read pair equal weight as in Scherer et al. (2020); `recompute_qfdrp.py`
uses it. Without network access, applying `code/patches/mHapCPEL_qfdrp_per_pair.patch` to a copy
of `code/mHapCPEL` gives the same files.

Other software: R 4.6.1 with ggplot2 4.0.3, patchwork 1.3.2, ggbeeswarm 0.7.3 and GenomicRanges
1.64.0 (Bioconductor); mHapSuite 2.1 (Java 8); htslib (bgzip, tabix); bedtools 2.x.

## Data

- **Lung cancer cell line mHap files** (CCLE RRBS; Zenodo, doi:10.5281/zenodo.20719439):
  `bash code/data/download_ccle_lung.sh` downloads `SCLC_mhap.tar.gz`, `NSCLC_mhap.tar.gz` and
  `sample.txt` (1.96 GB in all) into `data/raw/ccle_lung_zenodo20719439/` and checks their MD5.
- **Inputs of the CCLE analysis** (Figure 4), in `data/raw/ccle_expression/`. Included in this
  repository:
  - `Exp_raw.RData`: data frame `Exp`, 25,363 genes x 171 cell lines (columns named by SRX
    accession), expression from the CCLE 2019 RNA-seq data (DepMap portal), followed by five columns
    with the differential expression results of the submitted analysis (`delta`, `p_value`,
    `logFC`, `q_value`, `DEG`);
  - `promoters.RDA`: GRanges `promoters`, the 18,549 GREATv4 promoters (hg19) with their gene and
    the calls of the submitted analysis (`MM`, `MCR`, `CHALM`: Hyper, Hypo or NC; `DEG`: Up, Dn or
    NC), which `code/A5/reproduce_submitted.R` checks;
  - `sample.txt`: SRX accession and type of each cell line (the Zenodo file).

  Not included (231 MB): `methylation_CCLE_LUNG/<SRX>.txt`, the mHapSuite stat output of the 171
  cell lines. To make it from the mHap files above, run
  `code/CCLE_submitted/cmd_mHapSuite_CCLE_lung.sh` inside `data/raw/ccle_expression/` with a
  folder `meta/` holding the hg19 CpG file of mHapSuite (`hg19_CpG.gz` and its index) and
  `data/ref/GREATv4.genes.promoter_UD1000.hg19.bed`:

  ```bash
  cd data/raw/ccle_expression
  MHAPSUITE_JAR=<mHapSuite jar> MHAP_DIR=<directory of the extracted <SRX>.mhap.gz files> \
      bash ../../../code/CCLE_submitted/cmd_mHapSuite_CCLE_lung.sh
  ```

- **Inputs of the WGBS atlas analysis** (Figure 3): the WGBS data of the human cell-type
  methylation atlas (Loyfer et al., 2023; GEO GSE186458) in mHap format, merged into 82 groups
  of samples by cell type and source tissue; and, in `data/raw/atlas_promoter_summary/`, the
  mHapSuite stat output of each group from `code/atlas_submitted/get_meth.py`
  (`<group>.tsv.gz`).

## Simulations (Supplementary S.1 and S.2, Figure 2, Supplementary Table S3)

```bash
python code/sim/make_settings.py > code/sim/settings_A1.tsv   # the 60 settings (already here)
bash code/sim/run_all.sh <workers>              # 1,000 replicates per setting
bash code/sim/bench_A1.sh
python code/sim/check_bench.py                  # replicates 0 to 7 equal the benchmark
python code/sim/recompute_qfdrp.py --workers 8  # per-pair qFDRP (needs code/mHapCPEL_qfdrp)
python code/sim/summarize_A1.py
python code/sim/figure2_A1.py                   # Figure 2
python code/sim/supp_figures_A1.py              # Supplementary Figures S1.1 to S1.3 and S2.1
python code/sim/make_table_S3.py results/A1_simulations/tables \
    results/A1_simulations/tables/Supplementary_Table_S3.xlsx code/sim/settings_A1.tsv
```

Every replicate draws its random numbers from streams seeded by (seed = 20261204, replicate,
stage), so the results do not depend on the number of workers. Each run stores the simulated
reads, the fitted parameters, all model-based and empirical metric values, the test statistics
and P values, and checksums of the source files. `recompute_qfdrp.py` replays the stored reads
and permutation seeds: it first reproduces the stored values of all 11 empirical metrics and
the stored qFDRP P values exactly, then computes the per-pair qFDRP and its test.

## WGBS atlas (Figure 3, Supplementary S.5)

```bash
MHAP_DIR=<merged atlas mHap files> CPG=<hg38_CpG.gz> TABIX=<tabix> \
    bash code/A2/run_read_terms.sh 8            # results/A2_atlas/terms/
Rscript code/A2/atlas_decomposition.R           # results/A2_atlas/decomposition/
Rscript code/A2/figure3b_s5.R                   # results/A2_atlas/figures/
```

`atlas_read_terms.py` recomputes, from the reads, the counts behind MML, MCR and CHALM with the
semantics of mHapSuite stat; `atlas_decomposition.R` checks that they equal the mHapSuite output
at every promoter of every group.

## CCLE lung cancer cell lines (Figure 4, Supplementary S.4)

```bash
Rscript code/A5/reproduce_submitted.R results/A5_ccle/reproduce_submitted
Rscript code/A5/decompose_chalm.R results/A5_ccle/decompose_chalm
Rscript code/A5/figure_decomposition.R
Rscript code/A5/figure4a_tests_reads.R results/A5_ccle/figure4a
Rscript code/A5/figure4.R results/A5_ccle/figure4
Rscript code/A5/mcr_only_robustness.R results/A5_ccle/mcr_only_robustness
```

## mHapSuite options of the CCLE analysis

The submitted promoter metrics are reproduced exactly by `stat -metrics MM MCR CHALM -k4Plus 4`
without `-cutReads`, the command in `code/CCLE_submitted/cmd_mHapSuite_CCLE_lung.sh`:

```bash
JAR=<mHapSuite jar> CPG=<hg19_CpG.gz> bash code/A8/stat_variants.sh <SRX> <SRX.mhap.gz> results/A8_mhapsuite
python code/A8/compare_stat.py data/raw/ccle_expression/methylation_CCLE_LUNG/<SRX>.txt \
    results/A8_mhapsuite/<SRX>.*.tsv
python code/A8/overlap_check.py results/A8_mhapsuite --jar <mHapSuite jar> --htslib <dir with bgzip, tabix>
python code/A8/spillover.py <SRX.mhap.gz> <hg19_CpG.gz> data/ref/GREATv4.genes.promoter_UD1000.hg19.bed \
    data/raw/ccle_expression/methylation_CCLE_LUNG/<SRX>.txt results/A8_mhapsuite/spillover_<SRX>.tsv
```

## Implementation tests

```bash
python -m pytest -q code/tests
MHAPCPEL_SRC=$PWD/code/mHapCPEL_qfdrp/src python -m pytest -q code/tests   # same suite on e1bafc9
python code/tests/make_audit_report.py results/A7_audit
python code/tests/fdrp_definitions.py results/A7_audit/fdrp
python code/tests/mhapsuite_audit.py results/A7_audit/mhapsuite \
    --jar <mHapSuite jar> --htslib <dir with bgzip, tabix>
```

The reference functions enumerate all 2^N methylation states and share no code with mHapCPEL.
The tests check the closed-form metrics, the likelihood of partially observed reads, the read
sampler, the sign symmetry of the model, the empirical metrics of Supplementary Table S2 and
the granularity of the permutation P values.
