# Analysis scripts of the revision

Scripts for the analyses added or redone in the revision of "Unified quantification of DNA
methylation haplotype metrics under a discrete probability distribution model"
(Bioinformatics Advances). The mHapCPEL software itself is in `../src`.

Run every command from this folder (`scripts/`). Inputs go to `data/raw/` and outputs to
`results/`; of these, only the small inputs of the CCLE analysis in `data/raw/ccle_expression/`
are tracked. The folder names follow the items of the response to the reviewers (A1
simulations, A2 WGBS atlas, A3 read placement, A4 read-pair and concordance metrics, A5 CCLE cell
lines, A6 expression association simulation, A7 implementation tests, A8 mHapSuite options); `F1` redoes
Figure 1; `fix` holds the update of the stored CPEL
fits with the corrected estimator of mHapCPEL commit 6d8e3eb (see Setup).

| Paper | Scripts |
|---|---|
| Figure 1 (the five metrics over the CPEL parameters; reads and table of panel F) | `code/F1/` |
| Supplementary S.1 and S.2 (seeded simulations), Figure 2, Supplementary Figures S1.1 to S1.3 and S2.1, Supplementary Table S3 | `code/sim/` |
| Figure 3, Section 3.3, Supplementary S.5 and Figure S5.1 (CHALM versus MML + MCR in the WGBS atlas) | `code/A2/`, `code/atlas_submitted/get_meth.py` |
| Figure 4, Supplementary S.4, Supplementary Tables S4 and S5, Supplementary Figures S4.1 and S4.2 (lung cancer cell lines of the CCLE) | `code/A5/`, `code/CCLE_submitted/cmd_mHapSuite_CCLE_lung.sh`, `code/data/download_a5_refs.sh` |
| mHapSuite options behind the CCLE promoter metrics | `code/A8/` |
| Supplementary S.3 (eleven empirical metrics on the simulated reads, mixture scenario M, CPEL fits under a mixture), Supplementary Figures S3.1 and S3.2, the empirical sheets of Supplementary Table S3 | `code/A4/` |
| Supplementary S.6 (read placement: WGBS-like and RRBS-like reads), Supplementary Figures S6.1 and S6.2, Supplementary Table S6 | `code/A3/` |
| Supplementary S.7 (expression associations missed by MML, simulated from the CCLE cell lines; tests on CPEL-based metrics; reads from other distributions), Supplementary Figures S7.1 and S7.2, Supplementary Table S7 | `code/A6/` |
| Update of the stored CPEL fits with the corrected estimator (mHapCPEL 6d8e3eb) | `code/fix/` |
| Tests of the mHapCPEL implementation against the equations of the paper | `code/tests/` |

## Layout

```
code/
  MHAPCPEL_COMMIT      mHapCPEL commit the simulations were run with (905ffea; CPEL fits updated
                       with 6d8e3eb, see Setup)
  patches/             mHapCPEL_qfdrp_per_pair.patch: the change from 905ffea to e1bafc9 (qFDRP)
  F1/                  Figure 1 (one region of four CpG sites)
    f1lib.py             exact metrics by enumeration of the 16 states; empirical metrics of complete reads
    landscape.py         panels A to E: exact values on the 2000 x 2000 grid of ../Stat_para, closed-form
                         checks, and the mHapCPEL functions of 72e636a and 6d8e3eb on the same grid
    panel_f.py           panel F: metrics of the drawn reads, exact values, sampling ranges with 16 reads
    panelF_reads_published.json  the 16 reads drawn at each of the five points of the submitted panel F
    figure1.py           Figure 1 from the exact values, all heatmaps on one colour scale from 0 to 1
    check_legacy.py      error maps of the mHapCPEL functions against the exact values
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
    promoter_annotation.R  CpG island overlap and CpG content of the promoters
    per_gene_expression_cor.R  per-gene correlation with expression across the lines, with
                         permutations of the lines (Supplementary Figure S4.1)
    mcr_only_enrichment.R  CpG content and gene sets of the MCR-only promoters (Supplementary
                         Figure S4.2)
    figure_s4_1.py, figure_s4_2.py  Supplementary Figures S4.1 and S4.2
  CCLE_submitted/
    cmd_mHapSuite_CCLE_lung.sh  mHapSuite stat per cell line, as submitted
  A8/
    stat_variants.sh     reruns mHapSuite stat on one CCLE mHap file with several option sets
    compare_stat.py      compares a rerun with the submitted output, column by column
    overlap_check.py     how stat counts reads that extend beyond a region (with and without -cutReads)
    spillover.py         share of promoter CpG calls that lie outside the promoter
  A4/                  empirical metrics and mixtures (Supplementary S.3)
    run_sim_mixture.py   scenario M: group 1 a 50:50 mixture of (2, 1) and (-2, 1), group 2 (0, 0)
    population_values.py population values of the eleven metrics by enumeration of the 2^N states
    population_values_all.py  the same for every scenario of S.1 to S.3 (Supplementary Table S3)
    summarize_A4.py      rejection rates (scenarios A to D from the S.2 runs of code/sim, and M),
                         CPEL estimates under the mixture, Supplementary Figure S3.1
    build_table_S3.py    adds the empirical sheets to Supplementary Table S3
    misspecification.py  large-sample CPEL fit (KL projection) of 1,140 two-population mixtures
    nrc_bias.py          finite-sample bias of the empirical NRC
    perm_shape_check.py  permutation test with equal means and different shapes (qFDRP in M)
    figure_S3_2.py       Supplementary Figure S3.2
    atlas/               the eleven metrics at the Figure 3 promoters of the WGBS atlas
      atlas_metric_table.py  one merged atlas mHap file (reads code/A2/atlas_read_terms.py)
      atlas_corr_summary.py  Spearman correlations among the metrics, median over the 82 groups
      run_atlas_all.sh       all groups in parallel, then the summary and Figure S3.2
  A3/                  read placement (Supplementary S.6)
    make_windows.py      windows of 6 or 10 CpG sites in the Figure 3 promoters with their MspI fragments
    run_a3.py            one window size and read layout over the parameter and depth grid
    run_all.sh           every window size and layout
    summarize_a3.py      bias and RMSE of the empirical and CPEL-based estimates, read statistics
    strata_a3.py         bias by read completeness
    figure_s6.py         Supplementary Figures S6.1 and S6.2
    build_table_s6.py    Supplementary Table S6
    check_optimum.py     fitted parameters against multistart Powell searches (S.6, "Estimates")
    check_polish.py, check_residual.py, repro_fail.py  diagnostics of the estimator fix
  A6/                  expression associations missed by MML (Supplementary S.7)
    extract_windows.py   CCLE promoters, one window of 10 CpG sites each (chosen from read coverage
                         only) and the reads of every cell line clipped to it
    a6lib.py             enumeration of the 2^N states: population values, likelihood, empirical metrics
    fit_windows.py       CPEL fit per window and cell line on the real reads (mHapCPEL 6d8e3eb);
                         --check compares the likelihood and metrics with mHapCPEL
    simulate.py          scenarios, simulated reads with the real coverage, expression models M1 to M3,
                         tests per gene, Benjamini-Hochberg
    summarize_a6.py      power, FDR and calibration; variation of the drivers; simulated versus real metrics
    figure_s7.py         Supplementary Figure S7.1
    cpel_tests.py        tests on CPEL-based metrics: the reads of simulate.py regenerated, every window
                         and line refitted in every scenario and replicate, tests paired with simulate.py
    bench_cpel_fits.py   timing benchmark of those fits
    misspec_check.py     reads drawn from CPEL, a Markov chain with site-specific levels or a
                         two-population mixture: bias and across-line correlation of the empirical and
                         CPEL-based metrics with their region-level values
    figure_s7_2.py       Supplementary Figure S7.2, and the paired power differences
    build_table_s7.py    Supplementary Table S7 (spreadsheet; needs openpyxl)
  fix/                 corrected CPEL estimator (mHapCPEL 6d8e3eb) applied to the stored fits
    polish_runs.py       A1 and A4 runs: refits, model-based metrics and tests
    polish_a3.py         A3 runs: refits and model-based metrics
    polish_summary.py    how many fits and test decisions changed, by block and missingness
    compare_tables.py    old versus updated summary tables, cell by cell
    a1_numbers.py, a3_numbers.py  every number quoted in the paper from A1/A4 and A3, from a tables folder
    m_compare.py         scenario M: rejection rates and CPEL fits, old versus updated runs
  tests/
    cpel_audit_lib.py    reference implementations by enumeration of all 2^N methylation states
    test_cpel_audit.py   pytest suite for mHapCPEL
    mhapsuite_audit.py   mHapSuite stat versus the empirical formulas of Supplementary Table S2
    fdrp_definitions.py  FDRP and qFDRP: original, Supplementary S.3 and mHapCPEL versions
    make_audit_report.py
  data/
    download_ccle_lung.sh  lung cancer cell line mHap files from Zenodo, MD5 checked
    download_a5_refs.sh    CpG islands, gene sets and ChIP-Atlas targets of Supplementary S.4,
                         MD5 checked
data/ref/
  GREATv4.genes.promoter_UD1000.hg19.bed  GREATv4 promoters, TSS +/- 1 kb, hg19 (Figure 4)
  GREATv4.genes.hg38.tsv                  GREATv4 gene TSS, hg38
  atlas_promoters_TSS500_hg38.tsv         the 18,774 promoters of Figure 3 (TSS - 500 to TSS + 499, hg38)
  cpgIslandExt.hg19.txt.gz, msigdb_2024.1/, chipatlas_hg19_target_1kb/
                                          Supplementary S.4; downloaded by code/data/download_a5_refs.sh,
                                          not tracked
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
git clone https://github.com/hhllee9/mHapCPEL.git code/mHapCPEL_fix
git -C code/mHapCPEL_fix checkout 6d8e3eb
git clone https://github.com/hhllee9/mHapCPEL.git code/mHapCPEL_72e636a   # code/F1 only
git -C code/mHapCPEL_72e636a checkout 72e636a
```

The simulations were run with mHapCPEL at commit 905ffea (A1, A3) and e1bafc9 (A4). Commit
e1bafc9 changes only the empirical qFDRP, which now gives every read pair equal weight as in
Scherer et al. (2020); `recompute_qfdrp.py` and `code/A4` use it. Commit 6d8e3eb corrects the CPEL
estimator: `est_theta_sa` could stop before reaching the maximum of the likelihood, and now ends
with a local search (`Inference.polish_estimate`). The scripts in `code/fix` apply this search to
every stored fit and recompute the model-based metrics and tests; because the search draws no
random numbers, this gives the same results as rerunning the simulations with 6d8e3eb, which
the scripts check by rerunning random replicates with their seeds. All model-based results in
the paper come from the updated runs (`results/*_fix`). Without network access, applying `code/patches/mHapCPEL_qfdrp_per_pair.patch` to a copy
of `code/mHapCPEL` gives the same files.

Commit 72e636a (2026-07-01, the first public commit) is used only by `code/F1`, which compares
the closed-form functions that drew Figure 1 with the exact values.

Other software: R 4.6.1 with ggplot2 4.0.3, patchwork 1.3.2, ggbeeswarm 0.7.3 and GenomicRanges
1.64.0 and BSgenome.Hsapiens.UCSC.hg19 1.4.3 (Bioconductor); mHapSuite 2.1 (Java 8); htslib (bgzip, tabix); bedtools 2.x.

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

- **Reference files of Supplementary S.4**: `bash code/data/download_a5_refs.sh` downloads into
  `data/ref/` the CpG islands of the UCSC table cpgIslandExt (hg19), four collections of MSigDB
  2024.1 (Hallmark, C2 CGP, C3 TFT GTRD and C8; Liberzon et al., 2015) and the ChIP-Atlas target
  genes of ASCL1, NEUROD1 and POU2F3 (hg19, peak within 1 kb of the TSS; Zou et al., 2024), about
  11 MB in all, and checks their MD5. ChIP-Atlas regenerates its target gene files when it adds
  experiments, so a later download can differ (the script then warns); the paper used the files
  dated 2 February 2025 on the ChIP-Atlas server (downloaded on 2026-12-08). From these,
  `mcr_only_enrichment.R` takes the experiments on SCLC lines: ASCL1, 7 experiments on DMS 53,
  NCI-H128, NCI-H1963, NCI-H2107 and NCI-H889; NEUROD1, 8 on DMS 53, NCI-H446, NCI-H524 and
  NCI-H82; POU2F3, 23 on COR-L311, NCI-H1048, NCI-H211 and NCI-H526. ChIP-Atlas has no INSM1
  data.

- **Extracted mHap files** (Supplementary S.7): `code/A6/extract_windows.py` reads the mHap files
  of the 171 lines from `data/interim/ccle_mhap/` (`<SRX>.mhap.gz` with the `.tbi` index, as in the
  two Zenodo archives) and needs `tabix` on the PATH and the hg19 CpG file of mHapSuite (`--cpg`):

  ```bash
  mkdir -p data/interim/ccle_mhap && cd data/interim/ccle_mhap
  for t in SCLC NSCLC; do tar -xzf ../../raw/ccle_lung_zenodo20719439/${t}_mhap.tar.gz; done
  ```

- **Inputs of the WGBS atlas analysis** (Figure 3): the WGBS data of the human cell-type
  methylation atlas (Loyfer et al., 2023; GEO GSE186458) in mHap format, merged into 82 groups
  of samples by cell type and source tissue; and, in `data/raw/atlas_promoter_summary/`, the
  mHapSuite stat output of each group from `code/atlas_submitted/get_meth.py`
  (`<group>.tsv.gz`).

## Figure 1 (metrics over the CPEL parameters)

Panels A to E of the submitted Figure 1 were drawn by `../Stat_para/Statistics_Parameters.py` and
`../Stat_para/plot.py`, which evaluate the closed-form functions of `src/Inference.py` at every point
of a 2000 x 2000 grid (alpha and beta from -8 to 8, four CpG sites). Panel F had no script: its reads
are transcribed from the submitted figure into `code/F1/panelF_reads_published.json`. The scripts in
`code/F1` compute the five metrics exactly, by enumeration of the 16 methylation states, and compare
them with the functions of mHapCPEL 72e636a and 6d8e3eb.

```bash
python code/F1/landscape.py results/F1_landscape --step 1    # about 1 h on one thread
python code/F1/panel_f.py results/F1_landscape
python code/F1/figure1.py results/F1_landscape results/F1_landscape/Figure1_redrawn
python code/F1/check_legacy.py results/F1_landscape results/F1_landscape/Figure1_errors
```

The closed forms of PDR and CHALM agree with the enumeration to 1e-14, and MCR is at most 0.747 with
four CpG sites (`range_summary.tsv`, `closed_form_check.tsv`). Over the full grid, the functions of
72e636a differ from the exact values by at most 1.1e-3 (NME) and 2.6e-4 (MML and MCR), at alpha > 0
and beta > 5, and those of 6d8e3eb by at most 5.9e-9 (`legacy_errors.tsv`). In the table of panel F,
the observed values are the metrics of the 16 reads drawn and the theoretical values the exact ones;
with 16 reads the observed NME is biased low, for example 0.80 on average at (0, 0) against 1.00
(`panel_f_table.tsv`). `figure1.py` uses Arial when it is installed.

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

## Corrected CPEL estimator (all model-based simulation results)

```bash
python code/fix/polish_runs.py results/A1_simulations/runs results/A1_simulations_fix/runs --workers 48
python code/fix/polish_runs.py results/A4_readpair/runs results/A4_readpair_fix/runs --workers 16
python code/fix/polish_a3.py results/A3_readplacement results/A3_readplacement_fix --workers 32
python code/fix/polish_summary.py results/A1_simulations_fix/runs results/A4_readpair_fix/runs
python code/sim/summarize_A1.py results/A1_simulations_fix/runs results/A1_simulations_fix
python code/sim/figure2_A1.py results/A1_simulations_fix/runs results/A1_simulations_fix/figures
python code/sim/supp_figures_A1.py results/A1_simulations_fix/runs results/A1_simulations_fix/figures/supp
python code/sim/make_table_S3.py results/A1_simulations_fix/tables \
    results/A1_simulations_fix/tables/Supplementary_Table_S3.xlsx code/sim/settings_A1.tsv
python code/fix/a1_numbers.py results/A1_simulations_fix/tables results/A4_readpair_fix/tables
```

`polish_runs.py` copies `qfdrp_pair.npz`, so the summaries need no new `recompute_qfdrp.py`
run. The A3 and A4 summaries of the updated runs are under the next two headings.

## Empirical metrics and mixtures (Supplementary S.3)

```bash
for M in 5 8; do                                            # scenario M
  python code/A4/run_sim_mixture.py --mode unmat --m $M --n 4 --group1 "0.5:2,1;0.5:-2,1" --group2 "0,0" \
      --reads 20 --missing 0,25,50,75 --workers 32
done
python code/fix/polish_runs.py results/A4_readpair/runs results/A4_readpair_fix/runs --workers 16
python code/A4/summarize_A4.py results/A1_simulations_fix/runs results/A4_readpair_fix
python code/A4/population_values_all.py
python code/A4/build_table_S3.py results/A1_simulations_fix/tables/Supplementary_Table_S3.xlsx \
    results/A1_simulations_fix/tables/A1_rejection_long.csv results/A4_readpair_fix/tables/A4_rejection_long.csv \
    results/A4_readpair/population_values_all.csv Supplementary_Table_S3.xlsx
python code/A4/misspecification.py
python code/A4/nrc_bias.py
python code/A4/perm_shape_check.py
MHAP_DIR=<merged atlas mHap files> CPG=<hg38_CpG.gz> TABIX=<tabix> \
    bash code/A4/atlas/run_atlas_all.sh 8               # Supplementary Figure S3.2
```

Scenarios A to D are the S.2 runs of `code/sim`, whose reads also carry the eleven empirical
metrics; scenario M is simulated by `run_sim_mixture.py` with the same tests.

## Read placement (Supplementary S.6)

```bash
python code/A3/make_windows.py data/ref/atlas_promoters_TSS500_hg38.tsv <GRCh38 FASTA with .fai> \
    results/A3_readplacement/windows.json --N 6 10 --read-length 100 --seed 20261207
bash code/A3/run_all.sh 64
python code/fix/polish_a3.py results/A3_readplacement results/A3_readplacement_fix --workers 32
F=results/A3_readplacement_fix
python code/A3/summarize_a3.py $F/runs $F/tables
python code/A3/strata_a3.py $F/runs $F/tables
python code/A3/figure_s6.py $F/tables/summary_long.csv $F/figures --N 10 --depth 20
python code/A3/check_optimum.py $F/runs $F/tables --per-run 600 --workers 32
python code/A3/build_table_s6.py $F/tables Supplementary_Table_S6.xlsx
python code/fix/a3_numbers.py $F/tables
```

## Expression associations missed by MML (Supplementary S.7)

```bash
R=results/A6_expression
python code/A6/extract_windows.py --n-promoters 3000 --N 10 --seed 2026120706 --cpg <hg19_CpG.gz> \
    --out $R/windows_N10.pkl                  # needs methylation_CCLE_LUNG (see Data)
python code/A6/fit_windows.py --check $R/windows_N10.pkl
python code/A6/fit_windows.py $R/windows_N10.pkl $R/fits_N10.npz --workers 32 --seed 2026120706
python code/A6/simulate.py $R/windows_N10.pkl $R/fits_N10.npz $R/sim --reps 20 --workers 16 --seed 2026120706
python code/A6/summarize_a6.py $R/fits_N10.npz $R/sim
python code/A6/figure_s7.py $R/tables/A6_power.csv $R/figures --R2 0.1
python code/A6/bench_cpel_fits.py $R/windows_N10.pkl $R/fits_N10.npz $R/bench_cpel --windows 100 --workers 64
for st in reads fit tests summary; do
    python code/A6/cpel_tests.py $st $R/windows_N10.pkl $R/fits_N10.npz $R/sim $R/cpel --reps 20 --workers 64
done
python code/A6/misspec_check.py $R/windows_N10.pkl $R/fits_N10.npz $R/misspec --windows 200 --workers 32
python code/A6/figure_s7_2.py $R/cpel $R/misspec $R/figures --R2 0.1 --lines 171
python code/A6/build_table_s7.py $R $R/tables/Supplementary_Table_S7.xlsx
```

`fit_windows.py` uses the corrected estimator of `code/mHapCPEL_fix` (commit 6d8e3eb; another
checkout can be given with `MHAPCPEL_SRC=<its src folder>`). The fit computes the likelihood by
enumerating the 1,024 methylation patterns of a window; `--check` compares it, and the empirical
and population values of the metrics, with mHapCPEL on 200 random window and line pairs. In the paper, 2,041
of the 3,000 promoters drawn had a qualifying window (313,935 fits).

`cpel_tests.py` draws the reads of `simulate.py` again from the same random streams and checks that
their empirical metrics and the rows of the empirical tests are unchanged, so the CPEL-based and the
empirical tests use the same reads and expression values. Its fit stage refits every window and line
in every scenario and replicate (18,836,100 fits, about 16 h on 64 workers); every stage skips the tasks
already done, so an interrupted run can be restarted with the same commands. `misspec_check.py` takes
200 random windows (92,280 fits, about 9 min on 32 workers). `build_table_s7.py` adds the CPEL-based
tests and the sheets of the misspecification check when `$R/cpel` and `$R/misspec` exist.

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
bash code/data/download_a5_refs.sh
Rscript code/A5/promoter_annotation.R results/A5_ccle/annotation
Rscript code/A5/per_gene_expression_cor.R results/A5_ccle/per_gene_cor
Rscript code/A5/mcr_only_enrichment.R results/A5_ccle/mcr_only_enrichment
python code/A5/figure_s4_1.py results/A5_ccle/per_gene_cor results/A5_ccle/per_gene_cor/FigureS4.1
python code/A5/figure_s4_2.py results/A5_ccle/mcr_only_enrichment results/A5_ccle/mcr_only_enrichment/FigureS4.2
```

The last five commands make Supplementary Figures S4.1 and S4.2 and the numbers of the last two
paragraphs of Supplementary S.4. `per_gene_expression_cor.R` needs the output of
`promoter_annotation.R` and takes about 5 minutes on one thread (200 permutations of the lines);
`mcr_only_enrichment.R` needs `results/A5_ccle/decompose_chalm` and `results/A5_ccle/annotation`.
The figure scripts run in the `cpel` environment and use Arial where it is installed.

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
MHAPCPEL_SRC=$PWD/code/mHapCPEL_fix/src python -m pytest -q code/tests     # 216 tests on 6d8e3eb
python -m pytest -q code/tests          # 905ffea: the two tests of the corrected estimator fail
MHAPCPEL_SRC=$PWD/code/mHapCPEL_qfdrp/src python -m pytest -q code/tests   # e1bafc9: likewise
python code/tests/make_audit_report.py results/A7_audit
python code/tests/fdrp_definitions.py results/A7_audit/fdrp
python code/tests/mhapsuite_audit.py results/A7_audit/mhapsuite \
    --jar <mHapSuite jar> --htslib <dir with bgzip, tabix>
```

The reference functions enumerate all 2^N methylation states and share no code with mHapCPEL.
The tests check the closed-form metrics, the likelihood of partially observed reads, the read
sampler, the sign symmetry of the model, the empirical metrics of Supplementary Table S2 and
the granularity of the permutation P values, and that the estimator reaches the maximum of the
likelihood where the annealing alone stopped early (20 fully methylated reads).
