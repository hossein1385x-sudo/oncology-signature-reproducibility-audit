# Computational Reproducibility, Data Leakage, and Leakage-Resistant Benchmarking of Oncology Prognostic Gene Signatures (S01–S20)

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![R Version](https://img.shields.io/badge/R-4.5.3-276DC3.svg)](results/l3/l3_session_info.txt)

## Overview

This repository contains the complete, reproducible codebase, audit codebooks, standardized inputs, and statistical outputs for a three-phase preregistered meta-research audit of **20 published oncology prognostic gene/lncRNA signature studies (`S01`–`S20`)**:

- **Phase L1 (Quantitative Extraction):** Extraction of reported training, internal validation, and external validation discrimination metrics (`C-index`, 1/3/5-year time-dependent `AUC`) and methodological/PROBAST risk-of-bias indicators across all 20 studies.
- **Phase L2 (Computational Reproducibility & Code Audit):** Line-by-line static and empirical execution audit of all 19 code-matched GitHub repositories (`S06` excluded from code-matched denominators due to repository-manuscript mismatch), including dependency installation sweeps and minimized empirical reconstructions.
- **Phase L3 (Leakage-Resistant Nested Cross-Validation Benchmark):** Standardized, leakage-resistant (downstream leakage eliminated conditional on published gene panels; upstream gene-selection leakage remains) `5 × 5` repeated nested cross-validation (`25` outer test folds per study) across **10 evaluable studies (`S01, S02, S07, S09, S12, S13, S14, S15, S17, S20`)**, comparing **Simple linear learners** (`Ridge_Cox`, `LASSO_min`, `LASSO_1se`, `ElasticNet`, `Stepwise_Cox`, `Univariate_Cox`) against **Complex nonlinear learners** (`RSF`, `GBM_Cox`) on an equal footing.

---

## Key Findings

### 1. Phase L2 Computational Reproducibility Barriers (`n = 19` code-matched studies)
| Reproducibility Indicator / Barrier | Count (`n/19`) | Prevalence (%) |
| :--- | :---: | :---: |
| Out-of-the-box raw execution pass | 0 / 19 | 0.0% |
| Empirical reconstruction / verification pass (after intervention) | 9 / 19 | 47.4% |
| Undefined objects or schema bugs | 16 / 19 | 84.2% |
| Code–manuscript discrepancy | 12 / 19 | 63.2% |
| Hardcoded local file paths | 11 / 19 | 57.9% |
| Fatal R syntax / parse errors | 7 / 19 | 36.8% |
| Private, deleted, or obsolete packages (`RisktypeProfiler`, `CoxBoost`, `estimate`) | 4 / 19 | 21.1% |
| Computational environment documented (positive practice) | 3 / 19 | 15.8% |

### 2. Phase L3 Performance Inflation (`Delta = Reported L1 − Clean Nested-CV L3`)
Across the **9 cohort-matched studies** with verified primary discrimination metrics (`S01, S02, S07, S09, S13, S14, S15, S17, S20`):
- **Mean Reported L1:** `0.745` vs. **Mean Clean Nested-CV L3:** `0.649`
- **Mean Performance Inflation (`Delta`):** **`+0.096`** (Median: `+0.109`; 95% Bootstrap CI: `[+0.044, +0.151]`)
- **Hypothesis Tests:** One-sided paired Wilcoxon `P = .002`; one-sided paired t-test `P = .006`; two-sided exact sign-flip permutation `P = .004`.
- Because published gene panels were selected across whole cohorts, upstream gene-selection leakage remains; `+0.096` is therefore a conservative lower bound on end-to-end inflation.

### 3. Simple Linear vs. Complex Nonlinear Learners Conditional on Published Gene Panels (`k = 10` studies)
- **Win Rate:** Simple models outperformed Complex models in **8 / 10 studies** (`S01, S02, S07, S13, S14, S15, S17, S20`).
- **Mean C-index:** Simple `0.6420` (SD `0.0942`) vs. Complex `0.6263` (SD `0.0866`); Mean difference (`Complex − Simple`) = **`−0.0157`** (95% Bootstrap CI: `[−0.0329, −0.0016]`; Exact permutation `p = 0.0566`).
- **Multi-Gene Ranking (`k = 9`, excluding single-feature `S13`):** All 5 linear Cox models ranked ahead of nonlinear models (`Ridge_Cox = 0.6482`, `LASSO_min = 0.6475`, `ElasticNet = 0.6458`, `Stepwise_Cox = 0.6387`, `LASSO_1se = 0.6383`, `RSF = 0.6357`, `GBM_Cox = 0.6354`; Friedman `chi² = 10.05`, `p = 0.1227`).
- **Provenance Sensitivity:** Direction was consistent across both archived-repository studies (`k = 5`, Mean `Complex − Simple = −0.0209`) and Xena/TCGA reconstructed studies (`k = 5`, Mean `Complex − Simple = −0.0106`).

---

## Anti-Leakage Architecture (Phase L3)

Every data-dependent transformation is fit **strictly inside each outer training fold** and frozen before application to the outer test fold. This eliminates downstream modeling, preprocessing, tuning, and cutoff leakage conditional on published gene panels; it does not remove upstream gene-selection leakage from whole-cohort panel selection:
1. Event-stratified repeated outer CV (`5 repeats × 5 folds = 25` outer test folds; deterministic `seed = 20260101`).
2. Median imputation, zero/near-zero variance filtering, and gene-wise Z-score scaling (`mean`, `SD`) fit only on outer training folds.
3. Univariate Cox screening (`BH-FDR < 0.10` with logged top-`k` fallback) fit only on outer training folds.
4. Inner 5-fold CV hyperparameter tuning (`glmnet`, `gbm`) fit only on outer training folds.
5. Risk dichotomization cutoff frozen at `median(lp_train)` and transferred to outer test folds (no `surv_cutpoint`, no test-set median recomputation).
6. Out-of-fold evaluation of Harrell's C-index, 1/3/5-year `timeROC` AUC, calibration slope, and frozen-cutoff log-rank `p`-value.

---

## Repository Structure

```text
.
├── README.md
├── LICENSE
├── .gitignore
├── renv.lock                                      # Locked R package versions (R 4.5.3)
├── scripts/
│   ├── 01_pubmed_sampling_and_repo_scan_v2.R      # Sampling & repository discovery
│   ├── 01b_interactive_screening_helper.R         # Screening workflow
│   ├── 01c_pmc_fast_repo_scanner_v2.R             # PMC GitHub link scanner
│   ├── 01d_github_audit_dumper.R                  # Repository metadata & commit freeze
│   ├── 02_freeze_deviations_and_repos.R           # Archive freeze
│   ├── 02b_freeze_repos_via_httr.R                # HTTP commit archive fetcher
│   ├── fetch_l1_fulltexts.py                      # Full-text retrieval for L1
│   ├── run_l2_preflight_audit.py                  # Static syntax/path/dependency audit
│   ├── run_l2_s02_s20.py                          # L2 empirical checks (S02, S20)
│   ├── run_l2_s05_s12.py                          # L2 empirical checks (S05, S12)
│   ├── run_l2_s07_s03.py                          # L2 empirical checks (S07, S03)
│   ├── run_l2_s16_s17.py                          # L2 empirical checks (S16, S17)
│   ├── run_l2_final_sweep.py                      # Post-dependency-install sweep
│   ├── build_xena_l3_inputs.r                     # TCGA-HNSC L3 input builder (S09, S14)
│   ├── build_brca_s01_s15.r                       # TCGA-BRCA L3 input builder (S01, S15)
│   ├── run_l3_nested_cv_benchmark.r               # Leakage-resistant L3 Nested CV engine (v4.0)
│   └── run_l3_stats_and_plots_600dpi.r            # Statistical synthesis & 600 DPI figures
├── data/
│   ├── codebook/
│   │   ├── screening_log_final_v4.csv
│   │   ├── included_studies_20_master.csv
│   │   ├── repo_inventory_20.csv
│   │   ├── deviations_log.csv
│   │   ├── audit_leakage_probast_FINAL_20.csv
│   │   ├── l1_extraction_master_FINAL_20.csv
│   │   └── l2_reproducibility_master_FINAL_20.csv
│   └── l3_inputs/
│       └── S01.csv ... S20.csv                    # 10 standardized L3 input matrices
└── results/
    ├── l2/                                        # L2 preflight & reconstruction CSVs
    ├── l3/                                        # L3 fold-level, summary, logs & sessionInfo
    └── stats_and_figures/                         # Statistical report, tables & 600 DPI PNG/PDF figures
```

*Note: Third-party archived repositories (`data/archived_repos_zip/`) and raw multi-hundred-megabyte UCSC Xena count matrices are excluded from GitHub due to file-size limits and third-party copyright. Exact commit hashes for all 20 frozen repositories are recorded in `data/codebook/repo_inventory_20.csv`.*

---

## Reproducing Phase L3 & Figures

1. **Restore R environment** (R 4.5.3; key packages: `survival`, `glmnet`, `timeROC`, `randomForestSRC`, `gbm`, `ggplot2`, `data.table`):
   ```r
   renv::restore()
   ```
2. **Run the Leakage-Resistant Nested CV Benchmark (Phase L3):**
   ```r
   Rscript scripts/run_l3_nested_cv_benchmark.r --input_dir data/l3_inputs --out_dir results/l3
   ```
3. **Generate All Statistical Tests and 600 DPI Publication Figures:**
   ```r
   source("scripts/run_l3_stats_and_plots_600dpi.r")
   ```

---

## Author & Contact

- **Seyed Hossein Hosseini**
- **ORCID:** [0009-0002-4821-7543](https://orcid.org/0009-0002-4821-7543)
- **GitHub:** [@hossein1385x-sudo](https://github.com/hossein1385x-sudo)
- **Email:** hossein1385x@gmail.com
