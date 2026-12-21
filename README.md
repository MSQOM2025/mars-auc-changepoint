# MARS-AUC: Multiscale Tail-Adaptive Generalized-AUC Change-Point Detection

This repository contains the reproducible `R` and `Rcpp` implementation, Monte Carlo simulations, sensitivity studies, real-data analysis, and LaTeX manuscript for:

> **Multiscale Tail-Adaptive Generalized-AUC Change-Point Detection Without Moment Assumptions**

## Overview

`MARS-AUC` is a distribution-free multiple change-point detector evaluated over dense deterministic seeded intervals using a compact $[-1, 1]$-bounded dictionary of three antisymmetric rank-score kernels: Wilcoxon (`AUC`), Laplace median (`Laplace`), and Cauchy sine (`Cauchy`), isolated via Narrowest-Over-Threshold (`NOT`). Requiring only continuity of the error distribution, the method avoids finite-moment and uniform-spacing assumptions and adapts automatically to the kernel with the smallest Pitman variance constant across light, exponential, and power-law heavy tails.

## Repository Structure

```text
.
├── codes_paper/
│   ├── 00_mars_auc_core.R                # Rcpp kernels, dense seeded intervals, NOT recursion, and competitors
│   ├── 01_pitman_and_null.R              # Pitman variance constants (Table 1) and null FWER verification (Table 2)
│   ├── 02_pitman_triangle_and_single.R   # 3-panel Pitman non-dominance study (Figure 1) and single-CP benchmarks (Tables 3-4)
│   ├── 03_multi_heterogeneous.R          # Heterogeneous multi-change benchmark (Table 5)
│   ├── 03b_two_scale_stress.R            # Two-scale focal-pulse and subtle-step stress test (Table 6)
│   ├── 04_real_bladder_mars.R            # Bladder cancer array-CGH analysis and residual diagnostics (Section 4.4, Figure 2)
│   └── 04b_cgh_sensitivity.R             # Sensitivity to AR(1) correlation and state-dependent dispersion (Section 4.5, Table 7)
├── results_paper/                        # Generated CSV tables and PDF figures
├── paper_draft.tex                       # Main LaTeX manuscript
├── paper_refs.bib                        # BibTeX bibliography
└── README.md
```

## Requirements

- **R:** Version `4.4.0` or higher.
- **C++ Build Tools:** `Rtools` (Windows), Xcode Command Line Tools (macOS), or `g++` (Linux) for compiling `Rcpp` functions.
- **R Packages:** `Rcpp`, `matrixStats`, `not`, and `ecp` (checked and installed automatically by `codes_paper/00_mars_auc_core.R` if missing).
- **LaTeX (optional, for compiling the manuscript):** `pdflatex` and `bibtex`.

## Reproducibility Design

All Monte Carlo experiments enforce strict **Common Random Numbers (CRN)** isolation:
- `codes_paper/00_mars_auc_core.R` fixes the RNG state via `RNGkind("Mersenne-Twister", "Inversion", "Rejection")`.
- Each simulation scenario and replication sets an isolated `set.seed(...)` prior to generating noise sequences.
- Stochastic competitors (`NOT-HT` and `DAIS-PreAvg`, which internally sample random intervals via `not::not`) execute under separate isolated seeds so they never alter the shared data stream.
- All scripts (`01` through `04b`) can be executed independently in any order with identical numerical outputs.

## How to Run

1. Set the R working directory to the repository root (the directory containing `codes_paper/`).
2. Run the scripts in R or via `Rscript`:

```r
source("codes_paper/01_pitman_and_null.R")
source("codes_paper/02_pitman_triangle_and_single.R")
source("codes_paper/03_multi_heterogeneous.R")
source("codes_paper/03b_two_scale_stress.R")
source("codes_paper/04_real_bladder_mars.R")
source("codes_paper/04b_cgh_sensitivity.R")
```

### Mapping of Scripts to Manuscript Tables and Figures

| Script | Generated Outputs (`results_paper/`) | Manuscript Reference |
| :--- | :--- | :--- |
| `01_pitman_and_null.R` | `table1_pitman_tau.csv`, `table2_null_fwer.csv` | Table 1, Table 2 |
| `02_pitman_triangle_and_single.R` | `table_pitman_triangle.csv`, `fig_pitman_triangle.pdf`, `table3b_kernel_shares.csv`, `table3_single_comparison.csv` | Figure 1, Table 3, Table 4 |
| `03_multi_heterogeneous.R` | `table4_multi_heterogeneous.csv` | Table 5 |
| `03b_two_scale_stress.R` | `table5b_two_scale.csv` | Table 6 |
| `04_real_bladder_mars.R` | `table5_real_bladder_mars.csv`, `fig_real_bladder_mars.pdf` | Section 4.4, Figure 2 |
| `04b_cgh_sensitivity.R` | `table7_sensitivity_ar1.csv`, `table7b_sensitivity_disp.csv` | Section 4.5, Table 7 |

## Real Data

The bladder tumor array-CGH dataset (Stransky et al., 2006, *Nature Genetics* 38(12), 1386–1396) is loaded directly via `data("ACGH", package = "ecp")` in `codes_paper/04_real_bladder_mars.R` (`2215` BAC clones across `43` patients).



## License

The R/Rcpp simulation and implementation code in `codes_paper/` is released under the MIT License.
