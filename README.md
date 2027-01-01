# Replication Materials: Design-based Nonparametric Inference for Two-Stage Randomized Trials under Complex Dependence

This repository contains the replication code and aggregate outputs for:

> Yihui He and Eric J. Tchetgen Tchetgen (2026). *Design-based Nonparametric Inference for Two-Stage Randomized Trials under Complex Dependence.*

The estimator implementations live in the companion R package [`generalClusterExp`](https://github.com/yihuihe4Wharton/generalClusterExp).

## Repository structure

- `simulation/` — Monte Carlo simulation scripts, configuration files, table builders, and pre-computed summary tables reproducing Section 5 (Table 1) and the Supplementary Material simulation tables.
- `case_study/` — Empirical re-analysis of the Egger et al. (2022) Kenya cash-transfer experiment reproducing Section 6 (Figure 1) and the Supplementary Material case-study tables.

## Prerequisites

Install the companion R package from GitHub along with the required CRAN packages:

```r
install.packages(c(
  "Matrix", "data.table", "ggplot2", "haven", "optparse",
  "igraph", "cluster", "doParallel", "foreach", "remotes"
))
remotes::install_github("yihuihe4Wharton/generalClusterExp")
```

## 1. Simulation study (Section 5 and Supplementary Material)

All simulation scripts are self-contained under `simulation/`.

- **Rebuild the LaTeX tables from the pre-computed 2,000-replication summaries** (instant):
  ```bash
  cd simulation
  bash build_sim_tables.sh
  ```
- **Re-run the full Monte Carlo study** (2,000 replications across $N \in \{500, 1000, 2000\}$ and $\rho \in \{0, 0.5, 1\}$ under both independent Bernoulli and complete cluster randomization; see `simulation/README.md` for details and HPC submission):
  ```bash
  cd simulation
  Rscript test_server.R --config_file=config_main_binom.txt --ncores=8
  Rscript test_server.R --config_file=config_main_hypergeom.txt --ncores=8
  ```

## 2. Kenya cash-transfer case study (Section 6 and Supplementary Material)

Raw survey datasets from Egger et al. (2022) are large (~2.9 GB) and are not redistributed in this repository. All four required `.dta` files come from the public replication package of Egger et al. (2022) (*Econometrica*); see [`case_study/DATA.md`](case_study/DATA.md) for exact download paths and SHA-256 checksums.

Once the four `.dta` files are placed under `case_study/data/egger2022/` (or pointed to via `GCE_CASE_DATA`):

```bash
Rscript case_study/run_all.R
Rscript case_study/05_paper_tables.R
Rscript case_study/07_plot_results.R
```

Aggregate estimates, tables, and Figure 1 (`case_study/output/figure_case_study_comparison.pdf`) are already included in `case_study/output/` so tables and plots can also be inspected or regenerated directly without downloading the raw data.
