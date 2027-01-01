# Case Study: Kenya Cash-Transfer Experiment (Section 6 and Supplementary Material)

This directory reproduces the empirical re-analysis of Egger et al. (2022) in Section 6 (Figure 1) and the Supplementary Material tables using the [`generalClusterExp`](https://github.com/yihuihe4Wharton/generalClusterExp) package.

## Overview

The analysis compares three estimators on the same public 1 km and 2 km village proximity networks constructed from the Egger et al. (2022) public replication archive:

- Difference-in-means (DIM) estimator of Hudgens and Halloran (2008)
- Cluster-level inverse-probability-of-treatment weighted (IPTW) estimator of Leung (2025)
- Marginal Radon--Nikodym (MRN) estimator of He and Tchetgen Tchetgen (2026)

Separately, published benchmark estimates from Leung (2025) (Table 3 and Supplement Tables SA.4.1--SA.4.3, based on restricted centroid distances) are stored and checksum-validated in `output/leung_published_benchmark.csv`. See `DATA.md` for raw data download instructions and `REPLICATION_AUDIT.md` for the technical audit.

## Running

1. Install the companion package:
   ```r
   remotes::install_github("yihuihe4Wharton/generalClusterExp")
   ```
2. Download the four public `.dta` files from the Egger et al. (2022) replication archive into `case_study/data/egger2022/` (see `DATA.md`), or set `GCE_CASE_DATA` to your local data directory.
3. Run the pipeline from the repository root:
   ```bash
   Rscript case_study/run_all.R
   Rscript case_study/05_paper_tables.R
   Rscript case_study/07_plot_results.R
   ```

Optional environment variables: `GCE_CASE_DATA` (path to raw data directory, default `case_study/data`), `GCE_PKG_ROOT` (optional path to local `generalClusterExp` source checkout; if unset, loads the installed `generalClusterExp` package), and `GCE_RADII` (default `1,2`).

## Files

| File | Purpose |
|---|---|
| `DATA.md` | Egger et al. (2022) public data download paths and SHA-256 checksums |
| `00_setup.R` | Paths, design constants, outcome definitions, and package loader |
| `01_build_data.R` | Village-level panels and public 1 km / 2 km annulus networks |
| `02_leung_reference.R` | Direct R implementation of Leung's estimator for numerical verification |
| `02_published_benchmark.R` | Published numerical targets from Leung (2025) at 1.6 and 2 km |
| `03_run_comparison.R` | DIM, IPTW, and MRN estimation |
| `04_tables.R` | General CSV and LaTeX table builders |
| `05_paper_tables.R` | Manuscript and Supplementary Material LaTeX tables |
| `07_plot_results.R` | Generates Figure 1 (`output/figure_case_study_comparison.pdf`) |
| `run_all.R` | End-to-end driver script |
| `REPLICATION_AUDIT.md` | Technical audit of the public vs. restricted distance matrices |
