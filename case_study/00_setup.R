##############################################################
# Case study: Egger et al. (2022) GE cash-transfer experiment.
#
# Standalone analysis code: it loads generalClusterExp from source and lives
# outside the package, so nothing here ships with the package build.
#
# Replaces the cluster-level IPTW analysis of Leung (2025) --- the empirical
# application in `app_elig.py` / `app_nonelig.py` of his online supplement ---
# with the estimators of He and Tchetgen Tchetgen (2026), and reports both
# side by side. Leung's own estimator is `iptw()` in this package
# (Proposition 3.9(iv)), so the comparison is IPTW vs MRN on identical data,
# identical network and identical assignment law.
#
# Only the case study is ported. The Monte Carlo study of the supplement
# (`monte_carlo.py`, `latex_tables.py`, `plot_clusters.py`) is out of scope.
##############################################################

suppressPackageStartupMessages({
  library(haven)
  library(data.table)
  library(Matrix)
})

## ---- paths -------------------------------------------------------------

# Root of the shared raw-materials directory (case_study/data). Override with
# the GCE_CASE_DATA environment variable.
# run_all.R resolves this before sourcing; the fallback assumes the caller's
# working directory is this script's own directory.
if (!exists("DATA_ROOT")) {
  DATA_ROOT <- Sys.getenv("GCE_CASE_DATA", "")
  if (!nzchar(DATA_ROOT)) {
    DATA_ROOT <- normalizePath(file.path(getwd(), "data"), mustWork = FALSE)
  }
}

# Optional local path to the generalClusterExp package sources. If unset or
# absent, load_generalClusterExp() loads the installed CRAN/GitHub package.
if (!exists("PKG_ROOT")) {
  PKG_ROOT <- Sys.getenv("GCE_PKG_ROOT", "")
}

FILES <- list(
  village   = file.path(DATA_ROOT, "egger2022/data/GE_VillageLevel_ECMA.dta"),
  household = file.path(DATA_ROOT, "egger2022/data/GE_HHLevel_ECMA.dta"),
  census    = file.path(DATA_ROOT, "egger2022/data/GE_HH-Census_Analysis_HHLevel.dta"),
  buffers   = file.path(DATA_ROOT,
                        "egger2022/rawdata/VillageBuffers_GE_HHs_1km_Increments_PUBLIC.dta"),
  # Optional synthetic file from Leung (2025); only needed if GCE_DIST_SRC=distmatrix.
  distmat   = file.path(DATA_ROOT,
                        "leung2025/data-results/data/villages_extended_distancematrix.dta")
)
required_files <- FILES[c("village", "household", "census", "buffers")]
if (identical(Sys.getenv("GCE_DIST_SRC", "buffers"), "distmatrix")) {
  required_files <- FILES
}
missing <- vapply(required_files, function(f) !file.exists(f), logical(1))
if (any(missing)) {
  stop("Missing raw data: ", paste(required_files[missing], collapse = ", "),
       ". Download the Egger et al. (2022) public archive (see case_study/DATA.md) ",
       "and place files under case_study/data/ or set GCE_CASE_DATA.")
}

# Everything this pipeline writes goes here.
if (!exists("OUT_DIR")) OUT_DIR <- file.path(getwd(), "output")

## ---- design constants (Egger et al. 2022 two-stage randomization) -------

# Sublocations ("clusters") were randomized to high / low saturation; villages
# ("units") within a sublocation were randomized to treatment, with 2/3 treated
# in high-saturation and 1/3 in low-saturation sublocations. These are exactly
# Leung's p = 2/3 and q = 0.5.
DESIGN <- list(
  dist1   = "binom", params1 = list(prob = 2 / 3),   # regime phi_1 = high saturation
  dist0   = "binom", params0 = list(prob = 1 / 3),   # regime phi_0 = low saturation
  distC   = "binom", paramsC = list(prob = 0.5)      # cluster-level assignment
)

## ---- outcomes (identical list and order to Leung's app_*.py) -----------

OUTCOMES <- c(
  "p2_consumption_wins_PPP", "nondurables_exp_wins_PPP",
  "h2_1_foodcons_12mth_wins_PPP", "h2_3_temptgoods_12_wins_PPP",
  "durables_exp_wins_PPP", "p1_assets_wins_PPP",
  "h1_10_housevalue_wins_PPP", "h1_11_landvalue_wins_PPP",
  "p3_totincome_wins_PPP", "p11_6_nettransfers_wins2_PPP",
  "tottaxpaid_all_wins_PPP", "totprofit_wins_PPP",
  "p3_3_wageearnings_wins_PPP"
)

OUTCOME_LABELS <- c(
  "consumption", "non-durable", "food", "temptation", "durable", "assets",
  "housing", "land", "income", "transfers", "tax", "profits", "earnings"
)

# Overall effect on eligibles as reported by Egger et al. (2022), Table I,
# columns 1 (reduced form) and 2 (IV); reproduced from Leung's app_elig.py so
# that the ported tables keep his reference columns. Order: estimate, SE per
# outcome, in the order of OUTCOMES.
EGGER_RF <- c(293.59, 60.11, 187.65, 58.59, 72.04, 36.96, 6.55, 5.79, 95.09,
              12.64, 178.78, 24.66, 376.92, 26.37, 51.28, 186.22, 79.43, 43.80,
              -1.68, 6.81, 1.94, 1.28, 26.24, 23.67, 42.43, 32.23)
EGGER_IV <- c(338.57, 109.38, 227.20, 99.63, 133.84, 63.99, 5.91, 8.82, 109.01,
              20.24, 183.38, 44.26, 477.29, 38.80, 158.47, 260.91, 135.70, 92.10,
              -7.43, 13.06, -0.09, 2.02, 35.85, 47.66, 73.66, 60.82)

## ---- load the package under development --------------------------------

#' Source the package R/ directory (avoids needing an installed build).
load_generalClusterExp <- function(pkg_root = "") {
  if (nzchar(pkg_root) && dir.exists(file.path(pkg_root, "R"))) {
    for (f in list.files(file.path(pkg_root, "R"), pattern = "[.]R$", full.names = TRUE)) {
      source(f, local = globalenv())
    }
    return(invisible(TRUE))
  }
  if (requireNamespace("generalClusterExp", quietly = TRUE)) {
    suppressPackageStartupMessages(library(generalClusterExp))
    return(invisible(TRUE))
  }
  stop("Package 'generalClusterExp' is not installed and GCE_PKG_ROOT is not set. ",
       "Install it via remotes::install_github('yihuihe4Wharton/generalClusterExp').")
}
