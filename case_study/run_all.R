#!/usr/bin/env Rscript
##############################################################
# Driver. Run from anywhere:
#
#   Rscript "<...>/case_study/run_all.R"
#
# Optional environment variables:
#   GCE_CASE_DATA  root of the Egger / Leung replication bundle
#   GCE_PKG_ROOT   root of the generalClusterExp package source
#   GCE_RADII      comma-separated public-annulus radii in km (default "1,2")
#   GCE_DIST_SRC   "buffers" (default) or "distmatrix" (synthetic; see README)
#
# GCE_CASE_OUTPUT overrides output/. Its crn/ subfolder includes the matched
# four-method comparison. Run 07_plot_results.R for both figure versions.
# Optional check from case_study/: Rscript check_crn.R
##############################################################

HERE <- tryCatch({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  # Rscript encodes spaces in --file= as "~+~"; this project's path has one.
  f <- gsub("~+~", " ", f, fixed = TRUE)
  if (length(f)) dirname(normalizePath(f)) else getwd()
}, error = function(e) getwd())

# Load generalClusterExp from GCE_PKG_ROOT if provided, otherwise use the
# installed package (remotes::install_github("yihuihe4Wharton/generalClusterExp")).
PKG_ROOT <- Sys.getenv("GCE_PKG_ROOT", "")
if (!nzchar(PKG_ROOT)) {
  local_pkg <- file.path(HERE, "../../network_misspecification/general_cluster_exp")
  if (file.exists(file.path(local_pkg, "R", "variance.R"))) PKG_ROOT <- local_pkg
}
OUT_DIR <- Sys.getenv("GCE_CASE_OUTPUT", file.path(HERE, "output"))

DATA_ROOT <- Sys.getenv("GCE_CASE_DATA", "")
if (!nzchar(DATA_ROOT)) DATA_ROOT <- normalizePath(file.path(HERE, "data"),
                                                   mustWork = FALSE)
source(file.path(HERE, "00_setup.R"))
source(file.path(HERE, "01_build_data.R"))
source(file.path(HERE, "02_leung_reference.R"))
source(file.path(HERE, "02_published_benchmark.R"))
source(file.path(HERE, "03_run_comparison.R"))
source(file.path(HERE, "04_tables.R"))
load_generalClusterExp(PKG_ROOT)
if (!nzchar(PKG_ROOT) && packageVersion("generalClusterExp") < "0.1.1")
  stop("Set GCE_PKG_ROOT to the updated package or install generalClusterExp >= 0.1.1")

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

RADII <- as.numeric(strsplit(Sys.getenv("GCE_RADII", "1,2"), ",")[[1]])
DIST_SRC <- Sys.getenv("GCE_DIST_SRC", "buffers")

message("Package   : ", PKG_ROOT)
message("Data root : ", DATA_ROOT)
message("Distances : ", DIST_SRC)
message("Radii (km): ", paste(RADII, collapse = ", "))

## ---- run ---------------------------------------------------------------

elig <- run_sample("eligible", radii = RADII, dist_source = DIST_SRC)
none <- run_sample("nonelig",  radii = RADII, dist_source = DIST_SRC)

results <- rbindlist(list(elig$results, none$results), use.names = TRUE, fill = TRUE)
fwrite(results, file.path(OUT_DIR, "results_all.csv"))

# Difference in means: IPT weights on an identity adjacency, network-free and
# therefore the same at every radius. Used as the baseline in the paper figure.
results_dim <- rbindlist(lapply(c("eligible", "nonelig"), run_dim))
fwrite(results_dim, file.path(OUT_DIR, "results_dim.csv"))
write_crn_results(results, results_dim, OUT_DIR)
fwrite(rbindlist(list(cbind(sample = "eligible", elig$networks),
                      cbind(sample = "nonelig",  none$networks))),
       file.path(OUT_DIR, "network_summary.csv"))

## ---- validation against Leung's own code -------------------------------

check <- check_against_leung(results)
fwrite(check, file.path(OUT_DIR, "check_vs_leung_python.csv"))

published <- published_leung_benchmark()
validate_published_benchmark(published)
fwrite(published, file.path(OUT_DIR, "leung_published_benchmark.csv"))
benchmark_file <- file.path(OUT_DIR, "leung_published_benchmark.csv")
benchmark_md5 <- unname(tools::md5sum(benchmark_file))
expected_benchmark_md5 <- "bbae71909af86d71cb57ad3b7e445803"
if (!identical(benchmark_md5, expected_benchmark_md5)) {
  stop("Published Leung benchmark checksum changed: ", benchmark_md5,
       ". Verify every entry against Table 3 and Tables SA.4.1--SA.4.3.")
}
writeLines(c(paste0("md5=", benchmark_md5),
             "source=Leung (2025), Table 3 and Supplement Tables SA.4.1--SA.4.3",
             "radii_km=1.6,2"),
           file.path(OUT_DIR, "leung_published_benchmark_checksum.txt"))

proxy_iptw <- results[method == "iptw",
                      .(sample, r_n, outcome_label, effect,
                        proxy_estimate = estimate, proxy_se = se,
                        proxy_n_used = n_used)]
setnames(proxy_iptw, "r_n", "proxy_r_n")
proxy_iptw[, benchmark_r_n := fifelse(proxy_r_n == 1, 1.6, proxy_r_n)]
published_comparison <- copy(published)
setnames(published_comparison, "r_n", "benchmark_r_n")
benchmark_comparison <- merge(published_comparison, proxy_iptw,
                              by = c("sample", "benchmark_r_n",
                                     "outcome_label", "effect"),
                              all.x = TRUE)
benchmark_comparison[, `:=`(
  estimate_difference = proxy_estimate - estimate,
  se_difference = proxy_se - se)]
fwrite(benchmark_comparison,
       file.path(OUT_DIR, "benchmark_vs_public_proxy.csv"))

## ---- design summary ----------------------------------------------------

cr <- elig$radii$cluster_radii
message(sprintf("Cluster radii  mean %.2f | min %.2f | max %.2f | sd %.2f",
                mean(cr), min(cr), max(cr), sd(cr)))
message(sprintf("Cluster sizes  mean %.2f | min %d | max %d",
                mean(elig$radii$cluster_sizes), min(elig$radii$cluster_sizes),
                max(elig$radii$cluster_sizes)))

## ---- tables ------------------------------------------------------------

N_CLUSTERS <- elig$networks$n_clusters[1]

for (r in RADII) {
  fwrite(table_eligible(results, r),
         file.path(OUT_DIR, sprintf("table_eligible_r%g.csv", r)))
  net <- elig$networks[r_n == r]
  write_latex(
    table_eligible(results, r, latex = TRUE),
    file.path(OUT_DIR, sprintf("table_eligible_r%g.tex", r)),
    caption = sprintf("Effects on eligibles, $r_n=%g$ km", r),
    label = sprintf("tab:elig-r%g", r),
    note = sprintf(paste(
      "%d villages (units), %d sublocations (clusters). Standard errors in",
      "parentheses. IPTW is the cluster-level inverse-probability estimator of",
      "Leung (2025) (Proposition 3.9(iv)); MRN is the marginal",
      "Radon--Nikodym estimator of He and Tchetgen Tchetgen (2026)",
      "(Proposition 3.9(i)). Both use the same network, the same",
      "assignment law and the same variance rule",
      "($\\hat\\Sigma_1$, Theorem 5.4). Columns RF and IV are the reduced-form",
      "and IV estimates of the overall effect from Table I of Egger et al.",
      "(2022). At $r_n=%g$ km, %.2f percent of units are not well surrounded",
      "and are therefore discarded by IPTW; MRN uses all of them."),
      net$n_units, N_CLUSTERS, r, net$pct_excluded)
  )
}

fwrite(table_nonelig(results, RADII), file.path(OUT_DIR, "table_nonelig.csv"))
write_latex(
  table_nonelig(results, RADII, latex = TRUE),
  file.path(OUT_DIR, "table_nonelig.tex"),
  caption = "Overall effects on non-eligibles",
  label = "tab:nonelig",
  note = paste("Village-level means over non-eligible households. IPTW is",
               "Leung (2025); MRN is He and Tchetgen Tchetgen (2026).",
               "Standard errors in parentheses.")
)

eff <- table_efficiency(results)
fwrite(eff, file.path(OUT_DIR, "table_efficiency.csv"))
message("\nMRN / IPTW standard-error ratio (median across outcomes):")
print(eff)

message("\nWrote output to ", OUT_DIR)
