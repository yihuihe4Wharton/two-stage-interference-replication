#!/usr/bin/env Rscript
# Convert one (or two) *_accuracy_summaries.txt files into a LaTeX table that
# matches the Section 7 format of main.tex.
#
# Usage:
#   Rscript summaries_to_latex.R \
#     --hac binom_accuracy_summaries.txt \
#     [--nj  binom_nj_accuracy_summaries.txt] \
#     --label tab:sim_binom \
#     --caption "Simulation results under Bernoulli ..." \
#     [--methods leung,md,marginal_Radon,base_Radon] \
#     [--out binom.tex]
#
# --nj overlays a second source on the Marginal-Radon block, adding two
# extra rows (CI SE (NJ), SE (NJ)). MSE/oracle stats are taken from --hac.

suppressPackageStartupMessages(library(optparse))

option_list <- list(
  make_option("--hac",     type="character", default=NULL,
              help="Accuracy summary txt (HAC variance run)"),
  make_option("--bc",      type="character", default=NULL,
              help="Optional bias-corrected (BC) accuracy summary (overlay on marginal_Radon)"),
  make_option("--nj",      type="character", default=NULL,
              help="Deprecated alias for --bc"),
  make_option("--label",   type="character", default="tab:sim",
              help="LaTeX label"),
  make_option("--caption", type="character", default="Simulation results",
              help="Caption text"),
  make_option("--methods", type="character",
              default="leung,md,marginal_Radon",
              help="Comma-separated method order"),
  make_option("--out",     type="character", default=NULL,
              help="Output .tex file (default: stdout)")
)
opt <- parse_args(OptionParser(option_list=option_list))
if (is.null(opt$hac)) stop("--hac is required")

############################################################
# Parser
############################################################
parse_summary <- function(path) {
  txt <- readLines(path)
  if (!identical(txt[1], "Wald per replication | block HAC v1"))
    stop("Legacy coverage summaries are not compatible. Run run_local.R or regenerate the SGE batch.")
  config_starts <- grep("^=+\\s*$", txt)
  if (!length(config_starts)) stop(sprintf("No config blocks in %s", path))

  blocks <- list()
  for (i in seq_along(config_starts)) {
    s <- config_starts[i]
    e <- if (i < length(config_starts)) config_starts[i+1]-1 else length(txt)
    blk <- txt[s:e]

    get_param <- function(name) {
      pat <- sprintf("^\\s*%s\\s*:", name)
      m <- grep(pat, blk, value=TRUE)
      if (!length(m)) return(NA_character_)
      trimws(sub(sprintf(".*%s\\s*:\\s*", name), "", m[1]))
    }
    n           <- suppressWarnings(as.integer(get_param("n")))
    erdos_prop  <- suppressWarnings(as.numeric(get_param("erdos_prop")))
    cluster_num <- suppressWarnings(as.integer(get_param("cluster_num")))

    tab_start <- grep("^SUMMARY TABLE\\s*$", blk)
    if (!length(tab_start)) next
    data_lines <- blk[(tab_start[1]+2):length(blk)]
    data_lines <- data_lines[nzchar(trimws(data_lines))]
    data_lines <- data_lines[!grepl("^=", data_lines)]

    rows <- list()
    for (dl in data_lines) {
      parts <- strsplit(trimws(dl), "\\s+")[[1]]
      if (length(parts) < 9) next
      method <- parts[1]
      vals   <- suppressWarnings(as.numeric(parts[2:9]))
      rows[[method]] <- list(
        n_sims      = vals[1],
        rmse        = vals[2],
        mae         = vals[3],
        ci_oracle   = vals[4],
        ci_est      = vals[5],
        se_est      = vals[6],
        bias_oracle = vals[7],
        se_oracle   = vals[8]
      )
    }
    blocks[[length(blocks)+1]] <- list(
      n=n, erdos_prop=erdos_prop, cluster_num=cluster_num, rows=rows
    )
  }
  blocks
}

############################################################
# Pivot helpers
############################################################
find_block <- function(blks, n, rho) {
  if (is.null(blks)) return(NULL)
  for (b in blks) if (!is.na(b$n) && !is.na(b$erdos_prop) &&
                      b$n == n && abs(b$erdos_prop - rho) < 1e-9) return(b)
  NULL
}

fmt_num <- function(x) {
  if (is.null(x) || length(x)==0 || is.na(x) || !is.finite(x)) "---"
  else sprintf("%.3f", x)
}

method_label <- function(m) {
  switch(m,
    leung          = "IPW estimator \\citep{Leung2025}",
    md             = "Difference-in-means estimator",
    marginal_Radon = "Marginal Radon--Nikodym estimator",
    base_Radon     = "Complete Radon--Nikodym estimator",
    m
  )
}

rmse_fn <- function(r) if (is.null(r$rmse) || is.na(r$rmse)) NA else r$rmse

############################################################
# Build
############################################################
hac_blocks <- parse_summary(opt$hac)
bc_path    <- if (!is.null(opt$bc)) opt$bc else opt$nj
bc_blocks  <- if (!is.null(bc_path)) parse_summary(bc_path) else NULL

ns   <- sort(unique(vapply(hac_blocks, function(b) b$n,          integer(1))))
rhos <- sort(unique(vapply(hac_blocks, function(b) b$erdos_prop, numeric(1))))
n_ns   <- length(ns)
n_rhos <- length(rhos)

cluster_num_for <- function(n) {
  for (rho in rhos) {
    b <- find_block(hac_blocks, n, rho)
    if (!is.null(b) && !is.na(b$cluster_num)) return(b$cluster_num)
  }
  "?"
}

get_stat <- function(method, stat_fn, src = "hac") {
  src_blocks <- if (src == "hac") hac_blocks else bc_blocks
  out <- character(0)
  for (n in ns) for (rho in rhos) {
    b <- find_block(src_blocks, n, rho)
    val <- if (is.null(b) || is.null(b$rows[[method]])) NA
           else stat_fn(b$rows[[method]])
    out <- c(out, fmt_num(val))
  }
  out
}

emit_method <- function(method) {
  out <- character(0)
  out <- c(out, paste0(method_label(method), "\\\\"))

  if (method == "marginal_Radon" && !is.null(bc_blocks)) {
    out <- c(out,
      paste0("RMSE           & ", paste(get_stat(method, rmse_fn), collapse=" & "), " \\\\"),
      paste0("CI SE (HAC)    & ", paste(get_stat(method, function(r) r$ci_est),    collapse=" & "), " \\\\"),
      paste0("CI SE (BC)     & ", paste(get_stat(method, function(r) r$ci_est, "bc"), collapse=" & "), " \\\\"),
      paste0("CI SE$^*$      & ", paste(get_stat(method, function(r) r$ci_oracle), collapse=" & "), " \\\\"),
      paste0("SE (HAC)       & ", paste(get_stat(method, function(r) r$se_est),    collapse=" & "), " \\\\"),
      paste0("SE (BC)        & ", paste(get_stat(method, function(r) r$se_est, "bc"), collapse=" & "), " \\\\"),
      paste0("SE$^*$         & ", paste(get_stat(method, function(r) r$se_oracle), collapse=" & "), " \\\\")
    )
  } else {
    out <- c(out,
      paste0("RMSE      & ", paste(get_stat(method, rmse_fn),                   collapse=" & "), " \\\\"),
      paste0("CI SE     & ", paste(get_stat(method, function(r) r$ci_est),      collapse=" & "), " \\\\"),
      paste0("CI SE$^*$ & ", paste(get_stat(method, function(r) r$ci_oracle),   collapse=" & "), " \\\\"),
      paste0("SE        & ", paste(get_stat(method, function(r) r$se_est),      collapse=" & "), " \\\\"),
      paste0("SE$^*$    & ", paste(get_stat(method, function(r) r$se_oracle),   collapse=" & "), " \\\\")
    )
  }
  out
}

############################################################
# Assemble LaTeX
############################################################
methods <- strsplit(opt$methods, ",")[[1]]
align   <- paste0("l ", paste(rep(strrep("r", n_rhos), n_ns), collapse=" "))

lines <- c(
  "\\begin{table}[H]",
  "\\centering",
  paste0("\\caption{", opt$caption, "}"),
  paste0("\\label{", opt$label, "}"),
  "\\small",
  paste0("\\begin{tabular}{", align, "}"),
  "\\toprule",
  "&"
)
for (i in seq_along(ns)) {
  suffix <- if (i < length(ns)) " &" else " \\\\"
  lines <- c(lines,
    sprintf("  \\multicolumn{%d}{c}{$N=%d$ ($n=%s$)}%s",
            n_rhos, ns[i], cluster_num_for(ns[i]), suffix))
}
cmidrules <- paste(vapply(seq_along(ns), function(i) {
  c0 <- (i-1)*n_rhos + 2
  c1 <- c0 + n_rhos - 1
  sprintf("\\cmidrule(lr){%d-%d}", c0, c1)
}, character(1)), collapse="")
lines <- c(lines, cmidrules)

rho_strs <- vapply(rhos, function(r) {
  s <- sprintf("%g", r)
  if (!grepl("\\.", s)) s <- paste0(s, ".0")
  s
}, character(1))
lines <- c(lines,
  paste0("$\\rho$ & ", paste(rep(rho_strs, n_ns), collapse=" & "), " \\\\"),
  "\\midrule"
)

for (mi in seq_along(methods)) {
  lines <- c(lines, emit_method(methods[mi]))
  if (mi < length(methods)) lines <- c(lines, "\\midrule")
}
lines <- c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}")

out_txt <- paste(lines, collapse="\n")
if (is.null(opt$out)) cat(out_txt, "\n", sep="") else writeLines(out_txt, opt$out)
