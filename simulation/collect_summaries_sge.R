#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
})

option_list <- list(
  make_option(c("--config_file"), type="character", default=Sys.getenv("CONFIG_FILE", "config.csv"),
              help="Config CSV path (default env CONFIG_FILE, else config.csv)"),
  make_option(c("--batch_rds"), type="character", default=Sys.getenv("BATCH_RDS", ""),
              help="Path to <OUTPUT_PREFIX>_batch_all_configs.rds (can pass via env BATCH_RDS)"),
  make_option(c("--output_prefix"), type="character", default=Sys.getenv("OUTPUT_PREFIX", ""),
              help="If batch_rds not given, infer as <OUTPUT_PREFIX>_batch_all_configs.rds"),
  make_option(c("--out"), type="character", default="collected_summaries.txt",
              help="Output txt file"),
  make_option(c("--strict"), action="store_true", default=FALSE,
              help="Stop if batch_rds missing or row mismatch [default=%default]"),
  make_option(c("--out_profile"), type="character", default="collected_profiles.txt",
              help="Output txt file for profile summaries")
)

opt <- parse_args(OptionParser(option_list = option_list))

if (!file.exists(opt$config_file)) stop(sprintf("Config file not found: %s", opt$config_file))
cfg <- read.csv(opt$config_file, stringsAsFactors = FALSE, check.names = FALSE)

# Resolve batch_rds
if (nchar(opt$batch_rds) == 0) {
  if (nchar(opt$output_prefix) == 0) {
    # try infer from JOB_ID like your bash default
    job_id <- Sys.getenv("JOB_ID", "")
    if (nchar(job_id) == 0) stop("Need --batch_rds or --output_prefix (or JOB_ID env).")
    opt$output_prefix <- paste0("results_", job_id)
  }
  opt$batch_rds <- sprintf("%s_batch_all_configs.rds", opt$output_prefix)
}

if (!file.exists(opt$batch_rds)) {
  msg <- sprintf("Batch RDS not found: %s", opt$batch_rds)
  if (isTRUE(opt$strict)) stop(msg) else warning(msg)
}

compute_cluster_num <- function(row_df) {
  # only if both n and cluster_regime exist and are numeric-ish
  if (!("n" %in% names(row_df))) return(NULL)
  if (!("cluster_regime" %in% names(row_df))) return(NULL)
  
  n <- suppressWarnings(as.numeric(row_df[["n"]][1]))
  cr <- suppressWarnings(as.numeric(row_df[["cluster_regime"]][1]))
  if (is.na(n) || is.na(cr)) return(NULL)
  
  as.integer(round(n^cr))
}

fmt_val <- function(x) {
  if (is.null(x) || is.na(x)) return("NA")
  if (is.logical(x)) return(ifelse(x, "TRUE", "FALSE"))
  if (is.numeric(x)) return(format(x, digits = 8, trim = TRUE))
  as.character(x)
}

get_net_summary <- function(one) {
  if (is.null(one)) return(NULL)
  if (!is.null(one$net_summary)) return(one$net_summary)
  if (!is.null(one$results) && !is.null(one$results$net_summary)) return(one$results$net_summary)
  NULL
}

fmt_tab <- function(x) {
  if (is.null(x) || length(x) == 0) return("NA")
  if (!is.null(names(x))) {
    paste0(names(x), ":", as.integer(x), collapse = ", ")
  } else {
    paste0(seq_along(x) - 1L, ":", as.integer(x), collapse = ", ")
  }
}

config_block <- function(row_df, net_summary = NULL) {
  keys <- names(row_df)
  lines <- vapply(keys, function(k) sprintf("  %-18s: %s", k, fmt_val(row_df[[k]][1])), character(1))
  
  cn <- compute_cluster_num(row_df)
  if (!is.null(cn)) {
    lines <- c(lines, sprintf("  %-18s: %s", "cluster_num", fmt_val(cn)))
  }
  
  if (!is.null(net_summary)) {
    if (!is.null(net_summary$d_tabulate)) {
      lines <- c(lines, sprintf("  %-18s: %s", "d_tabulate", fmt_tab(net_summary$d_tabulate)))
    }
    if (!is.null(net_summary$neighbor_clusters_tabulate)) {
      lines <- c(lines, sprintf("  %-18s: %s", "neighbor_clusters_tabulate", fmt_tab(net_summary$neighbor_clusters_tabulate)))
    }
  }
  
  paste0(lines, collapse = "\n", "\n")
}

format_summary <- function(df) {
  if (is.null(df)) return("(No summary found)\n")
  df <- as.data.frame(df)
  paste(c(paste(names(df), collapse = " "), apply(df, 1, paste, collapse = " ")), collapse = "\n")
}

format_profile <- function(x) {
  if (is.null(x)) return("(No profile found)\n")
  
  # x might be a data.frame already (profile_summary), or a list with raw_results$profile
  prof_df <- NULL
  
  if (is.data.frame(x)) {
    prof_df <- x
  } else if (is.list(x) && !is.null(x$profile_summary) && is.data.frame(x$profile_summary)) {
    prof_df <- x$profile_summary
  } else if (is.list(x) && !is.null(x$raw_results) && !is.null(x$raw_results$profile)) {
    tmp <- do.call(rbind, x$raw_results$profile)
    if (!is.null(tmp) && nrow(tmp) > 0) {
      prof_df <- aggregate(
        cbind(time_sec, rss_mb_delta, vmem_mb_delta) ~ method,
        data = tmp, na.action = na.pass,
        FUN = function(x) mean(x, na.rm = TRUE)
      )
    }
  }
  
  if (is.null(prof_df) || nrow(prof_df) == 0) return("(No profile found)\n")
  
  prof_df <- as.data.frame(prof_df)
  for (j in seq_along(prof_df)) if (is.numeric(prof_df[[j]])) prof_df[[j]] <- round(prof_df[[j]], 3)
  
  note <- "(NOTE: memory statistics are based on sampled simulations; means computed with na.rm=TRUE)"
  paste(capture.output(print(prof_df, row.names = FALSE)), collapse = "\n")
}
# Read the batch list (length = nrow(config), entries may be NULL)
batch_list <- readRDS(opt$batch_rds)
if (!is.list(batch_list)) stop("batch_rds is not a list. Did you point to the correct *_batch_all_configs.rds?")

if (isTRUE(opt$strict) && length(batch_list) != nrow(cfg)) {
  stop(sprintf("Row mismatch: config has %d rows but batch rds list has %d entries.",
               nrow(cfg), length(batch_list)))
}

if (!all(vapply(batch_list, function(x) identical(x$version, "wald-block-v1"), logical(1))))
  stop("Missing or legacy batch. Regenerate with the corrected simulation runner.")
con <- file(opt$out, open = "wt")
on.exit(close(con), add = TRUE)

cat("Wald per replication | block HAC v1\n", file = con)
cat(sprintf("Collected summaries at %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), file = con)
cat(sprintf("CONFIG_FILE: %s\nBATCH_RDS:    %s\n\n",
            normalizePath(opt$config_file), normalizePath(opt$batch_rds)),
    file = con)

con_prof <- file(opt$out_profile, open = "wt")
on.exit(close(con_prof), add = TRUE)

cat(sprintf("Collected profile summaries at %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), file = con_prof)
cat(sprintf("CONFIG_FILE: %s\nBATCH_RDS:    %s\n\n",
            normalizePath(opt$config_file), normalizePath(opt$batch_rds)),
    file = con_prof)

n <- min(nrow(cfg), length(batch_list))

for (i in seq_len(n)) {
  row_i <- cfg[i, , drop = FALSE]
  one   <- batch_list[[i]]  # may be NULL
  ns <- get_net_summary(one)
  
  ## -------- summary file header --------
  cat("============================================================\n", file = con)
  cat(sprintf("CONFIG ROW: %d\n\n", i), file = con)
  cat("CONFIG PARAMETERS\n", file = con)
  cat(config_block(row_i,ns), file = con)
  cat("SUMMARY TABLE\n", file = con)
  
  ## -------- profile file header (ALWAYS write) --------
  cat("============================================================\n", file = con_prof)
  cat(sprintf("CONFIG ROW: %d\n\n", i), file = con_prof)
  cat("CONFIG PARAMETERS\n", file = con_prof)
  cat(config_block(row_i,ns), file = con_prof)
  cat("PROFILE SUMMARY\n", file = con_prof)
  
  ## -------- handle failed config --------
  if (is.null(one)) {
    cat("(ERROR) This config run returned NULL (likely failed).\n\n", file = con)
    cat("(ERROR) This config run returned NULL (likely failed).\n\n", file = con_prof)
    next
  }
  
  ## -------- summary --------
  summary_df <- NULL
  if (!is.null(one$summary)) summary_df <- one$summary
  if (is.null(summary_df) && !is.null(one$results) && !is.null(one$results$summary)) {
    summary_df <- one$results$summary
  }
  cat(format_summary(summary_df), file = con)
  cat("\n\n", file = con)
  
  ## -------- profile --------
  prof_obj <- if (!is.null(one$profile_summary)) one$profile_summary else one
  cat(format_profile(prof_obj), file = con_prof)
  cat("\n\n", file = con_prof)
}

message(sprintf("Done. Wrote summary: %s", normalizePath(opt$out)))
message(sprintf("Done. Wrote profile: %s", normalizePath(opt$out_profile)))