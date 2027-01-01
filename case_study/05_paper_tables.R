#!/usr/bin/env Rscript
##############################################################
# Paper-ready LaTeX for the case study section of main.tex.
#
# Emits, in the manuscript's own table style (booktabs, [H] floats, no
# threeparttable):
#   output/paper_case_study.tex          the three tables alone
#   output/paper_case_study_section.tex  the whole section, prose included,
#                                        ready for 06_insert_into_paper.R
#   output/paper_numbers.txt             the figures quoted in the prose
#
# The prose lives in section_prose_head.tex / section_prose_tail.tex beside
# this script, so re-running regenerates every number without touching it.
#
#   Rscript 05_paper_tables.R
##############################################################

suppressPackageStartupMessages(library(data.table))

HERE <- tryCatch({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  f <- gsub("~+~", " ", f, fixed = TRUE)
  if (length(f)) dirname(normalizePath(f)) else getwd()
}, error = function(e) getwd())
OUT_DIR <- Sys.getenv("GCE_CASE_OUTPUT", file.path(HERE, "output"))

res <- fread(file.path(OUT_DIR, "results_all.csv"))
net <- fread(file.path(OUT_DIR, "network_summary.csv"))
published <- fread(file.path(OUT_DIR, "leung_published_benchmark.csv"))

OUTCOME_LABELS <- c("consumption", "non-durable", "food", "temptation",
                    "durable", "assets", "housing", "land", "income",
                    "transfers", "tax", "profits", "earnings")
EGGER_RF <- c(293.59, 60.11, 187.65, 58.59, 72.04, 36.96, 6.55, 5.79, 95.09,
              12.64, 178.78, 24.66, 376.92, 26.37, 51.28, 186.22, 79.43, 43.80,
              -1.68, 6.81, 1.94, 1.28, 26.24, 23.67, 42.43, 32.23)

# Proper math minus, not a text hyphen, for negative estimates.
f2 <- function(x) sub("^-", "$-$", formatC(x, format = "f", digits = 2))
se <- function(x) paste0("{\\footnotesize (", f2(x), ")}")
cell <- function(est, std_err) {
  paste0(f2(est), " {\\footnotesize (", f2(std_err), ")}")
}
benchmark_cell <- function(est, std_err) {
  paste0(f2(est), " (", f2(std_err), ")")
}

#' Published eligible-sample IPTW benchmark at both reported radii.
published_table <- function() {
  d <- published[sample == "eligible" & r_n %in% c(1.6, 2) &
                   outcome_label %in% OUTCOME_LABELS]
  d[, outcome_label := factor(outcome_label, levels = OUTCOME_LABELS)]
  d[, radius_effect := paste0("r", ifelse(r_n == 1.6, "16", "2"),
                              "_", effect)]
  setorder(d, outcome_label, r_n)
  w <- dcast(d, outcome_label ~ radius_effect,
             value.var = c("estimate", "se"))
  body <- vapply(seq_len(nrow(w)), function(i) {
    paste(c(as.character(w$outcome_label[i]),
            benchmark_cell(w$estimate_r16_Direct[i], w$se_r16_Direct[i]),
            benchmark_cell(w$estimate_r16_Indirect[i], w$se_r16_Indirect[i]),
            benchmark_cell(w$estimate_r16_Total[i], w$se_r16_Total[i]),
            benchmark_cell(w$estimate_r2_Direct[i], w$se_r2_Direct[i]),
            benchmark_cell(w$estimate_r2_Indirect[i], w$se_r2_Indirect[i]),
            benchmark_cell(w$estimate_r2_Total[i], w$se_r2_Total[i])),
          collapse = " & ")
  }, character(1))
  c("\\begin{table}[H]", "\\centering",
    paste0("\\caption{Published eligible-sample IPTW benchmark from ",
           "\\citet{Leung2025} at both neighborhood radii. Estimates are ",
           "followed by standard errors in parentheses. The 1.6 km columns ",
           "combine their Table~3 and Table~SA.4.1; the 2 km columns reproduce ",
           "Table~SA.4.2.}"),
    "\\label{tab:case_leung_benchmark}", "\\scriptsize",
    "\\setlength{\\tabcolsep}{1pt}",
    "\\begin{tabular}{l rrr rrr}", "\\toprule",
    "& \\multicolumn{3}{c}{$r_n=1.6$ km} & \\multicolumn{3}{c}{$r_n=2$ km} \\\\",
    "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}",
    "Outcome & Direct & Indirect & Total & Direct & Indirect & Total \\\\",
    "\\midrule",
    paste0(body, " \\\\"),
    "\\bottomrule", "\\end{tabular}", "\\end{table}")
}

#' One estimate row plus its standard-error row, for the main results table
outcome_block <- function(dt, lab, egger_est, egger_se) {
  cols <- c("Direct_iptw", "Direct_mrn", "Indirect_iptw", "Indirect_mrn",
            "Total_iptw", "Total_mrn")
  est <- vapply(cols, function(k) f2(dt[key == k, estimate]), character(1))
  ses <- vapply(cols, function(k) se(dt[key == k, se]), character(1))
  c(paste(c(lab, est, f2(egger_est)), collapse = " & "),
    paste(c("",  ses, se(egger_se)),  collapse = " & "))
}

#' Main results table for one radius and one sample
main_table <- function(sample, r, label, caption) {
  d <- res[sample. == sample & r_n == r & method %in% c("iptw", "mrn") &
             effect %in% c("Direct", "Indirect", "Total")]
  d[, key := paste(effect, method, sep = "_")]
  rows <- unlist(lapply(seq_along(OUTCOME_LABELS), function(i) {
    outcome_block(d[outcome_label == OUTCOME_LABELS[i]], OUTCOME_LABELS[i],
                  EGGER_RF[2 * i - 1], EGGER_RF[2 * i])
  }))
  c("\\begin{table}[H]", "\\centering",
    paste0("\\caption{", caption, "}"),
    paste0("\\label{", label, "}"),
    "\\footnotesize", "\\setlength{\\tabcolsep}{4pt}",
    "\\begin{tabular}{l rr rr rr r}", "\\toprule",
    "& \\multicolumn{2}{c}{Direct $\\mathrm{CE}^D(\\phi_1)$}",
    "& \\multicolumn{2}{c}{Indirect $\\mathrm{CE}^I(0)$}",
    "& \\multicolumn{2}{c}{Total $\\mathrm{CE}^T$}",
    "& \\multicolumn{1}{c}{\\citet{Egger2022}} \\\\",
    "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\\cmidrule(lr){8-8}",
    "Outcome & IPTW & MRN & IPTW & MRN & IPTW & MRN & RF \\\\",
    "\\midrule",
    paste0(rows, " \\\\"),
    "\\bottomrule", "\\end{tabular}", "\\end{table}")
}

#' Overall policy effects for non-eligible households at both annulus radii
noneligible_overall_table <- function() {
  d <- res[sample. == "nonelig" & effect == "Overall" &
             method %in% c("iptw", "mrn")]
  d[, radius_method := paste0("r", r_n, "_", method)]
  w <- dcast(d, outcome_label ~ radius_method,
             value.var = c("estimate", "se"))
  w[, outcome_label := factor(outcome_label, levels = OUTCOME_LABELS)]
  setorder(w, outcome_label)
  body <- vapply(seq_len(nrow(w)), function(i) {
    paste(c(as.character(w$outcome_label[i]),
            cell(w$estimate_r1_iptw[i], w$se_r1_iptw[i]),
            cell(w$estimate_r1_mrn[i], w$se_r1_mrn[i]),
            cell(w$estimate_r2_iptw[i], w$se_r2_iptw[i]),
            cell(w$estimate_r2_mrn[i], w$se_r2_mrn[i])), collapse = " & ")
  }, character(1))
  c("\\begin{table}[H]", "\\centering",
    "\\caption{Overall policy effects on non-eligible households.}",
    "\\label{tab:case_nonelig_overall}", "\\scriptsize",
    "\\setlength{\\tabcolsep}{5pt}",
    "\\begin{tabular}{l rr rr}", "\\toprule",
    "& \\multicolumn{2}{c}{1 km annulus} & \\multicolumn{2}{c}{2 km annulus} \\\\",
    "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}",
    "Outcome & IPTW & MRN & IPTW & MRN \\\\", "\\midrule",
    paste0(body, " \\\\"),
    "\\bottomrule", "\\end{tabular}",
    "\\begin{minipage}{0.9\\textwidth}\\footnotesize\\vspace{2pt}\\textit{Notes:} Outcomes are unweighted village-level averages over non-eligible households, in PPP-adjusted USD. IPTW and MRN use the same public annulus network at each radius, assignment law, H\\'ajek normalization, and L\\\"owner-maximum HAC construction.\\end{minipage}",
    "\\end{table}")
}

#' Efficiency summary: SE ratios and the units each estimator can use
efficiency_table <- function() {
  d <- res[method %in% c("iptw", "mrn")]
  w <- dcast(d, sample. + r_n + outcome + effect ~ method,
             value.var = c("se", "n_used"))
  w[, ratio := se_mrn / se_iptw]
  s <- w[, .(med = median(ratio)), by = .(sample., r_n, effect)]
  used <- unique(w[, .(r_n, n_used_iptw)])[order(r_n)]
  med <- function(sample_value, effect_value) {
    s[sample. == sample_value & effect == effect_value][order(r_n), med]
  }
  elig_body <- vapply(c("Direct", "Indirect", "Total"), function(e) {
    paste(c(e, f2(med("eligible", e))), collapse = " & ")
  }, character(1))
  nonelig_overall <- paste(c("Overall", f2(med("nonelig", "Overall"))),
                           collapse = " & ")
  c("\\begin{table}[H]", "\\centering",
    paste0("\\caption{Median ratio of the MRN standard error to the IPTW ",
           "standard error across the 13 outcomes, for the estimands reported ",
           "by \\citet{Leung2025} in each sample. Both estimators are evaluated ",
           "on the same public annulus network at each radius, so this is not a comparison ",
           "with their published standard errors. Values below one favour MRN. ",
           "The last two rows report village support as a diagnostic.}"),
    "\\label{tab:case_efficiency}", "\\small",
    "\\begin{tabular}{l rr}", "\\toprule",
    "& \\multicolumn{2}{c}{$r_n$ (km)} \\\\",
    "\\cmidrule(lr){2-3}",
    "Sample and estimand & 1 & 2 \\\\",
    "\\midrule",
    "\\multicolumn{3}{l}{\\textit{Eligible households}} \\\\",
    paste0(elig_body, " \\\\"),
    "\\addlinespace",
    "\\multicolumn{3}{l}{\\textit{Non-eligible households}} \\\\",
    paste0(nonelig_overall, " \\\\"),
    "\\midrule",
    paste0("Villages used (IPTW) & ",
           paste(used$n_used_iptw, collapse = " & "), " \\\\"),
    paste0("Villages used (MRN) & ", paste(rep(653, 2), collapse = " & "), " \\\\"),
    "\\bottomrule", "\\end{tabular}", "\\end{table}")
}

setnames(res, "sample", "sample.")

core_tex <- c(
  main_table("eligible", 1, "tab:case_elig_r1",
             paste0("Effects on eligible households on the public annulus ",
                    "network, 1 km radius. ",
                    "Village-level averages of eligible-household outcomes, ",
                    "in PPP-adjusted USD. Standard errors in parentheses. ",
                    "IPTW and MRN use the same annulus network, assignment law, ",
                    "and L\\\"owner-maximum HAC construction. ",
                    "Column RF reproduces the reduced-form estimate of the ",
                    "overall effect from Table I of \\citet{Egger2022} as a ",
                    "descriptive scale benchmark.")),
  "",
  main_table("eligible", 2, "tab:case_elig_r2",
             paste0("Effects on eligible households on the public annulus ",
                    "network, 2 km radius. Layout as in ",
                    "Table~\\ref{tab:case_elig_r1}.")),
  "",
  noneligible_overall_table(),
  "",
  efficiency_table()
)

benchmark_tex <- published_table()
tex <- c(core_tex, "", benchmark_tex)

dir.create(OUT_DIR, showWarnings = FALSE)
writeLines(tex, file.path(OUT_DIR, "paper_case_study.tex"))

# Full section = prose (hand-written, versioned beside this script) + tables.
# 06_insert_into_paper.R splices this file into the manuscript.
if (all(file.exists(file.path(HERE, c("section_prose_head.tex", "section_prose_tail.tex"))))) {
  tail <- readLines(file.path(HERE, "section_prose_tail.tex"), warn = FALSE)
  benchmark_marker <- "% INSERT_LEUNG_BENCHMARK_TABLE_HERE"
  benchmark_at <- which(tail == benchmark_marker)
  if (length(benchmark_at) != 1L) {
    stop("Expected exactly one benchmark-table marker in section_prose_tail.tex.")
  }
  tail <- c(tail[seq_len(benchmark_at - 1L)], benchmark_tex,
            tail[(benchmark_at + 1L):length(tail)])
  writeLines(
    c(readLines(file.path(HERE, "section_prose_head.tex"), warn = FALSE), "",
      core_tex, "", tail),
    file.path(OUT_DIR, "paper_case_study_section.tex"))
}

## ---- figures quoted in the prose ---------------------------------------

d <- res[method %in% c("iptw", "mrn")]
w <- dcast(d, sample. + r_n + outcome + effect ~ method,
           value.var = c("se", "estimate", "n_used"))
w[, ratio := se_mrn / se_iptw]
num <- c(
  capture.output(print(w[, .(median_ratio = median(ratio)),
                         by = .(sample., r_n, effect)][order(sample., r_n, effect)])),
  "",
  capture.output(print(net[, .(sample, r_n, n_alltreat, n_nonetreat, pct_excluded,
                               deg_mean, phi_mean)])),
  "",
  "Consumption, eligible sample:",
  capture.output(print(w[outcome == "p2_consumption_wins_PPP" & sample. == "eligible",
                         .(r_n, effect, estimate_iptw, se_iptw,
                           estimate_mrn, se_mrn, ratio)][order(r_n, effect)]))
)
writeLines(num, file.path(OUT_DIR, "paper_numbers.txt"))
message("Wrote ", file.path(OUT_DIR, "paper_case_study.tex"))
