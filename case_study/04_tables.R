##############################################################
# Tables. Mirrors the layout of Leung's app_elig.py / app_nonelig.py output,
# with his difference-in-means column replaced by our MRN estimator.
##############################################################

fmt2 <- function(x) ifelse(is.na(x), "", formatC(x, format = "f", digits = 2))

#' Wrap a standard error for display
#'
#' Plain parentheses for the CSVs, Leung's \footnotesize form for the LaTeX.
paren <- function(x, latex = FALSE) {
  ifelse(x == "", "",
         if (latex) paste0("{\\footnotesize (", x, ")}") else paste0("(", x, ")"))
}

#' Interleave estimate and SE rows, Leung style
#'
#' Each outcome occupies two rows: the estimate, then the standard error in
#' parentheses on an unlabelled row.
stack_est_se <- function(dt, value_cols, latex = FALSE) {
  out <- data.table(outcome = as.vector(rbind(as.character(dt$outcome_label), "")))
  for (v in value_cols) {
    est <- fmt2(dt[[paste0("estimate_", v)]])
    se  <- paren(fmt2(dt[[paste0("se_", v)]]), latex = latex)
    out[[v]] <- as.vector(rbind(est, se))
  }
  out[]
}

#' Eligible-sample table: Direct / Indirect / Total, IPTW vs MRN
#'
#' Replaces Tables 3 / SA.4.1 / SA.4.2 of Leung's supplement. His
#' difference-in-means column is dropped; the Egger et al. reference columns are
#' kept for the overall effect.
table_eligible <- function(results, r, latex = FALSE) {
  dt <- results[sample == "eligible" & r_n == r &
                  method %in% c("iptw", "mrn") &
                  effect %in% c("Direct", "Indirect", "Total")]
  wide <- dcast(dt, outcome_label + effect ~ method,
                value.var = c("estimate", "se"))
  wide[, outcome_label := factor(outcome_label, levels = OUTCOME_LABELS)]

  parts <- lapply(c("Direct", "Indirect", "Total"), function(e) {
    w <- wide[effect == e][order(outcome_label)]
    tab <- stack_est_se(w, c("iptw", "mrn"), latex = latex)
    setnames(tab, c("iptw", "mrn"),
             c(paste(e, "IPTW"), paste(e, "MRN")))
    if (e != "Direct") tab[, outcome := NULL]
    tab
  })
  tab <- do.call(cbind, parts)
  tab[["Egger RF"]] <- as.vector(rbind(fmt2(EGGER_RF[seq(1, 26, 2)]),
                                       paren(fmt2(EGGER_RF[seq(2, 26, 2)]), latex)))
  tab[["Egger IV"]] <- as.vector(rbind(fmt2(EGGER_IV[seq(1, 26, 2)]),
                                       paren(fmt2(EGGER_IV[seq(2, 26, 2)]), latex)))
  tab[]
}

#' Non-eligible-sample table: overall effect by radius, IPTW vs MRN
#'
#' Replaces Table SA.4.3.
table_nonelig <- function(results, radii, latex = FALSE) {
  dt <- results[sample == "nonelig" & method %in% c("iptw", "mrn") &
                  effect == "Overall"]
  wide <- dcast(dt, outcome_label ~ method + r_n,
                value.var = c("estimate", "se"))
  wide[, outcome_label := factor(outcome_label, levels = OUTCOME_LABELS)]
  setorder(wide, outcome_label)
  cols <- unlist(lapply(radii, function(r) paste0(c("iptw_", "mrn_"), r)))
  tab <- stack_est_se(wide, cols, latex = latex)
  setnames(tab, cols,
           unlist(lapply(radii, function(r)
             c(sprintf("IPTW r=%g", r), sprintf("MRN r=%g", r)))))
  tab[]
}

#' Efficiency comparison: how much narrower are the MRN standard errors
#'
#' Reports, per effect and radius, the median ratio of the MRN standard error to
#' the IPTW standard error across outcomes, together with the number of units
#' each estimator gives nonzero weight.
table_efficiency <- function(results) {
  dt <- results[method %in% c("iptw", "mrn")]
  wide <- dcast(dt, sample + r_n + outcome + effect ~ method,
                value.var = c("se", "estimate", "n_used"))
  wide[, se_ratio := se_mrn / se_iptw]
  wide[, .(se_ratio_median = median(se_ratio, na.rm = TRUE),
           se_ratio_min    = min(se_ratio, na.rm = TRUE),
           se_ratio_max    = max(se_ratio, na.rm = TRUE),
           n_used_iptw     = n_used_iptw[1],
           n_used_mrn      = n_used_mrn[1]),
       by = .(sample, r_n, effect)][order(sample, r_n, effect)]
}

#' Write a data.table as a booktabs LaTeX tabular
write_latex <- function(tab, path, caption, label, note = NULL) {
  cols <- names(tab)
  align <- paste0("l", strrep("r", length(cols) - 1L))
  body <- apply(as.matrix(tab), 1, function(r) paste(r, collapse = " & "))
  lines <- c(
    "\\begin{table}[ht]", "\\centering",
    paste0("\\caption{", caption, "}"),
    "\\resizebox{\\columnwidth}{!}{%",
    "\\begin{threeparttable}",
    paste0("\\begin{tabular}{", align, "}"), "\\toprule",
    paste(paste(cols, collapse = " & "), "\\\\"), "\\midrule",
    paste0(body, " \\\\"), "\\bottomrule", "\\end{tabular}"
  )
  if (!is.null(note)) {
    lines <- c(lines, "\\begin{tablenotes}[para,flushleft]",
               paste0("  \\footnotesize ", note), "\\end{tablenotes}")
  }
  lines <- c(lines, "\\end{threeparttable}", "}",
             paste0("\\label{", label, "}"), "\\end{table}")
  writeLines(lines, path)
  invisible(path)
}

# All four methods on the same outcomes and working design. DIM has no radius.
# Keep the current manuscript tables and figure independent of this comparison.
write_crn_results <- function(results, dim_results, out_dir) {
  folder <- file.path(out_dir, "crn")
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  d <- rbindlist(list(results[method %in% c("iptw", "mrn", "crn")], dim_results),
                 use.names = TRUE, fill = TRUE)
  d[, `:=`(lo = estimate - 1.96 * se, hi = estimate + 1.96 * se)]
  crn_rows <- d[method == "crn"]
  stopifnot(nrow(crn_rows) == nrow(d[method == "mrn"]),
            all(crn_rows$well_defined), all(is.finite(crn_rows$lo)),
            all(is.finite(crn_rows$hi)))
  stopifnot(!anyDuplicated(crn_rows, by = c("sample", "effect", "outcome", "r_n")))
  fwrite(crn_rows, file.path(folder, "results_crn.csv"))

  # The paper uses the total effect on non-eligible households, not CE overall.
  d <- d[effect == "Total" | (sample == "eligible" & effect %in% c("Direct", "Indirect"))]
  fwrite(d, file.path(folder, "comparison.csv"))
}
