##############################################################
# Run the case study: IPTW, MRN and CRN, on identical data,
# identical network and identical assignment law.
##############################################################

# Leung's three eligible-sample effects, plus the overall effect he reports for
# the non-eligible sample, expressed as keys of this package's output.
EFFECT_MAP <- c(
  Direct   = "CE_direct_phi1",   # Ybar(1, phi1) - Ybar(0, phi1)
  Indirect = "CE_indirect_w0",   # Ybar(0, phi1) - Ybar(0, phi0)
  Total    = "CE_total",         # Ybar(1, phi1) - Ybar(0, phi0)
  Overall  = "CE_overall"        # Ybar(phi1)    - Ybar(phi0)
)

#' Fit one estimator and return the four mapped effects
#'
#' @param method "iptw" (Leung 2025), "mrn" (ours) or "crn".
#' @return A data.table of effect / estimate / se / variance_type.
fit_effects <- function(method, A, panel, Y, W_C, W_Y) {
  fn  <- switch(method, iptw = iptw, mrn = mrn, crn = crn,
                stop("Unknown method: ", method))
  fit <- fn(A, panel$cl, Y, W_C, W_Y,
            dist1 = DESIGN$dist1, params1 = DESIGN$params1,
            dist0 = DESIGN$dist0, params0 = DESIGN$params0,
            distC = DESIGN$distC, paramsC = DESIGN$paramsC)
  ce <- as.data.table(fit$causal_effects)
  out <- ce[match(EFFECT_MAP, key),
            .(effect = names(EFFECT_MAP), estimate, se, well_defined)]
  out[, `:=`(method = method, variance_type = fit$variance_type)]
  # Avoid a manuscript-specific theorem number in the package's CRN label.
  if (method == "crn") out[, variance_type := "CRN HAC (K3 positive spectral part)"]
  # Number of units with nonzero weights in at least one policy.
  out[, n_used := sum(fit$weights1 != 0 | fit$weights0 != 0)]
  out[]
}

#' Difference in means (Hudgens and Halloran, 2008) for one sample
#'
#' The own-cluster special case of the IPT weights: run `iptw()` on an identity
#' adjacency, so that a village's interference neighbourhood is the village
#' itself and its cluster neighbourhood is its own sublocation. No network
#' enters, so the estimates do not depend on the radius. On the eligible sample
#' this reproduces the difference-in-means column of Leung (2025).
#'
#' @param sample "eligible" or "nonelig".
#' @return A data.table of effects, one row per outcome x estimand.
run_dim <- function(sample) {
  panel <- build_village_panel(sample)
  W_C <- cluster_treatment(panel)
  W_Y <- as.integer(panel$treat)
  A <- Matrix::Diagonal(nrow(panel))
  res <- rbindlist(lapply(seq_along(OUTCOMES), function(o) {
    tab <- fit_effects("iptw", A, panel, panel[[OUTCOMES[o]]], W_C, W_Y)
    tab[, `:=`(sample = sample, outcome = OUTCOMES[o],
               outcome_label = OUTCOME_LABELS[o], method = "dim")]
    tab[]
  }))
  setcolorder(res, c("sample", "outcome", "outcome_label", "method",
                     "effect", "estimate", "se"))
  res[]
}

#' Run every outcome x radius x method for one sample
#'
#' @param sample "eligible" or "nonelig".
#' @param radii radii in km at which to build the interference network.
#' @param methods estimators to run.
#' @param dist_source "buffers" (real geography) or "distmatrix" (synthetic).
#' @param include_leung_reference also run the direct port of Leung's Python
#'   code, as a check on `iptw()`.
#' @return A list with `results`, `networks` and `radii` summaries.
run_sample <- function(sample,
                       radii = c(1, 2),
                       methods = c("iptw", "mrn", "crn"),
                       dist_source = "buffers",
                       include_leung_reference = TRUE) {

  panel <- build_village_panel(sample)
  W_C   <- cluster_treatment(panel)
  W_Y   <- as.integer(panel$treat)
  n     <- nrow(panel)
  dists <- village_distances(panel, dist_source)

  res <- list(); nets <- list()

  for (r_n in radii) {
    A <- build_adjacency(dists, n, r_n)
    ns <- network_summary(A, panel, W_C, r_n)
    nets[[length(nets) + 1L]] <- ns
    message(sprintf(paste0("[%s] r_n = %g km | mean degree %.2f (max %d) | ",
                           "clusters per neighbourhood %.2f (max %d) | ",
                           "all-treated %d, all-control %d, not well surrounded %.1f%%"),
                    sample, r_n, ns$deg_mean, ns$deg_max, ns$phi_mean, ns$phi_max,
                    ns$n_alltreat, ns$n_nonetreat, ns$pct_excluded))

    for (o in seq_along(OUTCOMES)) {
      Y <- panel[[OUTCOMES[o]]]

      for (m in methods) {
        tab <- fit_effects(m, A, panel, Y, W_C, W_Y)
        tab[, `:=`(sample = sample, r_n = r_n,
                   outcome = OUTCOMES[o], outcome_label = OUTCOME_LABELS[o])]
        res[[length(res) + 1L]] <- tab
      }

      if (include_leung_reference) {
        ref <- leung_effects(Y, A, panel, W_C,
                             p = DESIGN$params1$prob, q = DESIGN$paramsC$prob)
        ref[, `:=`(method = "leung_py", variance_type = "Leung (2025) max sandwich",
                   well_defined = TRUE, n_used = NA_integer_,
                   sample = sample, r_n = r_n,
                   outcome = OUTCOMES[o], outcome_label = OUTCOME_LABELS[o])]
        res[[length(res) + 1L]] <- ref
      }
    }
  }

  results <- rbindlist(res, use.names = TRUE, fill = TRUE)
  setcolorder(results, c("sample", "r_n", "outcome", "outcome_label",
                         "method", "effect", "estimate", "se"))
  list(results = results,
       networks = rbindlist(nets),
       radii = radii_summary(panel, dists))
}

#' Check that iptw() reproduces the direct port of Leung's Python estimator
#'
#' Point estimates must agree to numerical precision: his `p` and `1 - p` cancel
#' in the Hajek ratio, so the two weight sets differ only by a constant. Standard
#' errors need not agree exactly --- this package takes the Loewner max over the
#' corresponding estimand block, which dominates his scalar max --- so those are only
#' reported, not asserted.
check_against_leung <- function(results, tol = 1e-8) {
  wide <- dcast(results[method %in% c("iptw", "leung_py")],
                sample + r_n + outcome + effect ~ method,
                value.var = c("estimate", "se"))
  wide[, est_diff := abs(estimate_iptw - estimate_leung_py)]
  wide[, se_ratio := se_iptw / se_leung_py]
  worst <- max(wide$est_diff, na.rm = TRUE)
  rel   <- max(wide$est_diff / pmax(abs(wide$estimate_leung_py), 1), na.rm = TRUE)
  message(sprintf(
    "iptw() vs Leung's Python code: max |estimate difference| = %.3g (relative %.3g); SE ratio in [%.4f, %.4f]",
    worst, rel, min(wide$se_ratio, na.rm = TRUE), max(wide$se_ratio, na.rm = TRUE)))
  if (rel > tol) warning("iptw() and the Leung reference disagree by more than tol.")
  wide[]
}
