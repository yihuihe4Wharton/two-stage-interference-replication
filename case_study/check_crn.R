#!/usr/bin/env Rscript
# Run in case_study/ after run_all.R. This check independently reconstructs the
# Bernoulli likelihood ratios and K3+ quadratic forms, without fitting crn().
# The 84-sublocation Bernoulli working design has full local support. This
# calculation does not reconstruct the field experiment's stratified draws.
source("00_setup.R")
source("01_build_data.R")
folder <- file.path(Sys.getenv("GCE_CASE_OUTPUT", OUT_DIR), "crn")
results <- fread(file.path(folder, "results_crn.csv"))
radii <- sort(unique(results$r_n))
stopifnot(nrow(results) == length(radii) * 2L * length(OUTCOMES) * 4L,
          all(results$method == "crn"), all(results$well_defined),
          all(is.finite(results$estimate)), all(is.finite(results$se)), all(results$se > 0))
p1 <- DESIGN$params1$prob
p0 <- DESIGN$params0$prob
stopifnot(identical(DESIGN$dist0, "binom"), identical(DESIGN$dist1, "binom"),
          min(p0, p1) > 0, max(p0, p1) < 1)
effects <- list(Direct = c(3,4), Indirect = c(4,5), Total = c(3,5), Overall = c(1,2))
diagnostics <- list()
err <- c(estimate = 0, se = 0)
for (s in c("eligible", "nonelig")) {
  panel <- build_village_panel(s)
  Y <- as.matrix(panel[, ..OUTCOMES])
  w <- as.numeric(panel$treat)
  p <- ifelse(panel$hi_sat == 1, p1, p0)
  dists <- village_distances(panel, Sys.getenv("GCE_DIST_SRC", "buffers"))
  for (r in radii) {
    A <- as.matrix(build_adjacency(dists, nrow(panel), r))
    stopifnot(isSymmetric(A))
    kernel <- eigen((crossprod(A) > 0) * 1, symmetric = TRUE)
    ratio <- function(q) drop(exp(A %*% (dbinom(w, 1, q, log = TRUE) -
                                          dbinom(w, 1, p, log = TRUE))))
    high <- ratio(p1)
    low <- ratio(p0)
    W <- cbind(phi1 = high, phi0 = low, w1_phi1 = high*w/p1,
               w0_phi1 = high*(1-w)/(1-p1), w0_phi0 = low*(1-w)/(1-p0))
    diagnostics[[length(diagnostics)+1L]] <- data.table(
      sample = s, r_n = r, mean_key = colnames(W), hajek_denominator = colMeans(W))
    mu <- crossprod(W, Y) / colSums(W)
    V <- lapply(seq_len(ncol(W)), function(k) sweep(Y, 2, mu[k,]) * W[,k] / nrow(Y))
    for (e in names(effects)) {
      ij <- effects[[e]]
      z <- results[sample == s & r_n == r & effect == e]
      z <- z[match(OUTCOMES, outcome)]
      stopifnot(identical(z$outcome, OUTCOMES), all(z$n_used == nrow(panel)))
      v <- V[[ij[1]]] - V[[ij[2]]]
      se <- sqrt(colSums(crossprod(kernel$vectors, v)^2 * pmax(kernel$values, 0)))
      err <- pmax(err, c(max(abs(mu[ij[1],] - mu[ij[2],] - z$estimate)),
                         max(abs(se - z$se))))
    }
  }
}
print(err)
stopifnot(max(err) < 1e-8)
fwrite(rbindlist(diagnostics), file.path(folder, "hajek_denominators.csv"))
