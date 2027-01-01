##############################################################
# Line-for-line R port of Leung's estimator (functions.py:
# `hajek_estimator` and `standard_error`), used only to verify that this
# package's iptw() reproduces his empirical application.
#
# It is not part of the package: iptw() is the supported implementation
# (Proposition 3.9(iv)). This file exists so the port can be checked against
# the source it replaces.
##############################################################

#' Leung's Hajek estimator (functions.py::hajek_estimator)
leung_hajek <- function(Y, T1, T0, ET1, ET0) {
  w1 <- ifelse(T1 == 1, 1 / ET1, 0)
  w0 <- ifelse(T0 == 1, 1 / ET0, 0)
  mu1 <- sum(Y * w1) / sum(w1)
  mu0 <- sum(Y * w0) / sum(w0)
  list(estimate = mu1 - mu0,
       Z = (Y - mu1) * w1 - (Y - mu0) * w0)
}

#' Leung's standard error (functions.py::standard_error)
#'
#' `A_overlap` links units whose neighbourhoods intersect a common cluster;
#' `A_cluster` links units in the same cluster. The reported SE is the larger of
#' the two sandwich forms --- the scalar analogue of this package's Loewner-max
#' Sigma1 (Theorem 5.4).
leung_se <- function(Z, A_overlap, A_cluster) {
  s1 <- as.numeric(t(Z) %*% (A_overlap %*% Z))
  s2 <- as.numeric(t(Z) %*% (A_cluster %*% Z))
  sqrt(max(s1, s2)) / length(Z)
}

#' Leung's two variance kernels for a given adjacency
leung_kernels <- function(A, cl) {
  n <- nrow(A)
  K <- max(cl)
  # A0[i, c] = 1 iff cluster c intersects i's neighbourhood
  hits <- lapply(seq_len(n), function(i) unique(cl[which(A[, i] != 0)]))
  A0 <- sparseMatrix(i = rep(seq_len(n), lengths(hits)),
                     j = unlist(hits), x = 1, dims = c(n, K))
  A_overlap <- (A0 %*% Matrix::t(A0)) > 0
  A_cluster <- sparseMatrix(i = seq_len(n), j = cl, x = 1, dims = c(n, K))
  A_cluster <- (A_cluster %*% Matrix::t(A_cluster)) > 0
  list(overlap = A_overlap * 1, cluster = A_cluster * 1)
}

#' Leung's three eligible-sample effects plus the non-eligible overall effect
#'
#' Reproduces the `estimand_type` block of `app_elig.py` and the single
#' estimand of `app_nonelig.py`.
#'
#' @param Y village-level outcome.
#' @param A interference adjacency (with self-loops).
#' @param panel output of `build_village_panel()`.
#' @param W_C cluster-level treatment, indexed by cluster id.
#' @param p,q Leung's village and cluster assignment probabilities.
#' @return A data.table of effect / estimate / se.
leung_effects <- function(Y, A, panel, W_C, p = 2 / 3, q = 0.5) {
  n  <- nrow(A)
  cl <- panel$cl
  D  <- as.numeric(panel$treat)

  nb  <- lapply(seq_len(n), function(i) which(A[, i] != 0))
  cnb <- lapply(nb, function(v) unique(cl[v]))
  phi <- vapply(cnb, length, integer(1))
  alltreat  <- vapply(cnb, function(c) as.numeric(all(W_C[c] == 1)), numeric(1))
  nonetreat <- vapply(cnb, function(c) as.numeric(all(W_C[c] == 0)), numeric(1))

  ker <- leung_kernels(A, cl)

  # NOTE on ET0 for the indirect and total effects. app_elig.py uses
  # (1 - p) * (1 - q)^phi for P(D = 0, all neighbouring clusters in low
  # saturation), with p = 2/3. Under the Egger design that probability is
  # (2/3) * (1 - q)^phi, so w0 is inflated twofold. The Hajek ratio cancels the
  # constant, leaving his point estimates correct, but his Z --- and hence his
  # indirect and total standard errors --- are inflated. Reproduced verbatim
  # here so the port matches his output; iptw() uses the design probability.
  spec <- list(
    Direct   = list(T1 = D * alltreat,       ET1 = p * q^phi,
                    T0 = (1 - D) * alltreat, ET0 = (1 - p) * q^phi),
    Indirect = list(T1 = (1 - D) * alltreat,  ET1 = (1 - p) * q^phi,
                    T0 = (1 - D) * nonetreat, ET0 = (1 - p) * (1 - q)^phi),
    Total    = list(T1 = D * alltreat,        ET1 = p * q^phi,
                    T0 = (1 - D) * nonetreat, ET0 = (1 - p) * (1 - q)^phi),
    Overall  = list(T1 = alltreat,  ET1 = q^phi,
                    T0 = nonetreat, ET0 = (1 - q)^phi)
  )

  rbindlist(lapply(names(spec), function(nm) {
    s <- spec[[nm]]
    h <- leung_hajek(Y, s$T1, s$T0, s$ET1, s$ET0)
    data.table(effect = nm, estimate = h$estimate,
               se = leung_se(h$Z, ker$overlap, ker$cluster))
  }))
}
