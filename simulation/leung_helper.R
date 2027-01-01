##############################################################
#  Simulation Study: Network Interference with Misspecification
#  Section 5.1 Implementation (Sparse-aware)
##############################################################

library(MASS)
library(Matrix)
library(cluster)

##############################################################
# 1. PROPENSITY SCORE & EXPOSURE ESTIMATION
##############################################################

calculate_treatment_probability <- function(dist, params,
                                            treated_neighbors, total_neighbors, total_size) {
  if (dist == "binom") {
    return(dbinom(treated_neighbors,
                  size = total_neighbors,
                  prob = params$prob))
  } else if (dist == "hypergeom") {
      return(dhyper(treated_neighbors,
                    m = params$m,
                    n = total_size - params$m,
                    k = total_neighbors))
    } else {
    stop("Unsupported distribution")
  }
}

compute_exposure_leung <- function(A, C, W_C, 
                                   distC, paramsC
                                   ) {
  n <- nrow(A)
  
  cluster_sets <- lapply(seq_len(n), function(i) {
    neighborhood <- which(A[,i]!=0)
    unique(C[neighborhood])
  })
  
  n_clusters <- vapply(cluster_sets, length, integer(1))
  pi_1 <- calculate_treatment_probability(distC, paramsC,
                                          n_clusters, n_clusters, max(C))
  pi_0 <- calculate_treatment_probability(distC, paramsC,
                                          0, n_clusters, max(C))
  
  T <- vapply(cluster_sets, function(clusters) {
    wc <- W_C[clusters]
    if (all(wc == 1)) 1 else if (all(wc == 0)) 0 else -99
  }, numeric(1))
  
  list(T = T, pi_1 = pi_1, pi_0 = pi_0)
}

compute_propensity_md <- function(A, C, W_C, prob_C = 0.7) {
  n <- nrow(A)
  list(
    T = as.numeric(W_C[C] == 1),
    pi_1 = rep(prob_C, n),
    pi_0 = rep(1 - prob_C, n)
  )
}

##############################################################
# 2. ESTIMATORS
##############################################################

leung_estimator <- function(Y, T, pi_1, pi_0, sample_idx = NULL) {
  if (is.null(sample_idx)) sample_idx <- seq_along(Y)
  
  Y_s <- Y[sample_idx]
  T_s <- T[sample_idx]
  pi_1_s <- pi_1[sample_idx]
  pi_0_s <- pi_0[sample_idx]
  
  Y_1_hat <- sum(Y_s * (T_s == 1) / pi_1_s) / sum((T_s == 1) / pi_1_s, na.rm = TRUE)
  Y_0_hat <- sum(Y_s * (T_s == 0) / pi_0_s) / sum((T_s == 0) / pi_0_s, na.rm = TRUE)
  
  tau_hat <- Y_1_hat - Y_0_hat
  list(tau_hat = tau_hat, Y_1_hat = Y_1_hat, Y_0_hat = Y_0_hat)
}

md_estimator <- function(Y, T, pi_1, pi_0, sample_idx = NULL) {
  if (is.null(sample_idx)) sample_idx <- seq_along(Y)
  
  Y_s <- Y[sample_idx]
  T_s <- T[sample_idx]
  pi_1_s <- pi_1[sample_idx]
  pi_0_s <- pi_0[sample_idx]
  
  Y_1_hat <- sum(Y_s * (T_s == 1) / pi_1_s) / sum((T_s == 1) / pi_1_s)
  Y_0_hat <- sum(Y_s * (T_s == 0) / pi_0_s) / sum((T_s == 0) / pi_0_s)
  
  tau_hat <- Y_1_hat - Y_0_hat
  list(tau_hat = tau_hat, Y_1_hat = Y_1_hat, Y_0_hat = Y_0_hat)
}

##############################################################
# 3. VARIANCE ESTIMATION (Sparse-aware)
##############################################################

compute_leung_se <- function(Y, A, C, T, pi_1, pi_0, sample_idx, tau_hat_obj) {
  n <- length(Y)
  n_s <- length(sample_idx)
  
  Y_s <- Y[sample_idx]
  T_s <- T[sample_idx]
  A_s <- A[sample_idx, sample_idx, drop = FALSE]
  C_s <- C[sample_idx]
  pi_1_s <- pi_1[sample_idx]
  pi_0_s <- pi_0[sample_idx]
  
  resid_1 <- (Y_s - tau_hat_obj$Y_1_hat) * (T_s == 1) / pi_1_s
  resid_0 <- (Y_s - tau_hat_obj$Y_0_hat) * (T_s == 0) / pi_0_s
  
  g <- as.integer(factor(C_s))
  G <- max(g)
  
  Zc <- Matrix::sparseMatrix(i = seq_len(n_s), j = g, x = 1, dims = c(n_s, G))
  K2 <- Matrix::tcrossprod(Zc)
  K2@x[] <- 1
  
  ii <- integer(0)
  jj <- integer(0)
  for (i in seq_len(n_s)) {
    hood <- which(A_s[,i]!=0)
    clus <- unique(g[hood])
    ii <- c(ii, rep.int(i, length(clus)))
    jj <- c(jj, clus)
  }
  B <- Matrix::sparseMatrix(i = ii, j = jj, x = 1, dims = c(n_s, G))
  K1 <- Matrix::tcrossprod(B)
  K1@x[] <- 1
  
  V <- cbind(resid_1, resid_0) / n
  sqrt(marginal_hac_variance(V, K2, K1))
}

compute_md_se <- function(Y, A, C, T, pi_1, pi_0, sample_idx, tau_hat_obj) {
  n <- length(Y)
  n_s <- length(sample_idx)
  
  Y_s <- Y[sample_idx]
  T_s <- T[sample_idx]
  C_s <- C[sample_idx]
  pi_1_s <- pi_1[sample_idx]
  pi_0_s <- pi_0[sample_idx]
  
  resid_1 <- (Y_s - tau_hat_obj$Y_1_hat) * (T_s == 1) / pi_1_s
  resid_0 <- (Y_s - tau_hat_obj$Y_0_hat) * (T_s == 0) / pi_0_s
  
  g <- as.integer(factor(C_s))
  G <- max(g)
  
  Zc <- Matrix::sparseMatrix(i = seq_len(n_s), j = g, x = 1, dims = c(n_s, G))
  K <- Matrix::tcrossprod(Zc)
  
  r <- resid_1 - resid_0
  var_tau <- as.numeric(Matrix::crossprod(r, K %*% r))
  
  sqrt(var_tau) / n
}