##############################################################
# Robust Cluster Interference Analysis with HAC Variance
# Helper Functions for Our Proposed Method
##############################################################

##############################################################
# 1. HELPER FUNCTIONS
##############################################################

truncate_weights <- function(unit_weights, A, C, degree_trunc = 10, cluster_trunc = Inf) {
  n <- length(C)
  if (!inherits(A, "sparseMatrix")) A <- Matrix::Matrix(A, sparse = TRUE)
  
  degrees <- Matrix::colSums(A != 0) - 1
  
  adj <- lapply(seq_len(n), function(i) which(A[,i]!=0))
  
  cluster_counts <- integer(n)
  for (i in 1:n) {
    nb <- adj[[i]]
    if (length(nb)) cluster_counts[i] <- length(unique(C[nb]))
  }
  
  cluster_counts <- cluster_counts - 1
  
  unit_weights[degrees > degree_trunc | cluster_counts > cluster_trunc] <- 0
  unit_weights
}

# fast unit_weights: w_i = 1 / |cluster(C_i)|
make_clusterwise_unit_weights <- function(C,g) {
  g_norm <- g/sum(g)
  f <- as.factor(C)
  id <- as.integer(f)
  counts <- tabulate(id)
  g_norm[id] / counts[id]
}

calculate_treatment_probability <- function(dist, params,
                                            treated_neighbors, total_neighbors_in_cluster, total_size, 
                                            cluster_id = NULL) {
  if (dist == "binom") {
    return(dbinom(treated_neighbors,
                  size = total_neighbors_in_cluster,
                  prob = params$prob))
  } else if (dist == "hypergeom") {
    if (is.null(cluster_id)||length(params$m)==1){
      return(dhyper(treated_neighbors,
                    m = params$m,
                    n = total_size - params$m,
                    k = total_neighbors_in_cluster))
    } else {
      return(dhyper(treated_neighbors,
                    m = params$m[cluster_id],
                    n = total_size - params$m[cluster_id],
                    k = total_neighbors_in_cluster))
    }
  } else {
    stop("Unsupported distribution")
  }
}

##############################################################
# 2. WEIGHT CONSTRUCTION
##############################################################

Radon_weights <- function(A, C, Y, W_C, W_Y,
                              dist1 = "binom", params1 = list(prob = 0.5),
                              dist0 = "binom", params0 = list(prob = 0),
                              unit_weights = 1) {
  if (dist1 == "binom" && dist0 == "binom" &&
      params1$prob != params0$prob && any(c(params1$prob, params0$prob) %in% c(0, 1)))
    stop("CRN requires matching local support for both policies")
  if (!inherits(A, "sparseMatrix")) A <- Matrix::Matrix(A, sparse = TRUE)
  
  n <- nrow(A)
  cK <- length(unique(C))
  
  if (length(unit_weights) == 1) unit_weights <- rep(1/n, n)
  
  weights1 <- rep(0, n)
  weights0 <- rep(0, n)
  
  adj <- lapply(seq_len(n), function(i) which(A[,i]!=0))
  active_individuals <- which(unit_weights != 0)
  
  for (i in active_individuals) {
    weights1[i] <- 1
    weights0[i] <- 1
    nb <- adj[[i]]
    if (!length(nb)) next
    
    nb_clusters <- C[nb]
    totals <- tabulate(nb_clusters, nbins = cK)
    
    treated_rs <- rowsum(W_Y[nb], nb_clusters, reorder = FALSE)
    treated <- numeric(cK)
    treated[as.integer(rownames(treated_rs))] <- treated_rs[, 1]
    
    js <- which(totals > 0)
    for (j in js) {
      total_neighbors_in_cluster <- totals[j]
      treated_neighbors <- treated[j]
      
      prob1 <- calculate_treatment_probability(dist1, params1,
                                               treated_neighbors, total_neighbors_in_cluster, sum(C==j), j)
      prob0 <- calculate_treatment_probability(dist0, params0,
                                               treated_neighbors, total_neighbors_in_cluster, sum(C==j), j)
      
      if (W_C[j] == 1) {
        weights0[i] <- weights0[i] * prob0 / prob1
      } else {
        weights1[i] <- weights1[i] * prob1 / prob0
      }
    }
  }
  
  list(weights1 = weights1, weights0 = weights0)
}

marg_Radon_weights <- function(A, C, Y, W_C, W_Y,
                            dist1 = "binom", params1 = list(prob = 0.5),
                            dist0 = "binom", params0 = list(prob = 0),
                            distC = "binom", paramsC = list(prob = 0.7),
                            unit_weights = 1){
  if (!inherits(A, "sparseMatrix")) A <- Matrix::Matrix(A, sparse = TRUE)
  
  n <- nrow(A)
  cK <- length(unique(C))
  
  if (length(unit_weights) == 1) unit_weights <- rep(1/n, n)
  
  weights1 <- rep(0, n)
  weights0 <- rep(0, n)

  adj <- lapply(seq_len(n), function(i) which(A[,i]!=0))
  active_individuals <- which(unit_weights != 0)

  aux <- vector("list", n)
  N_total <- max(C)

  for (i in active_individuals) {
    nb <- adj[[i]]
    if (!length(nb)) next

    nb_clusters <- C[nb]
    totals <- tabulate(nb_clusters, nbins = cK)

    treated_rs <- rowsum(W_Y[nb], nb_clusters, reorder = FALSE)
    treated <- numeric(cK)
    treated[as.integer(rownames(treated_rs))] <- treated_rs[, 1]

    js <- which(totals > 0)
    weights1_factor = rep(0, length(js))
    weights0_factor = rep(0, length(js))
    for (j in seq_along(js)) {
      total_neighbors_in_cluster <- totals[js[j]]
      treated_neighbors <- treated[js[j]]
      cid <-js[j]

      prob1 <- calculate_treatment_probability(dist1, params1,
                                               treated_neighbors, total_neighbors_in_cluster, sum(C==cid), cid)
      prob0 <- calculate_treatment_probability(dist0, params0,
                                               treated_neighbors, total_neighbors_in_cluster, sum(C==cid), cid)
      weights0_factor[j] <- prob1 / prob0
      weights1_factor[j] <- prob0 / prob1
    }

    all_m_products_dp <- function(x, M = length(x)) {
      x <- as.numeric(x)
      K <- length(x)
      M <- as.integer(min(M, K))

      dp <- numeric(M + 1)
      dp[1] <- 1

      for (xi in x) {
        up_to <- min(M, K)
        for (k in seq(up_to, 1L, by = -1L)) {
          dp[k + 1L] <- dp[k + 1L] + xi * dp[k]
        }
      }
      dp
    }

    weights0_raw_terms <- NULL
    weights1_raw_terms <- NULL

    if(!all(is.finite(weights0_factor))){
      weights0[i] <- 0
    } else{
      weights0_raw_terms <- all_m_products_dp(weights0_factor)
      weights0_terms <- sapply(1:(length(js)+1), function(j) {
        weights0_raw_terms[j]*calculate_treatment_probability(distC, paramsC,
                                                              j-1, length(js), N_total)/choose(length(js),j-1)
      })
      weights0[i] <- 1/sum(weights0_terms)
    }

    if (!all(is.finite(weights1_factor))){
      weights1[i] <- 0
    } else{
      weights1_raw_terms <- all_m_products_dp(weights1_factor)
      weights1_terms <- sapply(1:(length(js)+1), function(j) {
        weights1_raw_terms[j]*calculate_treatment_probability(distC, paramsC,
                                                              length(js)+1-j, length(js), N_total)/choose(length(js),length(js)+1-j)
      })
      weights1[i] <- 1/sum(weights1_terms)
    }

    aux[[i]] <- list(
      js = js,
      f1 = weights1_factor,
      f0 = weights0_factor,
      e1 = weights1_raw_terms,
      e0 = weights0_raw_terms,
      K  = length(js)
    )
  }

  list(
    weights1 = weights1,
    weights0 = weights0,
    aux = list(
      per_unit = aux,
      active   = active_individuals,
      N_total  = N_total,
      distC    = distC,
      paramsC  = paramsC
    )
  )
}

construct_weights <- function(A, C, Y, W_C, W_Y,
                              dist1 = "binom", params1 = list(prob = 0.5),
                              dist0 = "binom", params0 = list(prob = 0),
                              distC = "binom", paramsC = list(prob = 0.7),
                              weight_method = "Radon_Nykodim", unit_weights = 1){
  if (weight_method == "Radon_Nykodim") {
    weights = Radon_weights(
      A, C, Y, W_C, W_Y = W_Y,
      dist1 = dist1, params1 = params1,
      dist0 = dist0, params0 = params0,
      unit_weights = unit_weights
    )
    weights1 <- weights$weights1
    weights0 <- weights$weights0
  } else if (weight_method == "Robust_Radon_Nykodim") {
    weights = Radon_weights(
      A, C, Y, W_C, W_Y = W_Y,
      dist1 = dist1, params1 = params1,
      dist0 = dist0, params0 = params0,
      unit_weights = unit_weights
    )
    if (distC == "binom") {
      q <- paramsC$prob
    } else {
      q <- sum(W_C == 1) / length(W_C)
    }
    W_C_unit <- W_C[C]
    weights1 <- weights$weights1 * (W_C_unit / q)
    weights0 <- weights$weights0 * ((1 - W_C_unit) / (1 - q))
  } else if (weight_method == "Marginal_Radon_Nykodim") {
    weights = marg_Radon_weights(
      A, C, Y, W_C, W_Y = W_Y,
      dist1 = dist1, params1 = params1,
      dist0 = dist0, params0 = params0,
      distC = distC, paramsC = paramsC,
      unit_weights = unit_weights
    )
    weights1 <- weights$weights1
    weights0 <- weights$weights0
  } else {
    stop(sprintf(
      "Unsupported weighting method: '%s'. Supported methods are: %s",
      weight_method,
      paste(c("Radon_Nykodim", "Robust_Radon_Nykodim", "Marginal_Radon_Nykodim"),
            collapse = ", ")
    ))
  }
  list(weights1 = weights1, weights0 = weights0,
       aux = if (weight_method == "Marginal_Radon_Nykodim") weights$aux else NULL)
}

esp_remove_one <- function(e, f_removed) {
  K <- length(e) - 1L
  if (K <= 0L) return(numeric(0))
  e_tilde <- numeric(K)
  e_tilde[1] <- 1
  if (K >= 2L) {
    for (k in seq_len(K - 1L)) {
      e_tilde[k + 1L] <- e[k + 1L] - f_removed * e_tilde[k]
    }
  }
  e_tilde
}

recompute_marg_weight_adj <- function(aux_i, removed_clusters,
                                      distC, paramsC_adj, N_adj) {
  js <- aux_i$js
  K  <- aux_i$K
  e1 <- aux_i$e1
  e0 <- aux_i$e0
  f1 <- aux_i$f1
  f0 <- aux_i$f0
  
  rm_pos <- which(js %in% removed_clusters)
  
  for (pos in rm_pos) {
    e1 <- esp_remove_one(e1, f1[pos])
    e0 <- esp_remove_one(e0, f0[pos])
  }
  K_new <- K - length(rm_pos)
  
  if (K_new < 0L || length(e1) == 0L) {
    return(list(weights1_adj = 0, weights0_adj = 0))
  }
  
  Lp1 <- K_new + 1L
  
  terms0 <- vapply(seq_len(Lp1), function(j) {
    e1[j] * calculate_treatment_probability(distC, paramsC_adj,
                                            j - 1L, K_new, N_adj) /
      choose(K_new, j - 1L)
  }, numeric(1))
  
  terms1 <- vapply(seq_len(Lp1), function(j) {
    e0[j] * calculate_treatment_probability(distC, paramsC_adj,
                                            K_new + 1L - j, K_new, N_adj) /
      choose(K_new, K_new + 1L - j)
  }, numeric(1))
  
  s0 <- sum(terms0); s1 <- sum(terms1)
  list(
    weights1_adj = if (is.finite(s1) && s1 != 0) 1 / s1 else 0,
    weights0_adj = if (is.finite(s0) && s0 != 0) 1 / s0 else 0
  )
}

##############################################################
# 3. VARIANCE KERNELS
##############################################################
psd_via_eigen <- function(K, tol = 1e-12) {
  Kd <- as.matrix(K)
  Kd <- (Kd + t(Kd)) / 2
  
  eg <- eigen(Kd, symmetric = TRUE)
  lam <- eg$values
  Q <- eg$vectors
  
  lam_pos <- pmax(lam, tol)
  Kpsd <- Q %*% (lam_pos * t(Q))
  (Kpsd + t(Kpsd)) / 2
}

psd_via_shift <- function(K, eps = 1e-12) {
  if (!inherits(K, "dgCMatrix")) {
    K <- methods::as(K, "dgCMatrix")
  }
  lam_min <- NA_real_
  if (requireNamespace("RSpectra", quietly = TRUE)) {
    lam_min <- as.numeric(RSpectra::eigs_sym(K, k = 1, which = "SA")$values[1])
  } else {
    lam_min <- min(eigen(as.matrix(K), symmetric = TRUE, only.values = TRUE)$values)
  }
  
  if (is.finite(lam_min) && lam_min < 0) {
    K <- K + Matrix::Diagonal(nrow(K), x = (-lam_min) + eps)
  }
  K
}

.K_plus <- function(A, active_weight = 1, psd_fun = "eigen") {
  if (!inherits(A, "sparseMatrix")) A <- Matrix::Matrix(A, sparse = TRUE)
  n <- nrow(A)
  
  if (length(active_weight) == 1) active_weight <- rep(1/n, n)
  active <- which(active_weight != 0)
  
  if (!length(active)) {
    return(Matrix::sparseMatrix(i = integer(0), j = integer(0), dims = c(n, n)))
  }
  
  apply_psd <- function(K,psd_fun) {
    if (psd_fun == "shift") {
      psd_via_shift(K)
    } else if (psd_fun == "eigen") {
      psd_via_eigen(K, tol = 0)
    } else {
      stop("Unsupported psd_fun. Choose either 'shift' or 'eigen'.")
    }
  }
  
  if (length(active) == n) {
    K_full <- Matrix::tcrossprod(A)
    if (length(K_full@x)) K_full@x[] <- 1
    return(apply_psd(K_full, psd_fun = psd_fun))
  }
  
  A_act <- A[active, active, drop = FALSE]
  K_act <- Matrix::tcrossprod(A_act)
  if (length(K_act@x)) K_act@x[] <- 1
  
  K_act <- apply_psd(K_act, psd_fun = psd_fun)
  
  s <- Matrix::summary(K_act)
  Matrix::sparseMatrix(
    i = active[s$i],
    j = active[s$j],
    x = s$x,
    dims = c(n, n)
  )
}

.cluster_kernel <- function(A, C, active_weight = 1) {
  if (!inherits(A, "sparseMatrix")) A <- Matrix::Matrix(A, sparse = TRUE)
  
  n <- length(C)
  if (nrow(A) != n || ncol(A) != n) {
    stop("Dimension mismatch: A must be n x n where n = length(C).")
  }
  
  if (length(active_weight) == 1) active_weight <- rep(1/n, n)
  active <- which(active_weight != 0)
  
  if (!length(active)) {
    z <- Matrix::sparseMatrix(i = integer(0), j = integer(0), dims = c(n, n))
    return(list(K1 = z, K2 = z))
  }
  
  # ---- fast path: all active -> compute directly on full ----
  if (length(active) == n) {
    g <- as.integer(factor(C))
    G <- max(g)
    
    # K2: same-cluster
    Zc <- Matrix::sparseMatrix(i = seq_len(n), j = g, x = 1, dims = c(n, G))
    K2 <- Matrix::tcrossprod(Zc)
    if (length(K2@x)) K2@x[] <- 1
    
    # K1: neighborhood-cluster
    ii <- integer(0); jj <- integer(0)
    for (i in seq_len(n)) {
      hood <- which(A[,i]!=0)
      clus <- unique(g[hood])
      ii <- c(ii, rep.int(i, length(clus)))
      jj <- c(jj, clus)
    }
    B <- Matrix::sparseMatrix(i = ii, j = jj, x = 1, dims = c(n, G))
    K1 <- Matrix::tcrossprod(B)
    if (length(K1@x)) K1@x[] <- 1
    
    return(list(K1 = K1, K2 = K2))
  }
  
  # ---- sliced path ----
  A_act <- A[active, active, drop = FALSE]
  C_act <- C[active]
  
  g_act <- as.integer(factor(C_act))
  G_act <- max(g_act)
  n_act <- length(active)
  
  # K2 on active
  Zc_act <- Matrix::sparseMatrix(i = seq_len(n_act), j = g_act, x = 1, dims = c(n_act, G_act))
  K2_act <- Matrix::tcrossprod(Zc_act)
  if (length(K2_act@x)) K2_act@x[] <- 1
  
  s2 <- Matrix::summary(K2_act)
  K2_full <- Matrix::sparseMatrix(i = active[s2$i], j = active[s2$j], x = 1, dims = c(n, n))
  
  # K1 on active
  ii <- integer(0); jj <- integer(0)
  for (i in seq_len(n_act)) {
    hood <- which(A_act[,i]!=0)
    clus <- unique(g_act[hood])
    ii <- c(ii, rep.int(i, length(clus)))
    jj <- c(jj, clus)
  }
  B_act <- Matrix::sparseMatrix(i = ii, j = jj, x = 1, dims = c(n_act, G_act))
  K1_act <- Matrix::tcrossprod(B_act)
  if (length(K1_act@x)) K1_act@x[] <- 1
  
  s1 <- Matrix::summary(K1_act)
  K1_full <- Matrix::sparseMatrix(i = active[s1$i], j = active[s1$j], x = 1, dims = c(n, n))

  list(K1 = K1_full, K2 = K2_full)
}

##############################################################
# 3b. BIAS-CORRECTED HAC VARIANCE UNDER COMPLETE RANDOMIZATION
##############################################################

# Implements the bias-corrected variance estimator of Section 6.3,
#   Sigma_hat_1^bc = Sigma_hat_1 - M_hat,
# where Sigma_hat_1 is the (Loewner-max) HAC estimator and M_hat removes the
# extra inflation induced by cluster-level complete randomization:
#   M_hat   = sum_{k: p_k in (p_overlap, 1 - p_overlap)} s_hat_k^2 / (|I_k| p_k (1 - p_k)),
#   s_hat_k = sum_{(i,j)} (T_{ij,k} - m_{ij,k} p_k) V_hat_{ij}.
# Here, for unit (i,j) with cluster-level interference neighborhood N^{cl}_{ij}
# (the set of clusters appearing among its A-neighbors):
#   T_{ij,k}  = number of TREATED clusters of stratum k inside N^{cl}_{ij},
#   m_{ij,k}  = number of clusters of stratum k inside N^{cl}_{ij},
#   p_k       = I_k / |I_k| is the known treated fraction in stratum k,
#   V_hat_{ij} = vt (the per-unit HAC contribution, scalar tau).
# `strata` is a list of integer vectors of cluster ids; NULL treats all
# clusters as a single stratum (unstratified complete randomization).
complete_rand_bias_correction <- function(A, C, W_C, vt,
                                          strata = NULL, p_overlap = 0) {
  if (!inherits(A, "sparseMatrix")) A <- Matrix::Matrix(A, sparse = TRUE)
  n <- length(C)
  cluster_ids <- sort(unique(C))

  if (is.null(strata)) strata <- list(cluster_ids)
  K <- length(strata)

  # stratum index for each cluster id (0 = not in any stratum)
  max_cl <- max(cluster_ids)
  stratum_of <- integer(max_cl)
  for (k in seq_len(K)) stratum_of[strata[[k]]] <- k

  # stratum-level quantities
  Ik        <- vapply(strata, length, integer(1))                    # |I_k|
  treated_k <- vapply(strata, function(s) sum(W_C[s] == 1), integer(1))
  p_k       <- treated_k / Ik                                        # treated fraction
  active_k  <- p_k > p_overlap & p_k < 1 - p_overlap                 # overlap / identification

  # cluster-level neighborhood for each unit
  adj <- lapply(seq_len(n), function(i) which(A[, i] != 0))

  s_hat <- numeric(K)   # one scalar per stratum (scalar tau)
  for (i in seq_len(n)) {
    if (vt[i] == 0) next
    clus <- unique(C[adj[[i]]])
    if (!length(clus)) next
    ks <- stratum_of[clus]
    treated_clus <- W_C[clus]
    in_k <- ks[ks > 0]
    if (!length(in_k)) next
    for (k in unique(in_k)) {
      sel  <- ks == k
      m_ik <- sum(sel)
      T_ik <- sum(treated_clus[sel] == 1)
      s_hat[k] <- s_hat[k] + (T_ik - m_ik * p_k[k]) * vt[i]
    }
  }

  M_hat <- 0
  for (k in seq_len(K)) {
    if (!active_k[k]) next
    M_hat <- M_hat + s_hat[k]^2 / (Ik[k] * p_k[k] * (1 - p_k[k]))
  }
  M_hat
}


##############################################################
# 4. NEYMAN JACKKNIFE VARIANCE FOR CLUSTER COMPLETE RANDOMIZATION
##############################################################

# Implements Sigma_hat_3 from the Neyman Jackknife framework (Park 2026).
# For each Gibbs rerandomization b:
#   - draw one treated cluster i1 and one control cluster i2 (forming S_b)
#   - V0_b = sum_{affected} vt - alpha(S) * sum_{unaffected} vt
#   where alpha(S) = sum(unit_weights[affected]) / sum(unit_weights[unaffected])
#   and "affected" = units with >=1 neighbor in cluster i1 or i2
# Returns: (n_cl - K) / B * sum_b V0_b^2
neyman_jackknife_var_cluster_complete <- function(
    A, C, W_C, unit_weights,
    Y,
    weight_1, weight_0,
    n_boot = 3000,
    strata = NULL
) {
  n          <- length(C)
  cluster_ids <- sort(unique(C))
  n_cl       <- length(cluster_ids)

  adj <- lapply(seq_len(n), function(i) which(A[, i] != 0))

  affected_by_cluster <- vector("list", max(cluster_ids))
  for (cl in cluster_ids) {
    cl_members <- which(C == cl)
    affected_by_cluster[[cl]] <- which(
      vapply(seq_len(n), function(i) any(adj[[i]] %in% cl_members), logical(1))
    )
  }

  if (is.null(strata)) strata <- list(cluster_ids)
  K <- length(strata)

  strata_sizes <- lengths(strata)

  treated_by_stratum <- lapply(strata, function(s) s[W_C[s] == 1])
  control_by_stratum  <- lapply(strata, function(s) s[W_C[s] == 0])

  n_treated_per_stratum <- vapply(treated_by_stratum, length, integer(1))
  n_control_per_stratum <- vapply(control_by_stratum, length, integer(1))

  # w_k = I_k * (|I_k| - I_k) / |I_k|  (Prop. NJ_spectral_gap)
  w_k <- (n_treated_per_stratum * n_control_per_stratum) / strata_sizes
  total_w <- sum(w_k)
  if (total_w == 0) stop("Some invalid strata for Neyman Jackknife variance estimation.")
  p_k <- w_k / total_w

  # Pre-compute weighted contributions for fast leave-S-out Hajek
  uw1   <- unit_weights * weight_1
  uw0   <- unit_weights * weight_0
  uw1Y  <- uw1 * Y
  uw0Y  <- uw0 * Y
  D1_full <- sum(uw1)
  D0_full <- sum(uw0)
  N1_full <- sum(uw1Y)
  N0_full <- sum(uw0Y)

  all_idx <- seq_len(n)
  V0_sq_sum <- 0

  for (b in seq_len(n_boot)) {
    k  <- sample.int(K, 1L, prob = p_k)
    i1 <- sample(treated_by_stratum[[k]], 1L)
    i2 <- sample(control_by_stratum[[k]], 1L)

    aff <- unique(c(affected_by_cluster[[i1]], affected_by_cluster[[i2]]))

    # Leave-S-out Hajek denominators / numerators (unaff = full - aff)
    D1_minus <- D1_full - sum(uw1[aff])
    D0_minus <- D0_full - sum(uw0[aff])
    N1_minus <- N1_full - sum(uw1Y[aff])
    N0_minus <- N0_full - sum(uw0Y[aff])

    ybar1_minus <- if (D1_minus > 0) N1_minus / D1_minus else 0
    ybar0_minus <- if (D0_minus > 0) N0_minus / D0_minus else 0

    # V_{0,d} = sum_{aff} u_i ( w^d_i Y_i - ybar^d_{-S} )
    V0_1 <- sum(uw1Y[aff]) - ybar1_minus * sum(unit_weights[aff])
    V0_0 <- sum(uw0Y[aff]) - ybar0_minus * sum(unit_weights[aff])
    V0   <- V0_1 - V0_0
    V0_sq_sum <- V0_sq_sum + V0^2
  }

  # Sigma_hat_3 = (1 / (lambda^LB * B)) * sum_b V0_b^2,  lambda^LB = 1/(2*total_w)
  2* total_w / n_boot * V0_sq_sum
}

##############################################################
# 5. MAIN ANALYSIS FUNCTIONS
##############################################################

one_run_analysis <- function(
    A, C, Y, W_C, W_Y,
    unit_weights = 1,
    degree_trunc = 10,
    cluster_trunc = Inf,
    weight_method_main = "Radon_Nykodim",
    weight_method_robust = "Marginal_Radon_Nykodim",
    dist1 = "binom", params1 = list(prob = 0.5),
    dist0 = "binom", params0 = list(prob = 0),
    distC = "binom", paramsC = list(prob = 0.7),
    n_boot_nj = 3000,
    use_jackknife = 0,
    use_bias_correction = 0
) {
  if (!inherits(A, "sparseMatrix")) A <- Matrix::Matrix(A, sparse = TRUE)
  if (length(unit_weights) == 1) unit_weights <- rep(1/n, n)
  
  unit_weights_main <- truncate_weights(
    unit_weights,
    A,
    C,
    degree_trunc = degree_trunc,
    cluster_trunc = cluster_trunc
  )
  
  weights_main <- construct_weights(
    A, C, Y, W_C, W_Y,
    dist1 = dist1, params1 = params1,
    dist0 = dist0, params0 = params0,
    distC = distC, paramsC = paramsC,
    weight_method = weight_method_main,
    unit_weights = unit_weights_main
  )

  weights1 <- weights_main$weights1
  weights0 <- weights_main$weights0
  aux_marg <- weights_main$aux

  unit_weights_robust <- pmax(unit_weights - unit_weights_main, 0)
  if (any(unit_weights_robust > 0)){
    weights_robust <- construct_weights(
      A, C, Y, W_C, W_Y,
      dist1 = dist1, params1 = params1,
      dist0 = dist0, params0 = params0,
      distC = distC, paramsC = paramsC,
      weight_method = weight_method_robust,
      unit_weights = unit_weights_robust
    )

    weights1 <- weights1 + weights_robust$weights1
    weights0 <- weights0 + weights_robust$weights0
    if (is.null(aux_marg)) aux_marg <- weights_robust$aux
  }
  
  if (weight_method_main == "Radon_Nykodim"){
    var_kernel1 <- .K_plus(A)
    var_kernel2 <- NULL
  } else{
    var_kernel <- .cluster_kernel(A, C)
    var_kernel1 <- var_kernel$K1
    var_kernel2 <- var_kernel$K2
  }
  

  
  weighted_outcome_treated <- sum(Y * weights1 * unit_weights) / sum(weights1 * unit_weights)
  weighted_outcome_control <- sum(Y * weights0 * unit_weights) / sum(weights0 * unit_weights)
  tau_hat <- weighted_outcome_treated - weighted_outcome_control
  
  V <- cbind(unit_weights * weights1 * (Y - weighted_outcome_treated),
             unit_weights * weights0 * (Y - weighted_outcome_control))
  vt <- V[, 1] - V[, 2]

  if (isTRUE(as.logical(use_jackknife)) &&
      distC == "hypergeom" &&
      weight_method_main != "Radon_Nykodim"){
    var_hat <- neyman_jackknife_var_cluster_complete(
      A, C, W_C, unit_weights,
      Y = Y,
      weight_1 = weights1, weight_0 = weights0,
      n_boot = n_boot_nj
    )
  } else {
    # ---- HAC variance estimator (Section 6.1 Loewner-max) ----
    if (is.null(var_kernel2)){
      var_hat <- as.numeric(Matrix::t(vt) %*% var_kernel1 %*% vt)
    } else {
      var_hat <- marginal_hac_variance(V, var_kernel1, var_kernel2)
    }

    # ---- optional bias correction under complete randomization (Section 6.3) ----
    # Sigma_hat_1^bc = Sigma_hat_1 - M_hat, floored at 0 to keep a valid variance.
    if (distC == "hypergeom" && !is.null(var_kernel2) && isTRUE(as.logical(use_bias_correction))) {
      M_hat   <- complete_rand_bias_correction(A, C, W_C, vt)
      var_hat <- max(var_hat - M_hat, 0)
    }
  }
  
  list(
    tau_hat = tau_hat,
    se_hat = sqrt(var_hat),
    weights1 = weights1,
    weights0 = weights0
  )
}

robust_cluster_exp_analysis <- function(
    A, C, Y, W_C, W_Y,
    dist1 = "binom", params1 = list(prob = 0.6),
    dist0 = "binom", params0 = list(prob = 0.3),
    distC = "binom", paramsC = list(prob = 0.5),
    unit_weights = 1,
    degree_trunc = 10,
    cluster_trunc = Inf,
    weight_method_main = "Radon_Nykodim",
    weight_method_robust = "Marginal_Radon_Nykodim",
    n_boot_nj = 500,
    use_jackknife = 0,
    use_bias_correction = 0
) {
  if (!inherits(A, "sparseMatrix")) A <- Matrix::Matrix(A, sparse = TRUE)

  n <- length(C)
  if (length(unit_weights) == 1) unit_weights <- rep(1/n, n)
  
  grid <- expand.grid(degree_trunc = degree_trunc,
                      cluster_trunc = cluster_trunc)
  
  results <- vector("list", length = nrow(grid))
  for (i in seq_len(nrow(grid))) {
    results[[i]] <- one_run_analysis(
      A, C, Y, W_C, W_Y,
      unit_weights = unit_weights,
      degree_trunc = grid$degree_trunc[i],
      cluster_trunc = grid$cluster_trunc[i],
      weight_method_main = weight_method_main,
      weight_method_robust = weight_method_robust,
      dist1 = dist1, params1 = params1,
      dist0 = dist0, params0 = params0,
      distC = distC, paramsC = paramsC,
      n_boot_nj = n_boot_nj,
      use_jackknife = use_jackknife,
      use_bias_correction = use_bias_correction
    )
  }

  results
}