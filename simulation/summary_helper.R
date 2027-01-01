# summary_helpers.R
# ------------------------------------------------------------
# Helpers for:
#  - enrich truncation results with true_tau
#  - summarize matrix estimators (no trunc)
#  - summarize trunc estimators (by trunc threshold)
# ------------------------------------------------------------

enrich_trunc_list <- function(trunc_list, Y1, Y0, true_tau_full) {
  lapply(trunc_list, function(x) {
    list(
      tau_hat    = x$tau_hat,
      se         = x$se,
      trunc      = x$trunc,
      true_tau   = true_tau_full
    )
  })
}

summarize_matrix_method <- function(mat, method) {
  ok <- rowSums(!is.finite(mat[, 1:3, drop = FALSE])) == 0
  mat <- mat[ok, , drop = FALSE]
  if (nrow(mat) == 0) return(NULL)
  
  tau_hats <- mat[, 1]
  ses      <- mat[, 2]
  true_taus <- mat[, 3]
  
  bias <- mean(tau_hats) - mean(true_taus)
  se_oracle <- sd(tau_hats)
  se_est <- mean(ses)
  
  ci_oracle <- mean(abs(tau_hats - true_taus) <= 1.96 * se_oracle)
  ci_est    <- mean(abs(tau_hats - true_taus) <= 1.96 * ses)
  
  rmse <- sqrt(mean((tau_hats - true_taus)^2))
  mae <- mean(abs(tau_hats - true_taus))
  
  data.frame(
    method = method,
    n = length(tau_hats),
    rmse = rmse,
    mae = mae,
    ci_oracle = ci_oracle,
    ci_est = ci_est,
    se_est = se_est,
    bias_oracle = bias,
    se_oracle = se_oracle,
    stringsAsFactors = FALSE
  )
}

flatten_trunc_results <- function(trunc_results, method_name) {
  rows <- list()
  k <- 0L
  
  for (sim in seq_along(trunc_results)) {
    one_sim <- trunc_results[[sim]]
    if (is.null(one_sim) || length(one_sim) == 0) next
    
    for (j in seq_along(one_sim)) {
      x <- one_sim[[j]]
      if (is.null(x$tau_hat) || is.null(x$se) || is.null(x$true_tau) || is.null(x$trunc)) next
      
      k <- k + 1L
      rows[[k]] <- data.frame(
        method = method_name,
        sim = sim,
        j = j,
        trunc = as.numeric(x$trunc),
        tau_hat = as.numeric(x$tau_hat),
        se = as.numeric(x$se),
        true_tau = as.numeric(x$true_tau),
        stringsAsFactors = FALSE
      )
    }
  }
  
  if (k == 0L) return(NULL)
  do.call(rbind, rows)
}

summarize_trunc_method <- function(trunc_results, method_name) {
  df <- flatten_trunc_results(trunc_results, method_name)
  if (is.null(df) || nrow(df) == 0) return(NULL)
  
  metrics <- function(d) {
    d <- d[is.finite(d$tau_hat) & is.finite(d$se) & is.finite(d$true_tau), ]
    tau_hats <- d$tau_hat
    ses      <- d$se
    true_taus <- d$true_tau
    
    bias <- mean(tau_hats) - mean(true_taus)
    se_oracle <- sd(tau_hats)
    se_est <- mean(ses)
    
    ci_oracle <- mean(abs(tau_hats - true_taus) <= 1.96 * se_oracle)
    ci_est    <- mean(abs(tau_hats - true_taus) <= 1.96 * ses)
    
    rmse <- sqrt(mean((tau_hats - true_taus)^2))
    mae <- mean(abs(tau_hats - true_taus))
    
    data.frame(
      n = length(tau_hats),
      rmse = rmse,
      mae = mae,
      ci_oracle = ci_oracle,
      ci_est = ci_est,
      se_est = se_est,
      bias_oracle = bias,
      se_oracle = se_oracle,
      stringsAsFactors = FALSE
    )
  }
  
  df$trunc_key <- format(df$trunc, scientific = FALSE, trim = TRUE)
  keys <- sort(unique(df$trunc_key))
  
  do.call(rbind, lapply(keys, function(k) {
    d <- df[df$trunc_key == k, , drop = FALSE]
    cbind(
      data.frame(method = method_name, stringsAsFactors = FALSE),
      metrics(d)
    )
  }))
}

net_summary <- function(net) {
  d <- as.integer(net$d)
  neighbor_clusters <- as.integer(net$neighbor_clusters)
  
  if (anyNA(d)) d <- d[!is.na(d)]
  if (anyNA(neighbor_clusters)) neighbor_clusters <- neighbor_clusters[!is.na(neighbor_clusters)]
  
  if (!length(d)) {
    d_tab <- integer(0)
  } else {
    if (min(d) < 0) stop("d must be nonnegative (starts at 0).")
    d_tab <- tabulate(d + 1L, nbins = max(d) + 1L)
    names(d_tab) <- as.character(0:(length(d_tab) - 1L))
  }
  
  if (!length(neighbor_clusters)) {
    nc_tab <- integer(0)
  } else {
    if (min(neighbor_clusters) < 0) stop("neighbor_clusters must be nonnegative (starts at 0).")
    nc_tab <- tabulate(neighbor_clusters + 1L, nbins = max(neighbor_clusters) + 1L)
    names(nc_tab) <- as.character(0:(length(nc_tab) - 1L))
  }
  
  list(
    d_tabulate = d_tab,
    neighbor_clusters_tabulate = nc_tab
  )
}

# Apply the matrix maximum to the two marginal means before contrasting.
marginal_hac_variance <- function(V, within, overlap) {
  if (any(!is.finite(V))) return(NA_real_)
  A <- as.matrix(Matrix::crossprod(V, within %*% V))
  B <- as.matrix(Matrix::crossprod(V, overlap %*% V))
  eig <- eigen(B - A, symmetric = TRUE)
  a <- c(1, -1)
  max(0, as.numeric(crossprod(a, A %*% a)) +
      sum(pmax(eig$values, 0) * as.numeric(crossprod(eig$vectors, a))^2))
}
