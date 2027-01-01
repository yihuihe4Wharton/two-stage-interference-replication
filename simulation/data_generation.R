##############################################################
#  Simulation Study: Network Interference with Misspecification
#  Section 5.1 Implementation

# Load required libraries
library(MASS)
library(Matrix)
library(cluster)  # For fast PAM clustering

##############################################################
# 1. NETWORK & CLUSTER GENERATION
##############################################################

##############################################################
# Data Generation for Network Interference Simulations
# Adjacency matrices are stored as sparse dgCMatrix
##############################################################

suppressPackageStartupMessages({
  library(Matrix)
  library(cluster)
})

##############################################################
# 1. NETWORK GENERATION
##############################################################

generate_cluster_network <- function(
    n,
    alpha = 0.6,
    cluster_num = round(n^(2/3)),
    interference_dist = 1.5,
    max_iter = 100,
    tol = 1e-10,
    erdos_prop = 0.2,
    verbose = TRUE,
    pam_once = FALSE
) {
  
  locations <- matrix(
    runif(2 * n, min = -(n * alpha)^(1/2), max = (n * alpha)^(1/2)),
    ncol = 2
  )
  
  dmat <- as.matrix(dist(locations, method = "euclidean"))
  
  if (n > 2000) {
    pam_result <- clara(
      locations, cluster_num, metric = "euclidean",
      samples = 5, sampsize = min(n, 1000 + 2 * cluster_num)
    )
  } else {
    pam_result <- pam(
      dmat, cluster_num, diss = TRUE,
      medoids = NULL,
      cluster.only = FALSE, pamonce = pam_once
    )
  }
  
  medoids <- pam_result$medoids
  C <- pam_result$clustering
  
  if (verbose) {
    message(sprintf("[generate_cluster_network] cluster size = %d", max(C)))
  }
  
  cluster_radii <- sapply(seq_len(cluster_num), function(m_idx) {
    members <- which(C == m_idx)
    if (length(members) == 0) return(0)
    max(dmat[medoids[m_idx], members])
  })
  
  r_n <- interference_dist #max(0.5 * median(cluster_radii), 1)
  
  A_origin <- Matrix::Matrix(dmat <= r_n, sparse = TRUE)
  A_origin <- as(as(A_origin * 1, "generalMatrix"), "CsparseMatrix")
  
  d_origin <- colSums(A_origin) - 1
  
  d_extra <- mean(d_origin) * erdos_prop
  p_extra <- min(max(d_extra / (n - 1), 0), 1)
  
  m <- n * (n - 1) / 2
  Utri <- rbinom(m, 1, p_extra)
  idx <- which(Utri == 1)
  
  if (length(idx) > 0) {
    ij <- which(upper.tri(matrix(0, n, n)), arr.ind = TRUE)
    ij <- ij[idx, , drop = FALSE]
    
    A_extra <- Matrix::sparseMatrix(
      i = c(ij[, 1], ij[, 2]),
      j = c(ij[, 2], ij[, 1]),
      x = 1,
      dims = c(n, n),
      giveCsparse = TRUE
    )
  } else {
    A_extra <- Matrix::sparseMatrix(
      i = integer(), j = integer(), x = numeric(),
      dims = c(n, n),
      giveCsparse = TRUE
    )
  }
  
  A <- A_origin + A_extra
  A@x[] <- 1
  A <- as(A, "dgCMatrix")
  
  d <- colSums(A) - 1
  
  neighbor_clusters <- integer(n)
  for (i in seq_len(n)) {
    nbr <- which(A[i, ] != 0)
    neighbor_clusters[i] <- length(unique(C[nbr]))
  }
  neighbor_clusters <- neighbor_clusters - 1
  
  if (verbose) {
    d_tab <- tabulate(d + 1L)
    names(d_tab) <- 0:(length(d_tab) - 1)
    message("[generate_cluster_network] degree distribution:")
    print(d_tab)
    
    nc_tab <- tabulate(neighbor_clusters + 1L)
    names(nc_tab) <- 0:(length(nc_tab) - 1)
    message("[generate_cluster_network] neighbor_clusters distribution:")
    print(nc_tab)
  }
  
  list(
    medoids = medoids,
    C = C,
    A = A,
    locations = locations,
    cluster_num = cluster_num,
    d = d,
    neighbor_clusters = neighbor_clusters,
    r_n = r_n
  )
}

##############################################################
# 2. TREATMENT ASSIGNMENT
##############################################################

assign_treatment <- function(
    C,
    dist1 = "binom", params1 = list(prob = 0.5),
    dist0 = "binom", params0 = list(prob = 0),
    distC = "binom", paramsC = list(prob = 0.7),
    members = NULL
) {
  n <- length(C)
  K <- max(C)
  
  # helper: params$m can be scalar or length-K vector
  get_m <- function(params, k) {
    if (is.null(params$m)) stop("For dist='hypergeom', params$m is required.")
    if (length(params$m) == 1) return(as.integer(params$m))
    return(as.integer(params$m[k]))
  }
  
  get_prob <- function(params) {
    if (is.null(params$prob)) stop("For dist='binom', params$prob is required.")
    as.numeric(params$prob)
  }
  
  cluster_size <- tabulate(C, nbins = K)
  
  # --------------------------------------------------
  # 1) assign cluster-level treatment W_C
  # --------------------------------------------------
  if (distC == "binom") {
    q <- get_prob(paramsC)
    W_C <- rbinom(K, 1, q)
    
  } else if (distC == "hypergeom") {
    mC <- get_m(paramsC, 1L)
    if (mC < 0 || mC > K) stop("paramsC$m must be between 0 and K.")
    W_C <- integer(K)
    if (mC > 0) {
      treated_clusters <- sample.int(K, size = mC, replace = FALSE)
      W_C[treated_clusters] <- 1L
    }
    
  } else {
    stop("Unsupported distC. Use 'binom' or 'hypergeom'.")
  }
  
  # --------------------------------------------------
  # 2) assign individual-level treatment W_Y | W_C
  # --------------------------------------------------
  W_Y <- integer(n)
  
  for (k in seq_len(K)) {
    idx <- if (is.null(members)) which(C == k) else members[[k]]
    nk <- length(idx)
    if (nk == 0) next
    
    if (W_C[k] == 1L) {
      dist <- dist1
      params <- params1
    } else {
      dist <- dist0
      params <- params0
    }
    
    if (dist == "binom") {
      p <- get_prob(params)
      W_Y[idx] <- rbinom(nk, 1, p)
      
    } else if (dist == "hypergeom") {
      mk <- get_m(params, k)
      if (mk < 0 || mk > nk) {
        stop(sprintf(
          "For cluster %d: params$m (= %d) must be between 0 and cluster size (= %d).",
          k, mk, nk
        ))
      }
      if (mk > 0) {
        treated_idx <- sample(idx, size = mk, replace = FALSE)
        W_Y[treated_idx] <- 1L
      }
      
    } else {
      stop("Unsupported dist1/dist0. Use 'binom' or 'hypergeom'.")
    }
  }
  
  list(W_C = W_C, W_Y = W_Y)
}

##############################################################
# 3. OUTCOME GENERATION
##############################################################

generate_autoregressive_error <- function(A, sigma = 1) {
  n <- nrow(A)
  eps <- rnorm(n, 0, sigma)
  row_sums <- colSums(A)
  M <- Diagonal(n) + Diagonal(x = 1 / row_sums) %*% A
  as.vector(M %*% eps)
}

generate_random_effects <- function(n, sigma = 1,
                                    beta_0 = 2, gamma_0 = 1) {
  list(
    beta = rnorm(n, beta_0, sigma),
    gamma = rnorm(n, gamma_0, sigma)
  )
}

generate_outcomes <- function(A, W_Y, epsilon, beta, gamma, alpha = -1) {
  as.vector(
    alpha +
      A %*% (beta * W_Y) +
      Matrix::Diagonal(x = W_Y) %*% A %*% (gamma * W_Y) +
      epsilon
  )
}

calculate_potential_outcome <- function(
    A,
    alpha = -1,
    beta = 2,
    gamma = 1,
    dist = "binom",
    params = list(prob = 0.5)
) {
  if (!inherits(A, "sparseMatrix")) {
    A <- Matrix::Matrix(A, sparse = TRUE)
  }
  
  if (dist == "binom") {
    if (is.null(params$prob)) {
      stop("For dist = 'binom', params$prob must be provided.")
    }
    
    prob <- as.numeric(params$prob)
    
    return(as.vector(
      alpha +
        prob * (A %*% beta) +
        (prob - prob^2) * gamma +
        prob^2 * (A %*% gamma)
    ))
    
  } else if (dist == "hypergeom") {
    
    stop("Potential outcome under hypergeometric assignment is not implemented yet.")
    
  } else {
    stop("Unsupported dist. Use 'binom' or 'hypergeom'.")
  }
}

##############################################################
# 4. BASELINE DATA GENERATION
##############################################################

generate_baseline_data <- function(
    net,
    dist1 = "binom", params1 = list(prob = 0.5),
    dist0 = "binom", params0 = list(prob = 0),
    distC = "binom", paramsC = list(prob = 0.7),
    effects = NULL
) {

  A <- net$A
  C <- net$C
  d <- net$d
  neighbor_clusters <- net$neighbor_clusters
  n <- nrow(A)

  assign <- assign_treatment(C,
                             dist1 = dist1, params1 = params1,
                             dist0 = dist0, params0 = params0,
                             distC = distC, paramsC = paramsC
                             )
  W_C <- assign$W_C
  W_Y <- assign$W_Y

  epsilon <- generate_autoregressive_error(A)
  if (is.null(effects)) effects <- generate_random_effects(n)
  beta <- effects$beta
  gamma <- effects$gamma
  
  Y <- generate_outcomes(A, W_Y, epsilon, beta, gamma)
  Y1 <- calculate_potential_outcome(A, beta = beta, gamma = gamma,
                                    dist = dist1, params = params1)
  Y0 <- calculate_potential_outcome(A, beta = beta, gamma = gamma,
                                    dist = dist0, params = params0)
  
  list(
    A = A,
    d = d,
    mean_d = mean(d),
    C = C,
    neighbor_clusters = neighbor_clusters,
    mean_neighbor_cluster = mean(neighbor_clusters),
    W_C = W_C,
    W_Y = W_Y,
    Y = Y,
    Y1 = Y1,
    Y0 = Y0
  )
}