# Vectorized evaluation of the replication designs, with one column per draw.
# All draws still use assign_treatment and seed + draw number.
prepare_network <- function(cfg, gce) {
  set.seed(cfg$seed)
  N <- cfg$n
  net <- generate_cluster_network(N, cluster_num = round(N^cfg$cluster_regime),
                                  erdos_prop = cfg$erdos_prop, verbose = FALSE,
                                  pam_once = 3L) # FastPAM1, same BUILD/SWAP objective
  effects <- generate_random_effects(N)
  A <- net$A
  g <- net$C
  n <- max(g)
  Z <- sparseMatrix(i = seq_len(N), j = g, x = 1, dims = c(N, n))
  B <- A %*% Z
  B@x[] <- 1
  K <- tcrossprod(B)
  K@x[] <- 1
  hood <- gce$.neighbour_indices(A)
  blocks <- lapply(hood, function(h) split(h, g[h]))
  policy_mean <- function(p) {
    mean(calculate_potential_outcome(A, beta = effects$beta, gamma = effects$gamma,
                                     params = list(prob = p)))
  }
  truth <- policy_mean(cfg$prob1) - policy_mean(cfg$prob0)
  list(net = net, n = n, g = g, members = split(seq_len(N), g), effects = effects,
       Z = Z, B = B, K = K, blocks = blocks, m = rowSums(B), truth = truth,
       K3 = if (cfg$crn) gce$.kernel_K3_plus(A))
}

# For each neighbourhood, the coefficient of z^j in the product of
# (L0 + z L1) over clusters sums likelihoods for exactly j treated clusters.
# This avoids enumerating 2^k configurations and works with a point mass at 0.
batch_weights <- function(net, cfg, W, D, pattern) {
  nr <- ncol(W)
  w1 <- w0 <- matrix(0, nrow(W), nr)
  if (cfg$crn) c1 <- c0 <- matrix(1, nrow(W), nr)
  for (i in seq_len(nrow(W))) {
    blocks <- net$blocks[[i]]
    k <- length(blocks)
    L1 <- L0 <- mix <- rep(1, nr)
    if (cfg$distC == "hypergeom") {
      dp <- matrix(0, k + 1L, nr)
      dp[1, ] <- 1
    }
    for (j in seq_along(blocks)) {
      h <- blocks[[j]]
      size <- length(h)
      t <- if (size == 1L) W[h, ] else colSums(W[h, , drop = FALSE])
      l1 <- if (cfg$prob1 == 0.5) 0.5^size else cfg$prob1^t * (1-cfg$prob1)^(size-t)
      l0 <- if (cfg$prob0 == 0) as.numeric(t == 0) else cfg$prob0^t * (1-cfg$prob0)^(size-t)
      L1 <- L1 * l1
      L0 <- L0 * l0
      if (cfg$distC == "binom") {
        mix <- mix * (cfg$probC * l1 + (1-cfg$probC) * l0)
      } else {
        for (r in j:1L) dp[r+1L, ] <- l0 * dp[r+1L, ] + l1 * dp[r, ]
        dp[1, ] <- l0 * dp[1, ]
      }
      if (cfg$crn) {
        actual <- ifelse(D[net$g[h[1]], ] == 1, l1, l0)
        c1[i, ] <- c1[i, ] * l1 / actual
        c0[i, ] <- c0[i, ] * l0 / actual
      }
    }
    if (cfg$distC == "hypergeom") mix <- as.numeric(pattern(k, 0:k) %*% dp)
    if (any(!is.finite(mix) | mix <= 0)) stop("Invalid local assignment likelihood")
    w1[i, ] <- L1 / mix
    w0[i, ] <- L0 / mix
  }
  list(w1 = w1, w0 = w0, c1 = if (cfg$crn) c1, c0 = if (cfg$crn) c0)
}

# Compute a'(A + (B-A)_+)a with a=(1,-1) and A,B of order two.
# In the indefinite case the positive spectral projector is (B-A-lo*I)/(hi-lo).
contrast_max <- function(A, B, x, y, z) {
  gap <- sqrt((x - y)^2 + 4 * z^2)
  hi <- (x + y + gap) / 2
  lo <- hi - gap
  ans <- A
  ans[lo >= 0 & !is.na(lo)] <- B[lo >= 0 & !is.na(lo)]
  j <- which(lo < 0 & hi > 0)
  ans[j] <- A[j] + hi[j] * (B[j] - A[j] - 2 * lo[j]) / gap[j]
  ans
}

batch_hajek <- function(Y, w1, w0, net, method, centered = NULL) {
  mu1 <- colSums(Y * w1) / colSums(w1)
  mu0 <- colSums(Y * w0) / colSums(w0)
  v1 <- w1 * sweep(Y, 2, mu1) / nrow(Y)
  v0 <- w0 * sweep(Y, 2, mu0) / nrow(Y)
  v <- v1 - v0
  if (method == "base_Radon") {
    # Unit overlap, positive spectral part, computed once per fixed network.
    variance <- colSums(v * (net$K3 %*% v))
  } else {
    a1 <- as.matrix(crossprod(net$Z, v1))
    a0 <- as.matrix(crossprod(net$Z, v0))
    variance <- colSums((a1 - a0)^2)
    if (method != "md") {
      b1 <- as.matrix(net$K %*% v1)
      b0 <- as.matrix(net$K %*% v0)
      variance <- contrast_max(variance, colSums(v * (b1 - b0)),
                               colSums(v1*b1) - colSums(a1^2),
                               colSums(v0*b0) - colSums(a0^2),
                               colSums(v1*b0) - colSums(a1*a0))
    }
  }
  pack <- function(q) cbind(estimate = mu1 - mu0, se = sqrt(pmax(q, 0)),
                             truth = net$truth, raw_variance = q)
  ans <- list(hac = pack(variance))
  if (!is.null(centered))
    ans$bc <- pack(variance - colSums(centered * v)^2)
  ans
}

batch_draws <- function(ids, cfg, net) {
  N <- cfg$n
  n <- net$n
  A <- net$net$A
  I <- round(n * cfg$probC)
  cr <- cfg$distC == "hypergeom"
  p <- if (cr) I/n else cfg$probC
  cp <- if (cr) list(m = I) else list(prob = p)
  D <- matrix(0, n, length(ids))
  W <- H <- matrix(0, N, length(ids))
  for (s in seq_along(ids)) {
    set.seed(cfg$seed + ids[s])
    z <- assign_treatment(net$g, params1 = list(prob = cfg$prob1),
                          params0 = list(prob = cfg$prob0), distC = cfg$distC,
                          paramsC = cp, members = net$members)
    D[, s] <- z$W_C
    W[, s] <- z$W_Y
    H[, s] <- rnorm(N)
  }
  Y <- -1 + as.matrix(A %*% (net$effects$beta * W)) +
    W * as.matrix(A %*% (net$effects$gamma * W)) + H + as.matrix(A %*% H) / rowSums(A)
  pattern <- function(k, t) {
    if (cr) dhyper(t, I, n-I, k) / choose(k,t) else p^t * (1-p)^(k-t)
  }
  Tn <- as.matrix(net$B %*% D)
  m <- net$m
  if (any(pattern(m,m) <= 0 | pattern(m,0) <= 0)) stop("IPTW lacks support")
  centered <- if (cr) (Tn - m*p) / sqrt(n*p*(1-p))
  w <- batch_weights(net, cfg, W, D, pattern)
  mrn <- batch_hajek(Y, w$w1, w$w0, net, "marginal_Radon", centered)
  own <- D[net$g, , drop = FALSE]
  ans <- list(leung = batch_hajek(Y, (Tn == m) / pattern(m,m),
                                  (Tn == 0) / pattern(m,0), net, "leung")$hac,
              md = batch_hajek(Y, own/p, (1-own)/(1-p), net, "md")$hac,
              marginal_Radon = mrn$hac)
  if (cr) ans$marginal_BC <- mrn$bc
  if (cfg$crn) ans$base_Radon <- batch_hajek(Y, w$c1, w$c0, net, "base_Radon")$hac
  ans
}
