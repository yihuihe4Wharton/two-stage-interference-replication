#!/usr/bin/env Rscript
# Run from simulation/. Compare batch calculations with the public API on the
# original DGP, including a draw with negative bias-corrected overall variance.
source("data_generation.R")
source("summary_helper.R")
source("fast_batches.R")
pkg <- Sys.getenv("GCE_PKG_ROOT", "../../network_misspecification/general_cluster_exp")
if (dir.exists(file.path(pkg, "R"))) {
  gce <- new.env()
  for (f in list.files(file.path(pkg, "R"), pattern = "[.]R$", full.names = TRUE))
    sys.source(f, gce)
} else gce <- asNamespace("generalClusterExp")

# A fixed average SE would give 100% coverage instead of 50%.
x <- cbind(c(1, 1), c(0.1, 1.1), c(0, 0))
stopifnot(summarize_matrix_method(x, "test")$ci_est == .5)
trunc <- lapply(1:2, function(i) list(list(tau_hat = 1, se = x[i,2], true_tau = 0, trunc = 1)))
stopifnot(summarize_trunc_method(trunc, "test")$ci_est == .5)
for (path in c("config_main_binom.txt", "config_main_hypergeom.txt", "config_crn_binom.txt")) {
  cfg <- subset(read.csv(path), n == 500 & erdos_prop == 1)
  cfg$crn <- cfg$prob0 == .2
  stopifnot(nrow(cfg) == 1L)
  net <- prepare_network(cfg, gce)
  cr <- cfg$distC == "hypergeom"
  cp <- if (cr) list(m = round(net$n * cfg$probC)) else list(prob = cfg$probC)
  ids <- c(1L, 2L, 31L)
  raw <- batch_draws(ids, cfg, net)
  stopifnot(identical("base_Radon" %in% names(raw), cfg$crn))
  for (j in seq_along(ids)) {
    set.seed(cfg$seed + ids[j])
    opts <- list(params0 = list(prob = cfg$prob0), params1 = list(prob = cfg$prob1),
                 distC = cfg$distC, paramsC = cp)
    z <- do.call(generate_baseline_data, c(list(net$net, effects=net$effects), opts))
    for (key in names(raw)) {
      fun <- switch(key, md = gce$iptw, leung = gce$iptw, base_Radon = gce$crn, gce$mrn)
      design <- if (key == "marginal_BC") "complete" else "bernoulli"
      A <- if (key == "md") Diagonal(cfg$n) else z$A
      messages <- character()
      fit <- withCallingHandlers(do.call(fun, c(list(A, z$C, z$Y, z$W_C, z$W_Y,
                                                      design = design), opts)),
        warning = function(w) {
          messages <<- c(messages, conditionMessage(w))
          invokeRestart("muffleWarning")
        })
      a <- c(1, -1)
      q <- drop(t(a) %*% fit$Sigma[1:2,1:2] %*% a)
      reference <- c(fit$causal_effects$estimate[1], fit$causal_effects$se[1],
                     mean(z$Y1-z$Y0), q)
      stopifnot(max(abs(raw[[key]][j, ] - reference)) < 1e-8)
      if (key == "marginal_BC" && j == 1L)
        stopifnot(q < 0, reference[2] == 0, length(messages) == 1L,
                  grepl("CE_overall", messages[1]))
    }
  }
  message(path, " passed")
}
