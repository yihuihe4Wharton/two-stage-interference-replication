#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(MASS)
  library(Matrix)
  library(cluster)
  library(parallel)
  library(optparse)
  library(RSpectra)
})

############################################################
# resolve script directory and setwd
############################################################
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", args[grep("^--file=", args)])
  if (length(f) == 0) return(getwd())
  dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE)))
}
setwd(get_script_dir())

############################################################
# helpers for core management
############################################################
get_nslots <- function() {
  s <- Sys.getenv("NSLOTS", unset = "")
  if (!nzchar(s)) return(NA_integer_)
  ns <- suppressWarnings(as.integer(s))
  if (is.na(ns) || ns <= 0) return(NA_integer_)
  ns
}

cap_cores <- function(nc) {
  ns <- get_nslots()
  if (!is.na(ns) && nc > ns) return(ns)
  nc
}

############################################################
# command line arguments
############################################################
source("server_helper.R")
option_list <- list(
  # batch
  make_option(c("--config"), type="character", default=NULL),
  make_option(c("--batch_mode"), action="store_true", default=FALSE),
  
  # output/checkpoint
  make_option(c("-o","--output"), type="character", default="results"),
  make_option(c("--checkpoint_freq"), type="integer", default=100),
  make_option(c("--resume"), type="character", default=NULL),
  
  # parallel
  make_option(c("--ncores"), type="integer", default=NULL),
  make_option(c("--no_parallel"), action="store_true", default=FALSE),
  
  # defaults if config missing columns
  make_option(c("--n"), type="integer", default=500),
  make_option(c("--n_sims"), type="integer", default=1000),
  make_option(c("--prob1"), type="double", default=0.5),
  make_option(c("--prob0"), type="double", default=0.2),
  
  # ---- cluster assignment ----
  make_option(c("--distC"), type="character", default="binom"),
  # probC is ALWAYS interpreted as a probability in [0,1]
  make_option(c("--probC"), type="double", default=0.7),
  
  make_option(c("--erdos_prop"), type="double", default=0.2),
  make_option(c("--cluster_regime"), type="double", default=2/3),
  make_option(c("--seed"), type="integer", default=123),
  make_option(c("--use_jackknife"), type="integer", default=0),
  make_option(c("--use_bias_correction"), type="integer", default=0),
  make_option(c("--verbose"), action="store_true", default=FALSE)
)

# Support the full-batch spelling used by the replication instructions.
args <- commandArgs(trailingOnly = TRUE)
if (any(grepl("^--config_file(=|$)", args))) {
  args <- c(sub("^--config_file(=|$)", "--config\\1", args), "--batch_mode")
}
opt <- parse_args(OptionParser(option_list=option_list), args = args)
explicit_output <- any(grepl("^(--output|-o)(=|$)", args))

if (is.null(opt$ncores)) opt$ncores <- max(1L, detectCores() - 1L, na.rm = TRUE)
opt$ncores <- cap_cores(opt$ncores)

############################################################
# source helpers (master)
############################################################
source("data_generation.R")
source("leung_helper.R")
source("our_helper.R")
source("summary_helper.R")

############################################################
# small helpers
############################################################
parse_num_vec <- function(x) {
  x <- trimws(as.character(x))
  if (!nzchar(x)) return(numeric(0))
  x <- gsub("^c\\(|\\)$", "", x)
  x <- gsub("\\s+", "", x)
  as.numeric(strsplit(x, ",", fixed = TRUE)[[1]])
}

get_cfg_val <- function(cfg, name, default = NA) {
  if (!name %in% names(cfg)) return(default)
  v <- cfg[[name]][1]
  if (is.null(v) || length(v) == 0) return(default)
  if (is.character(v) && !nzchar(v)) return(default)
  if (is.na(v)) return(default)
  v
}

############################################################
# compile probC -> standardized paramsC (for downstream APIs)
#
# Input convention:
#   - probC is ALWAYS a probability p in [0,1]
#
# Standardization:
#   - distC == "binom"     -> paramsC = list(prob = p)
#   - distC == "hypergeom" -> paramsC = list(m = round(cluster_num * p))
#
# Output convention (standard names used by helpers):
#   - returns list(distC = <...>, paramsC = <list(...)>)
############################################################
compile_paramsC <- function(distC, probC_value, cluster_num) {
  distC <- tolower(trimws(as.character(distC)))
  p <- as.numeric(probC_value)
  
  if (!is.finite(p) || is.na(p)) stop("probC must be a finite numeric probability.")
  if (p < 0 || p > 1) stop(sprintf("probC must be in [0,1]. Got %.6f", p))
  if (!is.finite(cluster_num) || is.na(cluster_num) || cluster_num <= 0) {
    stop("cluster_num must be a positive integer.")
  }
  
  if (distC == "binom") {
    list(distC = "binom", paramsC = list(prob = p))
  } else if (distC == "hypergeom") {
    m <- as.integer(round(as.numeric(cluster_num) * p))
    m <- max(0L, min(m, as.integer(cluster_num)))
    list(distC = "hypergeom", paramsC = list(m = m))
  } else {
    stop(sprintf("Unsupported distC='%s'. Use 'binom' or 'hypergeom'.", distC))
  }
}

############################################################
# one simulation
#
# External input uses "probC" (probability).
# Inside this function, we compile probC into standardized paramsC
#   -> distC_use / paramsC_use
# which are the standard names expected by downstream helper APIs.
#
# Estimators included:
#   - leung
#   - md
#   - marginal_Radon
#   - base_Radon
############################################################
run_one_simulation <- function(net, prob1, prob0,
                               distC, probC_value,
                               cluster_num,
                               sim_id,
                               use_jackknife = 0,
                               use_bias_correction = 0,
                               effects = NULL) {

  pc <- compile_paramsC(distC, probC_value, cluster_num)
  distC_use   <- pc$distC
  paramsC_use <- pc$paramsC

  baseline_data <- generate_baseline_data(
    net,
    dist1 = "binom", params1 = list(prob = prob1),
    dist0 = "binom", params0 = list(prob = prob0),
    distC = distC_use, paramsC = paramsC_use,
    effects = effects
  )
  
  A  <- baseline_data$A
  C  <- baseline_data$C
  W_C <- baseline_data$W_C
  W_Y <- baseline_data$W_Y
  Y  <- baseline_data$Y
  n  <- nrow(A)
  
  idx <- seq_len(n)
  out <- list(baseline_data = baseline_data)
  prof_rows <- list()
  
  # ============================================================
  # leung
  # ============================================================
  p <- profile_time_mem_sample("leung", {
    exp_leung <- compute_exposure_leung(A, C, W_C, distC_use, paramsC_use)
    le <- leung_estimator(Y, exp_leung$T, exp_leung$pi_1, exp_leung$pi_0, idx)
    list(
      tau_hat = le$tau_hat,
      se = compute_leung_se(
        Y, A, C,
        exp_leung$T,
        exp_leung$pi_1,
        exp_leung$pi_0,
        idx, le
      )
    )
  }, sim_id = sim_id)
  out$leung <- p$value
  prof_rows[[length(prof_rows) + 1]] <- p$profile
  
  # ============================================================
  # md
  # helper needs prob_C; for hypergeom we use empirical mean(W_C==1)
  # ============================================================
  probC_for_md <- if (distC_use == "binom") {
    paramsC_use$prob
  } else {
    mean(W_C == 1)
  }
  
  p <- profile_time_mem_sample("md", {
    exp_md <- compute_propensity_md(A, C, W_C, probC_for_md)
    md <- md_estimator(Y, exp_md$T, exp_md$pi_1, exp_md$pi_0, idx)
    list(
      tau_hat = md$tau_hat,
      se = compute_md_se(
        Y, A, C,
        exp_md$T,
        exp_md$pi_1,
        exp_md$pi_0,
        idx, md
      )
    )
  }, sim_id = sim_id)
  out$md <- p$value
  prof_rows[[length(prof_rows) + 1]] <- p$profile
  
  # ============================================================
  # our: Marginal_Radon (NO trunc)
  # ============================================================
  p <- profile_time_mem_sample("marginal_Radon", {
    rr <- robust_cluster_exp_analysis(
      A, C, Y, W_C, W_Y,
      dist1 = "binom", params1 = list(prob = prob1),
      dist0 = "binom", params0 = list(prob = prob0),
      distC = distC_use, paramsC = paramsC_use,
      unit_weights = 1,
      degree_trunc = Inf,
      cluster_trunc = Inf,
      weight_method_main = "Marginal_Radon_Nykodim",
      weight_method_robust = "Marginal_Radon_Nykodim",
      use_jackknife = use_jackknife,
      use_bias_correction = use_bias_correction
    )
    list(tau_hat = rr[[1]]$tau_hat, se = rr[[1]]$se_hat)
  }, sim_id = sim_id)
  out$marginal_Radon <- p$value
  prof_rows[[length(prof_rows) + 1]] <- p$profile
  
  # ============================================================
  # our: Base_Radon (NO trunc)
  # ============================================================
  # Only compare CRN under mutual support and independent cluster assignments.
  if (distC_use == "binom" && all(c(prob0, prob1) > 0 & c(prob0, prob1) < 1)) {
    p <- profile_time_mem_sample("base_Radon", {
      rr <- robust_cluster_exp_analysis(
        A, C, Y, W_C, W_Y,
        dist1 = "binom", params1 = list(prob = prob1),
        dist0 = "binom", params0 = list(prob = prob0),
        distC = distC_use, paramsC = paramsC_use,
        unit_weights = 1,
        degree_trunc = Inf,
        cluster_trunc = Inf,
        weight_method_main = "Radon_Nykodim",
        weight_method_robust = "Marginal_Radon_Nykodim",
        use_jackknife = use_jackknife,
        use_bias_correction = use_bias_correction
      )
      list(tau_hat = rr[[1]]$tau_hat, se = rr[[1]]$se_hat)
    }, sim_id = sim_id)
    out$base_Radon <- p$value
    prof_rows[[length(prof_rows) + 1]] <- p$profile
  }
  
  out$profile <- do.call(rbind, prof_rows)
  out
}

run_one_simulation_safe <- function(net, prob1, prob0,
                                    distC, probC_value,
                                    cluster_num,
                                    sim_id, seed,
                                    use_jackknife = 0,
                                    use_bias_correction = 0,
                                    effects = NULL) {
  tryCatch({
    set.seed(seed + sim_id)
    list(
      success = TRUE,
      results = run_one_simulation(
        net, prob1, prob0,
        distC, probC_value,
        cluster_num, sim_id,
        use_jackknife = use_jackknife,
        use_bias_correction = use_bias_correction,
        effects = effects
      )
    )
  }, error = function(e) {
    list(success = FALSE, error = e$message)
  })
}

############################################################
# monte carlo
############################################################
run_monte_carlo_server <- function(n, n_sims, prob1, prob0,
                                   distC, probC_value,
                                   erdos_prop, cluster_num,
                                   seed, ncores, use_parallel,
                                   output_prefix, checkpoint_freq,
                                   resume_file,
                                   use_jackknife = 0,
                                   use_bias_correction = 0) {
  
  log_mem("mc start")
  t0 <- Sys.time()
  
  spec <- list(n, n_sims, prob1, prob0, distC, probC_value, erdos_prop, cluster_num,
               seed, use_jackknife, use_bias_correction)
  if (!is.null(resume_file)) {
    st <- load_checkpoint(resume_file)
    if (!identical(st$version, "wald-block-v1") || !identical(st$spec, spec))
      stop("Checkpoint is from another configuration or an older variance estimator")
    all_results <- st$all_results
    net <- st$net
    effects <- st$effects
    start_sim <- st$last_sim + 1
    log_message(sprintf("RESUME: start_sim=%d/%d", start_sim, n_sims))
  } else {
    set.seed(seed)

    net <- generate_cluster_network(
      n = n,
      cluster_num = cluster_num,
      erdos_prop = erdos_prop
    )

    # Fix random effects (beta, gamma) once across all sims, so only
    # W, C, epsilon vary per replication.
    effects <- generate_random_effects(nrow(net$A))

    all_results <- list(
      leung = matrix(NA, n_sims, 3),
      md = matrix(NA, n_sims, 3),
      marginal_Radon = matrix(NA, n_sims, 3),
      base_Radon = matrix(NA, n_sims, 3),
      profile = vector("list", n_sims)
    )
    start_sim <- 1
  }
  
  if (!(distC == "binom" && all(c(prob0, prob1) > 0 & c(prob0, prob1) < 1)))
    all_results$base_Radon <- NULL
  cl <- NULL
  if (use_parallel && ncores > 1) {
    cl <- makeCluster(ncores)
    
    master_wd <- getwd()
    clusterExport(cl, "master_wd", envir = environment())
    clusterEvalQ(cl, setwd(master_wd))
    
    clusterEvalQ(cl, {
      suppressPackageStartupMessages({
        library(MASS)
        library(Matrix)
        library(cluster)
        library(RSpectra)
      })
      source("data_generation.R")
      source("leung_helper.R")
      source("our_helper.R")
      source("server_helper.R")
      source("summary_helper.R")
    })
    
    clusterExport(
      cl,
      varlist = c(
        "run_one_simulation",
        "run_one_simulation_safe",
        "compile_paramsC",
        "net",
        "prob1", "prob0", "distC", "probC_value",
        "cluster_num",
        "seed",
        "use_jackknife",
        "use_bias_correction",
        "effects"
      ),
      envir = environment()
    )
  }
  
  log_mem_cluster("cluster initialized", cl)
  
  sims_all <- if (start_sim <= n_sims) seq.int(start_sim, n_sims) else integer()
  chunk_size <- if (is.null(cl)) 1L else max(1L, as.integer(ncores) * 4L)
  
  make_chunks <- function(x, chunk_size) {
    split(x, ceiling(seq_along(x) / chunk_size))
  }
  
  for (chunk_s in make_chunks(sims_all, chunk_size)) {
    
    rr_list <- if (is.null(cl)) {
      lapply(chunk_s, function(i) {
        run_one_simulation_safe(
          net, prob1, prob0,
          distC, probC_value,
          cluster_num,
          i, seed,
          use_jackknife = use_jackknife,
          use_bias_correction = use_bias_correction,
          effects = effects
        )
      })
    } else {
      parLapply(
        cl, chunk_s,
        function(i) {
          run_one_simulation_safe(
            net, prob1, prob0,
            distC, probC_value,
            cluster_num,
            i, seed,
            use_jackknife = use_jackknife,
            use_bias_correction = use_bias_correction,
            effects = effects
          )
        }
      )
    }
    
    for (k in seq_along(chunk_s)) {
      s  <- chunk_s[[k]]
      rr <- rr_list[[k]]
      
      if (!isTRUE(rr$success)) {
        stop(sprintf("SIM %d FAILED: %s", s, rr$error))
      }
      
      res <- rr$results
      true_tau_full <- mean(res$baseline_data$Y1 - res$baseline_data$Y0)
      
      all_results$leung[s, ]          <- c(res$leung$tau_hat,          res$leung$se,          true_tau_full)
      all_results$md[s, ]             <- c(res$md$tau_hat,             res$md$se,             true_tau_full)
      all_results$marginal_Radon[s, ] <- c(res$marginal_Radon$tau_hat, res$marginal_Radon$se, true_tau_full)
      if (!is.null(res$base_Radon)) all_results$base_Radon[s, ]     <- c(res$base_Radon$tau_hat,     res$base_Radon$se,     true_tau_full)

      all_results$profile[[s]] <- transform(res$profile, sim = s)
      
      if (s %% checkpoint_freq == 0) {
        save_checkpoint(
          list(version = "wald-block-v1", spec = spec, all_results = all_results, net = net, effects = effects, last_sim = s),
          output_prefix
        )
        log_mem(sprintf("checkpoint %d", s))
      }
    }
  }
  
  if (!is.null(cl)) {
    log_mem_cluster("mc end (before stopCluster)", cl)
    stopCluster(cl)
  }
  
  ok_all <- vapply(all_results, function(m) {
    if (is.matrix(m)) any(complete.cases(m)) else TRUE
  }, logical(1))

  core_matrix_methods <- names(all_results)[vapply(all_results, is.matrix, logical(1))]
  if (!all(ok_all[names(ok_all) %in% core_matrix_methods])) {
    stop("Sanity check failed: at least one core estimator has no valid simulations.")
  }

  summary_df <- do.call(rbind, Filter(Negate(is.null), lapply(core_matrix_methods, function(m) {
    summarize_matrix_method(all_results[[m]], m)
  })))
  rownames(summary_df) <- NULL

  method_order <- c("leung", "md", "marginal_Radon", "base_Radon")
  summary_df$method <- factor(summary_df$method, levels = method_order)
  summary_df <- summary_df[order(summary_df$method), ]
  summary_df$method <- as.character(summary_df$method)
  
  prof_df <- do.call(rbind, all_results$profile)
  profile_summary <- if (!is.null(prof_df) && nrow(prof_df) > 0) {
    aggregate(
      cbind(time_sec, rss_mb_delta, vmem_mb_delta) ~ method,
      data = prof_df, na.action = na.pass,
      FUN = function(x) mean(x, na.rm = TRUE)
    )
  } else {
    NULL
  }
  
  net_summary <- net_summary(net)
  
  log_message(sprintf(
    "completed %d sims in %.1fs",
    n_sims,
    as.numeric(difftime(Sys.time(), t0, units="secs"))
  ))
  
  list(
    version = "wald-block-v1",
    summary = summary_df,
    raw_results = all_results,
    net_summary = net_summary,
    profile_summary = profile_summary
  )
}

############################################################
# main
############################################################
main <- function() {
  
  main_t0 <- Sys.time()
  log_message("Starting server simulation")
  log_mem("main start")
  
  if (!is.null(opt$config)) {
    
    if (!file.exists(opt$config)) stop("Config file not found")
    config <- read.csv(opt$config, stringsAsFactors = FALSE, check.names = FALSE)
    
    if (isTRUE(opt$batch_mode)) {
      log_message(sprintf("BATCH MODE: %d configs (%s)", nrow(config), opt$config))
      
      batch_results <- vector("list", nrow(config))
      
      for (i in seq_len(nrow(config))) {
        
        cfg_t0 <- Sys.time()
        cfg <- config[i, , drop = FALSE]
        
        n          <- as.integer(get_cfg_val(cfg, "n", opt$n))
        n_sims     <- as.integer(get_cfg_val(cfg, "n_sims", opt$n_sims))
        prob1      <- as.numeric(get_cfg_val(cfg, "prob1", opt$prob1))
        prob0      <- as.numeric(get_cfg_val(cfg, "prob0", opt$prob0))
        
        distC      <- as.character(get_cfg_val(cfg, "distC", opt$distC))
        probC_value <- as.numeric(get_cfg_val(cfg, "probC", opt$probC))
        
        erdos_prop <- as.numeric(get_cfg_val(cfg, "erdos_prop", opt$erdos_prop))
        cluster_num <- round(n^{as.numeric(get_cfg_val(cfg, "cluster_regime", opt$cluster_regime))})
        seed       <- as.integer(get_cfg_val(cfg, "seed", opt$seed))
        use_jackknife <- as.integer(get_cfg_val(cfg, "use_jackknife", opt$use_jackknife))
        use_bias_correction <- as.integer(get_cfg_val(cfg, "use_bias_correction", opt$use_bias_correction))

        ncores <- opt$ncores
        if ("ncores" %in% names(cfg)) {
          v <- get_cfg_val(cfg, "ncores", NA)
          if (!is.na(v)) ncores <- as.integer(v)
        }
        ncores <- cap_cores(ncores)

        base_prefix <- if (!explicit_output && "output" %in% names(cfg)) {
          v <- get_cfg_val(cfg, "output", opt$output)
          as.character(v)
        } else {
          opt$output
        }
        output_prefix <- sprintf("%s_config%02d", base_prefix, i)

        use_parallel <- !isTRUE(opt$no_parallel)

        log_message(sprintf("========== CONFIG %d/%d ==========", i, nrow(config)))
        log_message("PARAMETERS")
        log_message(sprintf("  output_prefix=%s", output_prefix))
        log_message(sprintf("  n=%d n_sims=%d seed=%d", n, n_sims, seed))
        log_message(sprintf("  prob1=%.6f prob0=%.6f distC=%s probC=%.6f erdos_prop=%.6f cluster_num=%d",
                            prob1, prob0, distC, probC_value, erdos_prop, cluster_num))
        log_message(sprintf("  ncores=%d parallel=%s checkpoint_freq=%d use_jackknife=%d use_bias_correction=%d",
                            ncores, if (use_parallel) "TRUE" else "FALSE", opt$checkpoint_freq, use_jackknife, use_bias_correction))

        batch_results[i] <- list(tryCatch(
          run_monte_carlo_server(
            n, n_sims, prob1, prob0,
            distC, probC_value,
            erdos_prop, cluster_num,
            seed, ncores, use_parallel,
            output_prefix,
            opt$checkpoint_freq,
            opt$resume,
            use_jackknife = use_jackknife,
            use_bias_correction = use_bias_correction
          ),
          error = function(e) {
            log_message(sprintf("CONFIG %d FAILED: %s", i, e$message))
            NULL
          }
        ))

        log_mem_cluster(sprintf("config %d end", i), NULL)
        log_message(sprintf(
          "CONFIG %d wall time: %.1f s",
          i,
          as.numeric(difftime(Sys.time(), cfg_t0, units = "secs"))
        ))
      }
      
      if (any(vapply(batch_results, is.null, logical(1)))) stop("A configuration failed")
      batch_rds <- sprintf("%s_batch_all_configs.rds", opt$output)
      saveRDS(batch_results, batch_rds)
      log_message(sprintf("Batch results saved: %s", batch_rds))
      
    } else {
      log_message("CONFIG MODE (single row): using first row")
      
      cfg <- config[1, , drop = FALSE]
      
      n          <- as.integer(get_cfg_val(cfg, "n", opt$n))
      n_sims     <- as.integer(get_cfg_val(cfg, "n_sims", opt$n_sims))
      prob1      <- as.numeric(get_cfg_val(cfg, "prob1", opt$prob1))
      prob0      <- as.numeric(get_cfg_val(cfg, "prob0", opt$prob0))
      
      distC      <- as.character(get_cfg_val(cfg, "distC", opt$distC))
      probC_value <- as.numeric(get_cfg_val(cfg, "probC", opt$probC))
      
      erdos_prop <- as.numeric(get_cfg_val(cfg, "erdos_prop", opt$erdos_prop))
      cluster_num <- round(n^{as.numeric(get_cfg_val(cfg, "cluster_regime", opt$cluster_regime))})
      seed       <- as.integer(get_cfg_val(cfg, "seed", opt$seed))
      use_jackknife <- as.integer(get_cfg_val(cfg, "use_jackknife", opt$use_jackknife))
      use_bias_correction <- as.integer(get_cfg_val(cfg, "use_bias_correction", opt$use_bias_correction))

      ncores <- opt$ncores
      if ("ncores" %in% names(cfg)) {
        v <- get_cfg_val(cfg, "ncores", NA)
        if (!is.na(v)) ncores <- as.integer(v)
      }
      ncores <- cap_cores(ncores)

      base_prefix <- if (!explicit_output && "output" %in% names(cfg)) {
        v <- get_cfg_val(cfg, "output", opt$output)
        as.character(v)
      } else {
        opt$output
      }
      output_prefix <- base_prefix

      use_parallel <- !isTRUE(opt$no_parallel)

      log_message("PARAMETERS (single)")
      log_message(sprintf("  output_prefix=%s", output_prefix))
      log_message(sprintf("  n=%d n_sims=%d seed=%d", n, n_sims, seed))
      log_message(sprintf("  prob1=%.6f prob0=%.6f distC=%s probC=%.6f erdos_prop=%.6f cluster_num=%d",
                          prob1, prob0, distC, probC_value, erdos_prop, cluster_num))
      log_message(sprintf("  ncores=%d parallel=%s checkpoint_freq=%d use_jackknife=%d use_bias_correction=%d",
                          ncores, if (use_parallel) "TRUE" else "FALSE", opt$checkpoint_freq, use_jackknife, use_bias_correction))

      result <- tryCatch(
        run_monte_carlo_server(
          n, n_sims, prob1, prob0,
          distC, probC_value,
          erdos_prop, cluster_num,
          seed, ncores, use_parallel,
          output_prefix,
          opt$checkpoint_freq,
          opt$resume,
          use_jackknife = use_jackknife,
          use_bias_correction = use_bias_correction
        ),
        error = function(e) {
          log_message(sprintf("SINGLE CONFIG FAILED: %s", e$message))
          NULL
        }
      )
      
      if (is.null(result)) stop("Simulation failed")
      saveRDS(result, paste0(output_prefix, "_result.rds"))
      log_mem("single config end")
    }
    
  } else {
    log_message("NO CONFIG FILE: running single config from command-line options")
    
    n          <- as.integer(opt$n)
    n_sims     <- as.integer(opt$n_sims)
    prob1      <- as.numeric(opt$prob1)
    prob0      <- as.numeric(opt$prob0)
    
    distC      <- as.character(opt$distC)
    probC_value <- as.numeric(opt$probC)
    
    erdos_prop <- as.numeric(opt$erdos_prop)
    cluster_num <- round(n^{as.numeric(opt$cluster_regime)})
    seed       <- as.integer(opt$seed)
    use_jackknife <- as.integer(opt$use_jackknife)
    use_bias_correction <- as.integer(opt$use_bias_correction)

    ncores <- cap_cores(opt$ncores)
    output_prefix <- opt$output
    use_parallel <- !isTRUE(opt$no_parallel)

    log_message("PARAMETERS (no-config single)")
    log_message(sprintf("  output_prefix=%s", output_prefix))
    log_message(sprintf("  n=%d n_sims=%d seed=%d", n, n_sims, seed))
    log_message(sprintf("  prob1=%.6f prob0=%.6f distC=%s probC=%.6f erdos_prop=%.6f cluster_num=%d",
                        prob1, prob0, distC, probC_value, erdos_prop, cluster_num))
    log_message(sprintf("  ncores=%d parallel=%s checkpoint_freq=%d use_jackknife=%d use_bias_correction=%d",
                        ncores, if (use_parallel) "TRUE" else "FALSE", opt$checkpoint_freq, use_jackknife, use_bias_correction))

    result <- tryCatch(
      run_monte_carlo_server(
        n, n_sims, prob1, prob0,
        distC, probC_value,
        erdos_prop, cluster_num,
        seed, ncores, use_parallel,
        output_prefix,
        opt$checkpoint_freq,
        opt$resume,
        use_jackknife = use_jackknife,
        use_bias_correction = use_bias_correction
      ),
      error = function(e) {
        log_message(sprintf("NO-CONFIG SINGLE FAILED: %s", e$message))
        NULL
      }
    )
    
    if (is.null(result)) stop("Simulation failed")
    saveRDS(result, paste0(output_prefix, "_result.rds"))
    log_mem("no-config single end")
  }
  
  log_mem("main end")
  log_message(sprintf(
    "TOTAL wall time: %.1f s",
    as.numeric(difftime(Sys.time(), main_t0, units = "secs"))
  ))
  log_message("Server simulation completed")
}

if (!interactive()) main()