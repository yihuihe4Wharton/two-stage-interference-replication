#!/usr/bin/env Rscript
# Rscript run_local.R [output_directory] [all|main|crn] [batch_size]
# Restart with the same arguments to resume. Existing paper outputs stay intact.
args <- commandArgs(TRUE)
here <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
here <- dirname(normalizePath(gsub("~+~", " ", here, fixed = TRUE)))
out <- if (length(args)) args[1] else file.path(here, "results", "wald")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out, mustWork = TRUE)
setwd(here)
mode <- if (length(args) >= 2) match.arg(args[2], c("all","main","crn")) else "all"
chunk <- if (length(args) >= 3) as.integer(args[3]) else 500L
stopifnot(is.finite(chunk), chunk >= 1L)
source("data_generation.R")
source("summary_helper.R")
source("fast_batches.R")
pkg <- Sys.getenv("GCE_PKG_ROOT", "../../network_misspecification/general_cluster_exp")
if (dir.exists(file.path(pkg, "R"))) {
  gce <- new.env()
  files <- list.files(file.path(pkg,"R"), pattern = "[.]R$", full.names = TRUE)
  for (f in files) sys.source(f, gce)
  package_id <- unname(tools::md5sum(files))
} else {
  if (!requireNamespace("generalClusterExp", quietly = TRUE) ||
      packageVersion("generalClusterExp") < "0.1.1")
    stop("Install generalClusterExp >= 0.1.1 or set GCE_PKG_ROOT to the updated source")
  gce <- asNamespace("generalClusterExp")
  package_id <- as.character(packageVersion("generalClusterExp"))
}
id <- list(package_id, R.version.string, as.character(packageVersion("cluster")),
           tools::md5sum(c("run_local.R","fast_batches.R","data_generation.R","summary_helper.R")))
write_checkpoint <- function(state, path) {
  f <- tempfile(tmpdir = dirname(path))
  saveRDS(state, f)
  if (!file.rename(f, path)) stop("Checkpoint failed")
}

run_row <- function(cfg, file) {
  spec <- list(id, cfg)
  state <- if (file.exists(file)) readRDS(file) else list(spec = spec, last = 0L, raw = list())
  if (!identical(state$spec, spec)) stop("Changed code or inputs. Choose a fresh output directory.")
  if (state$last < cfg$n_sims) {
    net <- prepare_network(cfg, gce)
    while (state$last < cfg$n_sims) {
      ids <- seq.int(state$last + 1L, min(cfg$n_sims, state$last + chunk))
      batch <- batch_draws(ids, cfg, net)
      for (m in names(batch)) state$raw[[m]] <- rbind(state$raw[[m]], batch[[m]])
      state$last <- max(ids)
      write_checkpoint(state, file)
      message(basename(file), " ", state$last, "/", cfg$n_sims)
    }
  }
  do.call(rbind, lapply(names(state$raw), function(m) {
    x <- state$raw[[m]]
    a <- summarize_matrix_method(x, m)
    if (is.null(a)) stop("No valid replications for ", m)
    data.frame(a, missing = nrow(x)-a$n, negative = sum(x[,4] < 0, na.rm=TRUE),
               zero = sum(x[,4] == 0, na.rm=TRUE))
  }))
}

run_grid <- function(name, path) {
  configs <- read.csv(path, stringsAsFactors = FALSE)
  configs$crn <- name == "crn_binom"
  if (any(configs$crn & (configs$distC != "binom" | configs$prob0 <= 0 |
      configs$prob1 >= 1 | configs$prob1 <= 0 | configs$prob0 >= 1)))
    stop("CRN comparison requires full support under both policies and Bernoulli clusters")
  rows <- vector("list", nrow(configs))
  for (i in seq_len(nrow(configs))) {
    cfg <- configs[i, ]
    result <- run_row(cfg, file.path(out, sprintf("%s_%02d.rds", name, i)))
    rows[[i]] <- data.frame(N = cfg$n, rho = cfg$erdos_prop, result)
  }
  write.csv(do.call(rbind, rows), file.path(out, paste0(name, ".csv")), row.names = FALSE)
  for (bc in if (name == "hypergeom") c(FALSE,TRUE) else FALSE) {
    lines <- "Wald per replication | block HAC v1"
    for (i in seq_along(rows)) {
      cfg <- configs[i, ]
      tab <- rows[[i]]
      tab <- tab[tab$method != (if (bc) "marginal_Radon" else "marginal_BC"), 3:11]
      tab$method[tab$method == "marginal_BC"] <- "marginal_Radon"
      lines <- c(lines, "============================", sprintf("n: %d", cfg$n),
                 sprintf("cluster_num: %d", round(cfg$n^cfg$cluster_regime)),
                 sprintf("erdos_prop: %g", cfg$erdos_prop),
                 sprintf("prob0: %g", cfg$prob0), sprintf("prob1: %g", cfg$prob1),
                 "SUMMARY TABLE", paste(names(tab), collapse = " "),
                 apply(tab, 1, paste, collapse = " "))
    }
    file <- paste0(name, if (bc) "_bc" else "", "_accuracy_summaries.txt")
    writeLines(lines, file.path(out, file))
  }
}
if (mode != "main") run_grid("crn_binom", "config_crn_binom.txt")
if (mode != "crn") {
  run_grid("binom", "config_main_binom.txt")
  run_grid("hypergeom", "config_main_hypergeom.txt")
}
message("Results: ", out)
