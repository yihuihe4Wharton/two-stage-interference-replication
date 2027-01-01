############################################################
# Logging (human-readable)
############################################################

log_message <- function(msg) {
  ts <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  cat(sprintf("[%s] %s\n", ts, msg))
  flush.console()
}

############################################################
# Memory inspection via /proc (Linux only)
############################################################

.read_status <- function(key) {
  f <- "/proc/self/status"
  if (!file.exists(f)) return(NA_real_)
  l <- readLines(f, warn = FALSE)
  ln <- l[startsWith(l, paste0(key, ":"))]
  if (!length(ln)) return(NA_real_)
  as.numeric(sub(".*:\\s+([0-9]+)\\s+kB.*", "\\1", ln))
}

mem_snapshot <- function() {
  c(
    rss_mb   = .read_status("VmRSS")  / 1024,
    vmem_mb  = .read_status("VmSize") / 1024,
    hwm_mb   = .read_status("VmHWM")  / 1024,
    peak_mb  = .read_status("VmPeak") / 1024
  )
}

log_mem <- function(tag) {
  m <- mem_snapshot()
  log_message(sprintf(
    "[MEM] %-24s RSS=%8.1f MB  HWM=%8.1f MB  VMEM=%8.1f MB  VPeak=%8.1f MB",
    tag, m["rss_mb"], m["hwm_mb"], m["vmem_mb"], m["peak_mb"]
  ))
}

cluster_mem_snapshot <- function(cl) {
  if (is.null(cl)) return(NULL)
  lst <- parLapply(cl, seq_along(cl), function(i) mem_snapshot())
  df <- do.call(rbind, lapply(lst, function(x) as.data.frame(as.list(x))))
  df
}

log_mem_cluster <- function(tag, cl) {
  log_mem(paste0(tag, " master"))
  if (is.null(cl)) return(invisible(NULL))
  df <- cluster_mem_snapshot(cl)
  mx <- apply(df, 2, function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE))
  log_message(sprintf(
    "[MEM] %-24s workers_max: RSS=%8.1f HWM=%8.1f VMEM=%8.1f VPeak=%8.1f",
    tag, mx["rss_mb"], mx["hwm_mb"], mx["vmem_mb"], mx["peak_mb"]
  ))
  invisible(df)
}

############################################################
# Profiling blocks (time + memory deltas)
############################################################

time_block <- function(label, expr) {
  t0 <- Sys.time()
  val <- force(expr)
  dt <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  list(value = val, time_sec = dt, error = NULL, label = label)
}

profile_time_mem_sample <- function(label, expr,
                                    sim_id = NA_integer_,
                                    mem_every = 50L,
                                    mem_methods = NULL,
                                    force_mem = FALSE) {
  # ---- decide whether to sample memory this time ----
  do_mem <- FALSE
  
  if (isTRUE(force_mem)) {
    do_mem <- TRUE
  } else {
    # sample by sim id frequency: every mem_every sims
    if (is.finite(mem_every) && mem_every > 0L &&
        is.finite(sim_id) && !is.na(sim_id) &&
        (sim_id %% mem_every == 0L)) {
      do_mem <- TRUE
    }
    
    # sample only for selected methods (optional)
    if (!is.null(mem_methods) && label %in% mem_methods) {
      do_mem <- TRUE
    }
  }
  
  # ---- run timing (always) ----
  if (!do_mem) {
    tb <- time_block(label, expr)
    return(list(
      value = tb$value,
      profile = data.frame(
        method = label,
        sim = sim_id,
        time_sec = tb$time_sec,
        rss_mb_delta = NA_real_,
        vmem_mb_delta = NA_real_,
        rss_mb_before = NA_real_,
        rss_mb_after  = NA_real_,
        stringsAsFactors = FALSE
      )
    ))
  }
  
  # ---- sampled memory branch ----
  m0 <- mem_snapshot()
  tb <- time_block(label, expr)
  m1 <- mem_snapshot()
  
  list(
    value = tb$value,
    profile = data.frame(
      method = label,
      sim = sim_id,
      time_sec = tb$time_sec,
      rss_mb_delta  = m1[["rss_mb"]]  - m0[["rss_mb"]],
      vmem_mb_delta = m1[["vmem_mb"]] - m0[["vmem_mb"]],
      rss_mb_before = m0[["rss_mb"]],
      rss_mb_after  = m1[["rss_mb"]],
      stringsAsFactors = FALSE
    )
  )
}

#############################################################
# Checkpointing (save/resume long jobs)
#############################################################

save_checkpoint <- function(state, prefix) {
  f <- sprintf("%s_checkpoint.rds", prefix)
  tmp <- tempfile(tmpdir = dirname(f))
  saveRDS(state, tmp)
  if (!file.rename(tmp, f)) stop("Cannot save checkpoint ", f)
  log_message(sprintf("Checkpoint saved: %s", f))
}

load_checkpoint <- function(f) {
  if (!file.exists(f)) stop("Checkpoint not found")
  x <- readRDS(f)
  log_message(sprintf("Loaded checkpoint (last_sim=%d)", x$last_sim))
  x
}