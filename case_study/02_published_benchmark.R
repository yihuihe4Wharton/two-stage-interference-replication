##############################################################
# Numerical benchmark transcribed from the current Leung paper and supplement.
#
# These values are a replication target, not estimates from the public proxy
# network.  The restricted centroid-distance matrix is required to regenerate
# them from the authors' Python scripts.
##############################################################

published_leung_benchmark <- function() {
  labs <- c("consumption", "non-durable", "food", "temptation", "durable",
            "assets", "housing", "land", "income", "transfers", "tax",
            "profits", "earnings")

  e16 <- data.table(
    outcome_label = labs,
    Direct_est = c(390.70,248.71,110.02,-5.27,123.08,249.58,422.82,-47.09,132.89,11.68,-1.52,48.70,59.35),
    Direct_se  = c(109.19,104.20,63.00,16.32,27.92,59.26,49.74,422.26,120.95,11.86,1.91,50.16,78.90),
    Indirect_est = c(9.51,43.18,34.11,12.17,-23.94,-35.18,18.77,307.03,64.90,-11.56,1.27,31.90,22.31),
    Indirect_se  = c(155.56,139.26,81.92,19.07,42.61,104.75,93.55,608.38,159.60,22.84,3.92,73.30,123.04),
    Total_est = c(400.21,291.90,144.14,6.90,99.14,214.40,441.60,259.93,197.80,0.11,-0.25,80.60,81.67),
    Total_se  = c(158.01,140.41,84.04,14.79,46.97,98.33,86.81,538.61,154.70,21.94,3.71,68.68,119.93)
  )
  e2 <- data.table(
    outcome_label = labs,
    Direct_est = c(458.57,302.79,141.56,-1.27,135.67,251.57,425.28,-381.97,195.64,3.87,0.11,32.37,134.09),
    Direct_se  = c(112.05,110.70,70.48,21.22,28.50,62.15,48.04,533.21,133.25,14.56,1.95,60.65,99.94),
    Indirect_est = c(63.41,92.02,69.97,7.51,-21.12,-1.78,-19.37,667.52,142.34,-12.72,0.09,32.10,98.88),
    Indirect_se  = c(185.15,171.83,107.03,20.02,45.92,121.35,101.37,682.49,170.94,24.96,4.30,73.81,122.24),
    Total_est = c(521.99,394.81,211.54,6.23,114.55,249.79,405.90,285.54,337.98,-8.85,0.20,64.48,232.97),
    Total_se  = c(185.76,167.98,103.43,16.87,50.43,112.25,98.87,594.10,171.01,23.93,4.63,76.64,123.66)
  )

  eligible_long <- function(x, r, table_name) {
    rbindlist(lapply(c("Direct", "Indirect", "Total"), function(effect) {
      data.table(sample = "eligible", r_n = r,
                 outcome_label = x$outcome_label, effect = effect,
                 estimate = x[[paste0(effect, "_est")]],
                 se = x[[paste0(effect, "_se")]],
                 source_table = table_name,
                 benchmark_type = "published_restricted_network")
    }))
  }

  n <- data.table(
    outcome_label = labs,
    est_2 = c(247.68,209.57,78.62,6.75,30.56,159.35,111.72,1132.78,250.09,12.45,-0.65,80.27,145.84),
    se_2  = c(145.79,140.05,81.01,7.35,16.01,127.86,510.87,1013.78,142.24,19.43,3.92,67.82,101.11),
    est_16 = c(228.51,195.41,94.80,2.30,22.79,80.62,198.86,353.26,167.14,9.48,3.11,92.67,43.22),
    se_16  = c(139.91,135.67,76.56,7.03,10.56,123.09,338.18,779.26,140.37,17.13,2.72,64.10,99.00)
  )
  nonelig <- rbindlist(list(
    data.table(sample = "nonelig", r_n = 1.6, outcome_label = n$outcome_label,
               effect = "Overall", estimate = n$est_16, se = n$se_16),
    data.table(sample = "nonelig", r_n = 2, outcome_label = n$outcome_label,
               effect = "Overall", estimate = n$est_2, se = n$se_2)
  ))
  nonelig[, `:=`(source_table = "SA.4.3",
                 benchmark_type = "published_restricted_network")]

  out <- rbindlist(list(
    eligible_long(e16, 1.6, "Table 3 and SA.4.1"),
    eligible_long(e2, 2, "SA.4.2"), nonelig), use.names = TRUE)
  setorder(out, sample, r_n, outcome_label, effect)
  out[]
}

validate_published_benchmark <- function(x) {
  stopifnot(nrow(x) == 104L, all(x$r_n %in% c(1.6, 2)))
  anchors <- x[sample == "eligible" & outcome_label == "consumption" &
                 effect == "Direct", .(r_n, estimate, se)][order(r_n)]
  stopifnot(identical(anchors$estimate, c(390.70, 458.57)),
            identical(anchors$se, c(109.19, 112.05)))
  invisible(TRUE)
}
