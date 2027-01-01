##############################################################
# Village-level analysis panel and the interference network.
#
# Units are the 653 GE-sample villages; clusters are the 84 sublocations.
# Outcomes are eligible- (or non-eligible-) household means aggregated to the
# village, exactly as in Leung's app_elig.py / app_nonelig.py.
##############################################################

#' Village-level analysis panel
#'
#' @param sample "eligible" or "nonelig"; which households are averaged into
#'   the village-level outcome.
#' @return A data.table with one row per village, ordered by `unit` (1..n):
#'   `village_code`, `sublocation_code`, `unit`, `cl` (cluster id 1..K),
#'   `hi_sat`, `treat`, and one column per entry of OUTCOMES.
build_village_panel <- function(sample = c("eligible", "nonelig")) {
  sample <- match.arg(sample)
  elig   <- if (sample == "eligible") 1L else 0L

  vil <- as.data.table(read_dta(FILES$village))[
    , .(sublocation_code, village_code, hi_sat, treat)]
  setorder(vil, village_code)
  vil[, unit := .I]
  vil[, cl := as.integer(factor(sublocation_code))]

  hh <- as.data.table(read_dta(FILES$household))
  agg <- hh[eligible == elig,
            lapply(.SD, mean, na.rm = TRUE),
            by = village_code, .SDcols = OUTCOMES]

  out <- merge(vil, agg, by = "village_code", all.x = TRUE)
  setorder(out, unit)

  bad <- vapply(out[, ..OUTCOMES], function(x) sum(!is.finite(x)), integer(1))
  if (any(bad > 0)) {
    warning("Non-finite village means for: ",
            paste(names(bad)[bad > 0], collapse = ", "))
  }
  out[]
}

#' Cluster-level treatment vector, indexed by cluster id
#'
#' @param panel output of `build_village_panel()`.
#' @return An integer vector of length K (= number of sublocations).
cluster_treatment <- function(panel) {
  wc <- panel[, .(w = unique(hi_sat)), by = cl][order(cl)]
  stopifnot(nrow(wc) == max(panel$cl))
  as.integer(wc$w)
}

#' Pairwise village distances, in kilometres
#'
#' Two sources:
#'
#' * `"buffers"` (default, and the only one with real geography in this
#'   bundle). `VillageBuffers_GE_HHs_1km_Increments_PUBLIC.dta` records, for
#'   every village centroid and every 1 km ring around it, the GE households of
#'   each other village falling in that ring. The distance from village i to
#'   village j is therefore the smallest ring of i in which some household of j
#'   appears --- i.e. the distance to j's nearest GE household, rounded up to a
#'   whole kilometre. Distances are symmetrized by taking the minimum of the two
#'   directions. Resolution is 1 km, and pairs further apart than the widest
#'   ring (21 km) are simply absent.
#'
#' * `"distmatrix"` reproduces Leung's centroid distances from
#'   `villages_extended_distancematrix.dta`. THE COPY DISTRIBUTED WITH HIS
#'   SUPPLEMENT CONTAINS RANDOMLY GENERATED VILLAGE SIZES AND DISTANCES; it
#'   exists here only for code parity and must not be used for inference.
#'
#' @param panel output of `build_village_panel()`.
#' @param source "buffers" or "distmatrix".
#' @return A data.table of `ii`, `jj` (unit indices) and `dist` (km), holding
#'   both directions of every linked pair plus the diagonal.
village_distances <- function(panel, source = c("buffers", "distmatrix")) {
  source <- match.arg(source)
  idx <- setNames(panel$unit, as.character(panel$village_code))

  if (source == "buffers") {
    b <- as.data.table(read_dta(FILES$buffers))
    b <- b[hh_ge > 0 &
             treatvill_code %in% panel$village_code &
             village_code   %in% panel$village_code]
    d <- b[, .(dist = min(distance)), by = .(i = treatvill_code, j = village_code)]
  } else {
    warning("source = 'distmatrix' uses villages_extended_distancematrix.dta, ",
            "whose village sizes and distances are RANDOMLY GENERATED in the ",
            "distributed supplement. Results are not interpretable.",
            call. = FALSE)
    dm <- as.data.table(read_dta(FILES$distmat))
    dm[, i := suppressWarnings(as.numeric(village1_code))]
    dm[, j := suppressWarnings(as.numeric(village2_code))]
    d <- dm[!is.na(i) & !is.na(j) &
              i %in% panel$village_code & j %in% panel$village_code,
            .(dist = min(dist)), by = .(i, j)]
  }

  # symmetrize, then guarantee the self-loops the estimators expect
  d <- rbind(d, d[, .(i = j, j = i, dist)])[, .(dist = min(dist)), by = .(i, j)]
  d <- rbind(d[i != j], data.table(i = panel$village_code,
                                   j = panel$village_code, dist = 0))
  d[, ii := idx[as.character(i)]]
  d[, jj := idx[as.character(j)]]
  d[!is.na(ii) & !is.na(jj), .(ii, jj, dist)]
}

#' Interference adjacency for a radius
#'
#' `A[i, j] = 1` iff village j lies within `r_n` km of village i. Self-loops are
#' always present, matching the convention of `mrn()` / `iptw()` / `crn()`.
#'
#' @param dists output of `village_distances()`.
#' @param n number of units.
#' @param r_n radius in kilometres.
#' @return A sparse 0/1 matrix.
build_adjacency <- function(dists, n, r_n) {
  dd <- dists[dist <= r_n]
  A <- sparseMatrix(i = dd$ii, j = dd$jj, x = 1, dims = c(n, n))
  A <- (A + Diagonal(n)) > 0
  as(as(A, "dMatrix"), "generalMatrix")
}

#' Network summary statistics for one radius
#'
#' Reports the neighbourhood sizes, the number of distinct clusters each
#' neighbourhood intersects (Leung's `phi`), and the share of units that are not
#' "well surrounded" --- neither all-treated nor all-control neighbouring
#' clusters --- which is exactly the share IPTW must discard.
network_summary <- function(A, panel, W_C, r_n) {
  n  <- nrow(A)
  cl <- panel$cl
  nb <- lapply(seq_len(n), function(i) which(A[, i] != 0))
  phi <- vapply(nb, function(v) length(unique(cl[v])), integer(1))
  status <- vapply(nb, function(v) {
    w <- W_C[unique(cl[v])]
    if (all(w == 1)) 1L else if (all(w == 0)) 0L else NA_integer_
  }, integer(1))
  data.table(
    r_n          = r_n,
    n_units      = n,
    n_clusters   = length(unique(cl)),
    deg_mean     = mean(vapply(nb, length, integer(1))),
    deg_max      = max(vapply(nb, length, integer(1))),
    phi_mean     = mean(phi),
    phi_max      = max(phi),
    n_alltreat   = sum(status == 1L, na.rm = TRUE),
    n_nonetreat  = sum(status == 0L, na.rm = TRUE),
    pct_excluded = 100 * mean(is.na(status))
  )
}

#' Leung's village and cluster radii summary statistics
#'
#' Village radius = widest 1 km ring around a village that still contains its
#' own GE households. Cluster radius uses the same construction as
#' `app_elig.py`: half the largest village-to-village distance within the
#' cluster, inflated by the two village radii.
radii_summary <- function(panel, dists) {
  b <- as.data.table(read_dta(FILES$buffers))
  b <- b[hh_ge > 0 & treatvill_code == village_code &
           village_code %in% panel$village_code]
  vil_radius <- b[, .(radius = max(distance)), by = village_code]
  vr <- setNames(vil_radius$radius, as.character(vil_radius$village_code))
  radius_of <- vr[as.character(panel$village_code)]
  radius_of[is.na(radius_of)] <- 0

  cl <- panel$cl
  cluster_radii <- vapply(sort(unique(cl)), function(c) {
    members <- panel$unit[cl == c]
    if (length(members) == 1L) return(radius_of[members])
    dd <- dists[ii %in% members & jj %in% members & ii != jj]
    if (!nrow(dd)) return(max(radius_of[members]))
    k <- which.max(dd$dist)
    (dd$dist[k] + radius_of[dd$ii[k]] + radius_of[dd$jj[k]]) / 2
  }, numeric(1))

  list(
    village_radii = as.numeric(radius_of),
    cluster_radii = as.numeric(cluster_radii),
    cluster_sizes = as.integer(table(cl))
  )
}
