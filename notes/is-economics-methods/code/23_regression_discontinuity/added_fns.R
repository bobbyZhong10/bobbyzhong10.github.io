# ==================================================================================================
# 23_regression_discontinuity / added_fns.R  --  helpers and constants of scripts 09 to 12
# (placebo cutoffs, predicted outcome, two ways of drawing an RD plot). Sourced by 09 to 12, by
# numbers_def_added.R and by the tests. Seeds: none here (the scripts set them; see 00_run_added.R).
#
#   placebo_cutoffs(x, c, h, k = 5) -> numeric   each side's 1/6, ..., k/(k+1) quantiles of the running
#                                                variable (left x < c, right x >= c), minus any point closer
#                                                than h to c. Reads the running variable and h only (h is
#                                                the main bandwidth, estimated from the outcome).
#   binned_means(x, y, c, nbins) -> data.frame   nbins equal-width bins on each side of c (never across c)
#   placebo_rd(x, y, c, pcs) -> data.frame       rdrobust at each placebo cutoff on its own side of c only
#   placebo_procedure(x, y, c)                   the whole procedure on one sample (MC): own h at c, cutoffs,
#                                                placebo_rd, any rejection raw and Holm
#   any_reject(p, alpha, adjust)                 does at least one test reject (adjust "none" or "holm")?
#   poly_jump(x, y, c, p)                        global polynomial of order p on each side; jump at c
#   gen_R1(n, seed)                              the R1 world of 01_dgp.R (sharp outcome); reproduces
#                                                aster_R1.rds exactly with seed 101
#   gen_R1c_viol(n, seed, sort, lo, a_min)       gen_R1c() of rd_fns.R line for line (sort = FALSE gives
#                                                aster_R1c.rds with seed 2101), optionally with sorting on
#                                                persistent demand a just below 80 (violation V3)
#   band_steps(x, delta), colocated_step(x, delta)   deterministic terms of violations V1 and V2
#   predict_covs(y, Z, folds = NULL)             OLS prediction of y from the covariates Z (cross-fitted
#                                                when folds is given)
# Base R plus rdrobust. Code and comments in English; y is log monthly GMV (USD).
# ==================================================================================================
source("rd_fns.R")      # .r1_mu0 (the R1 Y(0) mean) and gen_R1c, the chapter's own DGP code

## ---- constants of the placebo, violation, Monte Carlo and plot blocks ---------------------------
PC_K <- 5L                       # quantiles per side
PC_M_EXPECTED <- 9L              # placebo cutoffs on aster_R1.rds (81.617 is dropped: 1.617 < h)
ALPHA <- 0.05
V1_DELTA <- 0.20; V1_EDGES <- seq(50, 95, by = 5)      # V1: 5-point display bands
V2_DELTA <- 0.10                                        # V2: second programme from score 80
V3_LO <- 78; V3_A_MIN <- 0.20                           # V3: sorting on demand into (80, 81]
V3_SEED <- 213001; PRED_FOLD_SEED <- 213011
MC_R <- 1000L; MC_SEED0 <- 213200                       # replication r uses seed MC_SEED0 + r
PLOT_NBINS_SMALL <- 40L; PLOT_NBINS_LARGE <- 5L; PLOT_POLY_P <- 4L

.af_stop <- function(...) stop(..., call. = FALSE)

#' Placebo cutoffs: candidate points from the running variable's quantiles, drop rule from h (in the
#' scripts, the main bandwidth, which is estimated from the outcome; the function takes no outcome argument). On each
#' side of c (left: x < c; right: x >= c) the j/(k+1) quantiles, j = 1, ..., k (stats::quantile type 7); points
#' closer than h to c are dropped (|p - c| < h). Returns the points in ascending order.
placebo_cutoffs <- function(x, c, h, k = 5) {
  if (!is.numeric(x) || length(x) < 2L || any(!is.finite(x))) .af_stop("placebo_cutoffs: x must be finite numeric")
  if (!is.numeric(c) || length(c) != 1L || !is.finite(c)) .af_stop("placebo_cutoffs: c must be a finite scalar")
  if (!is.numeric(h) || length(h) != 1L || !is.finite(h) || h < 0) .af_stop("placebo_cutoffs: h must be >= 0")
  if (!is.numeric(k) || length(k) != 1L || k < 1 || k != round(k)) .af_stop("placebo_cutoffs: k must be a whole number >= 1")
  probs <- seq_len(k) / (k + 1)
  out <- numeric(0)
  for (side in list(x[x < c], x[x >= c])) {
    if (length(side) < 2L) next
    q <- stats::quantile(side, probs, names = FALSE, type = 7)
    out <- c(out, q[abs(q - c) >= h])
  }
  sort(out)
}

#' Means in nbins equal-width bins on each side of c: left [min(x), c) and right [c, max(x)], each cut
#' into nbins bins of equal width (left-closed; the last right bin also contains max(x)). Empty bins are
#' kept with n = 0 and NA means, so the number of rows is always 2 * nbins.
binned_means <- function(x, y, c, nbins) {
  if (!is.numeric(x) || !is.numeric(y) || length(x) != length(y)) .af_stop("binned_means: x and y must be numeric of equal length")
  if (!is.numeric(nbins) || length(nbins) != 1L || nbins < 1 || nbins != round(nbins)) .af_stop("binned_means: nbins must be a whole number >= 1")
  if (!any(x < c) || !any(x >= c)) .af_stop("binned_means: x needs points on both sides of c")
  one_side <- function(lo, hi, keep, side) {
    br <- seq(lo, hi, length.out = nbins + 1)
    xs <- x[keep]; ys <- y[keep]
    idx <- findInterval(xs, br, rightmost.closed = (side == "right"))
    if (side == "left") idx[xs >= c] <- NA
    do.call(rbind, lapply(seq_len(nbins), function(j) {
      s <- which(idx == j)
      data.frame(side = side, bin = j, lo = br[j], hi = br[j + 1], x_mid = (br[j] + br[j + 1]) / 2,
                 x_mean = if (length(s)) mean(xs[s]) else NA_real_,
                 y_mean = if (length(s)) mean(ys[s]) else NA_real_, n = length(s), stringsAsFactors = FALSE)
    }))
  }
  rbind(one_side(min(x), c, x < c, "left"), one_side(c, max(x), x >= c, "right"))
}

#' rdrobust at each placebo cutoff, using only the units on that cutoff's side of the true cutoff c,
#' so the true jump never enters a placebo fit. Defaults of rdrobust (local linear, triangular,
#' mserd at the placebo cutoff). est: conventional; est_bc, se_rob, ci_lo, ci_hi, p_rob: robust.
placebo_rd <- function(x, y, c, pcs) {
  do.call(rbind, lapply(pcs, function(p0) {
    s <- if (p0 < c) x < c else x >= c
    r <- rdrobust::rdrobust(y[s], x[s], c = p0)
    ci <- as.numeric(r$ci["Robust", ])
    data.frame(cutoff = p0, side = if (p0 < c) "left" else "right", est = r$coef["Conventional", 1],
               se = r$se["Conventional", 1], est_bc = r$coef["Robust", 1], se_rob = r$se["Robust", 1],
               ci_lo = ci[1], ci_hi = ci[2], p_rob = r$pv["Robust", 1], h = r$bws["h", "left"],
               n_left = as.integer(r$N_h[1]), n_right = as.integer(r$N_h[2]),
               x_min_used = min(x[s]), x_max_used = max(x[s]),
               excl0 = as.integer(ci[1] > 0 | ci[2] < 0), stringsAsFactors = FALSE)
  }))
}

#' Does at least one of the tests reject at level alpha? adjust = "none" (each at alpha) or "holm"
#' (familywise alpha; for this event identical to Bonferroni: min p < alpha / m).
any_reject <- function(p, alpha = ALPHA, adjust = c("none", "holm")) {
  adjust <- match.arg(adjust)
  if (!length(p)) return(FALSE)
  any(stats::p.adjust(p, method = adjust) < alpha)
}

#' The whole placebo procedure on one sample, as an analyst would run it: the main rdrobust at c gives h,
#' the cutoffs are the running variable's quantiles minus those closer than that h to c, then
#' placebo_rd. Also returns the main estimate and the poly-4 jump (for the plot block's Monte Carlo).
placebo_procedure <- function(x, y, c = 80) {
  m <- rdrobust::rdrobust(y, x, c = c)
  h <- m$bws["h", "left"]
  pcs <- placebo_cutoffs(x, c, h, k = PC_K)
  tab <- placebo_rd(x, y, c, pcs)
  list(main_est = m$coef["Conventional", 1], main_excl0 = as.integer(m$ci["Robust", 1] > 0 | m$ci["Robust", 2] < 0),
       h = h, m = nrow(tab), cutoffs = pcs, p = tab$p_rob, excl0 = tab$excl0,
       any_raw = any_reject(tab$p_rob, ALPHA, "none"), any_holm = any_reject(tab$p_rob, ALPHA, "holm"))
}

#' Global polynomial of order p fitted by OLS on each side of c (raw powers of (x - c) / max|x - c|,
#' as 02_core.R does); jump = right fit minus left fit at c. Also returns the two fits on a grid.
poly_jump <- function(x, y, c, p, grid_n = 200) {
  sc <- max(abs(x - c))
  fit_side <- function(s) stats::lm.fit(cbind(1, poly((x[s] - c) / sc, p, raw = TRUE)), y[s])$coefficients
  bl <- fit_side(x < c); br <- fit_side(x >= c)
  curve <- function(b, lo, hi) { g <- seq(lo, hi, length.out = grid_n)
    data.frame(x = g, yhat = as.numeric(cbind(1, poly((g - c) / sc, p, raw = TRUE)) %*% b)) }
  list(jump = unname(br[1] - bl[1]), left = curve(bl, min(x), c), right = curve(br, c, max(x)))
}

#' The R1 world of 01_dgp.R, sharp outcome only: score ~ N(74, 11^2) clamped to [45, 100], Y(0) mean
#' .r1_mu0, jump 0.20 at 80, noise N(0, 0.30^2), in the draw order of 01_dgp.R (scores, then the sharp
#' noise), so gen_R1(12000, 101) returns aster_R1.rds's score, D_sharp and y_sharp exactly.
gen_R1 <- function(n = 12000, seed) {
  if (missing(seed) || !is.numeric(seed) || length(seed) != 1L) .af_stop("gen_R1: seed is required")
  set.seed(seed)
  raw <- rnorm(n, mean = 74, sd = 11)
  x <- pmin(pmax(raw, 45), 100)
  s <- (x - 80) / 10
  mu0 <- 5.60 + 0.95 * s + 0.20 * s^2 + 0.50 * sin(4 * s)
  eps <- rnorm(n, 0, 0.30)
  d <- as.integer(x >= 80)
  list(x = x, d = d, y = mu0 + 0.20 * d + eps)
}

#' gen_R1c() of rd_fns.R line for line, plus violation V3 when sort = TRUE: every seller with true score
#' in [lo, 80) and persistent demand a > a_min is re-reviewed to the reported score 80 + (80 - x_true) / 2
#' in (80, 81]. No extra random numbers: sort = FALSE and sort = TRUE are the same sellers. Outcome and
#' covariates follow the true score (as in R1h); the badge d follows the reported score.
gen_R1c_viol <- function(n = 12000, seed, sort = FALSE, lo = V3_LO, a_min = V3_A_MIN) {
  if (missing(seed) || !is.numeric(seed) || length(seed) != 1L) .af_stop("gen_R1c_viol: seed is required")
  set.seed(seed)
  x <- pmin(pmax(rnorm(n, mean = 74, sd = 11), 45), 100)   # gen_R1c, verbatim from here ...
  d <- as.integer(x >= 80)
  a <- rnorm(n, 0, 0.20)
  g <- exp(0.02 * (x - 74))
  tenure <- round(g * rgamma(n, shape = 2.5, scale = 1.2), 2)
  gmv_prev <- .r1_mu0(x) - 0.10 + a + rnorm(n, 0, 0.12)
  eps <- rnorm(n, 0, 0.22)                                   # ... (gen_R1c draws eps inside y)
  x_true <- x
  moved <- as.integer(sort & x_true >= lo & x_true < 80 & a > a_min)
  x <- ifelse(moved == 1L, 80 + (80 - x_true) / 2, x_true)
  d <- as.integer(x >= 80)
  y <- .r1_mu0(x_true) + 0.20 * d + a + 0.04 * (tenure - 3 * g) + eps
  list(x = x, d = d, y = y, gmv_prev = gmv_prev, tenure = tenure, x_true = x_true, moved_true = moved,
       meta = list(seed = seed, sort = sort, lo = lo, a_min = a_min, share_moved = mean(moved)))
}

#' V1: a step of delta at each band edge (50, 55, ..., 95) at or below x.  V2: a step of delta at 80.
band_steps <- function(x, delta, edges = V1_EDGES) delta * vapply(x, function(v) sum(v >= edges), numeric(1))
colocated_step <- function(x, delta, c = 80) delta * as.numeric(x >= c)

#' OLS prediction of y from the covariate matrix Z (intercept added). folds = NULL: fit and predict on
#' the same sample. folds = integer vector of fold labels: each fold is predicted from the coefficients
#' fitted on the other folds (cross-fitting). Returns list(yhat, coef (full-sample fit), r2).
predict_covs <- function(y, Z, folds = NULL) {
  Z <- as.matrix(Z); X <- cbind("(Intercept)" = 1, Z)
  b <- stats::lm.fit(X, y)$coefficients
  names(b) <- c("(Intercept)", colnames(Z))
  yhat <- as.numeric(X %*% b)
  if (!is.null(folds)) {
    yhat <- numeric(length(y))
    for (f in unique(folds)) {
      tr <- folds != f
      bf <- stats::lm.fit(X[tr, , drop = FALSE], y[tr])$coefficients
      yhat[!tr] <- as.numeric(X[!tr, , drop = FALSE] %*% bf)
    }
  }
  list(yhat = yhat, coef = b, r2 = 1 - sum((y - as.numeric(X %*% b))^2) / sum((y - mean(y))^2))
}

#' The predicted-outcome check on one sample: RD (rdrobust defaults) of the full-sample prediction.
pred_rd <- function(x, yhat, c = 80) {
  r <- rdrobust::rdrobust(yhat, x, c = c)
  ci <- as.numeric(r$ci["Robust", ])
  list(est = r$coef["Conventional", 1], se = r$se["Conventional", 1], est_bc = r$coef["Robust", 1],
       se_rob = r$se["Robust", 1], ci_lo = ci[1], ci_hi = ci[2], p_rob = r$pv["Robust", 1],
       h = r$bws["h", "left"], n_left = as.integer(r$N_h[1]), n_right = as.integer(r$N_h[2]),
       excl0 = as.integer(ci[1] > 0 | ci[2] < 0))
}

#' Numbers of the plot block (deterministic, from one sample): bin widths, the gap between the two bin
#' means adjacent to c in each picture, the poly-p apparent jump.
plot_numbers <- function(x, y, c = 80) {
  bs <- binned_means(x, y, c, PLOT_NBINS_SMALL); bl <- binned_means(x, y, c, PLOT_NBINS_LARGE)
  adj <- function(b) b$y_mean[b$side == "right" & b$bin == 1L] - b$y_mean[b$side == "left" & b$bin == max(b$bin)]
  w <- function(b, s) b$hi[b$side == s][1] - b$lo[b$side == s][1]
  list(small = bs, large = bl, poly = poly_jump(x, y, c, PLOT_POLY_P),
       small_gap_adjacent = adj(bs), large_gap_adjacent = adj(bl),
       small_width_left = w(bs, "left"), small_width_right = w(bs, "right"),
       large_width_left = w(bl, "left"), large_width_right = w(bl, "right"))
}
