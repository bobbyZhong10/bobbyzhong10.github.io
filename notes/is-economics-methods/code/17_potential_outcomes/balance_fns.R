# ============================================================================
# balance_fns.R  —  hand-coded design-stage helpers for the chapter 17 additions
#   (sourced by 07_balance.R, 08_subclass_cem.R and tests/test_balance_fns.R)
#
#   smd(x, d, w = NULL)          standardized difference in means, treated minus control.
#                                Means are w-weighted within each group (w = NULL: equal
#                                weights); the denominator is always the UNWEIGHTED pooled SD
#                                sqrt((var_treated + var_control) / 2), so a weighting scheme
#                                is judged on a fixed scale. Same definition as chapter 18's
#                                design_fns.R (ruling C10: each chapter's code is self-contained).
#   var_ratio(x, d, w = NULL)    treated variance over control variance, each w-weighted with
#                                the unbiased reliability-weight formula
#                                sum w (x - m)^2 / (sum w - sum w^2 / sum w), which is var()
#                                for equal weights and drops a unit with weight zero.
#   subclass_att(y, d, ps, K)    subclassification on the propensity score for the ATT: the K
#                                strata are cut at the (1:(K-1))/K quantiles of the TREATED
#                                units' ps (type 7; a unit at a cut goes to the lower stratum,
#                                controls below or above every treated unit join the end
#                                strata); within-stratum differences in means are averaged with
#                                the treated counts as weights. SE: sqrt(sum_k (n1k/n1)^2
#                                (var1k/n1k + var0k/n0k)), the Neyman variance within strata,
#                                strata held fixed. A stratum with fewer than two treated or two
#                                control units is an error. Returns list(est, se).
# Seeds: none here. The toy data of tests/test_balance_fns.R use set.seed(150601).
# ============================================================================

.bf_check <- function(x, d, w) {
  if (!is.numeric(x) || !all(is.finite(x))) stop("x must be finite numeric", call. = FALSE)
  if (length(d) != length(x) || !all(d %in% c(0, 1))) stop("d must be 0/1 and as long as x", call. = FALSE)
  if (sum(d == 1) < 2 || sum(d == 0) < 2) stop("need at least two units in each group", call. = FALSE)
  if (is.null(w)) w <- rep(1, length(x))
  if (length(w) != length(x) || !all(is.finite(w)) || any(w < 0)) stop("w must be finite, >= 0, as long as x", call. = FALSE)
  if (sum(w[d == 1]) <= 0 || sum(w[d == 0]) <= 0) stop("w must be positive somewhere in each group", call. = FALSE)
  w
}

.wvar <- function(x, w) {
  m <- sum(w * x) / sum(w)
  sum(w * (x - m)^2) / (sum(w) - sum(w^2) / sum(w))
}

smd <- function(x, d, w = NULL) {
  w <- .bf_check(x, d, w)
  t <- d == 1; c0 <- d == 0
  m1 <- sum(w[t] * x[t]) / sum(w[t]); m0 <- sum(w[c0] * x[c0]) / sum(w[c0])
  (m1 - m0) / sqrt((var(x[t]) + var(x[c0])) / 2)
}

var_ratio <- function(x, d, w = NULL) {
  w <- .bf_check(x, d, w)
  t <- d == 1; c0 <- d == 0
  .wvar(x[t], w[t]) / .wvar(x[c0], w[c0])
}

subclass_att <- function(y, d, ps, K) {
  .bf_check(y, d, NULL)
  if (length(ps) != length(y) || !all(is.finite(ps))) stop("ps must be finite and as long as y", call. = FALSE)
  if (length(K) != 1L || K < 1 || K != round(K)) stop("K must be a positive integer", call. = FALSE)
  cuts <- if (K > 1) unname(quantile(ps[d == 1], probs = (1:(K - 1)) / K, type = 7)) else numeric(0)
  s <- findInterval(ps, cuts, left.open = TRUE) + 1L
  n1 <- sum(d == 1); est <- 0; v <- 0
  for (k in seq_len(K)) {
    y1 <- y[s == k & d == 1]; y0 <- y[s == k & d == 0]
    if (length(y1) < 2 || length(y0) < 2)
      stop(sprintf("subclass_att: stratum %d has %d treated and %d control units (need 2 each)",
                   k, length(y1), length(y0)), call. = FALSE)
    wk <- length(y1) / n1
    est <- est + wk * (mean(y1) - mean(y0))
    v <- v + wk^2 * (var(y1) / length(y1) + var(y0) / length(y0))
  }
  list(est = est, se = sqrt(v))
}
