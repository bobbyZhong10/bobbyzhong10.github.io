# ============================================================================
# design_fns.R  --  hand-coded helpers of the chapter 18 additions
#   (sourced by 05_obs_design.R, 07_lord_magnitude.R and tests/test_design_fns.R; the
#   inherited Aurora scripts 01 to 03 do not use it)
#
#   smd(x, d, w = NULL)        standardized difference in means, treated minus control.
#                              Means are w-weighted within each group (w = NULL: equal
#                              weights); the denominator is always the UNWEIGHTED pooled SD
#                              sqrt((var_treated + var_control) / 2), so a weighting scheme is
#                              judged on a fixed scale. Same definition as chapter 17's
#                              balance_fns.R (ruling C10: each chapter's code is self-contained).
#   implied_effect(itt, share) the per-affected-unit effect implied by an intention-to-treat
#                              effect: itt / share. share is the share of the assigned units
#                              that the treatment actually reaches; share <= 0 (or > 1, or not
#                              one finite number) is an error.
#
#   Nothing else lives here (fix round 1): the design stage (05_obs_design.R) sources this file,
#   so it holds no data-generating or outcome code. The data-generating processes and their
#   parameters are in the scripts that draw the data: block O in 04_obs_dgp.R, blocks L and M
#   in 07_lord_magnitude.R.
# Seeds: none here.
# ============================================================================

.df_check <- function(x, d, w) {
  if (!is.numeric(x) || !all(is.finite(x))) stop("x must be finite numeric", call. = FALSE)
  if (length(d) != length(x) || !all(d %in% c(0, 1))) stop("d must be 0/1 and as long as x", call. = FALSE)
  if (sum(d == 1) < 2 || sum(d == 0) < 2) stop("need at least two units in each group", call. = FALSE)
  if (is.null(w)) w <- rep(1, length(x))
  if (length(w) != length(x) || !all(is.finite(w)) || any(w < 0)) stop("w must be finite, >= 0, as long as x", call. = FALSE)
  if (sum(w[d == 1]) <= 0 || sum(w[d == 0]) <= 0) stop("w must be positive somewhere in each group", call. = FALSE)
  w
}

smd <- function(x, d, w = NULL) {
  w <- .df_check(x, d, w)
  t <- d == 1; c0 <- d == 0
  m1 <- sum(w[t] * x[t]) / sum(w[t]); m0 <- sum(w[c0] * x[c0]) / sum(w[c0])
  (m1 - m0) / sqrt((var(x[t]) + var(x[c0])) / 2)
}

implied_effect <- function(itt, share) {
  ok <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v)
  if (!ok(itt) || !ok(share)) stop("implied_effect: itt and share must be finite numeric scalars", call. = FALSE)
  if (share <= 0) stop("implied_effect: share must be positive (got ", share, ")", call. = FALSE)
  if (share > 1) stop("implied_effect: share is a share of units, at most 1 (got ", share, ")", call. = FALSE)
  itt / share
}
