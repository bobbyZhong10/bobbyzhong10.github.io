# ------------------------------------------------------------------
# added_fns.R -- helpers for the two-measures block of chapter 19 (04_two_measures.R)
#
#   attenuation(var_x, var_u)      lambda = var_x / (var_x + var_u): the factor by which OLS on a
#                                  noisy measure x + u (classical error u) shrinks the slope
#   ols_hc(y, m)                   OLS slope of y on m (with intercept), HC1 standard error
#   iv_two_measures(y, m1, m2)     slope of y on m1 with m2 as the instrument for m1 (just
#                                  identified), HC1 standard error: list(est, se)
#   ratio_delta(y, m1, m2)         OLS slope / instrumented slope, with the delta-method
#                                  standard error: list(est, se). Under independent errors this
#                                  estimates lambda; it is the data-based attenuation factor
#   plim_iv_corr(beta, var_x, var_u1, var_u2, rho)
#                                  probability limit of the instrumented slope when the two
#                                  measurement errors have correlation rho (derivation in the
#                                  header of 04_two_measures.R)
#   gen_two_measures(x_true, beta, sd_eps, sd_u1, sd_u2, rho, seed, intercept)
#                                  the data block: outcome y and two noisy measures of x_true
#
# HC1: the sandwich variance with the n / (n - 2) factor. No packages are used.
# ------------------------------------------------------------------

attenuation <- function(var_x, var_u) var_x / (var_x + var_u)

# Slope of y on m with instrument z (z = m gives OLS), HC1 standard error, and the
# influence function of the slope (used by ratio_delta).
.slope_hc <- function(y, m, z) {
  n <- length(y)
  zc <- z - mean(z); mc <- m - mean(m)
  den <- sum(zc * mc)
  b <- sum(zc * (y - mean(y))) / den
  e <- y - mean(y) - b * mc
  se <- sqrt(n / (n - 2) * sum(e^2 * zc^2)) / abs(den)
  list(est = b, se = se, infl = zc * e / (den / n))
}

ols_hc <- function(y, m) {
  f <- .slope_hc(y, m, m)
  list(est = f$est, se = f$se)
}

iv_two_measures <- function(y, m1, m2) {
  f <- .slope_hc(y, m1, m2)
  list(est = f$est, se = f$se)
}

ratio_delta <- function(y, m1, m2) {
  o <- .slope_hc(y, m1, m1); v <- .slope_hc(y, m1, m2)
  g <- o$infl / v$est - o$est * v$infl / v$est^2    # gradient (1 / b_iv, -b_ols / b_iv^2) applied to the influence functions
  list(est = o$est / v$est, se = sqrt(sum((g - mean(g))^2)) / length(g))
}

plim_iv_corr <- function(beta, var_x, var_u1, var_u2, rho) {
  beta * var_x / (var_x + rho * sqrt(var_u1 * var_u2))
}

# x_true: the latent regressor (a vector). Draw order (fixed, so the variants share draws):
# eps, z1, e2. The independent second measure uses e2, the correlated one mixes z1 and e2:
#   m1 = x + sd_u1 z1,  m2 = x + sd_u2 e2,  m2_corr = x + sd_u2 (rho z1 + sqrt(1 - rho^2) e2).
# seed = NULL leaves the random-number stream to the caller (used in the Monte Carlo).
gen_two_measures <- function(x_true, beta, sd_eps, sd_u1, sd_u2, rho, seed = NULL, intercept = 40) {
  if (!is.null(seed)) set.seed(seed)
  n <- length(x_true)
  eps <- rnorm(n, sd = sd_eps); z1 <- rnorm(n); e2 <- rnorm(n)
  u1 <- sd_u1 * z1
  u2 <- sd_u2 * e2
  u2_corr <- sd_u2 * (rho * z1 + sqrt(1 - rho^2) * e2)
  data.frame(y = intercept + beta * x_true + eps, x_true = x_true,
             m1 = x_true + u1, m2 = x_true + u2, m2_corr = x_true + u2_corr,
             u1 = u1, u2 = u2, u2_corr = u2_corr)
}
