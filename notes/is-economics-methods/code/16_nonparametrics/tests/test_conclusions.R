# ------------------------------------------------------------------
# tests/test_conclusions.R -- what chapter 16 concludes from its results, checked on the stored results.
# ------------------------------------------------------------------
source("numbers_def.R"); n <- collect_numbers16()
K <- readRDS("res_kernel.rds"); CV <- readRDS("res_cv.rds"); CU <- readRDS("res_curse.rds")
beta <- n$dgp_beta

## ---- one elasticity for a curve: elastic on average, inelastic at the low price (sections 1 and 6.2) ----
stopifnot(abs(n$linear_const_elas) > 1, abs(n$truth_elas_p2) < 1, abs(n$truth_elas_p55) > 1, abs(n$truth_elas_p8) > 1,
          n$truth_elas_ratio_p55_p2 > 9, n$truth_elas_ratio_p55_p2 < 10,     # "nearly tenfold"
          n$linear_r2 > 0.85, n$linear_reset_p < 1e-10)                      # high R squared, linearity rejected

## ---- local linear recovers the contrast in the slopes and flattens the steepest stretch (section 6.3) ----
stopifnot(abs(n$ll_slope_p55) > 2 * max(abs(n$ll_slope_p2), abs(n$ll_slope_p8)), abs(n$ll_slope_p55) < abs(n$truth_slope_p55))

## ---- boundary bias: both ends pulled inward for Nadaraya-Watson, nearly none for local linear (3.3, 6.3) ----
z <- abs(K$bias_tbl / K$bias_se)                                             # bias over its simulation standard error
stopifnot(n$bias_nw_left < 0, n$bias_nw_right > 0, all(z[, c(1, 3)] > 10), all(z[, 2] < 2), n$bias_se_max < 1e-4,
          abs(n$bias_ll_left) < abs(n$bias_nw_left) / 50, abs(n$bias_ll_right) < abs(n$bias_nw_right) / 50)
stopifnot(abs(optimize(function(x) readRDS("solstice.rds")$gp(x), c(4, 6))$minimum - 5) < 1e-3)   # inflection at 5

## ---- bias and variance against the bandwidth: U shape, bottom at 0.40, cross-validation close to it (6.4) ----
bv <- CV$bv; j <- which.min(bv["mse", ])
stopifnot(all(diff(bv["bias2", ]) > 0), all(diff(bv["variance", ]) < 0), CV$hs[j] == 0.4,
          all(diff(bv["mse", 1:j]) < 0), all(diff(bv["mse", j:ncol(bv)]) > 0),
          max(abs(bv["bias2", ] + bv["variance", ] - bv["mse", ])) < 1e-15,
          which.min(abs(CV$hs - CV$cv_bw)) == j)                             # 0.40 is the grid point closest to it
stopifnot(n$spline_mse_gcv < n$spline_mse_df3, n$spline_mse_gcv < n$spline_mse_df30, n$spline_gcv_df > 3, n$spline_gcv_df < 30)

## ---- partially linear model: the more flexible the control for price, the closer to 0.8 (4.3, 6.5) ----
miss <- abs(c(n$plm_z_only, n$plm_linear, n$plm_cubic, n$plm_robinson) - beta)
stopifnot(all(diff(miss) < 0), miss[4] < n$plm_robinson_se,
          n$plm_mc_linear_mean < beta - n$plm_mc_robinson_sd, abs(n$plm_mc_robinson_mean - beta) < n$plm_mc_robinson_sd / 10)

## ---- edge of the cube that holds 10% of the data (3.5, 6.6) ----
stopifnot(max(abs(CU$edge^CU$ds - 0.1)) < 1e-12, all(diff(CU$edge) > 0), n$edge_d10 > 0.79)

## ---- the neighborhood empties: same function, same n, more regressors (6.6) ----
cu <- CU$curse; d <- CU$dims
stopifnot(all(diff(cu["eff_h1", ]) < 0), cu["eff_h1", "5"] < 2,              # at the bandwidth of d = 1: almost empty
          all(diff(cu["h_best", ]) > 0), all(diff(cu["eff_best", ]) < 0),    # a wider one refills it only in part
          all(diff(cu["bias2", ]) > 0), all(diff(cu["variance", ]) > 0), all(diff(cu["mse", ]) > 0),
          round(n$curse_mse_ratio_d5_d1) == 30)
# for a small bandwidth the expected effective number is n (h sqrt(pi))^d: within 2% where it is above 30
approx <- CU$n * (cu["h_best", 1] * sqrt(pi))^d
stopifnot(all(abs(cu["eff_h1", 1:2] / approx[1:2] - 1) < 0.02))
for (b in CU$by_dim) {                                                       # U shape, bottom inside the grid
  m <- b[, "mse"]; i <- which.min(m)
  stopifnot(i > 1, i < length(m), all(diff(m[1:i]) < 0), all(diff(m[i:length(m)]) > 0),
            max(abs(b[, "bias2"] + b[, "variance"] - m)) < 1e-15)
}
# exact MSE for d = 1 without simulation. With weights w_i and S = sum(w), E[(sum(w_i u_i) / S)^2] is the integral
# over t > 0 of t E[(sum(w_i u_i))^2 exp(-t S)], and the expectation factors over the independent observations.
exact_mse <- function(h, n, sigma) {
  E <- function(f) integrate(f, 0, 1, rel.tol = 1e-10, subdivisions = 1000)$value   # x uniform on [-1, 1], f even
  w <- function(x) exp(-x^2 / (2 * h^2)); u <- function(x) cos(2 * x) - 1
  g <- function(s) vapply(s, function(l) {                                   # t = exp(l)
    t <- exp(l); p <- E(function(x) exp(-t * w(x)))
    A <- E(function(x) w(x) * u(x) * exp(-t * w(x)))
    B <- E(function(x) w(x)^2 * (u(x)^2 + sigma^2) * exp(-t * w(x)))
    t^2 * (n * p^(n - 1) * B + n * (n - 1) * p^(n - 2) * A^2)
  }, numeric(1))
  integrate(g, log(1e-5), log(10), rel.tol = 1e-8)$value
}
b1 <- CU$by_dim[[1]]
for (h in c(0.06, 0.07, 0.08)) {
  i <- which.min(abs(CU$hs - h))
  stopifnot(abs(exact_mse(h, CU$n, CU$sigma) - b1[i, "mse"]) < 5 * b1[i, "mse_se"])
}

## ---- constants quoted from density estimation (3.5, 4.1) ----
stopifnot(n$density_n_d1 == 4, n$density_n_d5 == 768, signif(n$density_n_d10, 3) == 842000)
