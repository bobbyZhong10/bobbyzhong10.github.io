# ------------------------------------------------------------------
# numbers_def.R -- collect_numbers16(dir = "."): the registered numbers of chapter 16 as a flat named list of
# finite numeric scalars. 08_summary.R writes it to numbers.json; tests/test_numbers_fresh.R recomputes it.
#
# Reads, in `dir`: solstice.rds (01), res_linear.rds (02), res_kernel.rds (03), res_cv.rds (04),
# res_robinson.rds (05), res_curse.rds (06), and the seeds and the numbers of Monte Carlo samples from the
# lines of the scripts that set them. Nothing is estimated here and no random numbers are drawn.
#
# Name scheme
#   dgp_*         design: products, noise, slope of the gentle decline of g, beta, seed
#   truth_*       slope g'(x) and elasticity x g'(x) of the demand curve at the prices 2, 5.5 and 8
#                 (suffix p2, p55, p8), and the ratio of the elasticities at 5.5 and 2
#   linear_*      constant-elasticity and linear fits: elasticity, slope, R squared, p-value of the RESET-type test
#   ll_*          local linear fit on the Solstice sample, bandwidth 0.6: slope at the three prices
#   bias_*        Monte Carlo bias of Nadaraya-Watson (nw) and local linear (ll) at the left end, in the interior
#                 and at the right end; se_max is the largest simulation standard error of the six
#   bv_*          squared bias, variance and MSE of local linear by bandwidth (suffix h015 to h200)
#   cv_*          bandwidth with the smallest MSE on that grid, and the least-squares cross-validation bandwidth
#   spline_*      smoothing spline: effective degrees of freedom under GCV, MSE with GCV, with 3 and with 30
#   plm_*         partially linear model, coefficient of advertising: z_only, linear, cubic, robinson on the
#                 Solstice sample; mc_* over repeated samples
#   edge_*        edge of a cube that holds 10% of the data in d dimensions, 0.1^(1/d)
#   curse_*       Nadaraya-Watson at the origin with d regressors (suffix d1, d2, d3, d5): eff_h1 = effective
#                 observations at the best bandwidth of d = 1; h, eff, bias2, variance, mse at the best
#                 bandwidth of d; mse_ratio_d5_d1
#   rule_*        constant of the normal reference rule for the bandwidth of a density, (4/3)^(1/5)
#   density_n_*   observations that keep the relative MSE of a normal-kernel estimate of the standard normal
#                 density at the origin at or below 0.1, by dimension (normal_density_n below)
#   mc_*          numbers of samples and seeds of the Monte Carlo experiments
# ------------------------------------------------------------------

# Relative MSE of the estimate of the d-dimensional standard normal density at the origin, normal kernel,
# bandwidth h, n observations: exact variance plus squared bias, divided by the squared density.
rel_mse_normal <- function(h, n, d)
  ((h^2 * (h^2 + 2))^(-d / 2) - (1 + h^2)^(-d)) / n + ((1 + h^2)^(-d / 2) - 1)^2

# Smallest whole n whose relative MSE, at the bandwidth that minimizes it, is at most `target`.
normal_density_n <- function(d, target = 0.1) {
  best <- function(n) optimize(function(lh) rel_mse_normal(exp(lh), n, d), log(c(0.05, 5)), tol = 1e-12)$objective
  ceiling(exp(uniroot(function(ln) best(exp(ln)) - target, log(c(1, 1e8)), tol = 1e-12)$root))
}

collect_numbers16 <- function(dir = ".") {
  rd <- function(f) {
    p <- file.path(dir, f)
    if (!file.exists(p)) stop("collect_numbers16: ", f, " is missing: run the script that writes it first")
    readRDS(p)
  }
  code <- function(file, pattern) {   # the number in the one line of a script that matches the pattern
    src <- readLines(file.path(dir, file), warn = FALSE)
    hit <- Filter(length, regmatches(src, regexec(pattern, src)))
    if (length(hit) != 1L) stop("collect_numbers16: ", file, " has ", length(hit), " lines matching ", pattern)
    as.numeric(hit[[1]][2])
  }
  S <- rd("solstice.rds"); tr <- S$truth
  L <- rd("res_linear.rds"); K <- rd("res_kernel.rds"); CV <- rd("res_cv.rds")
  RB <- rd("res_robinson.rds"); CU <- rd("res_curse.rds")

  nums <- list()
  put <- function(name, value) {
    if (name %in% names(nums)) stop("collect_numbers16: duplicate key ", name)
    value <- as.numeric(value)
    if (length(value) != 1L) stop("collect_numbers16: ", name, " is not a scalar")
    if (!is.finite(value)) stop("collect_numbers16: ", name, " is not finite (", value, ")")
    nums[[name]] <<- value
    invisible(NULL)
  }

  ## ---- design and true curve (sections 1 and 6.1) ----
  put("dgp_products", nrow(S$demand)); put("dgp_noise_sd", S$sigma); put("dgp_beta", tr$beta)
  put("dgp_decline_per_price_unit", -S$gp(1e4)); put("dgp_seed", code("01_dgp.R", "^set\\.seed\\((\\d+)\\)"))
  at <- c("p2", "p55", "p8")
  for (i in 1:3) { put(paste0("truth_slope_", at[i]), tr$slope[i]); put(paste0("truth_elas_", at[i]), tr$elas[i]) }
  put("truth_elas_ratio_p55_p2", tr$elas[2] / tr$elas[1])

  ## ---- parametric fits (sections 1 and 6.2) ----
  put("linear_const_elas", L$elas_hat); put("linear_slope", L$slope_lin)
  put("linear_r2", L$r2); put("linear_reset_p", L$reset_p)

  ## ---- kernel regression and local linear (section 6.3) ----
  put("ll_bandwidth", K$h)
  for (i in 1:3) put(paste0("ll_slope_", at[i]), K$ll_slopes[i])
  for (m in c("nw", "ll")) for (j in 1:3)
    put(paste0("bias_", m, "_", c("left", "interior", "right")[j]), K$bias_tbl[m, j])
  put("bias_se_max", max(K$bias_se))

  ## ---- bias, variance and smoothness (section 6.4) ----
  for (j in seq_along(CV$hs)) {
    tag <- sprintf("h%03.0f", 100 * CV$hs[j])
    put(paste0("bv_bandwidth_", tag), CV$hs[j])
    for (k in c("bias2", "variance", "mse")) put(paste0("bv_", k, "_", tag), CV$bv[k, j])
  }
  put("cv_h_mse_optimal", CV$h_opt); put("cv_h_cross_validation", CV$cv_bw)
  put("spline_gcv_df", CV$gcv_df); put("spline_mse_gcv", CV$mse_gcv)
  put("spline_mse_df3", CV$mse_over); put("spline_mse_df30", CV$mse_under)

  ## ---- partially linear model (sections 4.3, 5.1 and 6.5) ----
  put("plm_z_only", RB$b_naive1); put("plm_linear", RB$b_naive2); put("plm_cubic", RB$b_naive3)
  put("plm_robinson", RB$b_rob); put("plm_robinson_se", RB$se_rob)
  put("plm_mc_linear_mean", RB$mc_lin); put("plm_mc_robinson_mean", RB$mc_rob); put("plm_mc_robinson_sd", RB$mc_sd)

  ## ---- the curse of dimensionality (sections 3.5 and 6.6) ----
  for (i in seq_along(CU$ds)) put(paste0("edge_d", CU$ds[i]), CU$edge[i])
  put("curse_n", CU$n); put("curse_noise_sd", CU$sigma)
  put("curse_grid_min", min(CU$hs)); put("curse_grid_max", max(CU$hs)); put("curse_grid_step", CU$hs[2] - CU$hs[1])
  for (i in seq_along(CU$dims)) {
    v <- CU$curse[, i]; tag <- paste0("_d", CU$dims[i])
    put(paste0("curse_eff_h1", tag), v[["eff_h1"]]); put(paste0("curse_h", tag), v[["h_best"]])
    put(paste0("curse_eff", tag), v[["eff_best"]]); put(paste0("curse_bias2", tag), v[["bias2"]])
    put(paste0("curse_variance", tag), v[["variance"]]); put(paste0("curse_mse", tag), v[["mse"]])
  }
  put("curse_mse_ratio_d5_d1", CU$curse["mse", "5"] / CU$curse["mse", "1"])

  ## ---- constants (sections 3.5 and 4.1) ----
  put("rule_normal_reference", (4 / 3)^(1 / 5))
  for (d in c(1, 5, 10)) put(paste0("density_n_d", d), normal_density_n(d))

  ## ---- Monte Carlo experiments: numbers of samples and seeds (section 6) ----
  put("mc_samples_bias", code("03_kernel_local.R", "^R <- (\\d+)$")); put("mc_seed_bias", code("03_kernel_local.R", "^set\\.seed\\((\\d+)\\)"))
  put("mc_samples_bandwidth", code("04_series_cv.R", "^R +<- (\\d+)$")); put("mc_seed_bandwidth", code("04_series_cv.R", "^set\\.seed\\((\\d+)\\)"))
  put("mc_samples_robinson", code("05_robinson.R", "^R <- (\\d+)$")); put("mc_seed_robinson", code("05_robinson.R", "^set\\.seed\\((\\d+)\\)"))
  put("mc_samples_curse", CU$draws); put("mc_seed_curse", code("06_curse.R", "^set\\.seed\\((\\d+)\\)"))

  nums
}
