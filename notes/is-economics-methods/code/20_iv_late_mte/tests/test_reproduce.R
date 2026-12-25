# tests/test_reproduce.R
# The numbers of scripts 01 to 05, read from the stored meridian_data.rds, res_ols.rds, res_iv.rds,
# res_mte.rds and res_weak.rds, against the values printed in the chapter (difference < 5e-4 for three
# printed decimals; half a unit of the last printed digit otherwise). The three adoption shares
# that no script stores (42.2 %, 88.8 %, 11.2 %) are recomputed from meridian_data.rds with the
# expression of the chapter (E[D | Z = 0], E[D | Z = 1], 1 - E[D | Z = 1]).
# Run from the code directory:  Rscript tests/test_reproduce.R
d <- readRDS("meridian_data.rds"); iv <- readRDS("res_iv.rds"); ols <- readRDS("res_ols.rds"); mte <- readRDS("res_mte.rds")
wk <- readRDS("res_weak.rds")
tr <- d$truth; pr <- d$params; x <- d$dat
near <- function(v, printed, tol = 5e-4) abs(unname(v) - printed) < tol
stopifnot(near(tr$LATE, 0.784), near(tr$ATE, 2.018), near(tr$ATT, 3.056))            # true estimands
stopifnot(near(iv$b_2sls, 0.792), near(iv$se_2sls, 0.247),                            # 2SLS
          near(iv$wald, 0.792), near(iv$wald_se, 0.247),                                # Wald
          near(iv$fs_coef, 0.466), near(iv$fs_se, 0.005),                               # first stage
          near(iv$itt, 0.369), near(iv$itt_se, 0.117))                                  # ITT
stopifnot(near(iv$F_iid, 9483, 0.5), near(iv$eff_F, 9486, 0.5))                       # first-stage F, effective F
stopifnot(near(ols$b_ols, 12.104), near(ols$se_ols, 0.102), near(ols$b_adj, 5.285), near(ols$se_adj, 0.063),
          near(ols$sel_bias, 9.048))
stopifnot(near(pr$always_share, 0.421), near(pr$complier_share, 0.464), near(pr$never_share, 0.115))
stopifnot(near(ols$b_adj - tr$ATT, 2.230), near(iv$b_2sls - tr$LATE, 0.008), near(mte$mte_a_slope, -7.098))
stopifnot(near(1 - pr$rho_wu^2, 0.51), near(pr$t0 / pr$t1, 0.75))
stopifnot(near(tr$LATE - tr$ATE, -1.234), near(iv$w_complier, -0.299), near(iv$w_complier_oracle, -0.296),
          near(iv$w_all, 0.006))                                                      # who the compliers are
# continuous instrument: the two estimated MTE lines and the oracle ATT
stopifnot(near(mte$mte_a_int, 5.661), near(mte$mte_a_slope_se, 1.346), near(mte$cf_t0, 6.135), near(mte$cf_t1, 8.184),
          near(mte$cf_ate_se, 0.079), near(mte$att_oracle_cont, 2.922))
# weak design: the single sample, the Anderson-Rubin set (two rays), the 1,000 redraws
stopifnot(near(wk$fs_w_coef, 0.011), near(wk$F_w_iid, 3.77, 5e-3), near(wk$F_w_hc, 3.77, 5e-3),
          near(wk$b_w, 2.817), near(wk$se_w, 9.480), near(wk$ci_w[[1]], -15.764), near(wk$ci_w[[2]], 21.398),
          near(wk$b_ols_w, 15.9, 5e-2), near(wk$LATE_weak, 2.59, 5e-3))
stopifnot(identical(dim(wk$ar_ci), c(2L, 2L)), wk$ar_ci[1, 1] == -Inf, wk$ar_ci[2, 2] == Inf,
          near(wk$ar_ci[1, 2], 15.870), near(wk$ar_ci[2, 1], 1317.636))
stopifnot(near(wk$mc_median, 3.382), near(wk$mc_median_se, 0.36, 5e-3), near(wk$mc_mean, 29.133),
          near(wk$mc_cov, 0.931), near(wk$mc_cov_se, 0.008))
# recomputed adoption shares (printed as one-decimal percentages)
stopifnot(near(100 * mean(x$D[x$Z == 0]), 42.2, 0.05), near(100 * mean(x$D[x$Z == 1]), 88.8, 0.05),
          near(100 * (1 - mean(x$D[x$Z == 1])), 11.2, 0.05))
cat("test_reproduce: OK\n")
