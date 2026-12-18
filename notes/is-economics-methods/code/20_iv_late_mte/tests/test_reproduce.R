# tests/test_reproduce.R
# The old chapter 20 numbers the new text will cite (causal_phase23_prep.md section 5), read from the
# stored meridian_data.rds, res_iv.rds, res_ols.rds and res_mte.rds, against the values printed in the
# chapter (difference < 5e-4; F statistics, printed as integers, within 0.5). The three adoption shares
# that no old script stores (42.2 %, 88.8 %, 11.2 %) are recomputed from meridian_data.rds with the
# expression of the chapter (E[D | Z = 0], E[D | Z = 1], 1 - E[D | Z = 1]).
# Run from the code directory:  Rscript tests/test_reproduce.R
d <- readRDS("meridian_data.rds"); iv <- readRDS("res_iv.rds"); ols <- readRDS("res_ols.rds"); mte <- readRDS("res_mte.rds")
tr <- d$truth; pr <- d$params; x <- d$dat
near <- function(v, printed, tol = 5e-4) abs(unname(v) - printed) < tol
stopifnot(near(tr$LATE, 0.784), near(tr$ATE, 2.018), near(tr$ATT, 3.056))            # true estimands
stopifnot(near(iv$b_2sls, 0.792), near(iv$se_2sls, 0.247),                            # 2SLS
          near(iv$wald, 0.792), near(iv$wald_se, 0.252),                                # Wald
          near(iv$fs_coef, 0.466), near(iv$fs_se, 0.005),                               # first stage
          near(iv$itt, 0.369), near(iv$itt_se, 0.117))                                  # ITT
stopifnot(near(iv$F_iid, 9483, 0.5), near(iv$eff_F, 9486, 0.5))                       # first-stage F, effective F
stopifnot(near(ols$b_ols, 12.104), near(ols$se_ols, 0.102), near(ols$b_adj, 5.285), near(ols$se_adj, 0.063),
          near(ols$sel_bias, 9.048))
stopifnot(near(pr$always_share, 0.421), near(pr$complier_share, 0.464), near(pr$never_share, 0.115))
stopifnot(near(ols$b_adj - tr$ATT, 2.230), near(iv$b_2sls - tr$LATE, 0.008), near(mte$mte_a_slope, -7.098))
stopifnot(near(1 - pr$rho_wu^2, 0.51), near(pr$t0 / pr$t1, 0.75))
# recomputed adoption shares (printed as one-decimal percentages)
stopifnot(near(100 * mean(x$D[x$Z == 0]), 42.2, 0.05), near(100 * mean(x$D[x$Z == 1]), 88.8, 0.05),
          near(100 * (1 - mean(x$D[x$Z == 1])), 11.2, 0.05))
cat("test_reproduce: OK\n")
