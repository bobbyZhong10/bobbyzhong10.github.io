# tests/test_added.R
# The conclusions of the two-measures block, checked against res_two_measures.rds written by
# 04_two_measures.R. Thresholds were fixed before the first registered run (thresholds.md).
# Run from the code directory:  Rscript tests/test_added.R
source("../../tools/R/chapter_kit.R")
r <- readRDS("res_two_measures.rds")
N <- r$n; ratio_min <- 8

# ---- the brief ------------------------------------------------------------------
stopifnot(covers(r$iv, r$truth))                                   # the instrument recovers the slope
stopifnot(abs(r$ols$est - r$lambda * r$truth) < 3 * r$ols$se)      # OLS converges to lambda * beta
stopifnot(!covers(r$ols, r$truth))                                 # and misses the truth
stopifnot(!covers(r$iv_corr, r$truth))                             # correlated errors: the instrument fails

# ---- visibility of the last two (designed |beta (1 - lambda)| / se above ratio_min) ----
stopifnot(abs(r$truth * (1 - r$lambda)) / r$ols$se > ratio_min,
          abs(r$truth - r$plim$iv_corr) / r$iv_corr$se > ratio_min)

# ---- where the estimates go -------------------------------------------------------
stopifnot(abs(r$iv_corr$est - r$plim$iv_corr) < 3 * r$iv_corr$se,   # towards the derived probability limit
          abs(r$plim$iv_corr - r$truth) < abs(r$plim$ols - r$truth))   # still less biased than OLS here
stopifnot(abs(r$lambda_hat$est - r$lambda) < 3 * r$lambda_hat$se, r$lambda_hat$se > 0)
stopifnot(abs(r$err$cor_indep) < 3 / sqrt(N), abs(r$err$cor_corr - r$params$rho) < 3 / sqrt(N))

# ---- first stage ------------------------------------------------------------------
stopifnot(r$fs$F > 1000, abs(r$fs$cor - r$fs$cor_dgp) < 3 / sqrt(N))

# ---- Monte Carlo (what the estimator does, not what one draw did) ---------------------
mc <- r$mc
stopifnot(mc$R >= 500)
stopifnot(abs(mc$ols$mean - r$plim$ols) < 3 * mc$ols$mcse,
          abs(mc$iv$mean - r$truth) < 3 * mc$iv$mcse,
          abs(mc$iv_corr$mean - r$plim$iv_corr) < 3 * mc$iv_corr$mcse)
stopifnot(abs(mc$iv$cover - 0.95) < 3 * sqrt(0.95 * 0.05 / mc$R),
          mc$ols$cover <= 0.01, mc$iv_corr$cover <= 0.05)
stopifnot(abs(mc$lambda_hat$se_mean / mc$lambda_hat$sd - 1) < 0.10)
cat("test_added: OK\n")
