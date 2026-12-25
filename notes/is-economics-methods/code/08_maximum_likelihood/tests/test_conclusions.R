# ------------------------------------------------------------------
# tests/test_conclusions.R -- the teaching conclusions of chapter 8.
# Run from the chapter code directory after 01 to 05 (tests/run_tests.R does this).
# The source() line lets the file run on its own.
# ------------------------------------------------------------------
source("../../tools/R/chapter_kit.R")
tr <- readRDS("truth.rds"); c1 <- readRDS("res_cens.rds"); c2 <- readRDS("res_qmle.rds")
c3 <- readRDS("res_grouped.rds"); c4 <- readRDS("res_twostep.rds")
stopifnot(!covers(c1$ols_observed$ci, tr$C1$beta), covers(c1$mle$ci, tr$C1$beta))           # under censoring naive OLS misses the truth and the MLE covers it
stopifnot(abs(c1$se_hess / c1$se_opg - 1) < 0.10, abs(c2$se_hess / c2$se_opg - 1) > 0.30)      # A = B under correct specification; the two differ under misspecification
# one sample's 95% interval misses kappa_* in 5% of samples, so the coverage claim is tested on the Monte Carlo
stopifnot(c2$mc$cover_model <= 0.88, c2$mc$cover_sandwich >= 0.93, abs(c2$mc$mean_est - tr$C2$pseudo) < 0.003)  # from at least 1,000 replications (checked below)
stopifnot(max(abs(c1$trinity$W - c1$trinity$LR), abs(c1$trinity$LM - c1$trinity$LR)) < 0.10 * c1$trinity$LR)
stopifnot(max(abs(c3$cloglog_pooled - c3$grouped_mle)) < 1e-6)                               # pooled cloglog = grouped MLE
stopifnot(c4$se_corrected >= c4$se_naive, covers(c4$corrected$ci, tr$C4$beta))
# the Monte Carlo has at least 1,000 replications
stopifnot(c2$mc$R >= 1000)
