# tests/test_added.R
# The conclusions of the chapter 20 added blocks, checked against the result files written by
# 08_cov_iv.R, 09_ineq_test.R, 10_diagnostics.R and 11_shiftshare.R. Run from the code
# directory:  Rscript tests/test_added.R
# p_min: the power the inequality test must reach at the violation delta = -3 (200 replications).
# b_min: the least bias of the IV under non-random exposure, in Monte Carlo standard errors.
source("../../tools/R/chapter_kit.R")
c <- readRDS("res_cov_iv.rds"); t <- readRDS("truth_added.rds")
i <- readRDS("res_ineq.rds");   g <- readRDS("res_diag.rds");  s <- readRDS("res_shiftshare.rds")
p_min <- 0.8; b_min <- 5

## ==== the main conclusion of each block ====================================================
# saturated 2SLS equals the sat2sls_weights average of the cell Wald ratios (sample identity)
stopifnot(abs(c$sat$est - sum(c$weights$sat_w * c$cells$wald)) < 1e-8)
# with the covariate entering linearly, the population value is not any convex average of the cell LATEs
stopifnot(!(c$unsat_pop >= min(c$cells$late_true) && c$unsat_pop <= max(c$cells$late_true)))
# kappa-weighted complier mean and saturated 2SLS each cover their own target
stopifnot(covers(c$kappa, t$late), covers(c$sat, t$late_sat_weighted))
# inequality test: size under the valid DGP, power under the violation DGP
stopifnot(i$mc$valid_rate <= 0.05 + 2 * i$mc$valid_mcse, i$mc$viol_rate >= p_min)
# randomised encouragement: the instrument is balanced on the pre-treatment covariate, firm size (data of 01_dgp.R)
stopifnot(g$balance$p_joint > 0.05)
# shift-share (bounds relative to beta and to the non-random-exposure bias, not in mcse of the truth: a consistent
# IV estimator is biased in finite samples): as-good-as-random shocks and the recentred instrument land within 5 % of
# beta and within a tenth of the non-random-exposure bias; non-random exposure is biased by at least b_min mcse
near_truth <- function(x, nr) abs(x$mean - x$truth) <= 0.05 * abs(x$truth) && abs(x$mean - x$truth) <= 0.1 * abs(nr$bias)
stopifnot(near_truth(s$exo, s$nonrandom), near_truth(s$recentered, s$nonrandom),
          abs(s$nonrandom$mean - s$nonrandom$truth) > b_min * s$nonrandom$mcse)

## ==== block 08: mechanisms true by construction =============================================
stopifnot(c$defiers == 0, all(c$cells$fs > 0), all(c$cells$fs_F > 100))         # monotone, strong in every cell
stopifnot(abs(t$unsat_pop - c$unsat_pop) < 1e-12,
          abs(c$decomp_pop$beta - (sum(c$decomp_pop$omega * c$cells$late_true) + c$decomp_pop$B)) < 1e-10,
          abs(c$decomp_sample$beta - c$unsat$est) < 1e-8)                         # decompositions reproduce the estimates
stopifnot(abs(sum(c$weights$net_level_pop)) < 1e-12, any(abs(c$weights$net_level_pop) > 0.1))  # cross-cell level weights
stopifnot(abs(c$unsat$est - c$unsat_pop) < 3 * c$unsat$se,                    # the estimate goes to its own limit
          abs(c$dummies$est - t$late_dummies_weighted) < 3 * c$dummies$se)
stopifnot(abs(c$dummies$est - sum(c$weights$dummies_w * c$cells$wald)) < 1e-8,
          all(c$weights$dummies_w > 0), all(c$weights$sat_w > 0))              # convex when x is saturated
stopifnot(abs(c$kappa$est - sum(c$cells$n * c$cells$rf) / sum(c$cells$n * c$cells$fs)) < 1e-10)
stopifnot(max(abs(c$fixest_check)) < 1e-6)                                      # own 2SLS against fixest

## ==== block 09 =================================================================================
stopifnot(i$params$n_bins == 10, i$params$B == 999, i$mc$R == 200)
stopifnot(all(c(i$valid$p, i$viol$p, i$valid$p_seeds, i$viol$p_seeds) > 0),
          all(c(i$valid$p, i$viol$p, i$valid$p_seeds, i$viol$p_seeds) <= 1))
stopifnot(i$valid$defiers == 0, i$valid$z_in_y == 0)                           # valid DGP: no defiers, no direct Z term
stopifnot(abs(i$mc$valid_mcse - sqrt(i$mc$valid_rate * (1 - i$mc$valid_rate) / i$mc$R)) < 1e-12)

## ==== block 10 =================================================================================
stopifnot(abs(g$F$iid / g$legacy_F_iid - 1) < 1e-8, abs(g$F$hc1 / g$legacy_eff_F - 1) < 1e-8)   # reproduces res_iv.rds
stopifnot(sum(g$fs_rf$n) == 30000L, nrow(g$fs_rf) == 5L)
stopifnot(abs(g$visual_iv$slope - g$visual_iv$sat2sls) < 1e-8)                 # visual-IV slope = saturated 2SLS

## ==== block 11 =================================================================================
stopifnot(s$params$R == 500, length(s$params$M) == 2)
stopifnot(near_truth(s$recentered_small, s$nonrandom))                           # M = 100 re-draws
stopifnot(s$r2000$R == 2000L, near_truth(s$r2000$exo, s$r2000$nonrandom), near_truth(s$r2000$recentered, s$r2000$nonrandom),
          abs(s$r2000$nonrandom$bias) > b_min * s$r2000$nonrandom$mcse)
stopifnot(s$more_shocks$R == 500L, s$more_shocks$params$K == 4L * s$params$K)     # more shocks: size of the run only, no bound on its bias
stopifnot(max(s$shock_equiv_maxdiff, s$r2000$shock_equiv_maxdiff, s$more_shocks$shock_equiv_maxdiff) < 1e-8)  # BHJ Prop. 1
stopifnot(!is.null(s$exo$cover_shock), !is.null(s$recentered$cover_shock))

## ==== block 08 Monte Carlo: the mechanism holds across samples ====================
stopifnot(c$mc$R == 500L, !(c$mc$unsat$mean >= min(c$cells$late_true) && c$mc$unsat$mean <= max(c$cells$late_true)))
stopifnot(s$exo$truth == s$nonrandom$truth, s$nonrandom$truth == s$recentered$truth)
cat("test_added: OK\n")
