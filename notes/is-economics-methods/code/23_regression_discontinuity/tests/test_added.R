# tests/test_added.R
# Conclusions of the Task 32 additions to chapter 23, checked against res_placebo_cutoffs.rds
# (09_placebo_cutoffs.R), res_pred_outcome.rds (10_pred_outcome.R), the frozen numbers.json and
# aster_R1.rds. Run from the code directory:  Rscript tests/test_added.R
# Every threshold below was fixed in task-32-evidence/thresholds.md before the first registered run;
# none is changed to make a check pass. The constructed violations and the Monte Carlo rates are
# report-only (registered in numbers_added.json, not asserted), apart from the guards in Part 2.
source("added_fns.R")
nj <- jsonlite::read_json("numbers.json")
pcr <- readRDS("res_placebo_cutoffs.rds"); pr <- readRDS("res_pred_outcome.rds")
R1 <- readRDS("aster_R1.rds")

## ---- Part 1: the brief's assertions ------------------------------------------------------------------
# (1) placebo cutoffs: at most 2 of the robust 95% intervals exclude zero. With m independent tests at
#     level 0.05, P(Bin(m, 0.05) >= 3) is 0.0084 for m = 9 (0.0115 for m = 10): a false alarm is rare.
tab <- pcr$main$table
stopifnot(sum(tab$excl0) <= 2)
# (2) the true cutoff is still rejected (old keys of numbers.json; robust bias-corrected interval)
stopifnot(nj$r1_sharp_ci_rob_lo > 0, nj$r1_sharp_p_rob < 0.05)
# (3) the RD on the predicted outcome (aster_R1c.rds, full-sample fit) has a robust 95% interval covering 0
stopifnot(pr$main$rd$ci_lo <= 0, pr$main$rd$ci_hi >= 0)
# (4) binned_means returns as many bins as set, on each side, for both plot settings
for (nb in c(PLOT_NBINS_SMALL, PLOT_NBINS_LARGE)) {
  b <- binned_means(R1$dat$score, R1$dat$y_sharp, 80, nb)
  stopifnot(nrow(b) == 2L * nb, sum(b$side == "left") == nb, sum(b$side == "right") == nb)
}

## ---- Part 2: guards (keep Part 1 from passing vacuously) ---------------------------------------------
# the cutoffs are the rule's points on the R1 running variable with h = the old main bandwidth
stopifnot(identical(pcr$h_select, nj$r1_sharp_h), identical(tab$cutoff, placebo_cutoffs(R1$dat$score, 80, nj$r1_sharp_h)),
          nrow(tab) == PC_M_EXPECTED)
# each placebo fit used one side of the true cutoff only, and excl0 is the interval's decision
stopifnot(all(tab$x_max_used[tab$side == "left"] < 80), all(tab$x_min_used[tab$side == "right"] >= 80),
          identical(tab$excl0, as.integer(tab$ci_lo > 0 | tab$ci_hi < 0)), all(tab$ci_lo < tab$est_bc & tab$est_bc < tab$ci_hi),
          all(tab$n_left >= 20 & tab$n_right >= 20))
# Monte Carlo: every replication finished, the registered seeds were used, the rates are rates
mc <- pcr$mc
stopifnot(mc$R == MC_R, MC_R >= 200, identical(mc$seeds, MC_SEED0 + seq_len(MC_R)), mc$n_failed == 0L)
for (sc in c("valid", "v1", "v2")) {
  s <- mc[[sc]]
  stopifnot(s$any_holm <= s$any_raw, all(c(s$any_raw, s$any_holm, s$per_test) >= 0 & c(s$any_raw, s$any_holm, s$per_test) <= 1))
}
stopifnot(pr$mc$R == MC_R, identical(pr$mc$seeds, MC_SEED0 + seq_len(MC_R)), pr$mc$n_failed == 0L)
# the prediction model uses the two covariates only (no score, no treatment indicator)
stopifnot(identical(names(pr$main$coef), c("(Intercept)", "gmv_prev", "tenure")))
# the global-polynomial picture's apparent jump is the old key r1_poly4_est (same data, same model)
pj <- poly_jump(R1$dat$score, R1$dat$y_sharp, c = 80, p = PLOT_POLY_P)$jump
stopifnot(abs(pj - nj$r1_poly4_est) < 1e-10)

cat("test_added: OK\n")
