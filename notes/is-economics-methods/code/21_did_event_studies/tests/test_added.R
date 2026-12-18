# tests/test_added.R
# Conclusions of the Task 29 blocks. Thresholds were fixed before the first registered run in
# sdd_causal/task-29-evidence/thresholds.md (A1 to A8 there; the comments below name them).
# Run from the code directory:  Rscript tests/test_added.R
# Seeds: none (reads the .rds files written by 10 to 12).
source("../../tools/R/chapter_kit.R")
source("added_fns.R")
p  <- readRDS("dgp_params.rds"); tr <- readRDS("truth.rds"); t2 <- readRDS("truth19_added.rds")
pc <- readRDS("res_placebo_cg.rds"); pe <- readRDS("res_pretrend_equiv.rds"); pm <- readRDS("res_panelmatch.rds")

## A1: the CS interval for the placebo outcome covers 0 ------------------------------------------------
stopifnot(t2$pl_true == 0, covers(pc$pl, 0))

## A2: never-treated and not-yet-treated controls both cover the true simple ATT ------------------------
stopifnot(pc$truth == tr$true_att_simple, covers(pc$cg_nyt, tr$true_att_simple), covers(pc$cg_nev, tr$true_att_simple))

## A3: long = cumulated short, every cohort and pre-period, same sample, same (never-treated) controls -----
stopifnot(nrow(pe$ls$cmp) == sum(p$cohort_g - 1), pe$ls$control_group == "nevertreated",
          max(abs(pe$ls$cmp$diff)) < 1e-8, pe$ls$identity_maxdiff == max(abs(pe$ls$cmp$diff)))

## A4: the equivalence test's computation; the margin comes from the DGP constants alone --------------------
eq <- pe$eq$test
stopifnot(abs(eq$p - max(c(eq$p_upper, eq$p_lower))) < 1e-15, eq$reject_nonequiv == (eq$p < 0.05),
          eq$alpha == 0.05, pe$eq$margin == eq_margin(p), eq$margin == pe$eq$margin,
          identical(as.integer(pe$eq$e), -12:-2), length(pe$eq$beta) == 11L)
for (f in list(eq_margin, expected_cohort_att)) {
  stopifnot(identical(names(formals(f)), "p"),
            !grepl("readRDS|readLines|read\\.|read_|\\bload\\(|\\bfile\\(|\\bscan\\(|\\.rds|\\.csv|kestrel|fread",
                   paste(deparse(f), collapse = "\n")))
}
# recomputing the test from the stored coefficients gives the stored result
re <- equiv_tost(pe$eq$beta, pe$eq$V, pe$eq$margin)
stopifnot(abs(re$p - eq$p) < 1e-15, re$reject_nonequiv == eq$reject_nonequiv)

## A5' (fix round 1; replaces A5, whose interval was the package's block bootstrap): the city-cluster
## bootstrap interval of the PanelMatch pooled ATT covers its own estimand; matched controls untreated in the
## lead window. The package's own interval stays registered as a result and is not asserted.
stopifnot(covers(pm$pm$cluster, pm$pm$truth_pooled), pm$pm$controls_tau_max_abs == 0,
          abs(pm$pm$truth_pooled - mean(pm$pm$leads$truth)) < 1e-15,
          abs(pm$pm$pooled$est - mean(pm$pm$leads$est)) < 1e-12)
# the hand-written estimator is PanelMatch's point estimator (per lead and pooled), and the cluster
# bootstrap is centred on it
ka <- readRDS("kestrel_added.rds")
pp <- pm_point(ka)
stopifnot(max(abs(pp$leads - pm$pm$leads$est)) < 1e-12, abs(pp$pooled - pm$pm$pooled$est) < 1e-12,
          abs(pm$pm$cluster$est - pm$pm$pooled$est) < 1e-15,
          abs(pm$pm$if_mean$est - pm$pm$pooled$est) < 1e-12)
# every package SE method is registered on the registered sample
stopifnot(nrow(pm$pm$cond) == 6L, nrow(pm$pm$uncond) == 6L, all(pm$pm$cond$se > 0), all(pm$pm$uncond$se > 0))

## A6: two weighting targets differ by more than w_min; each estimate covers its own target ---------------
w_min <- 0.1 * tr$true_att_simple
stopifnot(pm$wt$truth_unit == tr$true_att_simple, pm$wt$truth_pop - pm$wt$truth_unit > w_min,
          covers(pm$wt$unit, pm$wt$truth_unit), covers(pm$wt$pop, pm$wt$truth_pop))

## A7: at the boundary of H0 the equivalence test does not over-reject -------------------------------------
mc <- pe$mc
stopifnot(mc$R == 300L, mc$rate_bound <= 0.05 + 2 * mc$rate_bound_mcse)

## A8: the violation scenario sits exactly at the margin; parallel trends give exact zeros ------------------
stopifnot(abs(pe$margin$nf_max_at_star - pe$eq$margin) < 1e-10, pe$margin$nf_max_pt < 1e-12)

## A9 (fix round 1): the cluster-bootstrap SE is within a factor 1.5 of the Monte Carlo sampling sd -------
mp <- pm$mc
stopifnot(mp$R == 200L, length(unique(mp$reps$r)) == 200L,
          pm$pm$cluster$se >= mp$sd_err_pooled / 1.5, pm$pm$cluster$se <= 1.5 * mp$sd_err_pooled)

## A10 (fix round 1): placebo rejection rates over the same 200 replications ------------------------------
stopifnot(abs(mp$pl_cover_valid - 0.95) <= 3 * sqrt(0.95 * 0.05 / 200), mp$pl_excl_viol >= 0.90)

## the generator of 10 as a function reproduces kestrel_added.rds -------------------------------------------
kp <- readRDS("kestrel_panel.rds")
set.seed(193001)
ka2 <- add_placebo_pop(kp, p, cohort_slopes(t2$s_star))
stopifnot(isTRUE(all.equal(ka2$y_pl, ka$y_pl, tolerance = 0)), isTRUE(all.equal(ka2$y_pl_viol, ka$y_pl_viol, tolerance = 0)),
          isTRUE(all.equal(ka2$pop, ka$pop, tolerance = 0)))

## smallest margin at which equivalence is declared on this sample ---------------------------------------
m0 <- eq_min_margin(pe$eq$beta, pe$eq$V)
stopifnot(isTRUE(equiv_tost(pe$eq$beta, pe$eq$V, m0 + 1e-9)$reject_nonequiv),
          isFALSE(equiv_tost(pe$eq$beta, pe$eq$V, m0 - 1e-9)$reject_nonequiv))

cat("test_added: OK\n")
