# tests/test_conclusions.R
# The teaching conclusions of chapter 25 that rest on scripts 04 to 08, checked against the .rds
# files written by 04 to 08. Run from the code directory:  Rscript tests/test_conclusions.R
#
# Part 1 holds the main conclusions. "On the block where selection on observables holds, the
# lagged-outcome placebo covers 0" is a 95% event in a single sample, so the assertion sits on the
# Monte Carlo coverage of that interval (R = 2000, band 0.95 +/- 4 binomial standard deviations);
# the single-sample result is in numbers.json (fal_a_plac1_covers0) and not asserted. Every other
# Part 1 assertion is a single-sample statement whose margin the DGP puts at 7.8 standard
# deviations or more. Part 2 adds guards, further design-guaranteed statements and the launch
# example of Section 3.9; Part 3 the Monte Carlo assertions, whose thresholds follow from the DGP
# and the number of replicates and not from the results.
source("../../tools/R/chapter_kit.R")    # covers()
source("sens_fns.R")

## ---- Part 1: main conclusions -----------------------------------------------------
sm <- readRDS("res_sensemakr.rds"); bm <- readRDS("res_benchmarks.rds"); fa <- readRDS("res_falsification.rds")
lr <- readRDS("res_lee_rosenbaum.rds"); oc <- readRDS("res_oster_conley.rds"); tr <- readRDS("truth.rds")
stopifnot(abs(sm$rv - 0.287) < 5e-4, abs(sm$r2yd_x - sm$hand$r2yd_x) < 1e-10)                 # sensemakr agrees with the hand formulas
stopifnot(covers(lr$att$lee, tr$att$tau), covers(lr$att$manski, tr$att$tau),                    # the Lee and the Manski bounds both cover the truth
          diff(lr$att$lee) < diff(lr$att$manski))                                               # the Lee bounds are narrower than the Manski bounds
stopifnot(fa$mc$a$plac_I_cover >= 0.9305, fa$mc$a$plac_I_cover <= 0.9695)                       # selection on observables holds: the placebo covers 0 (MC)
stopifnot(!covers(fa$b$plac_I, 0))                                                              # in the variant where it fails, it does not
stopifnot(fa$mc$b$I_bias > 0, fa$mc$b$II_bias < 0,                                              # when the two biases have opposite signs,
          fa$b$II$est < tr$fal$tau, tr$fal$tau < fa$b$I$est)                                    # the truth lies between the two estimates
for (u in oc$iv$uci) if (u$range[1] <= 0 && u$range[2] >= 0)                                    # when the gamma range contains 0,
  stopifnot(u$lo <= oc$iv$tsls$lo, u$hi >= oc$iv$tsls$hi)                                       # the union interval contains the 2SLS interval
stopifnot(any(vapply(oc$iv$uci, function(u) u$range[1] <= 0 && u$range[2] >= 0, logical(1))))    # (the loop is not empty)

## ---- Part 2: guards and design-guaranteed statements ---------------------------------
num1 <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v)
# sensemakr against the hand formulas, all registered pieces
stopifnot(abs(sm$rv - sm$hand$rv) < 1e-10, abs(sm$rv_alpha - sm$hand$rv_alpha) < 1e-10,
          abs(sm$t - sm$hand$t) < 1e-10, sm$df == sm$hand$df, abs(sm$rv - readRDS("nova_results.rds")$rv) < 1e-12)
# the omitted-variable-bias identity on Nova: with the simulation's U, naive minus oracle equals the
# bias formula at U's own partial R2 values (an exact identity of least squares)
stopifnot(abs(tr$nova$bias_actual - bias_bound(tr$nova$r2yz, tr$nova$r2dz, sm$se, sm$df)) < 1e-10)
# benchmark bounds: sensemakr and hand agree; the 1x bound leaves a positive estimate (derived margin
# about 16 sd); the bound at the simulation's true multipliers is computed
stopifnot(isTRUE(all.equal(as.numeric(bm$bounds$kd), c(1, 2, 3))), bm$max_abs_diff < 1e-10, bm$bounds$adj_est[1] > 0,
          num1(bm$truek$adj_est), num1(bm$truek$kd), num1(bm$truek$ky))
# bootstrap of the merchants: the formulas on sums of products agree with sensemakr and with an lm()
# refit; counting the sampling error of x's strength widens every interval
bt <- bm$boot$table; ci <- qt(0.975, sm$df) * bm$bounds$adj_se
stopifnot(bm$boot$diff_sample < 1e-10, bm$boot$diff_refit < 1e-10, bm$boot$B == 100000L, all(bt$k == 1:3),
          all(bt$lo < bm$bounds$adj_est), all(bm$bounds$adj_est < bt$hi), all(bt$se > bm$bounds$adj_se), all(bt$hi - bt$lo > 2 * ci))
# launch example of Section 3.9, threshold 0.1: settled at 1x (lower end above it), not settled at 2x
# (estimate above it, lower end below it, upper end above it), no launch at 3x (whole interval below zero)
stopifnot(bt$lo[1] > 0.1, bm$bounds$adj_est[2] > 0.1, bt$lo[2] < 0.1, bt$lo[2] > 0, bt$hi[2] > 0.1, bt$hi[3] < 0)
# extreme scenario: with R2_Y~Z|D,X = 1 the estimate reaches zero at R2_D~Z|X = partial R2 of D with Y
stopifnot(abs(bm$extreme$r2dz_cross[bm$extreme$r2yz == 1] - sm$r2yd_x) < 1e-12)
# falsification block: the two variants share every draw except the assignment rule
fd <- readRDS("nova_falsification.rds")
stopifnot(identical(fd$a[c("x", "y_pre", "u_management", "v_demand")], fd$b[c("x", "y_pre", "u_management", "v_demand")]),
          setequal(unique(fd$a$group), c("adopter", "decliner", "not_offered")),
          all((fd$b$group == "adopter") == (fd$b$adopt == 1)))
stopifnot(!covers(fa$b$ctrldiff, 0))                                       # the two control groups disagree under B (27 sd)
# attrition block: monotone selection holds by construction, R_i(1) >= R_i(0) for every merchant
ad <- readRDS("nova_attrition.rds")$data
stopifnot(all(ad$R1 >= ad$R0), all(ad$retained == ifelse(ad$treat == 1, ad$R1, ad$R0)),
          all(is.na(ad$log_sales) == (ad$retained == 0)),
          abs(lr$att$p_trim - (lr$att$q1 - lr$att$q0) / lr$att$q1) < 1e-12, lr$att$q1 > lr$att$q0)
stopifnot(lr$att$im[["lo"]] <= lr$att$lee[["lo"]], lr$att$im[["hi"]] >= lr$att$lee[["hi"]],
          lr$att$set_ci[["lo"]] <= lr$att$im[["lo"]], lr$att$set_ci[["hi"]] >= lr$att$im[["hi"]])
# Rosenbaum: the sign test rejects no effect at gamma = 1; the breakdown gamma for the true effect
# is not above the one for zero (fewer positive differences after the shift)
ro <- lr$ros
stopifnot(ro$p_g1_log10 < log10(0.05), ro$gamma_bd_0 > 1, ro$gamma_bd_0 >= ro$gamma_bd_truth,
          abs(rosenbaum_p(ro$pairs$diff, ro$gamma_bd_0) - 0.05) < 1e-9,
          max(abs(ro$pairs$x_t - ro$pairs$x_c)) <= ro$caliper)
# Oster: the approximation's pair is consistent and the exact delta solves the cubic on Nova's numbers
o <- oc$ost
for (i in seq_len(nrow(o$table))) {
  stopifnot(abs(oster_beta(o$b0, o$r0, o$b1, o$r1, o$table$rmax[i], o$table$delta_bd[i])) < 1e-8,
            abs(oster_cubic(o$b1, o$table$delta_bd_exact[i], o$b0, o$r0, o$b1, o$r1, o$table$rmax[i], o$var_y, o$var_x, o$tau_x)) < 1e-10)
}
stopifnot(nrow(o$table) >= 2)                                              # at least two choices of R2max
# Conley: the union over a fine grid equals the union over the two end points
for (u in oc$iv$uci) stopifnot(abs(u$lo - u$lo_ends) < 1e-12, abs(u$hi - u$hi_ends) < 1e-12)

## ---- Part 3: Monte Carlo -------------------------------------------------------------
mf <- fa$mc; ml <- lr$att$mc; mi <- oc$iv$mc
stopifnot(mf$R == 2000L, ml$R == 1000L, mi$R == 1000L)
# falsification, variant A: every interval is exact under the DGP (normal homoskedastic errors
# independent of treatment and x), coverage 0.95 within 4 binomial sd
for (k in c("I_cover", "II_cover", "plac_I_cover", "plac_II_cover", "ctrldiff_cover"))
  stopifnot(mf$a[[k]] >= 0.9305, mf$a[[k]] <= 0.9695)
# variant B: the placebo rejects and the two controls bracket the truth in essentially every sample
stopifnot(mf$b$plac_I_reject >= 0.99, mf$b$bracket >= 0.99)
# attrition: the bounds cover the truth and Lee is narrower in essentially every sample; the
# complete-case interval misses the truth in most samples
stopifnot(ml$lee_cover >= 0.99, ml$manski_cover >= 0.99, ml$lee_narrower >= 0.99, ml$cc_cover <= 0.10)
# IV: the union over [0, 0.10], which contains the true direct effect, covers at the nominal rate or
# more; the 2SLS interval that assumes no direct effect covers in fewer than half the samples
stopifnot(mi$uci_010_cover >= 0.9224, mi$tsls_cover <= 0.50)

cat("test_conclusions: OK\n")
