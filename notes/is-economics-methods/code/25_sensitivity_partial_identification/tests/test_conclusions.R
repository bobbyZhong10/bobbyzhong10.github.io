# tests/test_conclusions.R
# The teaching conclusions of chapter 25 that rest on the new blocks, checked against the .rds
# files written by 04 to 08. Run from the code directory:  Rscript tests/test_conclusions.R
#
# Part 1 is the Task 39 brief's test. One change of place, made before the first run with the
# registered seeds and recorded in the report and in task-39-evidence/thresholds.md: "on the block
# where selection on observables holds, the lagged-outcome placebo covers 0" is a 95% event in a
# single sample, so the assertion sits on the Monte Carlo coverage of that interval (R = 2000,
# band 0.95 +/- 4 binomial standard deviations); the single-sample result is registered
# (fal_a_plac_I_covers0) and not asserted. Every other Part 1 assertion is a single-sample
# statement whose margin the DGP puts at 7.8 standard deviations or more (thresholds.md).
# Part 2 adds guards and further design-guaranteed statements; Part 3 the Monte Carlo
# assertions. Thresholds and directions were fixed in thresholds.md before the first run.
source("../../tools/R/chapter_kit.R")    # covers()
source("sens_fns.R")

## ---- Part 1: the brief ------------------------------------------------------------
sm <- readRDS("res_sensemakr.rds"); bm <- readRDS("res_benchmarks.rds"); fa <- readRDS("res_falsification.rds")
lr <- readRDS("res_lee_rosenbaum.rds"); oc <- readRDS("res_oster_conley.rds"); tr <- readRDS("truth23.rds")
stopifnot(abs(sm$rv - 0.287) < 5e-4, abs(sm$r2yd_x - sm$hand$r2yd_x) < 1e-10)                 # 设计 5.7 节的对账
stopifnot(covers(lr$att$lee, tr$att$tau), covers(lr$att$manski, tr$att$tau),                    # Lee 界与 Manski 界都覆盖真值
          diff(lr$att$lee) < diff(lr$att$manski))                                               # Lee 界窄于 Manski 界
stopifnot(fa$mc$a$plac_I_cover >= 0.9305, fa$mc$a$plac_I_cover <= 0.9695)                       # 选择可观测成立：placebo 覆盖 0（MC）
stopifnot(!covers(fa$b$plac_I, 0))                                                              # 不成立的变体上不覆盖
stopifnot(fa$mc$b$I_bias > 0, fa$mc$b$II_bias < 0,                                              # 两个偏差方向相反时
          fa$b$II$est < tr$fal$tau, tr$fal$tau < fa$b$I$est)                                    # 真值落在两个估计之间
for (u in oc$iv$uci) if (u$range[1] <= 0 && u$range[2] >= 0)                                    # γ 区间含 0 时
  stopifnot(u$lo <= oc$iv$tsls$lo, u$hi >= oc$iv$tsls$hi)                                       # 并集区间包含 2SLS 区间
stopifnot(any(vapply(oc$iv$uci, function(u) u$range[1] <= 0 && u$range[2] >= 0, logical(1))))    # (the loop is not empty)

## ---- Part 2: guards and design-guaranteed statements ---------------------------------
num1 <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v)
# sensemakr against the hand formulas, all registered pieces (tolerance of the brief)
stopifnot(abs(sm$rv - sm$hand$rv) < 1e-10, abs(sm$rv_alpha - sm$hand$rv_alpha) < 1e-10,
          abs(sm$t - sm$hand$t) < 1e-10, sm$df == sm$hand$df, abs(sm$rv - readRDS("nova_results.rds")$rv) < 1e-12)
# the omitted-variable-bias identity on Nova: with the simulation's U, naive minus oracle equals the
# bias formula at U's own partial R2 values (an exact identity of least squares)
stopifnot(abs(tr$nova$bias_actual - bias_bound(tr$nova$r2yz, tr$nova$r2dz, sm$se, sm$df)) < 1e-10)
# benchmark bounds: sensemakr and hand agree; the 1x bound leaves a positive estimate (derived margin
# about 16 sd); the bound at the simulation's true multipliers is computed
stopifnot(isTRUE(all.equal(as.numeric(bm$bounds$kd), c(1, 2, 3))), bm$max_abs_diff < 1e-10, bm$bounds$adj_est[1] > 0,
          num1(bm$truek$adj_est), num1(bm$truek$kd), num1(bm$truek$ky))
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

## ---- Part 3: Monte Carlo (thresholds in thresholds.md) -------------------------------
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
