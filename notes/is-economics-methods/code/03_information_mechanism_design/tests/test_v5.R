# ------------------------------------------------------------------
# tests/test_v5.R -- conclusions of block V5 (08_discrimination.R -> res_v5.rds). Directions and margins were
# fixed from the model before the first registered run ($PP/task-38-evidence/thresholds.md).
# Run from the chapter code directory (tests/run_tests.R does this).
# ------------------------------------------------------------------
source("disc_fns.R")
v5 <- readRDS("res_v5.rds")
P <- v5$params

## ---- the brief's assertions ---------------------------------------------------------------------------------
# (a) same prior and same precision: the two groups' wage functions coincide
stopifnot(P$wage$base$A$mean == P$wage$base$B$mean, P$wage$base$A$sd_noise == P$wage$base$B$sd_noise,
          v5$base$max_abs_gap < 1e-12)
# (a) mean channel: at every common score the wage gap A - B has the sign of the prior-mean gap A - B
dmean <- P$wage$mean$A$mean - P$wage$mean$B$mean
stopifnot(dmean != 0, all(sign(v5$mean$gap) == sign(dmean)))
# (a) precision channel (common prior mean; B's score is the noisier): B's wage is flatter in the score; by true
# ability, B's average wage is lower above the common mean and higher below it
m <- P$wage$prec$A$mean; ab <- P$wage$abilities
stopifnot(P$wage$prec$A$mean == P$wage$prec$B$mean, P$wage$prec$B$sd_noise > P$wage$prec$A$sd_noise,
          v5$prec$slope_B < v5$prec$slope_A,
          any(ab > m), all(v5$prec$ability_wage_B[ab > m] < v5$prec$ability_wage_A[ab > m]),
          any(ab < m), all(v5$prec$ability_wage_B[ab < m] > v5$prec$ability_wage_A[ab < m]),
          v5$prec$band_above_B < v5$prec$band_above_A, v5$prec$band_below_B > v5$prec$band_below_A)
# (b) different base rates, scores calibrated within each group, one threshold: in this example the false
# positive rates differ AND the false negative rates differ (an example, not a statement about every score: see
# the counterexample below). Direction from the model: A's score distribution dominates B's in likelihood ratio,
# so A, the group with the higher base rate, has the higher FPR and the lower FNR; margin 0.1 (thresholds.md)
cA <- v5$calib$A; cB <- v5$calib$B
stopifnot(abs(cA$base_rate - cB$base_rate) > 0.05,
          max(abs(cA$table$good / cA$table$mass - cA$table$score)) < 1e-12,
          max(abs(cB$table$good / cB$table$mass - cB$table$score)) < 1e-12,
          cA$fpr - cB$fpr > 0.1, cB$fnr - cA$fnr > 0.1)

## ---- added tests (Task 38 implementer) ----------------------------------------------------------------------
# the stored results are what disc_fns.R gives on the stored parameters (recomputed, not read back)
sc <- P$wage$scores
for (k in c("base", "mean", "prec")) for (g in c("A", "B"))
  stopifnot(max(abs(v5[[k]][[paste0("wage_", g)]] - group_wage(sc, P$wage[[k]][[g]]))) < 1e-9)
stopifnot(max(abs(v5$prec$ability_wage_A - do.call(mean_wage_at_ability, c(list(ab), unname(P$wage$prec$A))))) < 1e-9,
          max(abs(v5$prec$ability_wage_B - do.call(mean_wage_at_ability, c(list(ab), unname(P$wage$prec$B))))) < 1e-9)
# mean channel: the gap is the same at every score, (1 - weight) times the mean gap
stopifnot(max(abs(v5$mean$gap - (1 - v5$mean$weight) * dmean)) < 1e-9)
# precision channel: the two wage lines cross at the common prior mean; the band means against the integrals
stopifnot(abs(v5$prec$crossing_score - m) < 1e-9, v5$checks$max_err_posterior < 1e-6,
          v5$checks$max_err_ability < 1e-6, v5$checks$max_err_band < 1e-5)
# within each group the employer breaks even on average: the precision channel creates no average gap
stopifnot(abs(v5$prec$group_mean_wage_A - m) < 1e-9, abs(v5$prec$group_mean_wage_B - m) < 1e-9)
# calibration: the stored rates are error_rates() on the stored distributions; Chouldechova's identity per group
stopifnot(abs(cA$fpr - error_rates(P$calib$score, P$calib$mass_A, P$calib$threshold)$fpr) < 1e-12,
          abs(cB$fnr - error_rates(P$calib$score, P$calib$mass_B, P$calib$threshold)$fnr) < 1e-12)
for (e in list(cA, cB))
  stopifnot(abs(e$fpr - e$base_rate / (1 - e$base_rate) * (1 - e$ppv) / e$ppv * (1 - e$fnr)) < 1e-12)
# balance fails in this example in both classes (Kleinberg, Mullainathan and Raghavan's quantities)
stopifnot(abs(cA$mean_score_good - cB$mean_score_good) > 0.01, abs(cA$mean_score_bad - cB$mean_score_bad) > 0.01)
# the counterexample: a different calibrated score for a group with B's base rate has exactly A's FPR and FNR
# at the same threshold, so "both rates cannot be equal" is a property of the example, not of every score
cx <- v5$calib$counter
stopifnot(abs(cx$rates$base_rate - cB$base_rate) < 1e-12, abs(cx$rates$fpr - cA$fpr) < 1e-12,
          abs(cx$rates$fnr - cA$fnr) < 1e-12, max(abs(cx$rates$table$good / cx$rates$table$mass - cx$score)) < 1e-12,
          abs(cx$rates$ppv - cA$ppv) > 0.01)
