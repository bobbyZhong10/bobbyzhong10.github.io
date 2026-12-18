# ------------------------------------------------------------------
# tests/test_disc_fns.R -- the functions of disc_fns.R (Task 38, block V5: statistical discrimination,
# calibration and error rates). Run from the chapter code directory (tests/run_tests.R does this).
# Every closed form is checked against an independent computation (numerical integration or a direct
# enumeration of the joint table of score and outcome), on parameters chosen here, not on the stored results.
# ------------------------------------------------------------------
source("disc_fns.R")

## ---- (a) signal extraction: wage = E[ability | score, group] ----------------------------------------------
# the weight on the score is the reliability var(ability) / (var(ability) + var(noise)): in (0, 1), falls with noise
stopifnot(abs(signal_weight(600, 600) - 0.5) < 1e-15,
          signal_weight(600, 400) > signal_weight(600, 600), signal_weight(600, 600) > signal_weight(600, 900),
          signal_weight(600, 900) > 0, signal_weight(600, 400) < 1)
# closed form against numerical Bayes (integrate the prior times the likelihood) at several scores and parameters
for (par in list(c(4000, 600, 600), c(3700, 600, 600), c(4000, 600, 400), c(4000, 600, 900), c(10, 2, 5))) {
  sc <- par[1] + par[2] * c(-2.5, -1, 0, 0.7, 2)
  num <- vapply(sc, function(t) posterior_wage_numeric(t, par[1], par[2], par[3]), numeric(1))
  stopifnot(max(abs(posterior_wage(sc, par[1], par[2], par[3]) - num)) < 1e-6 * max(1, par[1]))
}
# same prior and same precision: the two groups' wage functions coincide (the brief's first assertion)
sc <- seq(2500, 5500, by = 250)
PA <- list(mean = 4000, sd_ability = 600, sd_noise = 600); PB <- list(mean = 4000, sd_ability = 600, sd_noise = 600)
stopifnot(max(abs(group_wage(sc, PA) - group_wage(sc, PB))) == 0,
          max(abs(vapply(sc[c(1, 7, 13)], function(t) posterior_wage_numeric(t, 4000, 600, 600), numeric(1)) -
                  group_wage(sc[c(1, 7, 13)], PB))) < 1e-6 * 4000)
# mean channel: the wage gap at a common score has the sign of the prior-mean gap, and equals (1 - weight) * gap
for (d in c(-300, 300)) {
  gap <- posterior_wage(sc, 4000, 600, 600) - posterior_wage(sc, 4000 - d, 600, 600)
  stopifnot(all(sign(gap) == sign(d)), max(abs(gap - (1 - signal_weight(600, 600)) * d)) < 1e-9)
}
# precision channel: the noisier group's wage is flatter in the score; by true ability, its average wage is lower
# above the common mean, higher below, equal at the mean
stopifnot(diff(posterior_wage(c(0, 1), 4000, 600, 900)) < diff(posterior_wage(c(0, 1), 4000, 600, 400)))
th <- c(3000, 3500, 4000, 4500, 5000)
dA <- mean_wage_at_ability(th, 4000, 600, 400); dB <- mean_wage_at_ability(th, 4000, 600, 900)
stopifnot(all(dB[th > 4000] < dA[th > 4000]), all(dB[th < 4000] > dA[th < 4000]), abs(dB[3] - dA[3]) < 1e-9)
# the average wage at a given ability against numerical integration over the noise
for (sn in c(400, 900)) {
  num <- vapply(th, function(a) mean_wage_at_ability_numeric(a, 4000, 600, sn), numeric(1))
  stopifnot(max(abs(mean_wage_at_ability(th, 4000, 600, sn) - num)) < 1e-6)
}
# the average wage in an ability band (truncated-normal mean) against a double numerical integral
for (b in list(c(4000, Inf), c(-Inf, 4000), c(3500, 4800))) for (sn in c(400, 900)) {
  cf <- mean_wage_in_band(b[1], b[2], 4000, 600, sn)
  stopifnot(abs(cf - mean_wage_in_band_numeric(b[1], b[2], 4000, 600, sn)) < 1e-5)
}
# within each group the employer breaks even on average: the average wage over all abilities is the prior mean
stopifnot(abs(mean_wage_in_band(-Inf, Inf, 4000, 600, 900) - 4000) < 1e-9,
          abs(mean_wage_in_band(-Inf, Inf, 3700, 600, 400) - 3700) < 1e-9)

## ---- (b) calibration and error rates at a common threshold --------------------------------------------------
# a calibrated score: the probability of the good outcome among those with score r is r (by construction);
# error_rates enumerates the joint table (score, outcome) and reads the rates off it
er <- error_rates(c(0.2, 0.4, 0.6, 0.8), c(0.1, 0.2, 0.3, 0.4), threshold = 0.5)
stopifnot(abs(er$base_rate - 0.6) < 1e-15, abs(er$fpr - 0.5) < 1e-12, abs(er$fnr - 1/6) < 1e-12,
          abs(er$selected - 0.7) < 1e-12, abs(er$ppv - 0.5 / 0.7) < 1e-12)
# calibration read back from the joint table
stopifnot(max(abs(er$table$good / er$table$mass - er$table$score)) < 1e-12)
# an identity true for any classifier (Chouldechova's): FPR = pi / (1 - pi) * (1 - PPV) / PPV * (1 - FNR)
stopifnot(abs(er$fpr - er$base_rate / (1 - er$base_rate) * (1 - er$ppv) / er$ppv * (1 - er$fnr)) < 1e-12)
# the same score distribution in two groups: the same rates (no group difference to speak of)
e2 <- error_rates(c(0.2, 0.4, 0.6, 0.8), c(0.1, 0.2, 0.3, 0.4), threshold = 0.5)
stopifnot(identical(er[c("fpr", "fnr")], e2[c("fpr", "fnr")]))
# perfect prediction (scores 0 and 1 only): both error rates are zero, whatever the base rate
for (m in c(0.3, 0.6)) {
  ep <- error_rates(c(0, 1), c(1 - m, m), threshold = 0.5)
  stopifnot(ep$fpr == 0, ep$fnr == 0, abs(ep$base_rate - m) < 1e-15)
}
# balance (the score averages among the good and among the bad): under calibration
# E[r | good] = E[r^2] / pi and E[r | bad] = E[r (1 - r)] / (1 - pi)
stopifnot(abs(er$mean_score_good - sum(c(0.2, 0.4, 0.6, 0.8)^2 * c(0.1, 0.2, 0.3, 0.4)) / 0.6) < 1e-12,
          abs(er$mean_score_bad - sum(c(0.2, 0.4, 0.6, 0.8) * c(0.8, 0.6, 0.4, 0.2) * c(0.1, 0.2, 0.3, 0.4)) / 0.4) < 1e-12)
# calibrated_two_point builds a calibrated two-point score with given FPR, FNR and base rate; round trip
cx <- calibrated_two_point(fpr = 0.3, fnr = 0.3, base_rate = 0.6, threshold = 0.5)
ex <- error_rates(cx$score, cx$mass, threshold = 0.5)
stopifnot(abs(sum(cx$mass) - 1) < 1e-15, cx$score[1] < 0.5, cx$score[2] >= 0.5,
          abs(ex$fpr - 0.3) < 1e-12, abs(ex$fnr - 0.3) < 1e-12, abs(ex$base_rate - 0.6) < 1e-12)
# so the threshold statement is NOT general: a calibrated score with base rate 0.5 (scores 0.3, 0.7 equally
# likely) and this one with base rate 0.6 have the same FPR and the same FNR at threshold 0.5. What does hold
# under calibration with different base rates is that the PPV or the balance differs (checked here for this pair)
e5 <- error_rates(c(0.3, 0.7), c(0.5, 0.5), threshold = 0.5)
stopifnot(abs(e5$fpr - ex$fpr) < 1e-12, abs(e5$fnr - ex$fnr) < 1e-12, abs(e5$base_rate - ex$base_rate) > 0.05,
          abs(e5$ppv - ex$ppv) > 0.01,
          abs(e5$mean_score_good - ex$mean_score_good) > 0.01 || abs(e5$mean_score_bad - ex$mean_score_bad) > 0.01)
