# ------------------------------------------------------------------
# disc_fns.R -- functions for block V5 of chapter 3 (new section 3.9: statistical discrimination; calibration
# and error rates). Sourced by 08_discrimination.R and the V5 tests. Base R (stats) only.
#
# Models (the code names; the prose task picks the printed letters under notation_additions.md 5.13: the score is
# not written s or y, a group index is not g or G, the noise variance is declared apart from K.3's sigma^2):
#   (a) Signal extraction (the normal model of statistical discrimination). In group k, ability theta is
#       N(mean_k, sd_ability^2); the employer sees score = theta + noise, noise N(0, sd_noise_k^2) independent of
#       theta, and the group. Competing employers pay expected ability:
#         wage_k(score) = E[theta | score, k] = (1 - weight_k) mean_k + weight_k score,
#         weight_k = sd_ability^2 / (sd_ability^2 + sd_noise_k^2)   (the reliability of the score)
#       Given true ability theta, the average wage is E[wage_k | theta] = (1 - weight_k) mean_k + weight_k theta;
#       over an ability band (lo, hi) it uses the truncated-normal mean of theta.
#       Each closed form has a *_numeric twin that integrates the densities with stats::integrate instead.
#   (b) Calibration and error rates. A score r with a discrete distribution (score, mass) is calibrated within
#       the group when P(good | r) = r; the base rate is sum(r mass). Rule: select iff r >= threshold.
#       FPR = P(selected | bad), FNR = P(not selected | good), PPV = P(good | selected); balance quantities
#       E[r | good], E[r | bad]. error_rates() builds the joint table (score, good, bad) and reads them off it.
#       calibrated_two_point() constructs a calibrated two-point score with a given FPR, FNR and base rate.
# Money is in USD a month.
# ------------------------------------------------------------------

## =================================================================
## (a) Signal extraction
## =================================================================

#' Weight of the score in the posterior mean (the score's reliability).
signal_weight <- function(sd_ability, sd_noise) sd_ability^2 / (sd_ability^2 + sd_noise^2)

#' Wage = E[ability | score] in a group with prior N(mean, sd_ability^2) and noise sd sd_noise (vectorised in score).
posterior_wage <- function(score, mean, sd_ability, sd_noise) {
  w <- signal_weight(sd_ability, sd_noise)
  (1 - w) * mean + w * score
}

#' The same wage from a group's parameter list (mean, sd_ability, sd_noise).
group_wage <- function(score, par) posterior_wage(score, par$mean, par$sd_ability, par$sd_noise)

#' Numerical Bayes: E[theta | score] = int theta f(score | theta) f(theta) / int f(score | theta) f(theta).
posterior_wage_numeric <- function(score, mean, sd_ability, sd_noise) {
  joint <- function(th) stats::dnorm(score, th, sd_noise) * stats::dnorm(th, mean, sd_ability)
  lo <- mean - 12 * sd_ability; hi <- mean + 12 * sd_ability
  num <- stats::integrate(function(th) th * joint(th), lo, hi, rel.tol = 1e-12, subdivisions = 1000L)$value
  den <- stats::integrate(joint, lo, hi, rel.tol = 1e-12, subdivisions = 1000L)$value
  num / den
}

#' Average wage of workers whose true ability is theta: E[wage | theta] (vectorised in theta).
mean_wage_at_ability <- function(theta, mean, sd_ability, sd_noise) posterior_wage(theta, mean, sd_ability, sd_noise)

#' The same average by integrating the wage over the noise density.
mean_wage_at_ability_numeric <- function(theta, mean, sd_ability, sd_noise) {
  f <- function(nu) posterior_wage(theta + nu, mean, sd_ability, sd_noise) * stats::dnorm(nu, 0, sd_noise)
  stats::integrate(f, -12 * sd_noise, 12 * sd_noise, rel.tol = 1e-12, subdivisions = 1000L)$value
}

#' Mean ability in the band lo < theta < hi under N(mean, sd^2) (truncated-normal mean; lo, hi may be infinite).
band_mean_ability <- function(lo, hi, mean, sd_ability) {
  a <- (lo - mean) / sd_ability; b <- (hi - mean) / sd_ability
  mean + sd_ability * (stats::dnorm(a) - stats::dnorm(b)) / (stats::pnorm(b) - stats::pnorm(a))
}

#' Average wage of the workers whose ability lies in (lo, hi).
mean_wage_in_band <- function(lo, hi, mean, sd_ability, sd_noise)
  posterior_wage(band_mean_ability(lo, hi, mean, sd_ability), mean, sd_ability, sd_noise)

#' The same by a double numerical integral: over ability in the band, and over the noise for each ability.
mean_wage_in_band_numeric <- function(lo, hi, mean, sd_ability, sd_noise) {
  lo <- max(lo, mean - 12 * sd_ability); hi <- min(hi, mean + 12 * sd_ability)
  inner <- function(th) vapply(th, function(t) mean_wage_at_ability_numeric(t, mean, sd_ability, sd_noise), numeric(1))
  num <- stats::integrate(function(th) inner(th) * stats::dnorm(th, mean, sd_ability), lo, hi,
                          rel.tol = 1e-10, subdivisions = 1000L)$value
  den <- stats::integrate(function(th) stats::dnorm(th, mean, sd_ability), lo, hi, rel.tol = 1e-12)$value
  num / den
}

## =================================================================
## (b) Calibration and error rates
## =================================================================

#' Error rates of the rule "select iff score >= threshold" for a calibrated score with masses `mass` on the
#' values `score` (P(good | score) = score). Returns the joint table and base_rate, selected, fpr, fnr, ppv,
#' mean_score_good = E[r | good], mean_score_bad = E[r | bad].
error_rates <- function(score, mass, threshold) {
  stopifnot(length(score) == length(mass), all(score >= 0 & score <= 1), all(mass >= 0), abs(sum(mass) - 1) < 1e-12)
  tab <- data.frame(score = score, mass = mass, good = score * mass, bad = (1 - score) * mass,
                    selected = score >= threshold)
  good <- sum(tab$good); bad <- sum(tab$bad)
  list(table = tab, threshold = threshold,
       base_rate = good,
       selected = sum(tab$mass[tab$selected]),
       fpr = if (bad > 0) sum(tab$bad[tab$selected]) / bad else NA_real_,
       fnr = if (good > 0) sum(tab$good[!tab$selected]) / good else NA_real_,
       ppv = if (any(tab$selected)) sum(tab$good[tab$selected]) / sum(tab$mass[tab$selected]) else NA_real_,
       mean_score_good = sum(tab$score * tab$good) / good,
       mean_score_bad = sum(tab$score * tab$bad) / bad)
}

#' A calibrated two-point score (one value below the threshold, one at or above) with the given FPR, FNR and
#' base rate: mass m = fnr pi + (1 - fpr)(1 - pi) on score fnr pi / m, the rest on (1 - fnr) pi / (1 - m).
calibrated_two_point <- function(fpr, fnr, base_rate, threshold) {
  m <- fnr * base_rate + (1 - fpr) * (1 - base_rate)
  sc <- c(fnr * base_rate / m, (1 - fnr) * base_rate / (1 - m))
  if (!(sc[1] < threshold && sc[2] >= threshold)) stop("calibrated_two_point: no two-point score on both sides")
  list(score = sc, mass = c(m, 1 - m))
}
