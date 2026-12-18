# ------------------------------------------------------------------
# 08_discrimination.R -- block V5 of chapter 3 (new section 3.9): statistical discrimination in Vireo's hiring of
# remote ad reviewers, and calibration against error rates. Writes res_v5.rds. Uses no random numbers (no seed:
# every number is a closed form, checked against numerical integration or a direct enumeration). Functions:
# disc_fns.R.
#
# Scene. Vireo hires remote ad reviewers from two applicant groups, A and B, through a timed online test.
# A reviewer's ability theta is the value she creates for Vireo, in USD a month. Competing employers see the test
# score and the group, not theta, and pay the expected ability (the wage equals the conditional mean).
# Notation for the prose (notation_additions.md 5.13): the score is not written s or y, a group index is not g or
# G, and the test's noise variance is declared apart from K.3's sigma^2 (code: sd_noise).
#
# (a) Signal extraction. Prior theta ~ N(mean_k, 600^2) in group k; score = theta + noise, noise ~ N(0, sd_noise_k^2).
#     base       mean 4000 / 4000, sd_noise 600 / 600: same prior and precision, the wage lines coincide
#     mean       mean 4000 / 3700, sd_noise 600 / 600: the mean channel (a wage gap at every common score)
#     prec       mean 4000 / 4000, sd_noise 400 / 900: the precision channel (B's score is the noisier one)
#     Wages at scores 3000 to 5000; average wages by true ability at the same five values and in the two
#     half-bands theta > 4000 and theta < 4000; each group's average wage over all abilities.
# (b) Calibration and error rates. Vireo's probation score r in {0.2, 0.4, 0.6, 0.8} is the probability that the
#     reviewer passes the three-month probation, calibrated within each group; Vireo hires iff r >= 0.5.
#     Masses A (0.1, 0.2, 0.3, 0.4), B (0.4, 0.3, 0.2, 0.1): base rates 0.6 and 0.4. Rates per 1,000 applicants
#     are also stored. Counterexample: a calibrated two-point score for a group with B's base rate and exactly A's
#     FPR and FNR, so the example's "both rates differ" is not a statement about every calibrated score.
# Usage: Rscript 08_discrimination.R (from any directory). A few seconds.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("disc_fns.R")

grp <- function(mean, sd_noise) list(mean = mean, sd_ability = 600, sd_noise = sd_noise)
params <- list(
  wage = list(scores = c(3000, 3500, 4000, 4500, 5000), abilities = c(3000, 3500, 4000, 4500, 5000),
              base = list(A = grp(4000, 600), B = grp(4000, 600)),
              mean = list(A = grp(4000, 600), B = grp(3700, 600)),
              prec = list(A = grp(4000, 400), B = grp(4000, 900))),
  calib = list(score = c(0.2, 0.4, 0.6, 0.8), mass_A = c(0.1, 0.2, 0.3, 0.4), mass_B = c(0.4, 0.3, 0.2, 0.1),
               threshold = 0.5, applicants = 1000)
)
W <- params$wage; sc <- W$scores; ab <- W$abilities
wt <- function(par) signal_weight(par$sd_ability, par$sd_noise)

## ---- (a) base: same prior, same precision --------------------------------------------------------------------
base <- list(weight_A = wt(W$base$A), weight_B = wt(W$base$B),
             wage_A = group_wage(sc, W$base$A), wage_B = group_wage(sc, W$base$B))
base$max_abs_gap <- max(abs(base$wage_A - base$wage_B))

## ---- (a) mean channel ---------------------------------------------------------------------------------------
mn <- list(weight = wt(W$mean$A), wage_A = group_wage(sc, W$mean$A), wage_B = group_wage(sc, W$mean$B))
mn$gap <- mn$wage_A - mn$wage_B
mn$mean_gap <- W$mean$A$mean - W$mean$B$mean
# the extra score a B applicant needs to be paid what an A applicant with the same score is paid
mn$score_premium <- (1 - mn$weight) * mn$mean_gap / mn$weight

## ---- (a) precision channel ----------------------------------------------------------------------------------
A <- W$prec$A; B <- W$prec$B; m <- A$mean
pr <- list(weight_A = wt(A), weight_B = wt(B), slope_A = wt(A), slope_B = wt(B),
           wage_A = group_wage(sc, A), wage_B = group_wage(sc, B))
pr$wage_gap <- pr$wage_A - pr$wage_B
pr$crossing_score <- m                                    # (w_A - w_B)(score) = (weight_A - weight_B)(score - m)
pr$ability_wage_A <- mean_wage_at_ability(ab, A$mean, A$sd_ability, A$sd_noise)
pr$ability_wage_B <- mean_wage_at_ability(ab, B$mean, B$sd_ability, B$sd_noise)
pr$underpay_A <- pr$ability_wage_A - ab                   # average wage minus true ability (negative: underpaid)
pr$underpay_B <- pr$ability_wage_B - ab
pr$band_ability_above <- band_mean_ability(m, Inf, m, A$sd_ability)
pr$band_ability_below <- band_mean_ability(-Inf, m, m, A$sd_ability)
pr$band_above_A <- mean_wage_in_band(m, Inf, A$mean, A$sd_ability, A$sd_noise)
pr$band_above_B <- mean_wage_in_band(m, Inf, B$mean, B$sd_ability, B$sd_noise)
pr$band_below_A <- mean_wage_in_band(-Inf, m, A$mean, A$sd_ability, A$sd_noise)
pr$band_below_B <- mean_wage_in_band(-Inf, m, B$mean, B$sd_ability, B$sd_noise)
pr$group_mean_wage_A <- mean_wage_in_band(-Inf, Inf, A$mean, A$sd_ability, A$sd_noise)
pr$group_mean_wage_B <- mean_wage_in_band(-Inf, Inf, B$mean, B$sd_ability, B$sd_noise)

## ---- (a) checks: every closed form against numerical integration ---------------------------------------------
groups <- list(W$base$A, W$mean$B, A, B)
err_post <- max(unlist(lapply(groups, function(g)
  abs(group_wage(sc, g) - vapply(sc, function(t) posterior_wage_numeric(t, g$mean, g$sd_ability, g$sd_noise), numeric(1))))))
err_ab <- max(unlist(lapply(list(A, B), function(g)
  abs(mean_wage_at_ability(ab, g$mean, g$sd_ability, g$sd_noise) -
      vapply(ab, function(t) mean_wage_at_ability_numeric(t, g$mean, g$sd_ability, g$sd_noise), numeric(1))))))
err_band <- max(abs(c(pr$band_above_A - mean_wage_in_band_numeric(m, Inf, A$mean, A$sd_ability, A$sd_noise),
                      pr$band_above_B - mean_wage_in_band_numeric(m, Inf, B$mean, B$sd_ability, B$sd_noise),
                      pr$band_below_A - mean_wage_in_band_numeric(-Inf, m, A$mean, A$sd_ability, A$sd_noise),
                      pr$band_below_B - mean_wage_in_band_numeric(-Inf, m, B$mean, B$sd_ability, B$sd_noise))))
checks <- list(max_err_posterior = err_post, max_err_ability = err_ab, max_err_band = err_band)

## ---- (b) calibration and error rates -------------------------------------------------------------------------
C <- params$calib
cal <- list(A = error_rates(C$score, C$mass_A, C$threshold), B = error_rates(C$score, C$mass_B, C$threshold))
cx <- calibrated_two_point(fpr = cal$A$fpr, fnr = cal$A$fnr, base_rate = cal$B$base_rate, threshold = C$threshold)
cal$counter <- c(cx, list(rates = error_rates(cx$score, cx$mass, C$threshold)))

res_v5 <- list(params = params, base = base, mean = mn, prec = pr, checks = checks, calib = cal)
saveRDS(res_v5, "res_v5.rds")

## ---- print -------------------------------------------------------------------------------------------------
cat("(a) wages by score (USD a month)\n")
print(round(rbind(base_A = base$wage_A, base_B = base$wage_B, mean_A = mn$wage_A, mean_B = mn$wage_B,
                  prec_A = pr$wage_A, prec_B = pr$wage_B, prec_gap = pr$wage_gap) |> `colnames<-`(sc), 2))
print(round(c(weight_mean = mn$weight, gap_mean = mn$gap[1], score_premium = mn$score_premium,
              weight_A = pr$weight_A, weight_B = pr$weight_B), 4))
cat("(a) precision channel: average wage by true ability\n")
print(round(rbind(A = pr$ability_wage_A, B = pr$ability_wage_B, A_minus_ability = pr$underpay_A,
                  B_minus_ability = pr$underpay_B) |> `colnames<-`(ab), 2))
print(round(c(ability_above = pr$band_ability_above, above_A = pr$band_above_A, above_B = pr$band_above_B,
              below_A = pr$band_below_A, below_B = pr$band_below_B, mean_A = pr$group_mean_wage_A,
              mean_B = pr$group_mean_wage_B), 2))
print(signif(unlist(checks), 3))
cat("(b) calibration and error rates at threshold", C$threshold, "\n")
er_row <- function(e) c(base_rate = e$base_rate, selected = e$selected, fpr = e$fpr, fnr = e$fnr, ppv = e$ppv,
                        mean_score_good = e$mean_score_good, mean_score_bad = e$mean_score_bad)
print(round(rbind(A = er_row(cal$A), B = er_row(cal$B), counter = er_row(cal$counter$rates)), 4))
print(round(c(counter_score_lo = cx$score[1], counter_score_hi = cx$score[2], counter_mass_lo = cx$mass[1]), 4))
cat("Saved res_v5.rds\n")
