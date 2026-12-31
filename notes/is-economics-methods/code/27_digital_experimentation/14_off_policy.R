# ------------------------------------------------------------------
# 14_off_policy.R -- the value of a targeting policy from the logs of another policy (chapter 27, Sections 3.10 and 6.7).
#
# DESIGN (fixed before the first run). Lumen sends a delivery coupon (D = 1) or not (D = 0). X is an activity score in
# ten equal groups, x = 0.05, 0.15, ..., 0.95. Y is two-week revenue in dollars net of the coupon, Y = mu_D(X) + N(0, 5.75^2),
#   mu_0(x) = 2 + 6 x (mean 5 dollars), mu_1(x) - mu_0(x) = 1.5 - 3 x:
# the coupon helps inactive users and hurts active ones, and its average effect is zero.
# Target policy: a coupon to the less active half, pol(x) = 1{x < 0.5}. Its true value is 5.375 dollars.
# Logging policy: P(D = 1 | x) = plogis(slope (x - 0.5)), more coupons to active users, slope 1 (good overlap) and slope 8
# (poor overlap). The log keeps x, the arm, the outcome and the probability of the arm that was assigned.
# ESTIMATORS of the value: inverse-probability, self-normalized, direct and doubly robust. The outcome model of the last
# two is least squares of Y on (1, D, x): a constant coupon effect, which is wrong.
# Exact: limits and asymptotic standard deviations (ope_exact: sums over the ten groups), also with the recorded
# probabilities replaced by 0.5 for every user, with the wrong and with the right outcome model.
# One log of 5,000 users per logging policy: seeds 273011 (slope 1) and 273012 (slope 8).
# Monte Carlo of the finite-sample distribution, 400,000 logs of 5,000 users: seeds 273013 (slope 1) and 273014 (slope 8).
# Writes lumen_logs.rds and res_off_policy.rds. Run from this directory: Rscript 14_off_policy.R   (about a minute)
# Further seeds, for the check that printed digits do not depend on the seed: Rscript 14_off_policy.R <offset> <file>
# ------------------------------------------------------------------
if (!file.exists("adaptive_fns.R")) stop("14_off_policy.R: run it from the chapter 27 code directory", call. = FALSE)
source("adaptive_fns.R")
arg <- commandArgs(TRUE); off <- if (length(arg)) as.integer(arg[1]) else 0L
outfile <- if (length(arg) > 1L) arg[2] else "res_off_policy.rds"
N <- 5000L; R <- 400000L
slopes <- c(good = 1, poor = 8)
logs <- list(); res <- list()
for (k in names(slopes)) {
  g <- ope_design(slopes[[k]]); half <- matrix(0.5, 10, 2); i <- match(k, names(slopes))
  logs[[k]] <- ope_sample(g, N, 273010L + i + off)
  res[[k]] <- list(design = g, exact = ope_exact(g), wrong_prob = ope_exact(g, ehat = half),
                   run = ope_est(logs[[k]], as.integer(logs[[k]]$x < 0.5)), mc = ope_mc(g, N, R, 273012L + i + off))
}
res$params <- list(N = N, R = R, slopes = slopes, seeds = c(log_good = 273011, log_poor = 273012, mc_good = 273013, mc_poor = 273014))
if (outfile == "res_off_policy.rds") saveRDS(logs, "lumen_logs.rds")
saveRDS(res, outfile)

f4 <- function(v) paste(sprintf("%.4f", v), collapse = " ")
for (k in names(slopes)) { z <- res[[k]]
  cat(sprintf("14 off-policy evaluation, %s overlap: value %.4f, value of the logging policy %.4f, largest weight %.2f, effective share %.4f\n",
              k, z$exact$value, z$exact$value_logging, z$exact$w_max, z$exact$ess_share))
  cat("  limit   ", f4(z$exact$limit), "\n  asy sd  ", f4(sqrt(z$exact$nvar / N)), "\n  mc mean ", f4(z$mc$mean), "\n  mc sd   ", f4(z$mc$sd),
      "\n  cover   ", f4(z$mc$cover), "\n  run est ", f4(z$run$est), "\n  run se  ", f4(z$run$se), "| mean weight", f4(z$run$w_mean),
      "max", f4(z$run$w_max), "ess", f4(z$run$ess), "\n  recorded probabilities 0.5: limits", f4(z$wrong_prob$limit), "\n") }
