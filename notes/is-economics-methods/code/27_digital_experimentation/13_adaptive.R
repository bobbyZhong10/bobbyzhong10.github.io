# ------------------------------------------------------------------
# 13_adaptive.R -- a Lumen experiment with four banners whose assignment probabilities follow the data (chapter 27,
# Sections 3.10 and 6.7).
#
# DESIGN (fixed before the first run). Four banners A, B, C, D on the checkout page; the outcome is whether the user
# places an order in the session (0 / 1), known within minutes. True order rates mu = 0.10, 0.11, 0.12, 0.14. 10,000 users arrive
# in 50 batches of 200. Users are independent draws (super-population); arm means do not change over the experiment and
# users do not interfere (assumption A3 of the chapter).
#   equal split          2,500 users per arm, fixed in advance                                      (exact)
#   explore, then commit 500 users per arm, then the arm with the highest sample mean               (exact)
#   Thompson             uniform priors; the probabilities of a batch are the posterior probabilities, given the earlier
#                        batches, that each arm is best (best_prob, numerical integration)          (seed 273001)
#   Thompson with floor  e(d) = 0.05 + 0.8 x that probability                                       (seed 273002)
#   identical banners    Thompson, all four rates 0.10, 10,000 users (seed 273003) and 40,000 users in 50 batches of 800
#                        (seed 273004): does a larger experiment repair the usual interval?
# One registered experiment with the floor: seed 273005 (the loop printed in Section 6.7).
# ESTIMATORS of an arm mean: the sample mean with the usual interval; the inverse-probability estimator
# (1/N) sum 1{D = d} Y / e(d); the weighted average of the scores c + 1{D = d}(Y - c)/e(d), c the arm mean of the earlier
# batches, with weights sqrt(e(d)). The probabilities are the ones the users were assigned with, so they are exactly known.
# Monte Carlo: 200,000 experiments per design (drawn in chunks of 2,000); every rate and mean is stored with its standard error.
# two_period: the example of Section 3.10 (two identical arms, then r = 9 times as many users to the leader), exact.
# Writes res_adaptive.rds (summaries only). Run from this directory: Rscript 13_adaptive.R   (about a quarter of an hour)
# Further seeds, for the check that printed digits do not depend on the seed: Rscript 13_adaptive.R <offset> <file>
# ------------------------------------------------------------------
if (!file.exists("adaptive_fns.R")) stop("13_adaptive.R: run it from the chapter 27 code directory", call. = FALSE)
source("adaptive_fns.R")
arg <- commandArgs(TRUE); off <- if (length(arg)) as.integer(arg[1]) else 0L
outfile <- if (length(arg) > 1L) arg[2] else "res_adaptive.rds"
R <- 200000L
mu <- c(A = 0.10, B = 0.11, C = 0.12, D = 0.14); K <- length(mu); gap <- max(mu) - mu
Tb <- 50L; m <- 200L; N <- Tb * m; floor_e <- 0.05

## ---- one registered experiment ---------------------------------------------------------------------------
set.seed(273005L + off)
n <- S <- ipw <- ipw2 <- numeric(4)
for (b in 1:50) {
  p <- if (b == 1) rep(1/4, 4) else drop(best_prob(1 + S, 1 + n - S))   # posterior: P(arm d is best)
  e <- 0.05 + 0.8 * p                                  # recorded probabilities, fixed within the batch
  nb <- drop(rmultinom(1, 200, e))                     # assign the 200 users of the batch
  yb <- rbinom(4, nb, mu)                              # orders in each arm
  n <- n + nb; S <- S + yb
  ipw <- ipw + yb / e; ipw2 <- ipw2 + yb / e^2         # sums of 1{D = d} Y / e(d) and of its square
}
run <- list(n = n, mean = S / n, se = sqrt(S / n * (1 - S / n) / n), ipw = ipw / N,
            ipw_se = sqrt((ipw2 / N - (ipw / N)^2) / N), regret = sum(n * gap), e_last = e)

## ---- exact: equal split and explore, then commit -----------------------------------------------------------
n_eq <- N / K; n0 <- 500L
pick_eq <- etc_exact(mu, n_eq); pick_etc <- etc_exact(mu, n0)
equal <- list(regret = n_eq * sum(gap), pick = pick_eq, cover = wald_cover_exact(n_eq, mu["A"]),
              contrast_sd = sqrt((mu[["D"]] * (1 - mu[["D"]]) + mu[["A"]] * (1 - mu[["A"]])) / n_eq))
etc <- list(n0 = n0, regret = n0 * sum(gap) + (N - K * n0) * sum(pick_etc * gap), pick = pick_etc)

## ---- Monte Carlo ------------------------------------------------------------------------------------------
mu0 <- rep(0.10, 4)
one <- function(mu, Tb, m, fl, seed) {
  t0 <- proc.time()[["elapsed"]]
  z <- sim_adaptive(mu, R, Tb, m, fl, seed + off); s <- sim_summary(z, mu)
  # distribution of the t statistic of the first arm mean, for the figure
  yb <- z$S[, 1] / z$n[, 1]; tt <- (yb - mu[1]) / sqrt(yb * (1 - yb) / z$n[, 1])
  br <- seq(-8, 8, by = 0.1); s$t_hist <- tabulate(findInterval(pmin(pmax(tt, -7.99), 7.99), br), length(br) - 1L) / R / 0.1
  s$t_breaks <- br; s$ipw_below_rate <- mean(z$ipw[, 1] < mu[1])
  cat(sprintf("  floor %.2f, N = %d, seed %d: %.0f s\n", fl, Tb * m, seed + off, proc.time()[["elapsed"]] - t0))
  s
}
ts <- one(mu, Tb, m, 0, 273001L); tsf <- one(mu, Tb, m, floor_e, 273002L)
aa <- one(mu0, Tb, m, 0, 273003L); aa4 <- one(mu0, Tb, 4L * m, 0, 273004L)

res <- list(run = run, equal = equal, etc = etc, ts = ts, tsf = tsf, aa = aa, aa4 = aa4,
            two_period = c(r = 9, two_period_exact(9)),
            params = list(mu = mu, K = K, Tb = Tb, m = m, N = N, floor_e = floor_e, R = R,
                          seeds = c(ts = 273001, tsf = 273002, aa = 273003, aa4 = 273004, run = 273005)))
saveRDS(res, outfile)

f4 <- function(v) paste(sprintf("%.4f", v), collapse = " ")
cat("13 adaptive experiment: regret equal", equal$regret, "commit", f4(etc$regret), "Thompson", f4(ts$regret), "floor", f4(tsf$regret), "\n")
cat("  P(best arm picked): equal", f4(pick_eq[4]), "commit", f4(pick_etc[4]), "Thompson", f4(ts$pick_best), "floor", f4(tsf$pick_best), "\n")
for (s in c("ts", "tsf", "aa", "aa4")) { z <- res[[s]]
  cat(sprintf("  %-4s share ", s), f4(z$share$mean), "| naive", f4(z$naive$mean), "mcse", f4(z$naive$mcse), "\n       bias identity", f4(z$bias_identity),
      "| cover", f4(z$cover$rate), "same n", f4(z$cover_same_n), "\n       tails lo", f4(z$tail_lo$rate), "hi", f4(z$tail_hi$rate),
      "\n       ipw", f4(z$ipw$mean), "sd", f4(z$ipw$sd), "cover", f4(z$ipw_cover$rate), "\n       aw", f4(z$aw$mean), "sd", f4(z$aw$sd), "cover", f4(z$aw_cover$rate),
      "\n       naive sd", f4(z$naive$sd), "| contrast", f4(z$contrast), "\n       n quantiles arm 1", z$n_q[, 1], "\n") }
cat("  run: n", n, "mean", f4(run$mean), "ipw", f4(run$ipw), "(", f4(run$ipw_se), ") regret", run$regret, "\n")
cat("  two periods, r = 9: ", f4(res$two_period), "\n")
