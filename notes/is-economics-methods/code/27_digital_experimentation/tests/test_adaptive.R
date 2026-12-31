# tests/test_adaptive.R
# The conclusions of Section 6.7 of chapter 27 (and the exact example of Section 3.10), checked against the result files
# written by 13_adaptive.R (res_adaptive.rds) and 14_off_policy.R (res_off_policy.rds, lumen_logs.rds). The thresholds were
# fixed from the design before the first registered run, except in the assertions marked "after the first run" below, which
# record results of that run and were not fixed in advance:
#   3 mcse        a Monte Carlo quantity against a bound; 4 mcse against its own limit (many comparisons)
#   0.01          distance of the coverage of the reweighted estimator from 0.95 (nominal 95% intervals, moderate samples)
#   0.005         the same for off-policy intervals with good overlap (5,000 users, weights below 3)
#   45 orders     lower bound on the regret with a floor: 10,000 users x 0.05 x the sum of the gaps 0.09
#   0.03 dollars  allowance for the finite-sample bias of the ratio and regression estimators at N = 5,000
#   0.3 dollars   the direct method and the inverse-probability estimator with wrong probabilities miss the value by at
#                 least most of the gain from targeting, 0.375 dollars
# Run from the code directory:  Rscript tests/test_adaptive.R
source("adaptive_fns.R")
a <- readRDS("res_adaptive.rds"); o <- readRDS("res_off_policy.rds"); L <- readRDS("lumen_logs.rds")
p <- a$params; mu <- p$mu; gap <- max(mu) - mu; q <- qnorm(0.975)

## ==== the adaptive experiment ==============================================================================
stopifnot(p$N == 10000L, p$R == 200000L, identical(unname(mu), c(0.10, 0.11, 0.12, 0.14)), p$floor_e == 0.05)
# regret: the equal split is 2,500 x 0.09 = 225 orders; Thompson loses fewer, the floor costs at least 45
stopifnot(abs(a$equal$regret - 225) < 1e-9, a$ts$regret[["mean"]] < 225 - 3 * a$ts$regret[["mcse"]],
          a$tsf$regret[["mean"]] > 45, a$tsf$regret[["mean"]] > a$ts$regret[["mean"]] + 3 * a$tsf$regret[["mcse"]],
          a$tsf$regret[["mean"]] < 225 - 3 * a$tsf$regret[["mcse"]],
          abs(a$etc$regret - (500 * 0.09 + 8000 * sum(etc_exact(mu, 500) * gap))) < 1e-9)
# the regret per user of Thompson sampling falls over the experiment, that of the equal split does not
inc <- diff(c(0, a$ts$reg_path)); stopifnot(mean(inc[41:50]) < 0.5 * mean(inc[1:10]))
for (s in c("ts", "tsf", "aa", "aa4")) {
  z <- a[[s]]; m <- z$params$mu; se_ident <- sqrt(m * (1 - m) / (z$n$mean * p$R))
  # Theorem 3: the arm mean is biased downward, by -Cov(n_d, ybar_d) / E[n_d]
  stopifnot(all(z$naive$mean < m - 3 * z$naive$mcse), all(abs(z$naive$mean - m - z$bias_identity) < 4 * se_ident))
  # the usual t statistic is not standard normal: its lower tail is heavier than its upper tail
  stopifnot(all(z$tail_lo$rate > z$tail_hi$rate + 3 * sqrt(z$tail_lo$mcse^2 + z$tail_hi$mcse^2)))
}
# weights sqrt(e): with the floor, N e(d) is at least 500 for every arm and the interval is back at its level; without a floor the
# probability of the worst banner falls so low that one order moves the weighted sum by more than a third of its standard
# deviation (at the median probability of the last batch), and the interval covers too little
# (after the first run: the failure without a floor was found there; the band of 0.01 was fixed before the run, for all four
# designs, and is kept for the design with the floor)
stopifnot(all(abs(a$tsf$aw_cover$rate - 0.95) < 0.01), a$ts$aw_cover$rate[1] < 0.95 - 3 * a$ts$aw_cover$mcse[1],
          (1 - mu[1]) / sqrt(a$ts$e_last_q[2, 1]) > sqrt(p$N * mu[1] * (1 - mu[1])) / 3)
# the worst arm: the usual interval covers less often than nominal, and less often than with the same user counts fixed in advance
stopifnot(a$ts$cover$rate[1] < 0.95 - 3 * a$ts$cover$mcse[1], a$ts$cover$rate[1] < a$ts$cover_same_n[1] - 3 * a$ts$cover$mcse[1])
# identical banners, four times as many users: the lower tail stays above its nominal 2.5%
stopifnot(all(a$aa4$tail_lo$rate > 0.025 + 3 * a$aa4$tail_lo$mcse))
# the inverse-probability estimator is unbiased; with the floor its Monte Carlo mean shows it, and it is noisier than the arm mean
stopifnot(all(abs(a$tsf$ipw$mean - mu) < 4 * a$tsf$ipw$mcse), a$tsf$ipw$sd[1] > a$tsf$naive$sd[1])
# the equal split: usual interval nominal, contrast more precise than under Thompson sampling
stopifnot(abs(a$equal$cover - 0.95) < 0.01, a$equal$contrast_sd < a$ts$contrast[["sd"]])
# the example of Section 3.10: r = 9, bias -(r / (1 + r)) / (2 sqrt(pi)) standard errors of the first period
stopifnot(a$two_period[[1]] == 9, abs(a$two_period[["bias"]] + 0.9 / (2 * sqrt(pi))) < 1e-12, a$two_period[["t_lo"]] > 0.025,
          a$two_period[["t_hi"]] < 0.025)
# the registered experiment: the printed loop, run again
set.seed(p$seeds[["run"]]); n <- S <- ipw <- ipw2 <- numeric(4)
src <- readLines("13_adaptive.R"); i <- grep("^for \\(b in 1:50\\)", src); j <- i + which(src[(i + 1):length(src)] == "}")[1]
eval(parse(text = src[i:j]))
stopifnot(identical(unname(n), unname(a$run$n)), max(abs(ipw / 10000 - a$run$ipw)) < 1e-15, sum(n) == 10000)

## ==== off-policy evaluation ================================================================================
stopifnot(o$params$N == 5000L, o$params$R == 400000L)
for (k in c("good", "poor")) {
  z <- o[[k]]; V <- z$exact$value; lim <- z$exact$limit; asd <- sqrt(z$exact$nvar / o$params$N); est <- names(z$mc$mean)
  stopifnot(abs(V - 5.375) < 1e-12, abs(z$mc$mean[["ipw"]] - V) < 4 * z$mc$mcse[["ipw"]],
            all(abs(z$mc$mean - lim[est]) < 4 * z$mc$mcse + 0.03), all(abs(z$mc$sd / asd[est] - 1) < if (k == "good") 0.02 else 0.05))
  stopifnot(max(abs(lim[c("ipw", "sn", "dr", "dr_right")] - V)) < 1e-12, lim[["dm"]] < V - 0.3, z$mc$cover[["dm"]] < 0.5,
            asd[["dr"]] < asd[["ipw"]])
  # recorded probabilities replaced by one half (after the first run: the mean weights and the zero coupon coefficient)
  w <- z$wrong_prob$limit; stopifnot(abs(w[["ipw"]] - V) > 0.3, abs(w[["dr_right"]] - V) < 1e-12, abs(w[["dr"]] - V) > 1e-3,
                                               abs(z$exact$w_mean - 1) < 1e-12, z$wrong_prob$w_mean < 0.95, abs(z$exact$beta[2]) < 1e-12)
  # the registered log and its estimates
  g <- ope_design(o$params$slopes[[k]]); s <- ope_sample(g, o$params$N, o$params$seeds[[paste0("log_", k)]])
  stopifnot(identical(s, L[[k]]), isTRUE(all.equal(ope_est(s, as.integer(s$x < 0.5)), z$run, tolerance = 1e-12)))
}
stopifnot(all(abs(o$good$mc$cover[c("ipw", "sn", "dr")] - 0.95) < 0.005))
r <- sqrt(o$poor$exact$nvar / o$good$exact$nvar); stopifnot(all(r[c("ipw", "sn", "dr")] > 2))
cat("test_adaptive: OK\n")
