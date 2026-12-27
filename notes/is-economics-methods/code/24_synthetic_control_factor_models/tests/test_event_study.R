# tests/test_event_study.R
# The conclusions that Sections 3.9, 4.4 and 6.8 of chapter 24 draw from block S5, checked against
# aster_S5.rds, res_event.rds (09_event_study.R) and res_event_mc.rds (10_event_mc.R). Run from the code
# directory after them:   Rscript tests/test_event_study.R
# The bands come from the design: closed forms (ev_theory in event_fns.R) and the nominal 5% level.
source("event_fns.R")
S5 <- readRDS("aster_S5.rds"); r <- readRDS("res_event.rds"); mc <- readRDS("res_event_mc.rds"); d <- s5_design()
near <- function(a, b, tol) all(abs(a - b) < tol)

## ---- Part 1: the data block ---------------------------------------------------------------
stopifnot(identical(S5, gen_S5(24005)), identical(S5$design, d), identical(r$design, d))
stopifnot(all(diff(S5$G_spread) > diff(d$ev_w)), min(S5$G_spread) + d$est_w[1] >= 1,             # windows do not overlap and fit
          max(S5$G_spread) + 10 <= d$n_days, all(S5$G_shared == d$shared_event), d$gap_w[1] > d$est_w[2])
stopifnot(near(cor(S5$U[, 1:2])[1, 2], d$rho, 4 / sqrt(d$n_days)))

## ---- Part 2: the sample ----------------------------------------------------------------------
for (w in c("spread", "shared")) {
  x <- r[[w]]
  stopifnot(abs(x$tests$est - d$tau) < 3 * x$sd_exact, abs(x$pre$est) < 3 * x$pre$sd_exact)     # recovers the truth; nothing before
  # the error of the constant-mean and market-adjusted models beyond that of the market model comes from the market move
  stopifnot(near(x$models$mean$est - x$models$market$est, x$shift_mean, 0.35),
            near(x$models$adjusted$est - x$models$market$est, x$shift_adjusted, 0.35))
}
stopifnot(r$shared$sd_exact > 2 * r$spread$sd_exact,                                             # same firms, one date
          r$shared$tests$se_cs < 0.6 * r$shared$sd_exact,                                        # reported se far too small
          near(r$shared$tests$se_ts / r$shared$sd_exact, 1, 3 / sqrt(2 * 118)))                  # portfolio se: chi-square error only
# leakage moves exactly 0.6 out of the window and into the days before it, in every sample
stopifnot(near(r$spread$tests$est - r$leak$tests$est, d$leak * d$tau, 1e-10), near(r$leak$pre$est - r$spread$pre$est, d$leak * d$tau, 1e-10),
          d$leak * d$tau < r$leak$pre$sd_exact)                                                  # less than one sd of the pre-window test
stopifnot(near(r$arith$long$c, 250 + 250^2 / 120, 1e-9), r$arith$long$share > 0.5, r$spread$c_mean > 3, r$spread$c_mean < 3.2)

# conformal test of the shared portfolio: the day before the event has a negative gap that offsets part of the next
# two, so the sum of absolute gaps rejects where the signed sum, like the portfolio t, does not
cf <- r$conformal
stopifnot(cf$gaps[1] < 0, cf$gaps[2] > 0, cf$gaps[3] > 0, cf$p < 0.05, cf$p_block < 0.05, cf$p_signed > 0.05, r$shared$tests$p[["ts"]] > 0.05)
stopifnot(all(r$shared$tests$stat[c("cs", "patell", "bmp", "rank")] > 3.8), all(r$shared$tests$stat[c("ts", "kp", "rank_ts")] < 1.96))

## ---- Part 3: rejection rates under no effect ----------------------------------------------------
rj <- sapply(mc$worlds, `[[`, "reject"); th <- ev_theory(S5)
stopifnot(mc$R == 2e6, mc$seed0 == 24100000)
stopifnot(all(rj[, "spread"] > 0.04 & rj[, "spread"] < 0.06))                                    # every test is right when dates are spread out
stopifnot(all(rj[c("cs", "bmp", "kp"), "variance"] > 0.04 & rj[c("cs", "bmp", "kp"), "variance"] < 0.06),
          near(rj[c("patell", "ts"), "variance"], th$rej_patell_variance, 0.015), all(rj[c("rank", "rank_ts"), "variance"] > 0.06))
stopifnot(near(rj["patell", "shared"], th$rej_patell_shared, 0.02), near(rj["bmp", "shared"], th$rej_bmp_shared, 0.02),
          near(rj["cs", "shared"], th$rej_cs_shared, 0.02), rj["rank", "shared"] > 0.35)
stopifnot(near(rj["ts", "shared"], 0.05, 0.002),                                                 # exact t (Proposition 5)
          rj["kp", "shared"] > 0.04, rj["kp", "shared"] < 0.065, rj["rank_ts", "shared"] > 0.04, rj["rank_ts", "shared"] < 0.06)
# the sd of the mean CAR over the replications equals the exact one used beside the estimates
for (w in c("spread", "shared")) stopifnot(near(mc$worlds[[w]]$sd_mean_car / r[[w]]$sd_exact, 1, 0.005), abs(mc$worlds[[w]]$mean_car) < 0.01)
stopifnot(near(mc$worlds$shared$rbar, d$rho, 0.01), near(mc$worlds$spread$rbar, 0, 0.01))
stopifnot(all(sapply(mc$worlds, function(x) sum(x$hist)) == mc$R))
# the first batch of the stored run regenerates from its seed; the control variate is the exact rate of the
# statistic with known sigma_i, within 4 Monte Carlo standard errors of its simulated rate
b1 <- lapply(ev_mc_batch(mc$seed0 + 1, mc$B, S5), function(w) colSums(w$pval < mc$level))
stopifnot(identical(b1, mc$batch1))
ct <- mc$control; stopifnot(ct$exact == th$rej_bmp_shared, near(ct$known_sigma, ct$exact, 4 * sqrt(0.25 / mc$R)), near(ct$raw, rj["bmp", "shared"], 4 * sqrt(0.25 / mc$R)))

## ---- Part 4: the lm() code printed in Section 6.8 gives the registered statistics ----------------------
f <- S5$f
for (w in c("spread", "shared")) {
  G <- if (w == "shared") S5$G_shared else S5$G_spread; Y <- ev_add_effect(S5$Y0, G, c("0" = d$tau))
  car <- cc <- scar <- numeric(50); AR <- matrix(0, 120, 50)
  for (i in 1:50) {
    d1  <- data.frame(y = Y[, i], f = f); est <- G[i] - 130:11; ev <- G[i] + (-1:1)
    m   <- lm(y ~ f, data = d1[est, ])
    ar  <- d1$y - predict(m, d1); fc <- f - mean(f[est])
    cc[i]   <- 3 + 9 / 120 + sum(fc[ev])^2 / sum(fc[est]^2)
    car[i]  <- sum(ar[ev]); scar[i] <- car[i] / (summary(m)$sigma * sqrt(cc[i])); AR[, i] <- ar[est]
  }
  r1 <- cor(AR); rbar <- mean(r1[upper.tri(r1)]); st <- r[[w]]$tests$stat
  stopifnot(near(mean(car), r[[w]]$tests$est, 1e-8), near(t.test(car)$statistic, st[["cs"]], 1e-8),
            near(sum(scar) / sqrt(50 * 118 / 116), st[["patell"]], 1e-8), near(t.test(scar)$statistic, st[["bmp"]], 1e-8),
            near(t.test(scar)$statistic * sqrt((1 - rbar) / (1 + 49 * rbar)), st[["kp"]], 1e-8),
            near(mean(car) / sqrt(sum(rowMeans(AR)^2) / 118 * mean(cc)), st[["ts"]], 1e-8))
}
cat("test_event_study: OK\n")
