# tests/test_sens_fns.R
# Unit tests for the hand-coded helpers in sens_fns.R, on small fixed inputs (no random numbers).
# Run from the code directory:  Rscript tests/test_sens_fns.R
#
# Part 1 is the Task 39 brief's test. Reading recorded in the report: the brief's
# "manski_bounds 的宽度等于 (ymax - ymin) * P(s = 0)" is checked within each arm (the bound on
# E[Y(d)] has width (ymax - ymin) * P(s = 0 | D = d)); the bound on the effect is the difference
# of the two arm bounds, so its width is the sum of the two arm widths, checked as well.
# Part 2 checks the helpers against sensemakr 0.1.6, AER::ivreg and hand-computed cases.
source("sens_fns.R")

## ---- Part 1: the brief ------------------------------------------------------------
t <- c(0.5, 2, 30.4); df <- c(10, 500, 7997)
stopifnot(all(abs(partial_r2(t, df) - t^2 / (t^2 + df)) < 1e-15))
# f = t / sqrt(df) = 1: RV solves RV^2 = f^2 (1 - RV), so RV = (sqrt(5) - 1) / 2
stopifnot(abs(rv(sqrt(400), 400) - (sqrt(5) - 1) / 2) < 1e-12, abs(rv(-sqrt(7997), 7997) - (sqrt(5) - 1) / 2) < 1e-12)
pd <- c(seq(0.1, 3, length.out = 35), -seq(0.2, 2, length.out = 15))          # 35 positive of 50 pair differences
stopifnot(abs(rosenbaum_p(pd, 1) - binom.test(35, 50, 0.5, alternative = "greater")$p.value) < 1e-12)
g <- seq(1, 6, by = 0.25); stopifnot(all(diff(rosenbaum_p(pd, g)) > 0))
y <- c(1, 2, NA, 4, 0.5, NA, NA, 3); d <- c(1, 1, 1, 1, 0, 0, 0, 0); s <- as.integer(!is.na(y))
mb <- manski_bounds(y, d, s, ymin = 0, ymax = 5); arms <- attr(mb, "arms")
stopifnot(abs((arms["1", "hi"] - arms["1", "lo"]) - (5 - 0) * mean(s[d == 1] == 0)) < 1e-10,
          abs((arms["0", "hi"] - arms["0", "lo"]) - (5 - 0) * mean(s[d == 0] == 0)) < 1e-10,
          abs(unname(diff(mb)) - (5 - 0) * (mean(s[d == 1] == 0) + mean(s[d == 0] == 0))) < 1e-10)
b0 <- 0.9; r0 <- 0.10; b1 <- 0.7; r1 <- 0.25; rmax <- 0.5
stopifnot(abs(oster_beta(b0, r0, b1, r1, rmax, delta = oster_delta(b0, r0, b1, r1, rmax))) < 1e-8)

## ---- Part 2: against packages and hand-computed cases -------------------------------
suppressPackageStartupMessages(library(sensemakr))
# robustness value, point and significance versions, including sensemakr's extreme branch (t = 5,
# df = 4); alpha = 0 here is sensemakr's alpha = 1 (critical value 0)
for (cs in list(c(30.4, 7997, 1, 0), c(30.4, 7997, 1, 0.05), c(2.5, 60, 0.5, 0.10), c(5, 4, 1, 0.05),
                c(1.2, 300, 1, 0.05), c(-12, 999, 1, 0.01))) {
  mine <- rv(cs[1], cs[2], q = cs[3], alpha = cs[4])
  pkg <- robustness_value(cs[1], cs[2], q = cs[3], alpha = if (cs[4] == 0) 1 else cs[4])
  stopifnot(abs(mine - as.numeric(pkg)) < 1e-12)
}
stopifnot(rv(1.2, 300, alpha = 0.05) == 0)                                    # not significant: RV_alpha = 0
stopifnot(abs(rv(10, 100) - 0.5 * (sqrt(1 + 4) - 1)) < 1e-12)                 # f = 1 again
# bias and adjusted standard error
for (r2 in list(c(0.1, 0.2), c(0.5, 0.05), c(0.287, 0.287))) {
  stopifnot(abs(bias_bound(r2[1], r2[2], 0.023, 7997) - sensemakr::bias(se = 0.023, dof = 7997, r2dz.x = r2[2], r2yz.dx = r2[1])) < 1e-12,
            abs(adj_se(r2[1], r2[2], 0.023, 7997) - sensemakr::adjusted_se(se = 0.023, dof = 7997, r2dz.x = r2[2], r2yz.dx = r2[1])) < 1e-12)
}
# the robustness value is the equal-strength confounder that removes the estimate: bias at
# (RV, RV) equals |estimate|
est <- 0.6961; se <- 0.0229; dfx <- 7997; rr <- rv(est / se, dfx)
stopifnot(abs(bias_bound(rr, rr, se, dfx) - est) < 1e-12)
# benchmark bounds (Cinelli and Hazlett's formula as sensemakr implements it)
for (k in 1:3) {
  mine <- bench_r2(0.07, 0.15, kd = k, ky = k); pkg <- ovb_partial_r2_bound(r2dxj.x = 0.07, r2yxj.dx = 0.15, kd = k, ky = k)
  stopifnot(abs(mine$r2dz - pkg$r2dz.x) < 1e-12, abs(mine$r2yz - pkg$r2yz.dx) < 1e-12)
}
mine <- bench_r2(0.07, 0.15, kd = 1.7, ky = 2.4); pkg <- ovb_partial_r2_bound(r2dxj.x = 0.07, r2yxj.dx = 0.15, kd = 1.7, ky = 2.4)
stopifnot(abs(mine$r2dz - pkg$r2dz.x) < 1e-12, abs(mine$r2yz - pkg$r2yz.dx) < 1e-12)

# Lee bounds, hand-computed: q1 = 1, q0 = 0.8, trim 0.2 of the five treated outcomes 1..5;
# control mean 1: lower = mean(1:4) - 1 = 1.5, upper = mean(2:5) - 1 = 2.5
yl <- c(1:5, 1, 1, 1, 1, NA); dl <- rep(1:0, each = 5); sl <- as.integer(!is.na(yl))
lb <- lee_bounds(yl, dl, sl)
stopifnot(abs(lb[["lo"]] - 1.5) < 1e-12, abs(lb[["hi"]] - 2.5) < 1e-12, abs(attr(lb, "p_trim") - 0.2) < 1e-12,
          identical(attr(lb, "trimmed"), "treated"))
# fractional trimming: q1 = 1, q0 = 0.9 (10 controls, one missing), trim 0.1 of five values, keep
# mass 4.5: lower = (1+2+3+4+0.5*5)/4.5 - 2, upper = (5+4+3+2+0.5*1)/4.5 - 2
yf <- c(1:5, 2, 2, 2, 2, 2, 2, 2, 2, 2, NA); df_ <- c(rep(1, 5), rep(0, 10)); sf <- as.integer(!is.na(yf))
lf <- lee_bounds(yf, df_, sf)
stopifnot(abs(lf[["lo"]] - (12.5 / 4.5 - 2)) < 1e-12, abs(lf[["hi"]] - (14.5 / 4.5 - 2)) < 1e-12)
# equal retention: no trimming, both bounds equal the complete-case difference
ye <- c(1, 2, 3, NA, 0, 1, 1, NA); de <- rep(1:0, each = 4); se_ <- as.integer(!is.na(ye))
le <- lee_bounds(ye, de, se_); stopifnot(abs(le[["lo"]] - (2 - 2 / 3)) < 1e-12, abs(le[["hi"]] - (2 - 2 / 3)) < 1e-12)
# more retention among controls: the controls are trimmed, and relabelling the arms mirrors the bounds
lm_ <- lee_bounds(yl, 1 - dl, sl)
stopifnot(identical(attr(lm_, "trimmed"), "control"), abs(lm_[["lo"]] + lb[["hi"]]) < 1e-12, abs(lm_[["hi"]] + lb[["lo"]]) < 1e-12)
# Manski bounds, hand-computed (Part 1 data): arm 1 [1.75, 3.00], arm 0 [0.875, 3.375], effect [-1.625, 2.125]
stopifnot(abs(arms["1", "lo"] - 1.75) < 1e-12, abs(arms["1", "hi"] - 3) < 1e-12, abs(arms["0", "lo"] - 0.875) < 1e-12,
          abs(arms["0", "hi"] - 3.375) < 1e-12, abs(mb[["lo"]] + 1.625) < 1e-12, abs(mb[["hi"]] - 2.125) < 1e-12)

# Rosenbaum: zero differences are dropped; gamma_star solves p = alpha; no bias needed when p(1) >= alpha
stopifnot(abs(rosenbaum_p(c(pd, 0, 0), 1.7) - rosenbaum_p(pd, 1.7)) < 1e-15)
gs <- gamma_star(pd, 0.05); stopifnot(gs > 1, abs(rosenbaum_p(pd, gs) - 0.05) < 1e-9)
stopifnot(gamma_star(c(1, -1, 2, -2), 0.05) == 1)
# the upper bound at gamma is the binomial tail with success probability gamma / (1 + gamma)
stopifnot(abs(rosenbaum_p(pd, 3) - sum(dbinom(35:50, 50, 3 / 4))) < 1e-12)

# Oster: approximation by hand; exact delta of Proposition 3 is a root of the cubic of Proposition 2
stopifnot(abs(oster_delta(b0, r0, b1, r1, rmax) - 0.7 * 0.15 / (0.2 * 0.25)) < 1e-12,
          abs(oster_beta(b0, r0, b1, r1, rmax, 1) - (0.7 - 0.2 * 0.25 / 0.15)) < 1e-12,
          abs(oster_beta(b0, r0, b1, r1, rmax, 0) - b1) < 1e-15)
for (bh in c(0, 0.2, -0.1)) {
  de_ <- oster_delta_exact(b0, r0, b1, r1, rmax, var_y = 1.4, var_x = 0.25, tau_x = 0.2, beta = bh)
  stopifnot(is.finite(de_), abs(oster_cubic(b1 - bh, de_, b0, r0, b1, r1, rmax, 1.4, 0.25, 0.2)) < 1e-12)
}

# OLS helper against lm(); 2SLS against AER::ivreg (homoskedastic standard errors)
i <- 1:200; z <- rep(0:1, 100); x <- cos(i); dd <- as.integer(sin(1.7 * i) + 0.8 * z > 0.3)
yy <- 1 + 0.5 * dd + 0.3 * x + 0.2 * z + sin(2.3 * i)
o <- ols(yy, cbind(1, dd, x)); fl <- summary(lm(yy ~ dd + x))$coefficients
stopifnot(all(abs(o$coef - fl[, 1]) < 1e-12), all(abs(o$se - fl[, 2]) < 1e-12))
fit <- tsls(yy, dd, z, cbind(1, x))
iv <- summary(AER::ivreg(yy ~ dd + x | z + x))$coefficients
stopifnot(abs(fit$est - iv["dd", 1]) < 1e-10, abs(fit$se - iv["dd", 2]) < 1e-10,
          abs(fit$lo - (fit$est - qnorm(0.975) * fit$se)) < 1e-12)
# Conley et al.'s union of intervals: contains the 2SLS interval when the range contains 0; equals
# the union over the two end points (the lower end is concave and the upper end convex in gamma);
# a single gamma gives the 2SLS interval of y - gamma z
u1 <- conley_uci(fit, c(-0.1, 0.3))
stopifnot(u1[["lo"]] <= fit$lo, u1[["hi"]] >= fit$hi)
ends <- rbind(tsls(yy + 0.1 * z, dd, z, cbind(1, x))[c("lo", "hi")], tsls(yy - 0.3 * z, dd, z, cbind(1, x))[c("lo", "hi")])
stopifnot(abs(u1[["lo"]] - min(unlist(ends[, "lo"]))) < 1e-12, abs(u1[["hi"]] - max(unlist(ends[, "hi"]))) < 1e-12)
u2 <- conley_uci(fit, c(0.2, 0.2)); f2 <- tsls(yy - 0.2 * z, dd, z, cbind(1, x))
stopifnot(abs(u2[["lo"]] - f2$lo) < 1e-12, abs(u2[["hi"]] - f2$hi) < 1e-12)
# Imbens-Manski critical value: 1.96 for a point, towards 1.645 for a wide set
c0 <- attr(im_ci(1, 1, 0.1, 0.1), "c"); c1 <- attr(im_ci(0, 10, 0.1, 0.1), "c"); cm <- attr(im_ci(0, 0.1, 0.1, 0.05), "c")
stopifnot(abs(c0 - qnorm(0.975)) < 1e-9, abs(c1 - qnorm(0.95)) < 1e-6, cm > qnorm(0.95), cm < qnorm(0.975),
          abs(pnorm(cm + 0.1 / 0.1) - pnorm(-cm) - 0.95) < 1e-9)
# pair matching: greedy nearest neighbour without replacement, treated in decreasing x, caliper
pm <- pair_match(c(1, 0, 0.05, 0.9, 3, 5), c(1, 1, 0, 0, 0, 1), caliper = 0.2)
stopifnot(identical(pm$t, c(1L, 2L)), identical(pm$c, c(4L, 3L)))

# sens_fns.R defines functions only: no data generation and no seeds
src <- readLines("sens_fns.R")
stopifnot(!any(grepl("\\b(rnorm|rbinom|runif|sample|set\\.seed)\\(", src)))

cat("test_sens_fns: OK\n")
