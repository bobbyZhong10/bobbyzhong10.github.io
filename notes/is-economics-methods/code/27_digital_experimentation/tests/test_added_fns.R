# tests/test_added_fns.R
# Unit tests of added_fns.R (chapter 27, scripts 07 to 11). Toy data are written out by hand, or drawn with the
# test-only seeds 253901-253909 (no registered block uses them). Run from the code directory:
#   Rscript tests/test_added_fns.R
source("added_fns.R")
near <- function(a, b, tol = 1e-12) all(abs(a - b) < tol)

## ---- v_a(k, a) = P(chi2_{k+2} <= a) / P(chi2_k <= a) (Morgan and Rubin 2012, Theorem 3.1, eq. 9, p. 1271) -----
for (k in 1:6) stopifnot(v_a(k, Inf) == 1)
grid <- c(0.05, 0.3, 1, 2, 4, 8, 15)
for (k in 1:6) {
  v <- v_a(k, grid)
  stopifnot(all(diff(v) > 0), all(v < 1), all(v > 0))                          # increasing in a, below 1
  stopifnot(near(v, pchisq(grid, k + 2) / pchisq(grid, k)))
  # v_a is E[M | M <= a] / k for M ~ chi2_k (independent check by numerical integration)
  e <- sapply(grid, function(a) integrate(function(m) m * dchisq(m, k), 0, a)$value / pchisq(a, k) / k)
  stopifnot(near(v, e, 1e-6))
}
# k = 1: the truncated standard normal, E[Z^2 | |Z| <= c] = 1 - 2 c phi(c) / (2 Phi(c) - 1)
cc <- c(0.3, 1, 1.645, 2.5)
stopifnot(near(v_a(1, cc^2), 1 - 2 * cc * dnorm(cc) / (2 * pnorm(cc) - 1), 1e-12))

## ---- mahal_dist: hand computation (k = 1) and affine invariance (k = 2) ----------------------------------------
# x = 1..6, first three treated: mean difference -3, var(x) = 3.5, n p (1 - p) = 1.5, M = 1.5 * 9 / 3.5
stopifnot(near(mahal_dist(cbind(1:6), c(1, 1, 1, 0, 0, 0)), 1.5 * 9 / 3.5))
set.seed(253901)
X <- cbind(rnorm(60), rexp(60)); d <- integer(60); d[sample.int(60, 25)] <- 1L
A <- matrix(c(2, 1, -0.5, 3), 2); Xa <- sweep(X %*% A, 2, c(10, -4), "+")
stopifnot(near(mahal_dist(X, d), mahal_dist(Xa, d), 1e-9))
dd <- colMeans(X[d == 1, ]) - colMeans(X[d == 0, ])
stopifnot(near(mahal_dist(X, d), drop(t(dd) %*% solve(cov(X) * (1 / 25 + 1 / 35)) %*% dd), 1e-10))

## ---- rerandomize: first accepted assignment; a = Inf returns the first complete-randomization draw -----------
set.seed(253902)
X <- cbind(rnorm(200), rnorm(200), runif(200)); a <- qchisq(0.2, 3)
d1 <- rerandomize(X, 100, a, seed = 253903)
stopifnot(sum(d1) == 100, all(d1 %in% c(0L, 1L)), length(d1) == 200, mahal_dist(X, d1) <= a,
          identical(d1, rerandomize(X, 100, a, seed = 253903)),
          attr(d1, "tries") >= 1, near(attr(d1, "M"), mahal_dist(X, d1), 1e-10))
d_inf <- rerandomize(X, 100, Inf, seed = 253904)
set.seed(253904); i <- sample.int(200, 100)
stopifnot(attr(d_inf, "tries") == 1L, identical(which(d_inf == 1L), sort(i)))
# "the first accepted draw": replay the stream candidate by candidate and stop at the first M <= a
a_lo <- qchisq(0.01, 3); d_lo <- rerandomize(X, 100, a_lo, seed = 253903)
set.seed(253903); tr <- 0L
repeat { tr <- tr + 1L; i <- sample.int(200, 100); dc <- integer(200); dc[i] <- 1L; if (mahal_dist(X, dc) <= a_lo) break }
stopifnot(attr(d_lo, "tries") == tr, identical(which(d_lo == 1L), sort(i)), mahal_dist(X, d_lo) <= a_lo)

## ---- perm_within: treated count per stratum and the multiset inside each stratum are kept ---------------------
s <- rep(1:3, c(5, 7, 4)); d <- c(1, 1, 0, 0, 0, 1, 1, 1, 0, 0, 0, 0, 1, 0, 0, 0)
dp <- perm_within(d, s, seed = 253905)
stopifnot(identical(as.numeric(tapply(dp, s, sum)), as.numeric(tapply(d, s, sum))),
          all(sapply(1:3, function(g) identical(sort(dp[s == g]), sort(d[s == g])))),
          identical(dp, perm_within(d, s, seed = 253905)))
moved <- sapply(253906 + 0:30, function(sd) !identical(perm_within(d, s, seed = sd), d))
stopifnot(any(moved))
# the stratified assignment drawn for a design keeps the planned count in every stratum
sg <- rep(1:4, c(11, 20, 9, 30)); sh <- c(0.5, 0.5, 0.5, 0.25)
w <- assign_strat(sg, sh, seed = 253907)
stopifnot(identical(as.numeric(tapply(w, sg, sum)), as.numeric(floor(sh * c(11, 20, 9, 30)))))

## ---- lin_est (Lin 2013, section 2.2, p. 298: Y on T, z and T (z - zbar); HC2 standard error) -----------------
# (i) covariate unrelated to the outcome inside each arm (both within-arm slopes exactly zero): Lin = difference in
#     means, although the covariate is unbalanced (arm 1 mean 0, arm 0 mean 3)
y <- c(2, 5, 2, 3, 1, 1, 1, 5); x <- c(-1, 0, 1, 0, 2, 3, 4, 3); d <- c(1, 1, 1, 1, 0, 0, 0, 0)
stopifnot(near(lin_est(y, d, cbind(x))$est, 3 - 2, 1e-12))
# (ii) nonzero within-arm slopes, by hand: arm 1 x = (0, 1, 2), y = (1, 3, 2): mean x 1, mean y 2, slope 1/2;
#      arm 0 x = (1, 2, 3, 6), y = (2, 0, 1, 1): mean x 3, mean y 1, slope -1/14; overall mean x 15/7.
#      Lin = [2 - (1/2)(1 - 15/7)] - [1 - (-1/14)(3 - 15/7)] = difference in means 1 + 4/7 - 6/98 = 1 + 25/49
y <- c(1, 3, 2, 2, 0, 1, 1); x <- c(0, 1, 2, 1, 2, 3, 6); d <- c(1, 1, 1, 0, 0, 0, 0)
l <- lin_est(y, d, cbind(x))
stopifnot(near(l$est, 1 + 25 / 49, 1e-12))
# against estimatr::lm_lin (centred covariates, full interaction, HC2) on simulated data with three covariates
set.seed(253908)
n <- 300; Z <- cbind(rnorm(n), rexp(n), rbinom(n, 1, 0.3)); dd <- integer(n); dd[sample.int(n, 120)] <- 1L
yy <- 1 + Z %*% c(1, -0.5, 2) + dd * (0.4 + 0.8 * Z[, 1]) + rnorm(n)
ll <- lin_est(drop(yy), dd, Z)
df <- data.frame(y = drop(yy), d = dd, z1 = Z[, 1], z2 = Z[, 2], z3 = Z[, 3])
ref <- estimatr::lm_lin(y ~ d, covariates = ~ z1 + z2 + z3, data = df, se_type = "HC2")
stopifnot(near(ll$est, unname(coef(ref)["d"]), 1e-10), near(ll$se, unname(ref$std.error["d"]), 1e-10))
# Lin's identity on the same data: [mean y1 - b1'(mean x1 - mean x)] - [mean y0 - b0'(mean x0 - mean x)]
b1 <- coef(lm(yy[dd == 1] ~ Z[dd == 1, ]))[-1]; b0 <- coef(lm(yy[dd == 0] ~ Z[dd == 0, ]))[-1]; zb <- colMeans(Z)
stopifnot(near(ll$est, (mean(yy[dd == 1]) - sum(b1 * (colMeans(Z[dd == 1, ]) - zb))) -
                       (mean(yy[dd == 0]) - sum(b0 * (colMeans(Z[dd == 0, ]) - zb))), 1e-10))

## ---- cuped_est: theta = cov(y, x) / var(x) pooled; estimate = difference in means - theta (mean x1 - mean x0) -
# x = 1..6, y = (2, 1, 4, 3, 6, 8), odd units treated: Sxy = 22, Sxx = 17.5, theta = 22 / 17.5, mean x1 - mean x0 = -1,
# difference in means 0, so the CUPED estimate is 22 / 17.5
x <- 1:6; y <- c(2, 1, 4, 3, 6, 8); d <- c(1, 0, 1, 0, 1, 0)
cu <- cuped_est(y, d, x)
stopifnot(near(cu$theta, 22 / 17.5), near(cu$est, 22 / 17.5))
yc <- y - 22 / 17.5 * (x - 3.5)
stopifnot(near(cu$se, sqrt(var(yc[d == 1]) / 3 + var(yc[d == 0]) / 3)))

## ---- dim_est and strat_est (hand) -------------------------------------------------------------------------------
# strata: 1 = units 1-4 (treated y 4, 6; control 1, 3), 2 = units 5-10 (treated 10, 12; control 2, 4, 6, 8)
s <- c(1, 1, 1, 1, 2, 2, 2, 2, 2, 2); d <- c(1, 0, 1, 0, 1, 0, 0, 1, 0, 0); y <- c(4, 1, 6, 3, 10, 2, 4, 12, 6, 8)
st <- strat_est(y, d, s)
stopifnot(near(st$est, 0.4 * 3 + 0.6 * 6), near(st$se, sqrt(0.16 * (1 + 1) + 0.36 * (1 + (20 / 3) / 4))))
dm <- dim_est(y, d)
stopifnot(near(dm$est, mean(c(4, 6, 10, 12)) - mean(c(1, 3, 2, 4, 6, 8))),
          near(dm$se, sqrt(var(c(4, 6, 10, 12)) / 4 + var(c(1, 3, 2, 4, 6, 8)) / 6)))

## ---- wald_est: ITT / first stage = just-identified 2SLS; HC1 standard error against ivreg + sandwich ---------
set.seed(253909)
n <- 2000; z <- integer(n); z[sample.int(n, 1000)] <- 1L; c_ <- rbinom(n, 1, 0.4); dz <- z * c_
yz <- 3 + 2 * c_ + dz * 0.7 + rnorm(n, 0, 2)
w <- wald_est(yz, dz, z)
fit <- ivreg::ivreg(yz ~ dz | z)
stopifnot(near(w$est, w$itt / w$fs, 1e-12), near(w$est, unname(coef(fit)[2]), 1e-10),
          near(w$tsls, unname(coef(fit)[2]), 1e-10),
          near(w$se, sqrt(sandwich::vcovHC(fit, type = "HC1")[2, 2]), 1e-10),
          near(w$itt, mean(yz[z == 1]) - mean(yz[z == 0])), near(w$fs, mean(dz[z == 1]) - mean(dz[z == 0])))

## ---- ri_pvalue: Monte Carlo p-value (1 + #{|T_b| >= |T_obs|}) / (B + 1) and its standard error ---------------
s <- rep(1:2, each = 20); d <- rep(rep(c(1, 0), each = 10), 2); y <- 100 * d + seq(0, 1, length.out = 40)
for (sch in c("within", "across")) for (stt in c("strat", "dim")) {
  p <- ri_pvalue(y, d, s, B = 199, seed = 253901, scheme = sch, stat = stt)
  stopifnot(near(p$p, 1 / 200), near(p$mcse, sqrt(p$p * (1 - p$p) / 199)), p$B == 199)
}
set.seed(253902); yr <- rnorm(40) + s
p1 <- ri_pvalue(yr, d, s, B = 499, seed = 253903)
stopifnot(p1$p > 0, p1$p <= 1, near(p1$p * 500, round(p1$p * 500), 1e-9),
          identical(p1, ri_pvalue(yr, d, s, B = 499, seed = 253903)))
# the stratified statistic is unchanged by a constant added inside each stratum, so is its within-stratum p-value
p2 <- ri_pvalue(yr + c(0, 50)[s], d, s, B = 499, seed = 253903)
stopifnot(identical(p1$p, p2$p))
# the permutation draws keep the stratum counts under "within" and only the total under "across"
D <- ri_draws(d, s, B = 50, scheme = "within", seed = 253904)
stopifnot(nrow(D) == 50, all(D %*% (s == 1) == 10), all(D %*% (s == 2) == 10))
D <- ri_draws(d, s, B = 50, scheme = "across", seed = 253904)
stopifnot(all(rowSums(D) == 20), any(D %*% (s == 1) != 10))

## ---- design functions take no outcome --------------------------------------------------------------------------
for (f in c("lumen_design_rule", "rerandomize", "perm_within", "assign_strat", "mahal_dist")) {
  fm <- names(formals(get(f)))
  stopifnot(!any(fm %in% c("y", "y0", "y1", "outcome", "yobs")),
            !any(grepl("lumen_outcomes_added|y0|y1", deparse(body(get(f))))))
}
cat("test_added_fns: OK\n")
