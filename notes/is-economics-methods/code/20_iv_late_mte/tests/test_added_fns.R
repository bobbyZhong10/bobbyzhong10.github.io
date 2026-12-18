# tests/test_added_fns.R
# Unit tests of added_fns.R (chapter 20 added blocks). Run from the code directory:
#   Rscript tests/test_added_fns.R
source("added_fns.R")

## ---- wald_by_cell: two-cell toy computed by hand ------------------------------------
# cell 1: z = 1 rows (d, y) = (1, 5), (1, 3), (0, 1); z = 0 rows (1, 2), (0, 0)
# cell 2: z = 1 rows (1, 10), (0, 4); z = 0 rows (0, 2), (0, 6)
y <- c(5, 3, 1, 2, 0, 10, 4, 2, 6); d <- c(1, 1, 0, 1, 0, 1, 0, 0, 0)
z <- c(1, 1, 1, 0, 0, 1, 1, 0, 0);  g <- c(1, 1, 1, 1, 1, 2, 2, 2, 2)
w <- wald_by_cell(y, d, z, g)
stopifnot(identical(names(w)[1:5], c("cell", "fs", "rf", "wald", "n")))
fs1 <- 2 / 3 - 1 / 2; rf1 <- 3 - 1; fs2 <- 1 / 2 - 0; rf2 <- 7 - 4
stopifnot(abs(w$fs[1] - fs1) < 1e-12, abs(w$rf[1] - rf1) < 1e-12, abs(w$wald[1] - rf1 / fs1) < 1e-12, w$n[1] == 5,
          abs(w$fs[2] - fs2) < 1e-12, abs(w$rf[2] - rf2) < 1e-12, abs(w$wald[2] - rf2 / fs2) < 1e-12, w$n[2] == 4)

## ---- kappa_w: mean equals the complier share on a toy with known types ----------------
# p_Z = 0.5; 2 always-takers, 4 compliers, 2 never-takers, each type split evenly over z
z <- c(1, 0, 1, 1, 0, 0, 1, 0)
d <- c(1, 1, 1, 1, 0, 0, 0, 0)          # AT, AT, C(z=1), C(z=1), C(z=0), C(z=0), NT, NT
k <- kappa_w(z, d, rep(0.5, 8))
stopifnot(abs(mean(k) - 4 / 8) < 1e-12)
stopifnot(all(abs(k[3:6] - 1) < 1e-12))                       # compliers carry kappa = 1
# unequal p_Z by cell: p = 0.25 in cell A (4 rows: one C at z=1, one AT at z=0, two NT at z=0... balanced in expectation only)
# exact version: in each cell the z-split equals p, so the mean of kappa equals the share of compliers exactly
zA <- c(1, 0, 0, 0, 1, 0, 0, 0); dA <- c(1, 1, 1, 1, 0, 0, 0, 0)   # p = 0.25: AT (z=1, z=0 x3), NT (z=1, z=0 x3)
kA <- kappa_w(zA, dA, rep(0.25, 8))
stopifnot(abs(mean(kA) - 0) < 1e-12)                          # no compliers in this cell
zB <- c(1, 0, 0, 0); dB <- c(1, 0, 0, 0)                        # p = 0.25: four compliers
stopifnot(abs(mean(kappa_w(zB, dB, rep(0.25, 4))) - 1) < 1e-12)

## ---- two-stage least squares and its HC1 standard error --------------------------
set.seed(1)
n <- 3000; gg <- sample(1:3, n, TRUE, prob = c(.5, .3, .2)); pz <- c(.2, .8, .3)[gg]
zz <- rbinom(n, 1, pz); u <- runif(n); dd <- as.integer(u < pnorm(c(-.8, -.2, .4)[gg] + c(1.2, 1, .8)[gg] * zz))
yy <- 50 + 3 * gg^2 - 10 * u + dd * (6 - 8 * u) + rnorm(n, 0, 3)
f <- tsls(yy, cbind(1, gg, dd), cbind(1, gg, zz))
iv <- ivreg::ivreg(yy ~ gg + dd | gg + zz)
stopifnot(max(abs(f$coef - unname(coef(iv)))) < 1e-8,
          max(abs(f$se - sqrt(diag(sandwich::vcovHC(iv, type = "HC1"))))) < 1e-8)

## ---- saturated 2SLS = weighted average of cell Wald ratios (sample identity) ---------
s <- tsls_sat(yy, dd, zz, gg); wb <- wald_by_cell(yy, dd, zz, gg); sw <- sat2sls_weights(dd, zz, gg)
stopifnot(abs(sum(sw) - 1) < 1e-12, all(sw > 0), abs(s$est - sum(sw * wb$wald)) < 1e-10)
# weights are n_x * Var(E_n[D | x, z] | x), normalised
vx <- sapply(1:3, function(x) { i <- gg == x; p <- mean(zz[i]); p * (1 - p) * wb$fs[x]^2 * sum(i) })
stopifnot(max(abs(sw - vx / sum(vx))) < 1e-12)

## ---- dummies as controls, a single instrument: weights n p (1 - p) fs ----------------
c2 <- tsls_dummies(yy, dd, zz, gg)
wd <- sapply(1:3, function(x) { i <- gg == x; p <- mean(zz[i]); p * (1 - p) * wb$fs[x] * sum(i) })
stopifnot(abs(c2$est - sum(wd / sum(wd) * wb$wald)) < 1e-10)

## ---- linear-covariate 2SLS: the cell-moment decomposition reproduces the estimate ---
un <- tsls_unsat(yy, dd, zz, gg)
mom <- cell_moments(yy, dd, zz, gg)
dc <- lin2sls_decomp(mom$px, mom$pz, mom$x, mom$mY, mom$mD)
stopifnot(abs(un$est - dc$beta) < 1e-8,
          abs(dc$beta - (sum(dc$omega * wb$wald) + dc$B)) < 1e-10,
          max(abs(rowSums(dc$lambda) - dc$net_level)) < 1e-12, abs(sum(dc$net_level)) < 1e-12)

## ---- kappa-weighted complier LATE: ratio of summed reduced forms to first stages ------
kl <- kappa_late(yy, dd, zz, gg)
stopifnot(abs(kl$est - sum(wb$n * wb$rf) / sum(wb$n * wb$fs)) < 1e-10, is.finite(kl$se), kl$se > 0,
          abs(kl$lo - (kl$est - qnorm(0.975) * kl$se)) < 1e-12)
# the same estimate from kappa_w directly: E[kappa Y (D / p - (1 - D) / (1 - p))] / E[kappa]
ph <- ave(zz, gg); kk <- kappa_w(zz, dd, ph)
stopifnot(abs(kl$est - sum(kk * yy * (dd / ph - (1 - dd) / (1 - ph))) / sum(kk)) < 1e-10)

## ---- density-inequality statistic: hand toy ------------------------------------
# two bins split at 0; z = 1: (y, d) = (-1, 1), (1, 1), (1, 0), (-1, 0); z = 0: (-1, 1), (-1, 0)
y <- c(-1, 1, 1, -1, -1, -1); d <- c(1, 1, 0, 0, 1, 0); z <- c(1, 1, 1, 1, 0, 0)
st <- late_ineq_stat(y, d, z, bins = c(-Inf, 0, Inf))
cl <- st$cells
# theta(bin 1, d = 1) = P(y<=0, D=1 | Z=1) - P(y<=0, D=1 | Z=0) = 1/4 - 1/2 = -1/4 (a violation)
th <- cl$theta[cl$bin == 1 & cl$d == 1]
stopifnot(abs(th - (-1 / 4)) < 1e-12)
# theta(bin 1, d = 0) = P(y<=0, D=0 | Z=0) - P(y<=0, D=0 | Z=1) = 1/2 - 1/4
stopifnot(abs(cl$theta[cl$bin == 1 & cl$d == 0] - 1 / 4) < 1e-12)
stopifnot(abs(st$stat - max(-cl$theta / cl$se, na.rm = TRUE)) < 1e-12)

## ---- the test: reproducible, a p-value in (0, 1], small under a gross violation -------
set.seed(3)
n <- 4000; z <- rbinom(n, 1, .5); u <- runif(n); d <- as.integer(u < .3 + .4 * z); y <- rnorm(n) + d
t1 <- late_ineq_test(y, d, z, bins = 8, B = 199, seed = 11); t2 <- late_ineq_test(y, d, z, bins = 8, B = 199, seed = 11)
stopifnot(identical(t1, t2), t1$p > 0, t1$p <= 1)
yv <- y - 3 * z                                                # a gross exclusion violation
stopifnot(late_ineq_test(yv, d, z, bins = 8, B = 199, seed = 11)$p < 0.05)

## ---- balance test: with one covariate the Wald statistic is the squared t ----------
set.seed(4); x1 <- rnorm(500); zb <- rbinom(500, 1, .5)
bt <- balance_test(zb, cbind(x1 = x1))
stopifnot(abs(bt$wald - (bt$coef$est[bt$coef$term == "x1"] / bt$coef$se[bt$coef$term == "x1"])^2) < 1e-10,
          abs(bt$p_joint - pchisq(bt$wald, 1, lower.tail = FALSE)) < 1e-12)

## ---- shift-share helpers ----------------------------------------------------------------
S <- matrix(c(.5, .5, 0, .2, .3, .5), 2, byrow = TRUE); gk <- c(1, 2, 3)
stopifnot(max(abs(ss_instrument(S, gk) - c(1.5, 2.3))) < 1e-12)
G <- matrix(c(1, 2, 3, 3, 2, 1), 3)                            # two re-draws of the shocks
stopifnot(max(abs(ss_expected(S, G) - drop(S %*% rowMeans(G)))) < 1e-12)
sl <- iv_slope(y = c(1, 3, 2, 5), x = c(0, 2, 1, 4), z = c(0, 1, 1, 2))
stopifnot(abs(sl$est - cov(c(0, 1, 1, 2), c(1, 3, 2, 5)) / cov(c(0, 1, 1, 2), c(0, 2, 1, 4))) < 1e-12)
# shock-level equivalence (Borusyak, Hull and Jaravel 2022, Proposition 1): same coefficient as the unit-level IV
set.seed(5); Sx <- matrix(rgamma(300 * 20, 0.3), 300); Sx <- Sx / rowSums(Sx); gx <- rnorm(20, 1, 2)
zx <- ss_instrument(Sx, gx); vx <- rnorm(300); xx <- 1 + zx + vx; yx <- 2 + 0.5 * xx + 0.8 * vx + rnorm(300)
sh <- ss_shock_iv(yx, xx, Sx, gx)
stopifnot(abs(sh$est - iv_slope(yx, xx, zx)$est) < 1e-10, is.finite(sh$se), sh$se > 0)
mx <- rep(1, 20)                                                # recentred: shock-level instrument g - mu
stopifnot(abs(ss_shock_iv(yx, xx, Sx, gx - mx)$est - iv_slope(yx, xx, zx - ss_instrument(Sx, mx))$est) < 1e-10)
cat("test_added_fns: OK\n")
