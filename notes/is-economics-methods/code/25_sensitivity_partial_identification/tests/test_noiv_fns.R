# tests/test_noiv_fns.R
# Unit tests for noiv_fns.R (corrections without an instrument, Sections 3.10, 4.9, 6.11), on small
# fixed inputs. Run from the code directory:  Rscript tests/test_noiv_fns.R
# Part 1 checks the copula correction, Part 2 the instrument built from heteroskedasticity against
# AER::ivreg with sandwich variances, Part 3 the closed forms behind the large-sample limits.
source("noiv_fns.R")
near <- function(a, b, tol = 1e-10) stopifnot(all(abs(as.numeric(a) - as.numeric(b)) < tol))
i <- 1:400; x <- cos(1.3 * i); H <- rep(0:1, 200); u <- sin(2.1 * i)
v <- u + (0.4 + 0.9 * H) * cos(3.7 * i); d <- 0.5 * x + 0.3 * H + v; y <- 1 + 0.2 * d + 0.4 * x - 0.1 * H + 0.7 * u + sin(5.3 * i)

## ---- Part 1: copula correction -------------------------------------------------------------
s <- normal_score(d)
stopifnot(all(is.finite(s)), abs(max(s) - qnorm(400 / 401)) < 1e-12, all(diff(s[order(d)]) > 0))      # finite at the largest observation
near(normal_score(c(3, 1, 1, 2)), qnorm(c(4, 2, 2, 3) / 5))                                          # ties get one value
f <- copula_fit(y, d, cbind(1, x)); l <- summary(lm(y ~ d + s + x))$coefficients
near(c(f$est, f$se, f$add, f$add_se), c(l["d", 1:2], l["s", 1:2])); near(f$r, cor(d, s))
# the score of a 0/1 regressor takes two values and is an affine function of the regressor
b <- as.integer(d > 0.3); near(cor(b, normal_score(b)), 1); stopifnot(anyNA(coef(lm(y ~ b + normal_score(b) + x))))
# a lognormal regressor: the exact score is the standardized log, qnorm(F(d)) = (log d - m) / s
dl <- exp(0.3 + 0.8 * s); near(qnorm(plnorm(dl, 0.3, 0.8)), (log(dl) - 0.3) / 0.8, 1e-8)
# the bootstrap on sorted weights equals a refit on the resampled rows, with and without ties in d
for (dd in list(d, round(d, 1))) {
  set.seed(5); b1 <- copula_boot(y, dd, cbind(1, x), 3)
  set.seed(5); o <- order(dd); b2 <- replicate(3, { k <- o[sample.int(400, 400, TRUE)]; copula_fit(y[k], dd[k], cbind(1, x[k]))$est })
  near(b1, b2, 1e-9)
}

## ---- Part 2: instrument from heteroskedasticity ----------------------------------------------
suppressPackageStartupMessages({library(AER); library(sandwich)})
g <- het_iv(y, d, cbind(1, x, H), H)
vh <- resid(lm(d ~ x + H)); yt <- resid(lm(y ~ x + H)); h <- (H - mean(H)) * vh
iv <- ivreg(y ~ d + x + H | h + x + H)
near(g$est, coef(iv)["d"], 1e-9); near(g$se_usual, sqrt(vcovHC(iv, type = "HC0")["d", "d"]), 1e-9)
near(g$est, g$cov_ratio, 1e-9)                                                                        # Theorem 8 (i), sample version
m <- function(a, k) mean(a[H == k]); near(g$est, (m(vh * yt, 1) - m(vh * yt, 0)) / (m(vh^2, 1) - m(vh^2, 0)), 1e-9)   # two groups
fs <- lm(d ~ h + x + H); near(g$F, coef(fs)["h"]^2 / vcovHC(fs, type = "HC0")["h", "h"], 1e-7)
bp <- lm(I(vh^2) ~ H); near(g$bp_t, coef(bp)["H"] / sqrt(vcovHC(bp, type = "HC0")["H", "H"]), 1e-8)

## ---- Part 3: closed forms for the limits -----------------------------------------------------
G <- emg(0.6, 0.8); I <- function(q) integrate(q, -8, 40, rel.tol = 1e-11, subdivisions = 2000L)$value
near(c(I(G$dens), I(function(t) t * G$dens(t)), I(function(t) t^2 * G$dens(t)), I(function(t) t^3 * G$dens(t))), c(1, 0, 1, G$skew), 1e-7)
for (q in c(-1.5, 0, 2)) {
  near(G$lower(q), integrate(G$dens, -Inf, q, rel.tol = 1e-11)$value, 1e-8); near(G$lower(q) + G$upper(q), 1)
  k <- function(n) dnorm(n / 0.6) / 0.6 * dexp(q + 0.8 - n, 1 / 0.8)                                  # joint density of N and D
  near(G$EN(q), integrate(function(n) n * k(n), -8, q + 0.8, rel.tol = 1e-11)$value / integrate(k, -8, q + 0.8, rel.tol = 1e-11)$value, 1e-7)
}
# under the copula assumptions the correction has no asymptotic bias and add tends to rho sigma_eps
sdl <- sqrt(exp(1) * (exp(1) - 1)); P <- proj_limit(function(z) 0.39 * z, function(z) (exp(z) - exp(0.5)) / sdl, identity, dnorm, -12, 14)
near(c(P$bias, P$add, P$r, P$ols_bias), c(0, 0.39, 1 / sqrt(exp(1) - 1), 0.39 / sqrt(exp(1) - 1)), 1e-7)

src <- readLines("noiv_fns.R"); stopifnot(!any(grepl("\\b(rnorm|rbinom|runif|rexp|set\\.seed)\\(", src)))   # functions only
cat("test_noiv_fns: OK\n")
