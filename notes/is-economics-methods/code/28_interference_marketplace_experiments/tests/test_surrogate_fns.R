# tests/test_surrogate_fns.R
# Unit tests of surrogate_fns.R: the estimators against independent computations, the closed forms of Section 3.10
# against direct derivations, and the vectorized simulator against user-level data. Run from the code directory:
#   Rscript tests/test_surrogate_fns.R
# Tolerances were fixed before the first run. Test-only seeds: 265901 to 265905.
source("surrogate_fns.R")
near <- function(a, b, tol = 1e-9) all(abs(unlist(a) - unlist(b)) <= tol * pmax(1, abs(unlist(b))))
P <- SUR_PAR; v1 <- c("x", "w1"); v2 <- c("x", "w1", "w2")

## 1. population moments: the closed form of the linear model of Section 3.10 for the bias of the index
for (k in 1:4) {
  z <- SUR_CASES[k, ]; m <- sur_moments(k)
  stopifnot(near(m$tau, P$psi1 * z$eta1 + P$psi2 * z$eta2), near(m$Sigma["w1", "w1"] - (P$w1_x * P$x_sd)^2, 100))
  omega <- z$phi / (z$phi^2 + z$sd_e1^2)                                  # slope of u on w1 given x
  stopifnot(near(sur_exact(k, v1)$bias, z$eta1 * z$theta * omega - P$psi2 * z$eta2),   # confounding minus omitted channel
            near(sur_exact(k, v2)$bias, z$eta1 * z$theta * omega))
}
stopifnot(near(c(sapply(1:4, function(k) sur_exact(k, v1)$bias)), c(0, 3, 3.6, 10)), near(c(sapply(1:4, function(k) sur_moments(k)$tau)), c(7.5, 4.5, 7.5, -2.5)))

## 2. small user-level sample: estimators against direct formulas
P5 <- P; P5$N1 <- 60L; P5$N0 <- 50L; P5$n_lab <- 12L; P5$n_his <- 40L
b <- sur_base(265901L, P5); s <- surrogate_case(b, 3, P5); E <- s$E; H <- s$H
stopifnot(sum(E$d) == 60, sum(E$lab[E$d == 1]) == 12, sum(E$lab[E$d == 0]) == 12, nrow(H) == 40)
for (v in list(v1, v2)) {
  ix <- index_est(E, H, v); Z <- cbind(1, as.matrix(H[, v])); cf <- solve(t(Z) %*% Z, t(Z) %*% H$y); s2 <- sum((H$y - Z %*% cf)^2) / (40 - ncol(Z))
  V <- (s2 * solve(t(Z) %*% Z))[-1, -1]; nu <- drop(cbind(1, as.matrix(E[, v])) %*% cf)
  stopifnot(near(ix$est, mean(nu[E$d == 1]) - mean(nu[E$d == 0])),                       # slope form = arm means of the index
            near(ix$se_fixed^2, var(nu[E$d == 1]) / 60 + var(nu[E$d == 0]) / 50),          # Neyman variance of the index
            near(ix$se^2, ix$se_fixed^2 + drop(t(ix$eta) %*% V %*% ix$eta)))
  # corrected estimate: any prediction, any added constant
  a <- corrected_est(E, nu); a2 <- corrected_est(E, nu + 1000); L <- E$lab == 1
  hand <- (mean(nu[E$d == 1]) + mean((E$y - nu)[L & E$d == 1])) - (mean(nu[E$d == 0]) + mean((E$y - nu)[L & E$d == 0]))
  stopifnot(near(a$est, hand), near(a$est, a2$est, 1e-8), near(a$se, a2$se, 1e-8))
}
fo <- followed_est(E); tt <- t.test(E$y[E$lab == 1 & E$d == 1], E$y[E$lab == 1 & E$d == 0]); stopifnot(near(fo$est, -diff(tt$estimate)), near(fo$se, tt$stderr))
stopifnot(near(corrected_est(E, 0 * E$y)$est, fo$est), near(corrected_est(E, 0 * E$y)$se, fo$se))    # no prediction: the followed users alone

## 3. Theorem 6: exact unbiasedness and variance over every choice of the followed users in one arm (f and y arbitrary)
y <- c(3, 8, 1, 9, 4, 7); f <- c(2, 5, 5, 1, 0, 6); cb <- combn(6, 2)
est <- apply(cb, 2, function(i) mean(f) + mean((y - f)[i])); stopifnot(near(mean(est), mean(y)))
# the variance formula for independent draws: two routes, [V_Y - (1-q)(2C - V_f)]/n and the sum of the two groups
vy <- 7; vf <- 3; cc <- 2; n <- 10; N <- 40; q <- n / N
stopifnot(near((vy - 2 * (1 - q) * cc + (1 - q)^2 * vf) / n + (1 - q)^2 * vf / (N - n), (vy - (1 - q) * (2 * cc - vf)) / n))

## 4. the vectorized simulator computes the same estimators as the user-level functions
stat <- function(D, i) { M <- as.matrix(D[i, c("x", "w1", "w2", "y")]); list(n = nrow(M), m = matrix(colMeans(M), 1), S = array(var(M), c(4, 4, 1))) }
g <- function(a, l) stat(E, E$d == a & E$lab == l); hs <- stat(cbind(H), seq_len(nrow(H)))
for (v in list(v1, v2)) {
  o <- sur_from_stats(g(1, 1), g(1, 0), g(0, 1), g(0, 0), hs, v); ix <- index_est(E, H, v); a <- corrected_est(E, drop(as.matrix(E[, v]) %*% ix$psi)); di <- direct_est(E$y, E$d)
  stopifnot(near(c(o$index, o$index_se, o$index_se_fixed), c(ix$est, ix$se, ix$se_fixed)), near(c(o$corrected, o$corrected_se), c(a$est, a$se), 1e-8),
            near(c(o$direct, o$direct_se), c(di$est, di$se)), near(c(o$followed, o$followed_se), c(fo$est, fo$se)))
}
S <- rWishart(5, 9, diag(3) + 0.3); stopifnot(near(c(.vinv(S)[, , 4]), c(solve(S[, , 4]))))

## 5. sur_exact against user-level repeated sampling with small samples (4,000 samples, 4.5 standard errors)
P6 <- P; P6$N1 <- P6$N0 <- 60L; P6$n_lab <- 15L; P6$n_his <- 30L; x3 <- sur_exact(4, v1, P6); R <- 4000L
set.seed(265902L); dr <- matrix(0, R, 5)
for (r in seq_len(R)) {
  b <- sur_base(sample.int(.Machine$integer.max, 1), P6); s <- surrogate_case(b, 4, P6); ix <- index_est(s$E, s$H, v1)
  dr[r, 1:4] <- c(ix$est, corrected_est(s$E, drop(as.matrix(s$E[, v1]) %*% ix$psi))$est, direct_est(s$E$y, s$E$d)$est, followed_est(s$E)$est)
}
dr[, 5] <- dr[, 1] - dr[, 2]
z_mean <- (colMeans(dr) - c(x3$limit, rep(x3$tau, 3), x3$bias)) / (apply(dr, 2, sd) / sqrt(R))
z_sd <- (apply(dr, 2, sd) / c(x3$sd, x3$sd_corrected, x3$sd_direct, x3$sd_followed, x3$sd_gap) - 1) * sqrt(2 * R)
stopifnot(all(abs(z_mean) < 4.5), all(abs(z_sd) < 4.5 * 1.2))            # 1.2: products of estimates have heavier tails than the normal

## 5b. sd_gap with a very small history (12 users), where the error of the fitted index is a large part of the spread of
## index minus corrected estimate: a formula without eta' V_psi eta misses the simulated value here. Same threshold as block 5.
P7 <- P6; P7$n_his <- 12L; x7 <- sur_exact(4, v1, P7); set.seed(265903L)
gap <- replicate(R, { b <- sur_base(sample.int(.Machine$integer.max, 1), P7); s <- surrogate_case(b, 4, P7); ix <- index_est(s$E, s$H, v1)
  ix$est - corrected_est(s$E, drop(as.matrix(s$E[, v1]) %*% ix$psi))$est })
z_gap <- function(value) (sd(gap) / value - 1) * sqrt(2 * R)
stopifnot(abs(z_gap(x7$sd_gap)) < 4.5 * 1.2, abs(mean(gap) - x7$bias) < 4.5 * sd(gap) / sqrt(R),
          z_gap(sqrt(x7$sd_gap^2 - x7$sd_history^2)) > 4.5 * 1.2)         # the design tells the two formulas apart

## 6. break-even size of the history: with the index known the index beats the twelve-week experiment, at the break-even
## size the two leading variances agree
x <- sur_exact(1, v1); lead <- function(n) x$sd_fixed^2 + x$s2 * x$quad / n
stopifnot(near(x$n_break_even, x$quad * P$N1 * P$N0 / (P$N1 + P$N0)), near(lead(x$n_break_even), x$sd_direct^2))

## 7. the two-type example of Section 3.10 by hand
t2 <- two_type()
stopifnot(near(t2$mean_w, c(0.4, 0.6)), near(t2$mean_y, c(5.2, 2.8)), near(t2$nu0, c(2, 10)), near(t2$nu1, c(4, 2)), near(t2$effect_y, -2.4),
          near(t2$index, 1.6), near(t2$bias, 4), near(t2$bias_formula, 4))
cat("test_surrogate_fns: OK\n")
