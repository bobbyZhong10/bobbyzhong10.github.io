# ------------------------------------------------------------------
# tests/test_estimates.R -- the stored results satisfy the equations of the chapter. Everything is recomputed
# here in base R from the stored data and estimates, without the functions of scripts 01 to 04.
# Run from the chapter code directory (tests/run_tests.R does this).
# ------------------------------------------------------------------
D <- readRDS("demand_dgp.rds"); L <- readRDS("demand_logit.rds"); B <- readRDS("demand_blp.rds")
dt <- as.data.frame(D$dt); tr <- D$truth; J <- D$J; Tm <- D$Tm
stopifnot(identical(dt$t, rep(seq_len(Tm), each = J)), identical(dt$j, rep(seq_len(J), Tm)))
near <- function(a, b, tol) max(abs(as.numeric(a) - as.numeric(b))) < tol

# choice probabilities (draws x brands) of one market
probs <- function(delta, x1, p, s1, sp) {
  v <- exp(outer(s1 * D$nu_x1, x1) + outer(sp * D$nu_p, p) + rep(delta, each = D$R))
  v / (1 + rowSums(v))
}
# single-brand firms: markup = share / minus the own-price derivative of the share
markup <- function(pr, alpha, sp) colMeans(pr) / colMeans((alpha - sp * D$nu_p) * pr * (1 - pr))

## ---- the generated data are a pricing equilibrium at the true parameters ----
delta0 <- with(dt, tr$beta0 + tr$beta_x1 * x1 + tr$beta_x2 * x2 - tr$alpha * p + xi)
s_true <- mk_true <- s_hat <- mk_hat <- numeric(nrow(dt))
delta1 <- as.vector(B$delta_hat); alpha1 <- as.numeric(B$alpha)
for (m in seq_len(Tm)) {
  i <- which(dt$t == m)
  pr <- probs(delta0[i], dt$x1[i], dt$p[i], tr$sigma_x1, tr$sigma_p)
  s_true[i] <- colMeans(pr); mk_true[i] <- markup(pr, tr$alpha, tr$sigma_p)
  pr <- probs(delta1[i], dt$x1[i], dt$p[i], B$sigma_x1, B$sigma_p)
  s_hat[i] <- colMeans(pr); mk_hat[i] <- markup(pr, alpha1, B$sigma_p)
}
stopifnot(near(s_true, dt$s, 1e-8), near(dt$mc + mk_true, dt$p, 1e-8), min(tr$alpha - tr$sigma_p * D$nu_p) > 0)

## ---- plain logit: least squares and two-stage least squares on the inverted shares ----
riv <- function(v) ave(v, dt$t, FUN = sum) - v                       # sum over the rivals in the market
dif <- function(v) ave(v, dt$t, FUN = function(z) rowSums(outer(z, z, "-")^2))  # squared distance to the rivals
y <- log(dt$s) - log(dt$s0)
X <- cbind(1, dt$x1, dt$x2, dt$p)
tsls <- function(y, Z) { Xh <- qr.fitted(qr(Z), X); as.numeric(solve(crossprod(Xh, X), crossprod(Xh, y))) }
stopifnot(near(-qr.coef(qr(X), y)[4], L$a_ols, 1e-8),
          near(-tsls(y, cbind(1, dt$x1, dt$x2, dt$w, riv(dt$x1), riv(dt$x2)))[4], L$a_iv, 1e-8))

## ---- full BLP: inversion, linear parameters, objective, marginal cost ----
Z <- cbind(1, dt$x1, dt$x2, dt$w, riv(dt$x1), riv(dt$x2), riv(dt$w), dif(dt$x1), dif(dt$x2), dif(dt$w))
b <- tsls(delta1, Z)
xi <- delta1 - as.numeric(X %*% b)
stopifnot(near(s_hat, dt$s, 1e-10),                                   # predicted shares equal observed shares
          near(b, B$beta, 1e-7), near(-b[4], B$alpha, 1e-7),
          near(sum(qr.fitted(qr(Z), xi)^2), B$gmm_val, 1e-6),
          near(dt$p - mk_hat, B$mc_blp, 1e-7))

## ---- search from several starting points: which end point is kept ----
s <- B$search
stopifnot(nrow(s) == 5, s$start_sigma_x1[1] == 0.8, s$start_sigma_p[1] == 0.4, all(s$convergence == 0),
          B$gmm_val <= min(s$objective) + 1e-6, B$gmm_val %in% s$objective,
          B$sigma_x1 == s$end_sigma_x1[match(B$gmm_val, s$objective)],
          B$sigma_p == s$end_sigma_p[match(B$gmm_val, s$objective)])
