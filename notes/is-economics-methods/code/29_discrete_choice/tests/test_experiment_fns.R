# ------------------------------------------------------------------
# tests/test_experiment_fns.R -- the functions of experiment_fns.R against closed forms, brute force and numerical
# derivatives, and the results that section 3.6 derives. Run from the chapter code directory (tests/run_tests.R does this).
# Seeds 296791 to 296794 belong to this file only.
# ------------------------------------------------------------------
source("experiment_fns.R")
truth <- setNames(c(0.45, 0.20, 0.90, 0.60, -0.30), K_NAMES); prices <- c(10, 13, 16, 19)
near <- function(a, b, tol = 1e-8) stopifnot(max(abs(unname(a) - unname(b))) < tol)
num_grad <- function(f, p, h = 1e-5) vapply(seq_along(p), function(k) { e <- replace(numeric(length(p)), k, h); (f(p + e) - f(p - e)) / (2 * h) }, 0)

## ---- the draw: levels, one choice per task, consecutive tasks ----
set.seed(296791); d <- draw_experiment(60, 8, prices, truth)
stopifnot(all(d$W %in% 0:1), all(d$R %in% LEVELS$R), all(d$P %in% prices), all(d$choice %in% 0:2), identical(d$id, rep(1:60, each = 8L)))

## ---- conditional logit: general-purpose optimizer, first-order condition, information matrix ----
X <- design_matrices(d); f <- fit_experiment(d)
nll <- function(b) { v1 <- drop(X[[1]] %*% b); v2 <- drop(X[[2]] %*% b); -sum((d$choice == 1) * v1 + (d$choice == 2) * v2 - log(1 + exp(v1) + exp(v2))) }
stopifnot(abs(nll(f$b) + f$loglik) < 1e-8, max(abs(num_grad(nll, f$b)) * sqrt(diag(f$V))) < 1e-4)
H <- optimHess(f$b, nll); near(sqrt(diag(solve(H))) / sqrt(diag(f$V)), 1, 1e-3)

## ---- willingness to pay: delta method against numerical derivatives; the scale cancels ----
g <- num_grad(function(b) -b[4] / b[5], f$b, 1e-6); near(wtp(f, "guarantee"), c(-f$b[4] / f$b[5], sqrt(drop(g %*% f$V %*% g))), 1e-6)
scaled <- f; scaled$b <- 1.7 * f$b; scaled$V <- 1.7^2 * f$V; near(wtp(scaled, "guarantee"), wtp(f, "guarantee"))

## ---- difference in means = OLS slope; clustered variance = the sandwich of chapter 10, section 3.4 ----
y <- c(d$choice == 1, d$choice == 2) * 1; x <- c(d$G); id <- c(d$id, d$id); a <- amce_dim(x, y, id)
Z <- cbind(1, x); A <- solve(crossprod(Z)); u <- drop(y - Z %*% (A %*% crossprod(Z, y)))
near(a[["est"]], (A %*% crossprod(Z, y))[2]); near(a[["se"]], sqrt((A %*% crossprod(rowsum(Z * u, id)) %*% A)[2, 2] * 60 / 59))

## ---- theorem 1: the exact effect by brute force in both of its forms ----
S <- all_profiles(prices); v <- drop(S %*% truth); hi <- which(S[, "G"] == 1); lo <- which(S[, "G"] == 0)
part_i <- mean(outer(v[hi], v, function(a, b) exp(a) / (1 + exp(a) + exp(b)))) - mean(outer(v[lo], v, function(a, b) exp(a) / (1 + exp(a) + exp(b))))
z <- outer(v[lo], v, function(a, b) a - log(1 + exp(b))); part_ii <- mean(plogis(z + truth[["guarantee"]]) - plogis(z))
near(amce_exact(prices, truth)[["amce"]], part_i, 1e-12); near(part_i, part_ii, 1e-12); stopifnot(part_ii > 0, part_ii < truth[["guarantee"]] / 4)

## ---- quadrature, the lognormal identities, and the limit of the conditional logit ----
q <- gh(15); near(vapply(0:4, function(k) sum(q$w * q$x^k), 0), c(1, 0, 1, 0, 3))
l <- lognormal_par(0.30, 0.12); a_i <- exp(l[["m"]] + l[["s"]] * gh(31)$x); w <- gh(31)$w
near(c(sum(w * a_i), sqrt(sum(w * a_i^2) - 0.09)), c(0.30, 0.12)); near(sum(w / a_i) * 0.30, 1 + (0.12 / 0.30)^2)
near(clogit_limit(prices, matrix(truth, 1), 1), truth, 1e-7)                   # common tastes: the limit is the truth

## ---- mixed logit: score against numerical derivatives; without heterogeneity it is the conditional logit ----
set.seed(296792); nd <- taste_nodes(9); p <- c(0.45, 0.20, 0.90, 0.60, log(0.9), l[["m"]], log(l[["s"]]))
near(colSums(mixed_eval(p, d, nd)$score), num_grad(function(q) mixed_eval(q, d, nd)$loglik, p), 1e-4)
near(mixed_eval(c(truth[1:4], -20, log(0.30), -20), d, nd)$loglik, -nll(truth), 1e-5)

# the two averages of the willingness to pay: values, and delta-method errors against numerical derivatives
M <- crossprod(matrix(sin(1:49), 7)) / 1000 + diag(7) / 500; mw <- mixed_wtp(list(par = p, V = M))
r_of_m <- function(q) q[4] / exp(q[6] + exp(2 * q[7]) / 2); m_of_r <- function(q) q[4] * exp(-q[6] + exp(2 * q[7]) / 2)
se <- function(f) { g <- num_grad(f, p); sqrt(drop(g %*% M %*% g)) }
near(mw[, "est"], c(2, 2.32)); near(mw[, "est"], c(r_of_m(p), m_of_r(p))); near(mw[, "se"], c(se(r_of_m), se(m_of_r)), 1e-6)

## ---- pooled logit: first-order condition; only the ratio of the scales matters ----
D <- readRDS("choice_data.rds"); XR <- market_X(as.data.frame(D$grid)); cm <- c(D$truth$delta, D$truth$beta_r, -D$truth$alpha_bar)
set.seed(296793); mk <- draw_market(XR, cm, 3000); r <- pool_both(XR, mk, d, cm, truth); b <- r$pooled$b
ll <- function(th) {
  part <- function(V, Y, n) sum(Y * V) - sum(n * log(1 + rowSums(exp(V))))
  part(sapply(XR, function(x) drop(x %*% th[1:6])), mk$Y, mk$n) +
    part(sapply(X, function(x) th[8] + th[7] * drop(x[, c(3, 5, 2, 4)] %*% th[c(5, 6, 9, 10)])), cbind(d$choice == 1, d$choice == 2), 1)
}
stopifnot(abs(ll(b) - r$pooled$loglik) < 1e-7, max(abs(num_grad(ll, b)) * sqrt(diag(r$pooled$V))) < 1e-3, r$lr > -1e-7, sum(mk$n) == 3000)

## ---- theorem 2: truthful reports dominate, price by price ----
value <- 7; p_grid <- seq(0, 15, by = 0.25); payoff <- function(report) ifelse(p_grid <= report, value - p_grid, 0)
for (report in seq(0, 15, by = 0.5)) {
  gap <- payoff(value) - payoff(report); stopifnot(all(gap >= 0)); if (report != value) stopifnot(any(gap > 0))
}
