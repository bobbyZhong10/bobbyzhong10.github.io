# ------------------------------------------------------------------
# count_fns.R -- functions for block M5 of chapter 7: negative binomial, zero-inflated and hurdle
# models written as M-estimators (loss q = -log f, score s = grad_theta q', as in m_fns.R).
#
#   count_parts(y, m, a)            loss of one count with log mean m and a = log(eta^2) (NB2; a = -Inf: Poisson),
#                                   with its derivatives dm (in m) and da (in a)
#   nb2_parts(p, y, X)              NB2 regression, p = (theta, a)
#   nb1_parts(p, y, X)              NB1 regression, Var(y | x) = (1 + d) mu, p = (theta, log d)
#   zi_parts(p, y, X, pois)         zero-inflated NB2 (or Poisson): open with probability plogis(X kappa), count mean
#                                   exp(X beta) when open; p = (kappa, beta, a), without a when pois = TRUE
#   hurdle_parts(p, y, X)           hurdle model: Pr(y > 0) = plogis(X kappa), zero-truncated NB2 above zero
#   fit_q(parts, start, w, H)       minimise sum(w q): BFGS with the analytic score, then Newton steps; returns the
#                                   estimate, the scores S and the mean Hessian A (numerical derivative of the score).
#                                   With H, steps with that fixed Hessian replace BFGS (faster; same solution)
#   wglm(y, X, w)                   Poisson PML with weights w (for the population cells, where glm is slow)
#   nb2_se(y, X, est)               standard errors of theta in the NB2 model: default and sandwich, expected Hessian
#   vcov_q(fit, n)                  sandwich variance of a fit_q() result
#   mean_two(p, X, model)           fitted E[y | x] of a zero-inflated ("zi") or a hurdle ("hurdle") model
#   log_ratio(fit, X, model, n)     implied log(E[y | D = 1] / E[y | D = 0]) and its standard error (delta method)
#   gen_M5(par), gen_M5d(par)       data generators (parameters and seeds in 08_counts.R)
#   m5_cells(par), m5d_cells(par)   the population as weighted cells (x on a grid, y = 0, 1, ...)
# w are weights that sum to one: 1/n for a sample, cell probabilities for the population, so the same code gives an
# estimate and its probability limit. Needs m_fns.R (exp_mean, m_vcov, poisson_parts). Only base R is used here.
# ------------------------------------------------------------------

## ---- the count loss: NB2 is a Poisson-gamma mixture with mean mu and variance mu + eta^2 mu^2 ----
count_parts <- function(y, m, a) {                 # q = -log f; m = log(mu), a = log(eta^2)
  mu <- exp(m); at_y <- function(f) f(0:max(y))[y + 1]                      # gamma functions, once per distinct count
  if (a == -Inf) return(list(q = mu - y * m + at_y(function(j) lgamma(j + 1)), dm = mu - y, da = 0 * y))   # Poisson
  h <- exp(-a); v <- 1 + mu / h; dm <- (mu - y) / v                         # h = 1 / eta^2
  list(q = at_y(function(j) lgamma(h) - lgamma(j + h) + lgamma(j + 1)) + (y + h) * log(v) - y * (m + a),
       dm = dm, da = h * (at_y(function(j) digamma(j + h) - digamma(h)) - log(v)) + dm)
}
nb2_parts <- function(p, y, X) {
  k <- ncol(X); f <- count_parts(y, drop(X %*% p[1:k]), p[k + 1])
  list(q = f$q, S = cbind(f$dm * X, f$da))
}

#' NB1: gamma shape h = mu / d, so that Var(y | x) = (1 + d) mu. The score in theta contains
#' digamma(y + h) - digamma(h) = sum_{j < y} 1 / (j + h), which is not linear in y.
nb1_parts <- function(p, y, X) {
  k <- ncol(X); d <- exp(p[k + 1]); h <- exp(drop(X %*% p[1:k])) / d
  dh <- digamma(h) - digamma(y + h) + log1p(d)
  list(q = lgamma(h) - lgamma(y + h) + lgamma(y + 1) + (y + h) * log1p(d) - y * log(d),
       S = cbind(h * dh * X, -h * dh + (y + h) * d / (1 + d) - y))
}

## ---- two-process models ----
zi_parts <- function(p, y, X, pois = FALSE) {
  k <- ncol(X); pr <- plogis(drop(X %*% p[1:k]))                            # probability of being open
  f <- count_parts(y, drop(X %*% p[k + 1:k]), if (pois) -Inf else p[2 * k + 1])
  l0 <- log1p(pr * expm1(-f$q))                                             # y = 0: log(1 - pr + pr f(0))
  r <- ifelse(y > 0, 1, pr * exp(-f$q - l0))                                # probability of being open given y
  list(q = ifelse(y > 0, f$q - log(pr), -l0),
       S = cbind((pr - r) * X, r * f$dm * X, if (!pois) r * f$da))
}
hurdle_parts <- function(p, y, X) {
  k <- ncol(X); pr <- plogis(drop(X %*% p[1:k])); m <- drop(X %*% p[k + 1:k]); pos <- y > 0     # pr = Pr(y > 0 | x)
  f <- count_parts(y, m, p[2 * k + 1]); f0 <- count_parts(0 * y, m, p[2 * k + 1])               # f0$q = -log f(0)
  g <- 1 / expm1(f0$q)                                                                          # f(0) / (1 - f(0))
  list(q = ifelse(pos, f$q + log1p(-exp(-f0$q)) - log(pr), -log1p(-pr)),
       S = cbind((pr - pos) * X, pos * (f$dm + g * f0$dm) * X, pos * (f$da + g * f0$da)))
}

## ---- one fitting routine for every model: an M-estimator needs only q and its score ----
fit_q <- function(parts, start, w, H = NULL) {
  at <- list(); ev <- function(p) { if (!identical(p, at$p)) at <<- c(parts(p), list(p = p)); at }        # q and S at p, once
  Q <- function(p) sum(w * ev(p)$q); s <- function(p) colSums(w * ev(p)$S)
  hess <- function(p, h = 1e-5) sapply(seq_along(p), function(j) {
    e <- replace(0 * p, j, h); (s(p + e) - s(p - e)) / (2 * h) })
  if (is.null(H)) {
    p <- optim(start, Q, s, method = "BFGS", control = list(maxit = 500, reltol = 1e-8))$par
  } else {                                                                  # steps with a fixed Hessian H (Monte Carlo)
    p <- start
    for (it in 1:100) { step <- solve(H, s(p)); p <- p - step; if (max(abs(step)) < 1e-7) break }
  }
  for (it in 1:25) {                                                        # Newton-Raphson
    A <- hess(p); step <- solve(A, s(p)); p <- p - step
    if (max(abs(step)) < 1e-6) break
  }
  list(est = unname(p), S = unname(ev(p)$S), A = unname(A), Q = Q(p), w = w, converged = max(abs(step)) < 1e-6)
}
#' Sandwich A^-1 B A^-1' / n of a fit_q() result; with sample weights 1/n it is m_vcov(S, A).
vcov_q <- function(fit, n) {
  Ai <- solve(fit$A); Ai %*% crossprod(fit$S * sqrt(fit$w)) %*% t(Ai) / n
}

#' Poisson PML on weighted rows: Newton-Raphson from the log of the weighted mean of y.
wglm <- function(y, X, w) {                                              # Poisson PML on weighted cells: Newton
  b <- c(log(sum(w * y)), rep(0, ncol(X) - 1))
  for (it in 1:100) { mu <- exp_mean(X, b); st <- drop(solve(crossprod(X * (w * mu), X), crossprod(X, w * (y - mu)))); b <- b + st
                      if (max(abs(st)) < 1e-13) return(b) }
  stop("wglm: no convergence")
}

#' Standard errors of theta in the NB2 regression with the expected Hessian mean(mu / (1 + eta^2 mu) x x'): default
#' A^-1 / n (what MASS::glm.nb prints: right when Var = mu + eta^2 mu^2) and sandwich A^-1 B A^-1 / n.
nb2_se <- function(y, X, est) {
  k <- ncol(X); mu <- exp_mean(X, est[1:k]); v <- 1 + exp(est[k + 1]) * mu
  A <- crossprod(X * (mu / v), X) / length(y)
  list(default = sqrt(diag(solve(A)) / length(y)), robust = sqrt(diag(m_vcov((mu - y) / v * X, A))))
}

## ---- the conditional mean and the effect on it implied by a two-process model ----
mean_two <- function(p, X, model) {
  k <- ncol(X); mu <- exp_mean(X, p[k + 1:k]); pr <- plogis(drop(X %*% p[1:k]))
  if (model == "zi") return(pr * mu)
  f0 <- exp(-count_parts(0 * mu, log(mu), p[2 * k + 1])$q)                  # hurdle: divide by 1 - f(0)
  pr * mu / (1 - f0)
}
#' log(E m(1, x) / E m(0, x)), averaging the fitted means over all units with D (column 2 of X) set to 1 and to 0.
#' Influence function: -grad g' A^-1 s_i + m(1, x_i) / M1 - m(0, x_i) / M0 (the second part: x is a sample).
log_ratio <- function(fit, X, model, n) {
  X1 <- X0 <- X; X1[, 2] <- 1; X0[, 2] <- 0; w <- fit$w
  g <- function(p) log(sum(w * mean_two(p, X1, model)) / sum(w * mean_two(p, X0, model)))
  dg <- sapply(seq_along(fit$est), function(j) {
    e <- replace(0 * fit$est, j, 1e-5); (g(fit$est + e) - g(fit$est - e)) / 2e-5 })
  m1 <- mean_two(fit$est, X1, model); m0 <- mean_two(fit$est, X0, model)
  psi <- -drop(fit$S %*% solve(t(fit$A), dg)) + m1 / sum(w * m1) - m0 / sum(w * m0)
  list(est = g(fit$est), se = sqrt(sum(w * psi^2) / n))
}

## ---- block M5: data ----
#' M5a to M5c: x ~ N(0, 1), E[y | x] = exp(beta0 + beta1 x), y negative binomial with shape h(mu):
#' quadratic variance h = 1 / eta2 (NB2), proportional variance h = mu / d (NB1), cubic variance h = 1 / (c mu).
m5_shape <- function(par, mu) switch(par$variance, quadratic = rep(1 / par$eta2, length(mu)), linear = mu / par$d,
                                     cubic = 1 / (par$c * mu))
gen_M5 <- function(par, n = par$n) {
  x <- rnorm(n); mu <- exp(par$beta[1] + par$beta[2] * x)
  data.frame(x = x, y = as.numeric(rnbinom(n, size = m5_shape(par, mu), mu = mu)))
}
#' M5d: D ~ Bernoulli(1/2) (Quick Open), x ~ N(0, 1), open with probability plogis(X kappa), orders of an open shop NB2
#' with mean exp(X beta) and variance mu + eta2 mu^2, a closed shop has none; X = (1, D, x).
gen_M5d <- function(par, n = par$n) {
  x <- rnorm(n); D <- rbinom(n, 1, 0.5); X <- cbind(1, D, x)
  open <- rbinom(n, 1, plogis(drop(X %*% par$kappa)))
  data.frame(x = x, D = D, open_true = open, y = open * as.numeric(rnbinom(n, size = 1 / par$eta2, mu = exp_mean(X, par$beta))))
}

## ---- block M5: the population as weighted cells ----
#' x on a uniform grid with normal weights (spectrally accurate, as in pseudo_true_exp), y = 0, ..., ymax with its
#' probability. Cells with probability below 1e-20 are dropped.
m5_cells <- function(par, dx = 0.05, range = 8, ymax = 3000) {
  xg <- seq(-range, range, by = dx); wx <- dnorm(xg); wx <- wx / sum(wx); y <- 0:ymax
  out <- lapply(seq_along(xg), function(i) {
    mu <- exp(par$beta[1] + par$beta[2] * xg[i]); w <- wx[i] * dnbinom(y, size = m5_shape(par, mu), mu = mu)
    keep <- w > 1e-20; cbind(x = xg[i], y = y[keep], w = w[keep]) })
  as.data.frame(do.call(rbind, out))
}
m5d_cells <- function(par, dx = 0.05, range = 8, ymax = 3000) {
  xg <- seq(-range, range, by = dx); wx <- dnorm(xg); wx <- wx / sum(wx); y <- 0:ymax
  out <- lapply(0:1, function(d) lapply(seq_along(xg), function(i) {
    X <- cbind(1, d, xg[i]); pr <- plogis(drop(X %*% par$kappa))
    f <- pr * dnbinom(y, size = 1 / par$eta2, mu = exp_mean(X, par$beta)); f[1] <- f[1] + 1 - pr
    w <- wx[i] / 2 * f; keep <- w > 1e-20; cbind(x = xg[i], D = d, y = y[keep], w = w[keep]) }))
  as.data.frame(do.call(rbind, unlist(out, recursive = FALSE)))
}
