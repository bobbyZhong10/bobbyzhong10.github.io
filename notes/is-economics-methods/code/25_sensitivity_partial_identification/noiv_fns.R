# =====================================================================
# 25_sensitivity_partial_identification / noiv_fns.R
# Hand-coded helpers for Sections 3.10, 4.9 and 6.11 of chapter 25: corrections for an endogenous
# regressor that use no excluded instrument. Functions only: no data are generated and no seed is set
# here (copula_boot() draws bootstrap weights from the caller's stream). Sourced by 11_instrument_free.R
# and by tests/test_noiv_fns.R, which checks the functions against lm(), AER::ivreg with sandwich
# variances, and closed forms.
#
# Outcome equation: y = tau d + X beta + eps, X includes the constant, d endogenous.
#
# Gaussian copula correction (Park and Gupta 2012, control-function form):
#   normal_score(d)          qnorm(F_n(d)) with F_n(d) = #{j: d_j <= d} / (n + 1). Dividing by n + 1 instead
#                            of n keeps the score of the largest observation finite. Ties get the
#                            same value.
#   copula_fit(y, d, X)      OLS of y on d, the normal score of d, and X. Returns est (coefficient on d),
#                            se (the classical OLS standard error, which treats the score as known),
#                            add (coefficient on the score, an estimate of rho sigma_eps), add_se,
#                            r (sample correlation of d and its score).
#   copula_boot(y, d, X, B)  bootstrap standard error of est: B draws of the observations with
#                            replacement, the distribution function re-estimated in every draw.
#                            Returns the B estimates.
#
# Instrument built from heteroskedasticity (Rigobon 2003; Lewbel 2012):
#   het_iv(y, d, X, H)       H is one exogenous variable (also a column of X). vhat = residual of d on X;
#                            instrument h = (H - mean(H)) vhat; just-identified 2SLS of y on d and X.
#                            est also equals cov(H, vhat ytilde) / cov(H, vhat^2), ytilde the residual
#                            of y on X. Returns est; se (corrected: the instrument uses an estimated mean of
#                            H and an estimated first stage; under E[eps | X] = 0 and E[v | X] = 0 only the
#                            mean matters to first order, and the influence function is (H - mu)(v eps - E[v eps]) /
#                            cov(H, v^2)); se_usual (heteroskedasticity-robust 2SLS standard error that
#                            treats h as an ordinary observed instrument); F (robust first-stage F of h,
#                            the effective F with one instrument); bp_t (robust t statistic of H in the
#                            regression of vhat^2 on H: the visible part of the relevance condition).
#
# Large-sample limits of the copula correction, computed by numerical integration:
#   proj_limit(m, d, s, f, lo, hi)  coefficients on d and on the score in the projection of m(D) =
#                            E[eps | D] on (1, D, score(D)), D with density f: the asymptotic bias of est and
#                            the limit of add. d has mean 0 and variance 1 in the worlds used here.
#   emg(sd, scale)           D + scale = N + G with N ~ N(0, sd^2) and G exponential with mean scale
#                            (centred: D has mean 0): density, distribution function, E[N | D], skewness.
# =====================================================================

normal_score <- function(d) stats::qnorm(rank(d, ties.method = "max") / (length(d) + 1))

.ols_fast <- function(y, W) {                              # coefficients and classical standard errors
  A <- chol2inv(chol(crossprod(W))); b <- drop(A %*% crossprod(W, y))
  s2 <- sum((y - W %*% b)^2) / (nrow(W) - ncol(W))
  list(b = b, se = sqrt(diag(A) * s2))
}

copula_fit <- function(y, d, X) {
  s <- normal_score(d); f <- .ols_fast(y, cbind(d, s, X))
  list(est = f$b[1], se = f$se[1], add = f$b[2], add_se = f$se[2], r = stats::cor(d, s))
}

copula_boot <- function(y, d, X, B) {
  n <- length(d); o <- order(d); y <- y[o]; d <- d[o]; X <- as.matrix(X)[o, , drop = FALSE]
  last <- cumsum(rle(d)$lengths); first <- c(1L, last[-length(last)] + 1L)
  tied <- length(last) < n; grp <- if (tied) rep(seq_along(last), last - first + 1L)
  W0 <- cbind(d, 0, X)
  vapply(seq_len(B), function(b) {
    w <- tabulate(sample.int(n, n, TRUE), n); Fn <- cumsum(w)
    if (tied) Fn <- Fn[last][grp]
    k <- w > 0; W <- W0[k, , drop = FALSE]; W[, 2] <- stats::qnorm(Fn[k] / (n + 1)); wk <- w[k]
    solve(crossprod(W, wk * W), crossprod(W, wk * y[k]))[1]
  }, numeric(1))
}

het_iv <- function(y, d, X, H) {
  X <- as.matrix(X); n <- length(y); Q <- chol2inv(chol(crossprod(X)))
  res <- function(a) drop(a - X %*% (Q %*% crossprod(X, a)))
  v <- res(d); yt <- res(y); Hc <- H - mean(H); h <- Hc * v; ht <- res(h)
  den <- sum(ht * d)                                       # = sum(h v) = n cov(H, v^2)
  est <- sum(ht * y) / den; e <- yt - est * v              # e: 2SLS residual (X partialled out)
  ve <- v * e
  pi_h <- sum(ht * d) / sum(ht^2); u <- v - pi_h * ht      # first stage of d on h and X
  bp <- sum(Hc * v^2) / sum(Hc^2); eb <- v^2 - mean(v^2) - bp * Hc
  list(est = est, se = sqrt(sum((Hc * (ve - mean(ve)))^2)) / abs(den), se_usual = sqrt(sum((ht * e)^2)) / abs(den),
       F = pi_h^2 * sum(ht^2)^2 / sum((ht * u)^2), bp_t = bp * sum(Hc^2) / sqrt(sum((Hc * eb)^2)),
       cov_ratio = mean(Hc * v * yt) / mean(Hc * v^2))
}

proj_limit <- function(m, d, s, f, lo, hi) {
  E <- function(g) stats::integrate(function(t) g(t) * f(t), lo, hi, rel.tol = 1e-11, abs.tol = 1e-13, subdivisions = 2000L)$value
  mu <- c(E(d), E(s), E(m))
  cv <- function(a, b, i, j) E(function(t) a(t) * b(t)) - mu[i] * mu[j]
  S <- matrix(c(cv(d, d, 1, 1), cv(d, s, 1, 2), cv(d, s, 1, 2), cv(s, s, 2, 2)), 2); k <- c(cv(d, m, 1, 3), cv(s, m, 2, 3))
  b <- solve(S, k)
  list(bias = b[1], add = b[2], ols_bias = k[1] / S[1, 1], r = S[1, 2] / sqrt(S[1, 1] * S[2, 2]), var_d = S[1, 1], mean_d = mu[1])
}

emg <- function(sd, scale) {
  l <- 1 / scale; y <- function(d) d + scale
  dens <- function(d) l * exp(sd^2 * l^2 / 2 - l * y(d) + stats::pnorm(y(d) / sd - l * sd, log.p = TRUE))
  # upper tail 1 - F, accurate in both tails
  upper <- function(d) stats::pnorm(y(d) / sd, lower.tail = FALSE) + dens(d) / l
  lower <- function(d) stats::pnorm(y(d) / sd) - dens(d) / l
  score <- function(d) ifelse(d > 0, stats::qnorm(upper(d), lower.tail = FALSE), stats::qnorm(pmax(lower(d), 1e-300)))
  EN <- function(d) { t <- y(d) / sd - l * sd; sd^2 * l - sd * exp(stats::dnorm(t, log = TRUE) - stats::pnorm(t, log.p = TRUE)) }
  list(dens = dens, upper = upper, lower = lower, score = score, EN = EN, skew = 2 * scale^3 / (sd^2 + scale^2)^1.5)
}
