# =====================================================================
# 25_sensitivity_partial_identification / sens_fns.R
# Hand-coded helpers of chapter 25. Functions only: no data are generated and no seed is set here
# (tests/test_sens_fns.R checks this and checks the helpers against sensemakr 0.1.6, AER::ivreg
# and hand-computed cases). Sourced by 04 to 08 and by the tests.
#
# Omitted-variable bias in partial R2 terms (Cinelli and Hazlett 2020). Z is an omitted
# confounder; R2_{D~Z|X} is the share of the residual variance of the treatment D (after X) that Z
# explains, R2_{Y~Z|D,X} the share of the residual variance of the outcome Y (after D and X) that
# Z explains. se and df are those of the treatment coefficient in the regression WITHOUT Z.
#   partial_r2(t, df)                  t^2 / (t^2 + df): partial R2 of a regressor with the outcome
#                                      from its t statistic and the residual degrees of freedom
#   rv(t, df, q = 1, alpha = 0)        robustness value. RV is the common value R2 = R2_{D~Z|X} =
#                                      R2_{Y~Z|D,X} at which a confounder EQUALLY strong with the
#                                      treatment and with the outcome removes the share q of the
#                                      estimate (alpha = 0), or, with alpha > 0 (RV_alpha), brings the
#                                      adjusted (1 - alpha) interval to (1 - q) * estimate. It is a
#                                      statement about equal strengths: a confounder weaker than RV on
#                                      one side can still remove the estimate if it is stronger on the
#                                      other side (any pair on the zero contour of bias_bound()).
#                                      Closed form: f_q = q|t|/sqrt(df); f_crit = |t_{alpha/2, df-1}| /
#                                      sqrt(df - 1) (0 when alpha = 0); g = f_q - f_crit;
#                                      RV = (sqrt(g^4 + 4 g^2) - g^2) / 2 for g > 0, else 0; and
#                                      (f_q^2 - f_crit^2) / (1 + f_q^2) when g > 0 and f_q > 1 / f_crit
#                                      (sensemakr's "extreme" case: a stronger outcome side shrinks the
#                                      standard error by more than it adds bias, so the most damaging
#                                      outcome-side strength lies below RV). alpha = 0 here is sensemakr's alpha = 1.
#   bias_bound(r2yz, r2dz, se, df)     |bias| = se * sqrt(df) * sqrt(r2yz * r2dz / (1 - r2dz))
#   adj_se(r2yz, r2dz, se, df)         se of the adjusted estimate: se * sqrt((1 - r2yz)/(1 - r2dz)) *
#                                      sqrt(df / (df - 1)) (as sensemakr::adjusted_se)
#   bench_r2(r2dxj, r2yxj, kd, ky)     the partial R2 pair implied by a confounder kd times as strong as
#                                      the observed covariate X_j in explaining D and ky times in
#                                      explaining Y (r2dxj = R2_{D~Xj|X-j}, r2yxj = R2_{Y~Xj|D,X-j});
#                                      Cinelli and Hazlett (2020)'s bound from a benchmark covariate, the
#                                      formula of sensemakr::ovb_partial_r2_bound; r2yz is capped at 1
# Bounds under missing outcomes. y is the outcome (NA where it is not recorded), d the treatment
# (0/1), s = R_i = R_i(D_i) the indicator that the outcome is recorded (chapter 18, 3.8:
# R_i(d) is whether the outcome would be recorded under treatment status d); q_d = P(R_i = 1 | D_i = d).
#   lee_bounds(y, d, s)                Lee (2009) bounds on the effect for merchants recorded under both
#                                      arms. Assumes D random and monotone selection, R_i(1) >= R_i(0)
#                                      for all i when q1 >= q0 (or <= for all i when q0 > q1): then
#                                      the arm with more retention is trimmed by the share
#                                      pi_trim = |q1 - q0| / max(q1, q0) from the top (lower bound) or the
#                                      bottom (upper bound). Trimmed means are those of the empirical
#                                      distribution: the boundary observation enters with the fractional
#                                      weight that makes the kept share exactly 1 - pi_trim (Lee uses the
#                                      sample quantile; the two differ by at most one observation's
#                                      weight). Returns c(lo, hi) with attributes q0, q1, p_trim and
#                                      trimmed ("treated" or "control").
#   manski_bounds(y, d, s, ymin, ymax) worst-case bounds (Manski 1990) on E[Y(1)] - E[Y(0)] when the
#                                      outcome is known to lie in [ymin, ymax]: each arm's mean
#                                      E[Y(d)] lies in [q_d m_d + ymin (1 - q_d), q_d m_d + ymax (1 - q_d)]
#                                      (m_d the recorded mean), width (ymax - ymin) P(s = 0 | D = d); the
#                                      effect bound is the difference, width the sum of the two. No
#                                      assumption on who is missing. Attribute "arms": the two arm bounds.
#   im_ci(lo, hi, se_lo, se_hi, level) confidence interval for a partially identified parameter: lo -
#                                      c se_lo, hi + c se_hi with c solving
#                                      Phi(c + (hi - lo)/max(se_lo, se_hi)) - Phi(-c) = level (Imbens and
#                                      Manski 2004); c is 1.96 for a point and tends to 1.645 for a wide set
# Rosenbaum's sensitivity model for matched pairs: within a pair matched on x, the odds of
# treatment of the two merchants may differ by at most the factor Gamma (1/Gamma <= odds ratio <=
# Gamma) because of unobserved u. Gamma bounds the within-pair odds, nothing else.
#   rosenbaum_p(pairs_diff, gamma)     upper bound on the one-sided p-value of the sign test of no
#                                      effect: with T positive differences among the n non-zero ones,
#                                      P(Binomial(n, gamma / (1 + gamma)) >= T); at gamma = 1 it is the
#                                      exact sign test. Vectorised over gamma. (Chapter's own derivation;
#                                      the model is Rosenbaum 2002's.)
#   gamma_star(pairs_diff, alpha)      the breakdown value Gamma_bd: smallest Gamma at which the upper
#                                      bound reaches alpha (1 when the test does not reject at Gamma = 1)
# Oster (2019): short regression of Y on D (coefficient b0, R2 r0), long regression with the
# observed controls (b1, r1); rmax is the R2 of a hypothetical regression that also includes the
# unobserved index. delta is the proportional-selection coefficient: selection on unobservables is
# delta times selection on observables (each scaled by the variance of its index).
#   oster_delta(b0, r0, b1, r1, rmax)            delta that moves the approximate bias-adjusted
#                                                coefficient to 0: b1 (r1 - r0) / ((b0 - b1)(rmax - r1))
#   oster_beta(b0, r0, b1, r1, rmax, delta)      approximate bias-adjusted coefficient
#                                                b1 - delta (b0 - b1)(rmax - r1) / (r1 - r0)
#   oster_delta_exact(b0, r0, b1, r1, rmax, var_y, var_x, tau_x, beta = 0)
#                                                Oster's Proposition 3: the delta at which the
#                                                coefficient equals beta, with var_y = Var(Y),
#                                                var_x = Var(D), tau_x = Var of the residual of D on the
#                                                controls
#   oster_cubic(nu, delta, ...)                  Oster's f(nu) of Proposition 2 (bias nu = b1 - beta);
#                                                oster_delta_exact() is the delta at which it is 0
# Instrumental variables with a possible direct effect beta_Z of the instrument on the outcome
# (Conley, Hansen and Rossi 2012):
#   ols(y, X)                          OLS coefficients and classical standard errors
#   tsls(y, d, z, X, level)            just-identified 2SLS of y on d with instrument z and exogenous
#                                      columns X (X includes the intercept); classical (homoskedastic)
#                                      standard error as AER::ivreg's summary; normal-quantile interval;
#                                      first stage with its F statistic. Keeps the data for conley_uci().
#   conley_uci(fit, gamma_range, n_grid) union over gamma in gamma_range of the 2SLS intervals for
#                                      y - gamma z (the outcome net of a direct effect gamma). The lower end
#                                      is concave and the upper end convex in gamma, so the union is
#                                      attained at the end points; the function still evaluates a grid
#                                      (n_grid points plus 0 when 0 is in the range) and returns the
#                                      grid as attribute "grid".
# Matching:
#   pair_match(x, d, caliper)          greedy 1:1 nearest-neighbour matching on the scalar x without
#                                      replacement: treated in decreasing x (ties by row), each takes the
#                                      nearest unused control if it is within the caliper. Returns the
#                                      row indices data.frame(t, c).
# =====================================================================

partial_r2 <- function(t, df) t^2 / (t^2 + df)

rv <- function(t, df, q = 1, alpha = 0) {
  if (alpha < 0 || alpha >= 1) stop("rv: alpha must be in [0, 1)", call. = FALSE)
  fq <- q * abs(t / sqrt(df))
  fcrit <- if (alpha == 0) 0 else abs(stats::qt(alpha / 2, df = df - 1)) / sqrt(df - 1)
  g <- fq - fcrit
  out <- ifelse(g > 0, 0.5 * (sqrt(g^4 + 4 * g^2) - g^2), 0)
  if (fcrit > 0) {
    xr <- g > 0 & fq > 1 / fcrit
    out[xr] <- ((fq^2 - fcrit^2) / (1 + fq^2))[xr]
  }
  out
}

bias_bound <- function(r2yz, r2dz, se, df) se * sqrt(df) * sqrt(r2yz * r2dz / (1 - r2dz))

adj_se <- function(r2yz, r2dz, se, df) se * sqrt((1 - r2yz) / (1 - r2dz)) * sqrt(df / (df - 1))

bench_r2 <- function(r2dxj, r2yxj, kd = 1, ky = kd) {
  r2dz <- kd * r2dxj / (1 - r2dxj)
  r2zxj <- kd * r2dxj^2 / ((1 - kd * r2dxj) * (1 - r2dxj))
  if (any(r2dz >= 1) || any(r2zxj >= 1)) stop("bench_r2: impossible multiplier kd", call. = FALSE)
  r2yz <- ((sqrt(ky) + sqrt(r2zxj)) / sqrt(1 - r2zxj))^2 * (r2yxj / (1 - r2yxj))
  list(r2dz = r2dz, r2yz = pmin(r2yz, 1))
}

.check_ds <- function(y, d, s, who) {
  if (length(y) != length(d) || length(d) != length(s)) stop(who, ": y, d and s must have the same length", call. = FALSE)
  if (!all(d %in% 0:1) || !all(s %in% 0:1)) stop(who, ": d and s must be 0/1", call. = FALSE)
  if (anyNA(y[s == 1])) stop(who, ": a recorded outcome (s = 1) is NA", call. = FALSE)
  if (!any(d == 1 & s == 1) || !any(d == 0 & s == 1)) stop(who, ": each arm needs a recorded outcome", call. = FALSE)
}

# mean of the lowest (keep = "low") or highest share 1 - p of the sorted vector v, fractional
# weight on the boundary observation
.trim_mean <- function(v, p, keep) {
  v <- sort(v); if (keep == "high") v <- rev(v)
  n <- length(v); m <- (1 - p) * n; k <- floor(m); fr <- m - k
  (sum(v[seq_len(k)]) + if (fr > 0 && k < n) fr * v[k + 1] else 0) / m
}

lee_bounds <- function(y, d, s) {
  .check_ds(y, d, s, "lee_bounds")
  q1 <- mean(s[d == 1]); q0 <- mean(s[d == 0])
  y1 <- y[d == 1 & s == 1]; y0 <- y[d == 0 & s == 1]
  if (q1 >= q0) {
    p <- (q1 - q0) / q1
    lo <- .trim_mean(y1, p, "low") - mean(y0); hi <- .trim_mean(y1, p, "high") - mean(y0); who <- "treated"
  } else {
    p <- (q0 - q1) / q0
    lo <- mean(y1) - .trim_mean(y0, p, "high"); hi <- mean(y1) - .trim_mean(y0, p, "low"); who <- "control"
  }
  structure(c(lo = lo, hi = hi), q0 = q0, q1 = q1, p_trim = p, trimmed = who)
}

manski_bounds <- function(y, d, s, ymin, ymax) {
  .check_ds(y, d, s, "manski_bounds")
  if (any(y[s == 1] < ymin | y[s == 1] > ymax)) stop("manski_bounds: a recorded outcome lies outside [ymin, ymax]", call. = FALSE)
  arm <- function(k) {
    q <- mean(s[d == k]); m <- mean(ifelse(s[d == k] == 1, y[d == k], 0))
    c(lo = m + ymin * (1 - q), hi = m + ymax * (1 - q))
  }
  a1 <- arm(1); a0 <- arm(0)
  structure(c(lo = a1[["lo"]] - a0[["hi"]], hi = a1[["hi"]] - a0[["lo"]]), arms = rbind(`1` = a1, `0` = a0))
}

im_ci <- function(lo, hi, se_lo, se_hi, level = 0.95) {
  if (hi < lo) stop("im_ci: hi < lo", call. = FALSE)
  zmax <- stats::qnorm(1 - (1 - level) / 2)
  delta <- hi - lo; s <- max(se_lo, se_hi)
  cc <- if (delta == 0) zmax else
    stats::uniroot(function(c) stats::pnorm(c + delta / s) - stats::pnorm(-c) - level,
                   c(stats::qnorm(level), zmax + 1e-6), tol = 1e-13)$root
  structure(c(lo = lo - cc * se_lo, hi = hi + cc * se_hi), c = cc)
}

rosenbaum_p <- function(pairs_diff, gamma) {
  if (any(gamma < 1)) stop("rosenbaum_p: gamma must be >= 1", call. = FALSE)
  dd <- pairs_diff[pairs_diff != 0]; n <- length(dd); tt <- sum(dd > 0)
  stats::pbinom(tt - 1, n, gamma / (1 + gamma), lower.tail = FALSE)
}

gamma_star <- function(pairs_diff, alpha = 0.05) {
  if (rosenbaum_p(pairs_diff, 1) >= alpha) return(1)
  f <- function(lg) rosenbaum_p(pairs_diff, exp(lg)) - alpha
  up <- log(2); while (f(up) < 0) up <- 2 * up
  exp(stats::uniroot(f, c(0, up), tol = 1e-13)$root)
}

oster_delta <- function(b0, r0, b1, r1, rmax) b1 * (r1 - r0) / ((b0 - b1) * (rmax - r1))

oster_beta <- function(b0, r0, b1, r1, rmax, delta) b1 - delta * (b0 - b1) * (rmax - r1) / (r1 - r0)

oster_cubic <- function(nu, delta, b0, r0, b1, r1, rmax, var_y, var_x, tau_x) {
  db <- b0 - b1
  delta * (rmax - r1) * var_y * db * var_x +
    nu * (delta * (rmax - r1) * var_y * (var_x - tau_x) - (r1 - r0) * var_y * tau_x - var_x * tau_x * db^2) +
    nu^2 * tau_x * db * var_x * (delta - 2) +
    nu^3 * (delta - 1) * (tau_x * var_x - tau_x^2)
}

oster_delta_exact <- function(b0, r0, b1, r1, rmax, var_y, var_x, tau_x, beta = 0) {
  nu <- b1 - beta; db <- b0 - b1
  num <- nu * (r1 - r0) * var_y * tau_x + nu * var_x * tau_x * db^2 + 2 * nu^2 * tau_x * db * var_x +
    nu^3 * (tau_x * var_x - tau_x^2)
  den <- (rmax - r1) * var_y * db * var_x + nu * (rmax - r1) * var_y * (var_x - tau_x) + nu^2 * tau_x * db * var_x +
    nu^3 * (tau_x * var_x - tau_x^2)
  num / den
}

ols <- function(y, X) {
  X <- as.matrix(X); q <- qr(X)
  if (q$rank < ncol(X)) stop("ols: X is rank deficient", call. = FALSE)
  b <- qr.coef(q, y); r <- y - X %*% b
  s2 <- sum(r^2) / (nrow(X) - ncol(X))
  list(coef = drop(b), se = sqrt(diag(chol2inv(qr.R(q))) * s2))
}

tsls <- function(y, d, z, X, level = 0.95) {
  X <- as.matrix(X); n <- length(y)
  W <- cbind(d, X); Zm <- cbind(z, X)
  What <- Zm %*% solve(crossprod(Zm), crossprod(Zm, W))
  b <- unname(drop(solve(crossprod(What, W), crossprod(What, y))))
  r <- y - drop(W %*% b); s2 <- sum(r^2) / (n - ncol(W))
  se <- sqrt(s2 * solve(crossprod(What))[1, 1])
  zc <- stats::qnorm(1 - (1 - level) / 2)
  fs <- ols(d, Zm)
  structure(list(est = b[1], se = se, lo = b[1] - zc * se, hi = b[1] + zc * se,
                 fs_est = fs$coef[[1]], fs_se = fs$se[[1]], fs_F = (fs$coef[[1]] / fs$se[[1]])^2,
                 y = y, d = d, z = z, X = X, level = level), class = "tsls_fit")
}

conley_uci <- function(fit, gamma_range, n_grid = 201) {
  if (!inherits(fit, "tsls_fit")) stop("conley_uci: fit must come from tsls()", call. = FALSE)
  if (length(gamma_range) != 2L || gamma_range[1] > gamma_range[2]) stop("conley_uci: gamma_range must be c(lo, hi)", call. = FALSE)
  g <- seq(gamma_range[1], gamma_range[2], length.out = n_grid)
  if (gamma_range[1] <= 0 && gamma_range[2] >= 0) g <- c(g, 0)
  g <- sort(unique(g))
  grid <- do.call(rbind, lapply(g, function(gm) {
    f <- tsls(fit$y - gm * fit$z, fit$d, fit$z, fit$X, fit$level)
    data.frame(gamma = gm, est = f$est, se = f$se, lo = f$lo, hi = f$hi)
  }))
  structure(c(lo = min(grid$lo), hi = max(grid$hi)), grid = grid, range = gamma_range)
}

pair_match <- function(x, d, caliper) {
  tr <- which(d == 1); co <- which(d == 0)
  tr <- tr[order(-x[tr], tr)]
  avail <- rep(TRUE, length(co)); xc <- x[co]
  t_out <- c_out <- integer(length(tr)); k <- 0L
  for (i in tr) {
    if (!any(avail)) break
    dist <- abs(xc - x[i]); dist[!avail] <- Inf
    j <- which.min(dist)
    if (dist[j] <= caliper) { k <- k + 1L; t_out[k] <- i; c_out[k] <- co[j]; avail[j] <- FALSE }
  }
  data.frame(t = t_out[seq_len(k)], c = c_out[seq_len(k)])
}
