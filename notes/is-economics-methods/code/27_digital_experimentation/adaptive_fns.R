# ------------------------------------------------------------------
# adaptive_fns.R -- helpers of scripts 13 to 15 of chapter 27 (Sections 3.10, 4.5 and 6.7). Base R only.
#
# Adaptive experiment: K arms with Bernoulli outcomes (rates mu), users arrive in batches of m; the assignment
# probabilities are fixed within a batch and depend on the earlier batches only.
#   best_prob(a, b, G)          posterior probability that each arm has the highest rate when the posteriors are
#                               independent Beta(a[d], b[d]): integral of f_d(x) prod_{j != d} F_j(x) dx, computed on G
#                               equally spaced nodes (rows = posteriors, columns = arms; a vector is one posterior)
#   sim_adaptive(mu, R, Tb, m, floor_e, seed, chunk)
#                               R Thompson-sampling experiments: e(d) = floor_e + (1 - K floor_e) best_prob; per arm the
#                               user counts, sample means, inverse-probability estimates, weighted scores and the
#                               assignment probabilities of the last batch
#   sim_summary(z, mu)          Monte Carlo means, standard deviations, interval coverage, each with its standard error
#   etc_exact(mu, n0)           probability that each arm has the highest sample mean after n0 users per arm (ties
#                               broken at random), exact
#   wald_cover_exact(n, mu)     coverage of the usual 95% interval ybar +- 1.96 sqrt(ybar (1 - ybar) / n) when n is
#                               fixed in advance, exact, for every n in a vector
#   two_period_exact(r)         two identical arms, n users each, then r n further users all to the leader: bias of
#                               the arm mean in units of sigma / sqrt(n) and the tail probabilities of the t statistic, exact
# Off-policy evaluation: x takes ten values with equal probability, two arms, Y = mu_d(x) + N(0, sigma^2), target policy
# pol(x) = 1{x < 0.5}, logging probability e(1 | x) = plogis(slope (x - 0.5)).
#   ope_design(slope)           the design (a list)
#   ope_formula(g, muhat, ehat) limit and variance (times N) of the value estimator with outcome model muhat and recorded
#                               probabilities ehat (Theorem 4 of the chapter: one sum over the ten values of x)
#   ope_exact(g, ehat)          limits and asymptotic variances (times N) of the four estimators, and of the doubly robust
#                               estimator of the gain over no coupons
#   ope_sample(g, N, seed)      one log, one row per user
#   ope_est(log, pol)           the four estimates and their standard errors from a log
#   ope_mc(g, N, R, seed)       R logs, simulated through their cell counts, cell means and cell sums of squares
# ------------------------------------------------------------------

## ==== adaptive assignment ==================================================================================
best_prob <- function(a, b, G = 128L) {
  if (!is.matrix(a)) { a <- matrix(a, 1L); b <- matrix(b, 1L) }
  K <- ncol(a); R <- nrow(a); ds <- seq_len(K)
  mn <- a / (a + b); s <- sqrt(mn * (1 - mn) / (a + b + 1)); lc <- lbeta(a, b)
  lo <- pmax(do.call(pmin, lapply(ds, function(d) mn[, d] - 7 * s[, d])), 0)
  hi <- pmin(do.call(pmax, lapply(ds, function(d) mn[, d] + 7 * s[, d])), 1)
  h <- (hi - lo) / G; h2 <- h / 2; h12 <- h^2 / 12
  A <- lapply(ds, function(d) a[, d] - 1); B <- lapply(ds, function(d) b[, d] - 1); L <- lapply(ds, function(d) lc[, d])
  cum <- p <- rep(list(numeric(R)), K); f <- Fd <- vector("list", K)
  for (k in seq_len(G)) {
    x <- lo + h * (k - 0.5); y <- 1 - x; lx <- log(x); ly <- log(y); cx <- h12 / x; cy <- h12 / y
    for (d in ds) {
      f[[d]] <- fd <- exp(A[[d]] * lx + B[[d]] * ly - L[[d]])
      # distribution function at the node: trapezoid sum with its first Euler-Maclaurin correction h^2 f'(x) / 12
      z <- h * cum[[d]] + fd * (h2 - A[[d]] * cx + B[[d]] * cy)
      Fd[[d]] <- (z + abs(z)) / 2
      cum[[d]] <- cum[[d]] + fd
    }
    for (d in ds) { q <- f[[d]]; for (j in ds[-d]) q <- q * Fd[[j]]; p[[d]] <- p[[d]] + q }
  }
  p <- do.call(cbind, p)
  p / rowSums(p)
}

sim_adaptive <- function(mu, R, Tb, m, floor_e = 0, seed, chunk = 2000L) {
  set.seed(seed)
  K <- length(mu); out <- list(); done <- 0L; reg_path <- numeric(Tb); gap <- max(mu) - mu
  while (done < R) {
    r <- min(chunk, R - done); z0 <- matrix(0, r, K)
    n <- S <- ipw <- ipw2 <- sh <- shg <- sh2 <- sh2g <- sh2g2 <- z0
    for (b in seq_len(Tb)) {
      p <- if (b == 1L) z0 + 1 / K else best_prob(1 + S, 1 + n - S)
      e <- floor_e + (1 - K * floor_e) * p
      # multinomial allocation of the m users of the batch, as a sequence of binomials
      left <- rep(m, r); ptot <- rep(1, r); nb <- z0
      for (d in seq_len(K - 1L)) {
        nb[, d] <- rbinom(r, left, pmin(e[, d] / ptot, 1)); left <- left - nb[, d]; ptot <- ptot - e[, d]
      }
      nb[, K] <- left
      Sb <- z0; for (d in 1:K) Sb[, d] <- rbinom(r, nb[, d], mu[d])
      # inverse-probability sums: sum 1{D = d} Y / e and sum 1{D = d} Y^2 / e^2 (Y is 0 or 1)
      ie <- ifelse(nb > 0, 1 / e, 0)
      ipw <- ipw + Sb * ie; ipw2 <- ipw2 + Sb * ie^2
      # scores g = c + 1{D = d} (Y - c) / e with c the arm mean of the earlier batches (0 in the first), weights sqrt(e)
      cc <- ifelse(n > 0, S / pmax(n, 1), 0); w <- sqrt(e); g1 <- cc + (1 - cc) * ie; g0 <- cc - cc * ie
      sg <- (m - nb) * cc + Sb * g1 + (nb - Sb) * g0
      sg2 <- (m - nb) * cc^2 + Sb * g1^2 + (nb - Sb) * g0^2
      sh <- sh + m * w; shg <- shg + w * sg
      sh2 <- sh2 + m * e; sh2g <- sh2g + e * sg; sh2g2 <- sh2g2 + e * sg2
      n <- n + nb; S <- S + Sb
      reg_path[b] <- reg_path[b] + sum(n %*% gap)
    }
    N <- Tb * m; aw <- shg / sh
    out[[length(out) + 1L]] <- list(n = n, S = S, ipw = ipw / N, ipw_se = sqrt((ipw2 / N - (ipw / N)^2) / N),
                                    aw = aw, aw_se = sqrt(sh2g2 - 2 * aw * sh2g + aw^2 * sh2) / sh, e_last = e)
    done <- done + r
  }
  c(sapply(names(out[[1L]]), function(k) do.call(rbind, lapply(out, `[[`, k)), simplify = FALSE),
    list(reg_path = reg_path / R, params = list(mu = mu, R = R, Tb = Tb, m = m, floor_e = floor_e, seed = seed)))
}

sim_summary <- function(z, mu) {
  R <- nrow(z$n); K <- length(mu); q <- qnorm(0.975)
  cm <- function(x) list(mean = colMeans(x), sd = apply(x, 2, sd), mcse = apply(x, 2, sd) / sqrt(R))
  rate <- function(x) { r <- colMeans(x); list(rate = r, mcse = sqrt(r * (1 - r) / R)) }
  M <- matrix(mu, R, K, byrow = TRUE)
  yb <- z$S / z$n; se <- sqrt(yb * (1 - yb) / z$n)
  regret <- drop(z$n %*% (max(mu) - mu)); top <- max.col(yb, ties.method = "first")
  bs <- which.max(mu); ws <- which.min(mu)
  ct <- yb[, bs] - yb[, ws]; cse <- sqrt(se[, bs]^2 + se[, ws]^2); ctr <- mu[bs] - mu[ws]
  # bias identity: E[ybar_d] - mu_d = -Cov(n_d, ybar_d) / E[n_d]
  ident <- vapply(1:K, function(d) -cov(z$n[, d], yb[, d]) / mean(z$n[, d]), numeric(1))
  cs <- function(est, s) rate(abs(est - M) <= q * s)
  same_n <- vapply(1:K, function(d) {                       # a fixed design with the same user counts
    u <- sort(unique(z$n[, d])); mean(wald_cover_exact(u, mu[d])[match(z$n[, d], u)])
  }, numeric(1))
  tt <- (yb - M) / se
  list(share = cm(z$n / rowSums(z$n)), n = cm(z$n), n_q = apply(z$n, 2, quantile, c(0.1, 0.5, 0.9)),
       e_last_q = apply(z$e_last, 2, quantile, c(0.1, 0.5, 0.9)),
       naive = cm(yb), bias_identity = ident, cover = cs(yb, se), cover_same_n = same_n,
       tail_lo = rate(tt < -q), tail_hi = rate(tt > q),
       ipw = cm(z$ipw), ipw_cover = cs(z$ipw, z$ipw_se), aw = cm(z$aw), aw_cover = cs(z$aw, z$aw_se),
       regret = c(mean = mean(regret), sd = sd(regret), mcse = sd(regret) / sqrt(R)),
       pick_best = { r <- mean(top == bs); c(rate = r, mcse = sqrt(r * (1 - r) / R)) },
       contrast = { r <- mean(abs(ct - ctr) <= q * cse)
                    c(truth = ctr, mean = mean(ct), sd = sd(ct), mcse = sd(ct) / sqrt(R), cover = r, cover_mcse = sqrt(r * (1 - r) / R)) },
       reg_path = z$reg_path, params = z$params)
}

etc_exact <- function(mu, n0) {
  s <- 0:n0; K <- length(mu)
  f <- sapply(mu, function(p) dbinom(s, n0, p)); Fm <- sapply(mu, function(p) pbinom(s - 1, n0, p))
  # E[1 / (1 + ties)] = integral over u in (0, 1) of prod_j (P(S_j < s) + u P(S_j = s)); Gauss-Legendre with G nodes is
  # exact for polynomials of degree 2 G - 1, here degree K - 1
  G <- 4L; i <- seq_len(G - 1L); J <- matrix(0, G, G); J[cbind(i, i + 1L)] <- J[cbind(i + 1L, i)] <- i / sqrt(4 * i^2 - 1)
  ev <- eigen(J, symmetric = TRUE); u <- (ev$values + 1) / 2; wt <- ev$vectors[1, ]^2
  stopifnot(K - 1 <= 2 * G - 1)
  vapply(1:K, function(d) sum(vapply(seq_len(G), function(g) {
    q <- f[, d]; for (j in (1:K)[-d]) q <- q * (Fm[, j] + u[g] * f[, j]); wt[g] * sum(q)
  }, numeric(1))), numeric(1))
}

wald_cover_exact <- function(n, mu) {
  q <- qnorm(0.975)
  vapply(n, function(k) {
    w <- 9 * sqrt(k * mu * (1 - mu)) + 9; s <- max(0, floor(k * mu - w)):min(k, ceiling(k * mu + w))
    yb <- s / k
    sum(dbinom(s, k, mu)[abs(yb - mu) <= q * sqrt(yb * (1 - yb) / k)])
  }, numeric(1))
}

two_period_exact <- function(r) {
  # Z1, Z2: standardized first-period means; arm 1 leads when Z1 > Z2; Z': standardized mean of the r n later users.
  # t = Z1 when the arm trails, t = (Z1 + sqrt(r) Z') / sqrt(1 + r) when it leads. P(leads | Z1) = pnorm(Z1).
  q <- qnorm(0.975); k <- sqrt(1 + r)
  trail <- function(z) dnorm(z) * pnorm(-z)
  lead_hi <- function(z) dnorm(z) * pnorm(z) * pnorm(-(q * k - z) / sqrt(r))
  lead_lo <- function(z) dnorm(z) * pnorm(z) * pnorm((-q * k - z) / sqrt(r))
  int <- function(f, lo, hi) integrate(f, lo, hi, rel.tol = 1e-10)$value
  c(bias = -(r / (1 + r)) / (2 * sqrt(pi)),
    t_lo = int(trail, -Inf, -q) + int(lead_lo, -Inf, Inf), t_hi = int(trail, q, Inf) + int(lead_hi, -Inf, Inf))
}

## ==== off-policy evaluation ================================================================================
ope_design <- function(slope) {
  x <- (1:10) / 10 - 0.05; pol <- as.integer(x < 0.5); e1 <- plogis(slope * (x - 0.5))
  mu <- cbind(2 + 6 * x, 3.5 + 3 * x)                       # columns: no coupon, coupon; effect 1.5 - 3 x, zero on average
  list(slope = slope, x = x, px = rep(0.1, 10), pol = pol, e = cbind(1 - e1, e1), mu = mu, sigma = 5.75,
       value = mean(mu[cbind(1:10, pol + 1)]))
}

.at <- function(M, pol) M[cbind(seq_along(pol), pol + 1)]    # the column of the arm the target policy chooses

ope_formula <- function(g, muhat, ehat = g$e) {
  m <- .at(g$mu, g$pol); mh <- .at(muhat, g$pol); e <- .at(g$e, g$pol); eh <- .at(ehat, g$pol)
  # given x the score mh + 1{D = pol} (Y - mh) / eh has mean mh + (e / eh)(m - mh) and second moment around mh
  # (e / eh^2)(sigma^2 + (m - mh)^2)
  cm <- mh + e / eh * (m - mh); cv <- e / eh^2 * (g$sigma^2 + (m - mh)^2) - (e / eh * (m - mh))^2
  lim <- sum(g$px * cm)
  c(limit = lim, nvar = sum(g$px * cv) + sum(g$px * (cm - lim)^2))
}

# least squares of Y on (1, D, x) in the population of the log: coefficients and the 3 x 3 moment matrix
.ope_wls <- function(g) {
  Z <- rbind(cbind(1, 0, g$x), cbind(1, 1, g$x)); w <- c(g$px * g$e[, 1], g$px * g$e[, 2]); y <- c(g$mu)
  A <- crossprod(Z * w, Z); list(beta = drop(solve(A, crossprod(Z * w, y))), A = A, Z = Z, w = w, y = y)
}

ope_exact <- function(g, ehat = g$e) {
  k <- .ope_wls(g); fit <- cbind(k$beta[1] + k$beta[3] * g$x, k$beta[1] + k$beta[2] + k$beta[3] * g$x)
  m <- .at(g$mu, g$pol); e <- .at(g$e, g$pol); eh <- .at(ehat, g$pol)
  ipw <- ope_formula(g, 0 * g$mu, ehat); dr <- ope_formula(g, fit, ehat); dr_right <- ope_formula(g, g$mu, ehat)
  sn_lim <- sum(g$px * e / eh * m) / sum(g$px * e / eh)
  sn_nvar <- sum(g$px * e / eh^2 * (g$sigma^2 + (m - sn_lim)^2)) / sum(g$px * e / eh)^2
  # direct method: beta'gbar with gbar the mean of (1, pol(x), x); influence function c (Y - z'beta) + (g(x)'beta - limit)
  Gx <- cbind(1, g$pol, g$x); dm_lim <- sum(g$px * drop(Gx %*% k$beta)); cz <- drop(k$Z %*% solve(k$A, crossprod(Gx, g$px)))
  r <- k$y - drop(k$Z %*% k$beta); kk <- rep(drop(Gx %*% k$beta) - dm_lim, 2)
  dm_nvar <- sum(k$w * (cz^2 * (g$sigma^2 + r^2) + 2 * cz * r * kk + kk^2))
  # the gain of the target policy over no coupons, estimated by the mean of the score differences with the right
  # probabilities: given x with pol(x) = 1 the difference has mean mu_1 - mu_0 and variance
  # (sigma^2 + a1^2) / e_1 + (sigma^2 + a0^2) / e_0 - (a1 - a0)^2, a_d = mu_d - muhat_d
  a <- g$mu - fit; tau <- g$pol * (g$mu[, 2] - g$mu[, 1]); gain <- sum(g$px * tau)
  gain_nvar <- sum(g$px * g$pol * ((g$sigma^2 + a[, 2]^2) / g$e[, 2] + (g$sigma^2 + a[, 1]^2) / g$e[, 1] - (a[, 2] - a[, 1])^2)) +
    sum(g$px * (tau - gain)^2)
  list(value = g$value, beta = k$beta, gain = gain, gain_nvar = gain_nvar,
       limit = c(ipw = ipw[["limit"]], sn = sn_lim, dm = dm_lim, dr = dr[["limit"]], dr_right = dr_right[["limit"]]),
       nvar = c(ipw = ipw[["nvar"]], sn = sn_nvar, dm = dm_nvar, dr = dr[["nvar"]], dr_right = dr_right[["nvar"]]),
       w_max = max(1 / eh), w_mean = sum(g$px * e / eh), ess_share = sum(g$px * e / eh)^2 / sum(g$px * e / eh^2),
       value_logging = sum(g$px * rowSums(g$e * g$mu)))
}

ope_sample <- function(g, N, seed) {
  set.seed(seed)
  i <- sample.int(10L, N, replace = TRUE); d <- rbinom(N, 1, g$e[i, 2])
  data.frame(x = g$x[i], d = d, y = g$mu[cbind(i, d + 1L)] + rnorm(N, 0, g$sigma), e = g$e[cbind(i, d + 1L)])
}

ope_est <- function(log, pol) {
  N <- nrow(log); y <- log$y; w <- (log$d == pol) / log$e
  fit <- lm(y ~ d + x, data = log); mu <- unname(predict(fit, transform(log, d = pol)))
  sc <- mu + w * (y - mu)
  est <- c(ipw = mean(w * y), sn = sum(w * y) / sum(w), dm = mean(mu), dr = mean(sc))
  Z <- model.matrix(fit); cz <- drop(Z %*% solve(crossprod(Z) / N, colMeans(cbind(1, pol, log$x))))
  psi <- cz * resid(fit) + mu - est[["dm"]]
  se <- c(ipw = sd(w * y) / sqrt(N), sn = sqrt(sum(w^2 * (y - est[["sn"]])^2)) / sum(w), dm = sqrt(mean(psi^2) / N),
          dr = sd(sc) / sqrt(N))
  list(est = est, se = se, w_mean = mean(w), w_max = max(w), ess = sum(w)^2 / sum(w^2))
}

ope_mc <- function(g, N, R, seed) {
  set.seed(seed)
  # cell counts: multinomial over the 20 cells (x, d); cell means and sums of squares of the normal outcome
  pr <- c(g$px * g$e[, 1], g$px * g$e[, 2]); C <- length(pr); mu <- c(g$mu)
  nc <- t(rmultinom(R, N, pr)); stopifnot(all(rowSums(nc) == N))
  yb <- matrix(rnorm(R * C), R); ss <- matrix(0, R, C)
  for (j in 1:C) { yb[, j] <- ifelse(nc[, j] > 0, mu[j] + g$sigma * yb[, j] / sqrt(pmax(nc[, j], 1)), 0)
                   ss[, j] <- ifelse(nc[, j] > 1, g$sigma^2 * rchisq(R, pmax(nc[, j] - 1, 1)), 0) }
  z <- ope_from_cells(nc, yb, ss, g)
  q <- qnorm(0.975); est <- z$est; cov <- abs(est - g$value) <= q * z$se; rt <- colMeans(cov)
  list(mean = colMeans(est), sd = apply(est, 2, sd), mcse = apply(est, 2, sd) / sqrt(R), cover = rt,
       cover_mcse = sqrt(rt * (1 - rt) / R), R = R, N = N, seed = seed)
}

# the four estimates and standard errors from cell counts nc, cell means yb and cell sums of squares ss (R x 20)
ope_from_cells <- function(nc, yb, ss, g) {
  N <- rowSums(nc); x <- rep(g$x, 2); d <- rep(0:1, each = 10); pol <- rep(g$pol, 2); w <- (d == pol) / c(g$e)
  mt <- function(v) drop(nc %*% v) / N; my <- function(v) drop((nc * yb) %*% v) / N       # means of v and of v Y
  # least squares of Y on (1, d, x) after centring d and x
  md <- mt(d); mx <- mt(x); m1 <- my(rep(1, 20)); sdd <- md * (1 - md); sxx <- mt(x^2) - mx^2; sdx <- mt(d * x) - md * mx
  sdy <- my(d) - md * m1; sxy <- my(x) - mx * m1; det <- sdd * sxx - sdx^2
  bd <- (sxx * sdy - sdx * sxy) / det; bx <- (sdd * sxy - sdx * sdy) / det; b0 <- m1 - bd * md - bx * mx
  P <- outer(rep(1, length(N)), pol); X <- outer(rep(1, length(N)), x); D <- outer(rep(1, length(N)), d); W <- outer(rep(1, length(N)), w)
  mu <- b0 + bd * P + bx * X                                          # fitted outcome under the target policy
  ipw <- my(w); sw <- mt(w); sn <- ipw / sw; dm <- rowSums(nc * mu) / N
  sc <- mu + W * (yb - mu); dr <- rowSums(nc * sc) / N
  s2 <- function(v, a) rowSums(nc * v^2 + a^2 * ss)                    # sum over users of (v + a (Y - cell mean))^2
  mpol <- mt(pol)                                                     # cz: weight of a residual in the direct estimate
  ad <- (sxx * (mpol - md)) / det; ax <- (-sdx * (mpol - md)) / det
  cz <- 1 + ad * (D - md) + ax * (X - mx); fit <- b0 + bd * D + bx * X
  list(est = cbind(ipw = ipw, sn = sn, dm = dm, dr = dr),
       se = cbind(ipw = sqrt((s2(W * yb, W) - N * ipw^2) / (N - 1) / N), sn = sqrt(s2(W * (yb - sn), W)) / (N * sw),
                  dm = sqrt(s2(cz * (yb - fit) + mu - dm, cz)) / N, dr = sqrt((s2(sc, W) - N * dr^2) / (N - 1) / N)))
}
