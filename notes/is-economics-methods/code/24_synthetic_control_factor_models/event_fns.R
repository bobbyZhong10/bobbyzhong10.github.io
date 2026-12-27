# ------------------------------------------------------------------
# event_fns.R -- event studies with stock returns, written by hand (block S5, chapter 24,
# Sections 3.9, 4.4 and 6.8). Base R only. Sourced by 09 to 11 and by the tests.
#
# Functions
#   s5_design()                          the design constants of block S5 (one place)
#   gen_S5(seed)                         firms, market and industry series, untreated returns
#   ev_weights(f, est, ev, model)        CAR = sum_t w_t Y_t: the day weights w, and c = sum(w^2)
#   ev_fit(y, f, est, ev, model)         normal-return model of one firm, abnormal returns, CAR
#   ev_panel(Y, f, G, ...)               ev_fit for every firm, stacked in event time
#   ev_tests(p)                          the seven statistics of Section 4.4, with p-values
#   ev_exact_sd(f, G, ..., sigma, rho)   exact sd of the mean CAR under the design of S5
#   ev_conformal(u, h)                   conformal p-value over all placements of h event days
#   ev_mc_batch(...)                     vectorised Monte Carlo of the same statistics under H0
#   ev_theory(...)                       closed forms that the Monte Carlo is compared with
#
# Notation (chapter symbol -> code): return Y_it -> Y[t, i], in percent; market return f_t -> f;
# loading mu_i -> mu; event day G_i -> G; event time e = t - G_i; estimation window of T_E days
# -> est_w = c(first, last) in event time; event window E -> ev_w; |E| -> h.
#
# Normal-return models: "market" Y(0) = alpha + mu f + u; "mean" Y(0) = alpha + u (loading 0);
# "adjusted" Y(0) = f + u (alpha 0, loading 1; nothing is estimated except the variance).
#
# Variance (Proposition 4): with X the T_E x k estimation-window regressors and a = the sum of the
# regressor rows over the event window, Var(CAR) = sigma^2 c, c = h + a'(X'X)^(-1) a. For the
# market model c = h + h^2/T_E + (sum_e (f_e - fbar))^2 / sum_est (f_t - fbar)^2.
# ------------------------------------------------------------------

s5_design <- function() list(
  n_firms = 50L, n_days = 640L,
  est_w = c(-130L, -11L), gap_w = c(-10L, -2L), ev_w = c(-1L, 1L),   # event time
  first_event = 131L, spacing = 10L, shared_event = 321L,            # calendar days
  mkt_mean = 0.04, mkt_sd = 1.0,                                     # percent per day
  alpha_sd = 0.03, mu_lo = 0.5, mu_hi = 1.7, sigma_lo = 1.2, sigma_hi = 3.2,
  rho = 0.10,                    # correlation of two firms' idiosyncratic returns on one day
  tau = 1.5,                     # announcement effect on event day 0, percent, every firm
  leak = 0.4, leak_w = c(-5L, -2L),   # leakage variant: this share arrives before the window
  sd_mult = 2)                   # event-variance variant: day-0 sd of u multiplied by this

# Untreated returns of block S5. u_it = sigma_i (sqrt(rho) h_t + sqrt(1 - rho) eps_it): h_t is an
# industry shock the analyst does not observe, independent of the market.
gen_S5 <- function(seed, d = s5_design()) {
  set.seed(seed)
  N <- d$n_firms; Tn <- d$n_days
  alpha <- rnorm(N, 0, d$alpha_sd)
  mu    <- runif(N, d$mu_lo, d$mu_hi)
  sigma <- runif(N, d$sigma_lo, d$sigma_hi)
  f   <- rnorm(Tn, d$mkt_mean, d$mkt_sd)
  h   <- rnorm(Tn)
  eps <- matrix(rnorm(Tn * N), Tn, N)
  U   <- sweep(sqrt(d$rho) * h + sqrt(1 - d$rho) * eps, 2, sigma, "*")
  Y0  <- sweep(outer(f, mu), 2, alpha, "+") + U
  list(Y0 = Y0, f = f, h = h, U = U, alpha = alpha, mu = mu, sigma = sigma,
       G_spread = d$first_event + d$spacing * (seq_len(N) - 1L), G_shared = rep(d$shared_event, N),
       design = d, seed = seed)
}

# Add an effect path (vector named by event time) at the event days G.
ev_add_effect <- function(Y0, G, path) {
  e <- as.integer(names(path))
  for (i in seq_len(ncol(Y0))) Y0[G[i] + e, i] <- Y0[G[i] + e, i] + path
  Y0
}

.ev_X <- function(f, model) switch(model, market = cbind(1, f), mean = matrix(1, length(f), 1),
                                   adjusted = matrix(0, length(f), 0), stop("unknown model: ", model, call. = FALSE))

ev_weights <- function(f, est, ev, model = "market") {
  w <- numeric(length(f)); w[ev] <- 1
  X <- .ev_X(f, model)
  if (ncol(X)) {
    a <- colSums(X[ev, , drop = FALSE])
    w[est] <- -drop(X[est, , drop = FALSE] %*% solve(crossprod(X[est, , drop = FALSE]), a))
  }
  list(w = w, c = sum(w^2))
}

ev_fit <- function(y, f, est, ev, model = "market") {
  X <- .ev_X(f, model); k <- ncol(X)
  base <- if (model == "adjusted") f else numeric(length(f))
  b <- if (k) solve(crossprod(X[est, , drop = FALSE]), crossprod(X[est, , drop = FALSE], y[est])) else numeric(0)
  ar <- y - base - if (k) drop(X %*% b) else 0
  if (model == "adjusted") { s2 <- var(ar[est]); df <- length(est) - 1L     # mean removed for the variance only
  } else { df <- length(est) - k; s2 <- sum(ar[est]^2) / df }
  cc <- ev_weights(f, est, ev, model)$c
  car <- sum(ar[ev])
  list(b = drop(b), s2 = s2, df = df, ar = ar, c = cc, car = car, scar = car / sqrt(s2 * cc))
}

# Every firm, stacked in event time. AR has one row per event time in `path_w`.
ev_panel <- function(Y, f, G, est_w, ev_w, model = "market", path_w = NULL) {
  N <- ncol(Y); est_e <- est_w[1]:est_w[2]; ev_e <- ev_w[1]:ev_w[2]
  if (is.null(path_w)) path_w <- ev_w
  pe <- path_w[1]:path_w[2]
  fits <- lapply(seq_len(N), function(i) ev_fit(Y[, i], f, G[i] + est_e, G[i] + ev_e, model))
  g <- function(nm) vapply(fits, function(x) x[[nm]], 0)
  list(car = g("car"), scar = g("scar"), s2 = g("s2"), c = g("c"), df = fits[[1]]$df, N = N, h = length(ev_e),
       T_E = length(est_e), f = f, G = G, est_e = est_e, ev_e = ev_e, model = model,
       b = vapply(fits, function(x) if (length(x$b)) x$b else NA_real_, numeric(max(1, length(fits[[1]]$b)))),
       AR_est = vapply(seq_len(N), function(i) fits[[i]]$ar[G[i] + est_e], numeric(length(est_e))),
       AR_ev = matrix(vapply(seq_len(N), function(i) fits[[i]]$ar[G[i] + ev_e], numeric(length(ev_e))), length(ev_e), N),
       AR_path = matrix(vapply(seq_len(N), function(i) fits[[i]]$ar[G[i] + pe], numeric(length(pe))), length(pe), N,
                        dimnames = list(pe, NULL)))
}

# The seven statistics from their sufficient statistics (vectors over Monte Carlo replications, or
# scalars for one sample). m1/v1: mean and variance (N - 1) of CAR; m2/v2: the same for SCAR;
# rbar: average pairwise correlation of the estimation-window abnormal returns, aligned in event
# time; sp2: SSR of the cross-firm mean abnormal return over T_E - k; cbar: mean of c_i;
# rk: mean over the event window of (cross-firm mean rank - (T+1)/2); sk2: mean over all T days of
# the squared deviation of the daily cross-firm mean rank.
.ev_stats <- function(N, T_E, h, k, m1, v1, m2, v2, rbar, sp2, cbar, rk, sk2) {
  Tn <- T_E + h; df <- T_E - k
  bmp <- m2 / sqrt(v2 / N)
  list(cs      = m1 / sqrt(v1 / N),                                              # t with N - 1 df
       patell  = sqrt(N) * m2 / sqrt(df / (df - 2)),                             # normal
       bmp     = bmp,                                                            # t with N - 1 df
       rank    = sqrt(N) * rk / sqrt((Tn + 1) * (Tn - h) / (12 * h)),            # normal
       ts      = m1 / sqrt(sp2 * cbar),                                          # t with T_E - k df
       kp      = bmp * sqrt((1 - rbar) / (1 + (N - 1) * rbar)),                  # t with N - 1 df
       rank_ts = rk / sqrt(sk2 / h))                                             # normal
}
.ev_pvals <- function(st, N, T_E, k) {
  tp <- function(x, df) 2 * pt(-abs(x), df); np <- function(x) 2 * pnorm(-abs(x))
  list(cs = tp(st$cs, N - 1), patell = np(st$patell), bmp = tp(st$bmp, N - 1), rank = np(st$rank),
       ts = tp(st$ts, T_E - k), kp = tp(st$kp, N - 1), rank_ts = np(st$rank_ts))
}

ev_rbar <- function(AR_est) {                       # average off-diagonal correlation, abnormal returns about zero mean
  N <- ncol(AR_est); Z <- sweep(AR_est, 2, sqrt(colMeans(AR_est^2)), "/")
  (mean(rowSums(Z)^2) - N) / (N * (N - 1))
}

ev_tests <- function(p) {
  k <- p$T_E - p$df
  R <- apply(rbind(p$AR_est, p$AR_ev), 2, rank); Tn <- p$T_E + p$h
  dev <- rowMeans(R) - (Tn + 1) / 2
  st <- .ev_stats(p$N, p$T_E, p$h, k, m1 = mean(p$car), v1 = var(p$car), m2 = mean(p$scar), v2 = var(p$scar),
                  rbar = ev_rbar(p$AR_est), sp2 = sum(rowMeans(p$AR_est)^2) / p$df, cbar = mean(p$c),
                  rk = mean(dev[p$T_E + seq_len(p$h)]), sk2 = mean(dev^2))
  list(stat = unlist(st), p = unlist(.ev_pvals(st, p$N, p$T_E, k)), est = mean(p$car),
       se_cs = sd(p$car) / sqrt(p$N),                                             # behind the cross-sectional t
       se_ts = sqrt(sum(rowMeans(p$AR_est)^2) / p$df * mean(p$c)),                # behind the portfolio t
       rbar = ev_rbar(p$AR_est))
}

# Exact sd of the mean CAR when u_it = sigma_i (sqrt(rho) h_t + sqrt(1-rho) eps_it): CAR_i = w_i'u_i + effect,
# so Cov(CAR_i, CAR_j) = sigma_i sigma_j (w_i'w_j) (rho + (1 - rho) 1{i = j}).
ev_exact_sd <- function(f, G, est_w, ev_w, sigma, rho, model = "market") {
  W <- vapply(seq_along(G), function(i) ev_weights(f, G[i] + est_w[1]:est_w[2], G[i] + ev_w[1]:ev_w[2], model)$w, numeric(length(f)))
  S <- crossprod(sweep(W, 2, sigma, "*"))
  sqrt(sum(rho * S) + (1 - rho) * sum(diag(S))) / length(G)
}

# Conformal p-value of Section 3.7 for residuals u whose last h entries are the event days, over all
# choose(length(u), h) placements of the event window: the test of conformal_p(scheme = "iid", n_perm = Inf)
# in sc_fns.R, by direct enumeration, which is feasible because h is small.
ev_conformal <- function(u, h) {
  a <- abs(u); Tn <- length(a); S0 <- sum(a[(Tn - h + 1):Tn])
  mean(colSums(matrix(a[combn(Tn, h)], h)) >= S0 - 1e-12 * max(1, abs(S0)))
}

# One Monte Carlo batch under H0 (mean effect zero), B replications, three worlds on the same draws:
#   spread    each firm its own event day (G_spread)
#   variance  the same, with u on event day 0 multiplied by sd_mult
#   shared    one event day for all firms (G_shared)
# The market series f, the firms' sigma and the event days are those of the stored sample; alpha and mu
# drop out of every abnormal return, so they are set to zero. Returns, for each world, B x 7 matrices of
# statistics and p-values, and bmp0: the standardized cross-sectional t with the true sigma_i in place of
# the estimates. In the world "shared" bmp0 is exactly lam_bmp times a t with N - 1 df (ev_theory), which
# makes it a control variate for the rejection rate of the feasible statistic (10_event_mc.R).
ev_mc_batch <- function(seed, B, S5) {
  d <- S5$design; N <- d$n_firms; f <- S5$f; sig <- S5$sigma
  est_e <- d$est_w[1]:d$est_w[2]; ev_e <- d$ev_w[1]:d$ev_w[2]
  T_E <- length(est_e); h <- length(ev_e); Tn <- T_E + h; i0 <- which(ev_e == 0L)
  set.seed(seed)
  H <- matrix(rnorm(d$n_days * B), d$n_days, B)
  worlds <- c("spread", "variance", "shared")
  z0 <- function() list(s1 = numeric(B), q1 = numeric(B), s2 = numeric(B), q2 = numeric(B), z1 = numeric(B), z2 = numeric(B), Z = matrix(0, T_E, B),
                        A = matrix(0, T_E, B), K = matrix(0, Tn, B), cc = 0)
  acc <- setNames(lapply(worlds, function(w) z0()), worlds)
  col <- rep(seq_len(B), each = Tn); seqr <- rep(seq_len(Tn), B)
  for (i in seq_len(N)) {
    eps <- matrix(rnorm(Tn * B), Tn, B)
    for (w in worlds) {
      G <- if (w == "shared") S5$G_shared[i] else S5$G_spread[i]
      days <- c(G + est_e, G + ev_e)
      U <- sig[i] * (sqrt(d$rho) * H[days, ] + sqrt(1 - d$rho) * eps)
      if (w == "variance") U[T_E + i0, ] <- d$sd_mult * U[T_E + i0, ]
      X <- cbind(1, f[days]); Xe <- X[seq_len(T_E), ]
      AR <- U - X %*% solve(crossprod(Xe), crossprod(Xe, U[seq_len(T_E), ]))
      a <- colSums(X[T_E + seq_len(h), ]); cc <- h + sum(a * solve(crossprod(Xe), a))
      ssr <- colSums(AR[seq_len(T_E), ]^2)
      car <- colSums(AR[T_E + seq_len(h), ]); scar <- car / sqrt(ssr / (T_E - 2) * cc)
      o <- order(col, AR, method = "radix"); r <- integer(Tn * B); r[o] <- seqr
      x <- acc[[w]]
      x$s1 <- x$s1 + car;  x$q1 <- x$q1 + car^2
      x$s2 <- x$s2 + scar; x$q2 <- x$q2 + scar^2
      z <- car / (sig[i] * sqrt(cc)); x$z1 <- x$z1 + z; x$z2 <- x$z2 + z^2
      x$Z <- x$Z + AR[seq_len(T_E), ] / rep(sqrt(ssr / T_E), each = T_E)
      x$A <- x$A + AR[seq_len(T_E), ]; x$K <- x$K + r; x$cc <- x$cc + cc
      acc[[w]] <- x
    }
  }
  lapply(acc, function(x) {
    m1 <- x$s1 / N; m2 <- x$s2 / N
    dev <- x$K / N - (Tn + 1) / 2
    st <- .ev_stats(N, T_E, h, 2L, m1, (x$q1 - N * m1^2) / (N - 1), m2, (x$q2 - N * m2^2) / (N - 1),
                    rbar = (colMeans(x$Z^2) - N) / (N * (N - 1)), sp2 = colSums((x$A / N)^2) / (T_E - 2), cbar = x$cc / N,
                    rk = colMeans(dev[T_E + seq_len(h), ]), sk2 = colMeans(dev^2))
    list(stat = do.call(cbind, st), pval = do.call(cbind, .ev_pvals(st, N, T_E, 2L)), mean_car = m1,
         bmp0 = x$z1 / N / sqrt((x$z2 - x$z1^2 / N) / (N - 1) / N),
         rbar = (colMeans(x$Z^2) - N) / (N * (N - 1)))
  })
}

# Closed forms. lam_*: the sd of the statistic when one event date is shared and the correlation is rho.
#   Patell: sum of N standardized CARs, Var = 1 + (N-1) rho.
#   BMP: the cross-sectional variance of the standardized CARs also shrinks, to 1 - rho on average, so the
#        statistic is lam times a t with N - 1 df, lam^2 = (1 + (N-1) rho) / (1 - rho) (exact for known sigma_i
#        and normal returns).
#   cross-sectional t: the same with unequal sigma_i (ratio of the true variance to the expected reported one).
#   variance world: the window variance goes from h to h - 1 + sd_mult^2, plus the parameter part.
ev_theory <- function(S5, level = 0.05) {
  d <- S5$design; N <- d$n_firms; r <- d$rho; s <- S5$sigma; h <- diff(d$ev_w) + 1; zc <- qnorm(1 - level / 2); tc <- qt(1 - level / 2, N - 1)
  lam_pat <- sqrt(1 + (N - 1) * r); lam_bmp <- sqrt((1 + (N - 1) * r) / (1 - r))
  v_true <- (r * sum(s)^2 + (1 - r) * sum(s^2)) / N^2
  v_rep  <- (sum(s^2) / N - v_true) / (N - 1)
  lam_cs <- sqrt(v_true / v_rep)
  par <- ev_weights(S5$f, d$shared_event + d$est_w[1]:d$est_w[2], d$shared_event + d$ev_w[1]:d$ev_w[2])$c - h
  vr <- mean(vapply(S5$G_spread, function(g) {
    c0 <- ev_weights(S5$f, g + d$est_w[1]:d$est_w[2], g + d$ev_w[1]:d$ev_w[2])$c; (c0 + d$sd_mult^2 - 1) / c0 }, 0))
  list(lam_patell = lam_pat, lam_bmp = lam_bmp, lam_cs = lam_cs, n_eff = N / (1 + (N - 1) * r), n_eff_max = 1 / r,
       rej_patell_shared = 2 * pnorm(-zc / lam_pat), rej_bmp_shared = 2 * pt(-tc / lam_bmp, N - 1),
       rej_cs_shared = 2 * pt(-tc / lam_cs, N - 1), var_ratio = vr, rej_patell_variance = 2 * pnorm(-zc / sqrt(vr)),
       c_shared = par + h)
}
