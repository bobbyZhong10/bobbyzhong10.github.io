# ------------------------------------------------------------------
# added_fns.R -- helpers for the added blocks of chapter 20 (scripts 08 to 12). No packages are used.
#
# Instrumental variables with a covariate (block 08)
#   wald_by_cell(y, d, z, g)        data.frame(cell, fs, rf, wald, n): per cell of g, the first stage
#                                   E_n[D|Z=1] - E_n[D|Z=0], the reduced form (same for Y) and their ratio
#   cell_se(y, d, z, g)             data.frame(cell, pz, fs_se, rf_se, wald_se, fs_F): per-cell share of
#                                   Z = 1, standard errors of the two differences in means (unequal
#                                   variances), delta-method SE of the Wald ratio, first-stage F = (fs/se)^2
#   sat2sls_weights(d, z, g)        weights of the saturated 2SLS: n_x Var_n(E_n[D | x, Z] | x), normalised
#   kappa_w(z, d, pz)               kappa = 1 - D (1 - Z) / (1 - p_Z(X)) - (1 - D) Z / p_Z(X)
#   kappa_late(y, d, z, g)          kappa-weighted complier LATE with its delta-method SE: list(est, se, lo, hi)
#   tsls(y, X, Z)                   two-stage least squares with HC1 standard errors: list(coef, se)
#   tsls_unsat(y, d, z, x)          2SLS of y on d with x entering linearly (instruments 1, x, z)
#   tsls_dummies(y, d, z, g)        2SLS with cell dummies as controls and z alone as the instrument
#   tsls_sat(y, d, z, g)            saturated 2SLS: cell dummies as controls, z x cell dummies as instruments
#   cell_moments(y, d, z, x)        the cell moments (P(x), p_Z(x), E[Y | x, z], E[D | x, z]) of a sample
#   lin2sls_decomp(px, pz, x, mY, mD)
#                                   the linear-covariate 2SLS written on cell moments: beta, the weights
#                                   lambda_xz on each (x, z) cell mean, the net weight on each x's outcome
#                                   level, the weights omega_x on the cell LATEs and the remainder B
# Density inequalities (block 09)
#   late_ineq_stat(y, d, z, bins)   binned inequality moments and the max-t statistic: list(stat, cells)
#   late_ineq_test(y, d, z, bins, B, seed)
#                                   Gaussian multiplier bootstrap of the statistic at the least-favourable
#                                   null: list(stat, p, B)
# Diagnostics (block 10)
#   ols_hc1(y, X)                   OLS with HC1 covariance: list(coef, vcov, se)
#   balance_test(z, X)              regression of z on X (with intercept), HC1 Wald test that all slopes are 0
# Shift-share (block 11)
#   ss_instrument(S, g)             z_i = sum_k s_ik g_k
#   ss_expected(S, G)               average of the instrument over the shock re-draws in the columns of G
#   iv_slope(y, x, z)               just-identified IV slope with an intercept, HC1 standard error
#   ss_shock_iv(y, x, S, g)         the equivalent shock-level IV and its exposure-robust standard error
#                                   (Borusyak, Hull and Jaravel 2022, Propositions 1 and 5, pp. 188 and 197)
# Data blocks
#   gen_cov_block(n, prm)           the stratified-encouragement block (08); prm from cov_params()
#   cov_truth(prm)                  its population values, analytic (U uniform)
#   gen_ineq(n)                     one Meridian sample for block 09 (valid DGP; the violation adds delta Z)
#   gen_ss_units(prm), gen_ss_shocks(prm, case)  the shift-share units and shocks (11)
#
# Derivations used here (the chapter's own; labelled "derived"):
# (D1) Saturated 2SLS. With cell dummies as controls and Z x dummies as instruments, the fitted first stage is
#      the cell-by-z mean of D; after removing cell means it equals (Z - p_x) fs_x within cell x (p_x the
#      sample share of Z = 1 in x). Hence beta = sum_x n_x p_x (1 - p_x) fs_x rf_x / sum_x n_x p_x (1 - p_x) fs_x^2
#      = sum_x w_x Wald_x with w_x proportional to n_x p_x (1 - p_x) fs_x^2 = n_x Var_n(E_n[D | x, Z] | x).
#      Exact in every sample. The idea goes back to Angrist and Imbens (1995) (not on disk; derived here).
# (D2) Dummies as controls, Z alone as instrument: the instrument after removing cell means is Z - p_x, so
#      beta = sum_x n_x p_x (1 - p_x) rf_x / sum_x n_x p_x (1 - p_x) fs_x, weights proportional to n_x p_x (1 - p_x) fs_x.
# (D3) x entering linearly: the instrument after projection on (1, x) is Z~ = Z - a - b x = (Z - p_x) + r_x,
#      r_x = p_x - a - b x. Summing over the (x, z) cells, beta = sum_xz lambda_xz E[Y | x, z] with
#      lambda_xz = P(x, z) z~_xz / den, den = sum_xz P(x, z) z~_xz E[D | x, z]. Within x the two weights do not
#      cancel: their sum is P_x r_x / den, a weight on the LEVEL of x's outcome. Substituting
#      E[Y | x, 1] = E[Y | x, 0] + fs_x LATE_x: beta = sum_x omega_x LATE_x + B, omega_x = P_x p_x (1 - p_x + r_x)
#      fs_x / den and B = sum_x P_x r_x E[Y | x, 0] / den. B is zero only when the levels are orthogonal to r.
# (D4) kappa. Under independence of Z given X, exclusion and monotonicity, E[kappa | X, type] is 0 for always-
#      and never-takers and 1 for compliers, so E[kappa g(Y, D, X)] = P(c) E[g | c]. With
#      g = Y (D / p - (1 - D) / (1 - p)): kappa D / p = D (Z - p) / (p (1 - p)) and kappa (1 - D) / (1 - p) =
#      -(1 - D)(Z - p) / (p (1 - p)), so E[kappa g] = E[(Z - p(X)) Y / (p(X)(1 - p(X)))] = E[RF(X)] and
#      E[kappa] = E[FS(X)]; the ratio is the complier LATE E[Y1 - Y0 | c]. With p(X) the sample cell share the
#      estimate equals sum_x n_x rf_x / sum_x n_x fs_x exactly. The kappa idea is Abadie (2003) (not on disk);
#      the steps above are derived here.
# (D5) SE of the kappa estimate: delta method on the influence function of the ratio of sums, including the
#      sampling of cell sizes and of p_x: IF_i = [rf_x - est fs_x + Z_i e_i / p_x - (1 - Z_i) e_i / (1 - p_x)] / FSbar,
#      e_i = (Y_i - Ybar_xz) - est (D_i - Dbar_xz), FSbar = sum_x (n_x / n) fs_x; se = sqrt(sum IF^2) / n.
# (D6) Density inequalities. Under independence, exclusion and monotonicity, for every outcome set B,
#      P(Y in B, D = 1 | Z = 1) - P(Y in B, D = 1 | Z = 0) = P(Y1 in B, complier) >= 0 and
#      P(Y in B, D = 0 | Z = 0) - P(Y in B, D = 0 | Z = 1) = P(Y0 in B, complier) >= 0
#      (Kitagawa 2015, eq. 1.1, p. 2044). The binned max-t statistic and its multiplier bootstrap below are the
#      chapter's simplified construction (derived), not Kitagawa's variance-weighted Kolmogorov-Smirnov test.
# ------------------------------------------------------------------

## ---- instrumental variables with a covariate ---------------------------------------------
wald_by_cell <- function(y, d, z, g) {
  cells <- sort(unique(g))
  out <- lapply(cells, function(x) {
    i <- g == x; i1 <- i & z == 1; i0 <- i & z == 0
    fs <- mean(d[i1]) - mean(d[i0]); rf <- mean(y[i1]) - mean(y[i0])
    data.frame(cell = x, fs = fs, rf = rf, wald = rf / fs, n = sum(i))
  })
  do.call(rbind, out)
}

cell_se <- function(y, d, z, g) {
  cells <- sort(unique(g))
  out <- lapply(cells, function(x) {
    i <- g == x; i1 <- i & z == 1; i0 <- i & z == 0; n1 <- sum(i1); n0 <- sum(i0)
    fs <- mean(d[i1]) - mean(d[i0]); rf <- mean(y[i1]) - mean(y[i0]); w <- rf / fs
    v <- function(a) mean((a - mean(a))^2)
    fs_se <- sqrt(v(d[i1]) / n1 + v(d[i0]) / n0); rf_se <- sqrt(v(y[i1]) / n1 + v(y[i0]) / n0)
    e1 <- y[i1] - w * d[i1]; e0 <- y[i0] - w * d[i0]                   # Wald: delta method on rf - w fs
    wald_se <- sqrt(v(e1) / n1 + v(e0) / n0) / abs(fs)
    data.frame(cell = x, pz = n1 / sum(i), fs_se = fs_se, rf_se = rf_se, wald_se = wald_se, fs_F = (fs / fs_se)^2)
  })
  do.call(rbind, out)
}

sat2sls_weights <- function(d, z, g) {
  cells <- sort(unique(g))
  w <- vapply(cells, function(x) {
    i <- g == x; dh <- ave(d[i], z[i])                                 # E_n[D | x, Z] for each firm of cell x
    sum(i) * mean((dh - mean(dh))^2)
  }, numeric(1))
  stats::setNames(w / sum(w), cells)
}

kappa_w <- function(z, d, pz) 1 - d * (1 - z) / (1 - pz) - (1 - d) * z / pz

.ci <- function(est, se) list(est = est, se = se, lo = est - qnorm(0.975) * se, hi = est + qnorm(0.975) * se)

kappa_late <- function(y, d, z, g) {
  n <- length(y); p <- ave(z, g)
  k <- kappa_w(z, d, p)
  est <- sum(k * y * (d / p - (1 - d) / (1 - p))) / sum(k)
  wb <- wald_by_cell(y, d, z, g); idx <- match(g, wb$cell)
  ybar <- ave(y, g, z); dbar <- ave(d, g, z)
  e <- (y - ybar) - est * (d - dbar)
  FSbar <- sum(wb$n * wb$fs) / n
  inf <- (wb$rf[idx] - est * wb$fs[idx] + z * e / p - (1 - z) * e / (1 - p)) / FSbar
  .ci(est, sqrt(sum(inf^2)) / n)
}

tsls <- function(y, X, Z) {
  X <- as.matrix(X); Z <- as.matrix(Z); n <- nrow(X); k <- ncol(X)
  ZtZi <- solve(crossprod(Z))
  Xh <- Z %*% (ZtZi %*% crossprod(Z, X))                               # first-stage fitted values
  A <- solve(crossprod(Xh, X))
  b <- drop(A %*% crossprod(Xh, y))
  e <- drop(y - X %*% b)
  meat <- crossprod(Xh * e)
  V <- n / (n - k) * A %*% meat %*% t(A)
  list(coef = b, se = sqrt(diag(V)))
}

.dummies <- function(g) { cells <- sort(unique(g)); sapply(cells, function(x) as.numeric(g == x)) }

tsls_unsat <- function(y, d, z, x) {
  f <- tsls(y, cbind(1, x, d), cbind(1, x, z)); .ci(f$coef[3], f$se[3])
}
tsls_dummies <- function(y, d, z, g) {
  G <- .dummies(g); f <- tsls(y, cbind(d, G), cbind(z, G)); .ci(f$coef[1], f$se[1])
}
tsls_sat <- function(y, d, z, g) {
  G <- .dummies(g); f <- tsls(y, cbind(d, G), cbind(z * G, G)); .ci(f$coef[1], f$se[1])
}

cell_moments <- function(y, d, z, x) {
  cells <- sort(unique(x))
  px <- vapply(cells, function(v) mean(x == v), numeric(1))
  pz <- vapply(cells, function(v) mean(z[x == v]), numeric(1))
  m <- function(a) t(vapply(cells, function(v) c(mean(a[x == v & z == 0]), mean(a[x == v & z == 1])), numeric(2)))
  list(x = cells, px = px, pz = pz, mY = m(y), mD = m(d))
}

lin2sls_decomp <- function(px, pz, x, mY, mD) {
  Ex <- sum(px * x); Ez <- sum(px * pz); Exz <- sum(px * pz * x); Exx <- sum(px * x^2)
  b <- (Exz - Ex * Ez) / (Exx - Ex^2); a <- Ez - b * Ex
  zt <- cbind(0 - a - b * x, 1 - a - b * x)                             # instrument residual in (x, z = 0 / 1)
  P <- cbind(px * (1 - pz), px * pz)                                    # cell probabilities
  den <- sum(P * zt * mD)
  lambda <- P * zt / den
  r <- pz - a - b * x; fs <- mD[, 2] - mD[, 1]
  omega <- px * pz * (1 - pz + r) * fs / den
  B <- sum(px * r * mY[, 1]) / den
  list(beta = sum(lambda * mY), lambda = lambda, net_level = rowSums(lambda), omega = omega, B = B,
       r = r, den = den, a = a, b = b)
}

## ---- density inequalities --------------------------------------------------------------------
.ineq_parts <- function(y, d, z, bins) {
  if (length(bins) == 1L) {
    br <- unique(stats::quantile(y, seq(0, 1, length.out = bins + 1), names = FALSE))
  } else br <- bins
  br[1] <- -Inf; br[length(br)] <- Inf
  K <- length(br) - 1L
  b <- cut(y, br, labels = FALSE, right = TRUE)
  # moment k: a_ik with theta_k = E[a | Z = 1] - E[a | Z = 0] >= 0 under the null
  A <- cbind(sapply(seq_len(K), function(k) as.numeric(b == k & d == 1)),
             sapply(seq_len(K), function(k) -as.numeric(b == k & d == 0)))
  A <- matrix(A, nrow = length(y))
  i1 <- z == 1; i0 <- z == 0; n1 <- sum(i1); n0 <- sum(i0)
  m1 <- colMeans(A[i1, , drop = FALSE]); m0 <- colMeans(A[i0, , drop = FALSE])
  C <- matrix(0, nrow(A), ncol(A))
  C[i1, ] <- sweep(A[i1, , drop = FALSE], 2, m1) / n1
  C[i0, ] <- -sweep(A[i0, , drop = FALSE], 2, m0) / n0
  se <- sqrt(colSums(C^2))
  cells <- data.frame(bin = rep(seq_len(K), 2), d = rep(c(1, 0), each = K),
                      lo = rep(br[-(K + 1)], 2), hi = rep(br[-1], 2), theta = m1 - m0, se = se)
  cells$t <- ifelse(se > 0, -cells$theta / se, NA_real_)
  list(cells = cells, C = C, se = se)
}

late_ineq_stat <- function(y, d, z, bins) {
  p <- .ineq_parts(y, d, z, bins)
  list(stat = max(p$cells$t, na.rm = TRUE), cells = p$cells)
}

# seed = NULL continues the caller's random-number stream (used inside the Monte Carlo)
late_ineq_test <- function(y, d, z, bins, B, seed) {
  p <- .ineq_parts(y, d, z, bins)
  ok <- p$se > 0
  stat <- max(p$cells$t[ok])
  if (!is.null(seed)) set.seed(seed)
  xi <- matrix(stats::rnorm(B * length(y)), B)
  Tb <- -(xi %*% p$C[, ok, drop = FALSE])
  Tb <- sweep(Tb, 2, p$se[ok], "/")
  Tmax <- apply(Tb, 1, max)
  list(stat = stat, p = (1 + sum(Tmax >= stat)) / (B + 1), B = B)
}

## ---- diagnostics ---------------------------------------------------------------------------------
ols_hc1 <- function(y, X) {
  X <- as.matrix(X); n <- nrow(X); k <- ncol(X)
  XtXi <- solve(crossprod(X)); b <- drop(XtXi %*% crossprod(X, y)); e <- drop(y - X %*% b)
  V <- n / (n - k) * XtXi %*% crossprod(X * e) %*% XtXi
  list(coef = b, vcov = V, se = sqrt(diag(V)))
}

balance_test <- function(z, X) {
  X <- as.matrix(X); n <- nrow(X); q <- ncol(X)
  f <- ols_hc1(z, cbind(1, X))
  idx <- 1 + seq_len(q)
  bq <- f$coef[idx]; Vq <- f$vcov[idx, idx, drop = FALSE]
  wald <- drop(t(bq) %*% solve(Vq, bq))
  terms <- if (is.null(colnames(X))) paste0("x", seq_len(q)) else colnames(X)
  coef <- data.frame(term = c("(intercept)", terms), est = f$coef, se = f$se, t = f$coef / f$se,
                     p = 2 * stats::pnorm(-abs(f$coef / f$se)))
  list(coef = coef, wald = wald, df = q, p_joint = stats::pchisq(wald, q, lower.tail = FALSE),
       F = wald / q, p_F = stats::pf(wald / q, q, n - q - 1, lower.tail = FALSE), n = n)
}

## ---- shift-share ----------------------------------------------------------------------------------
ss_instrument <- function(S, g) drop(S %*% g)
ss_expected <- function(S, G) rowMeans(S %*% G)
iv_slope <- function(y, x, z) {
  f <- tsls(y, cbind(1, x), cbind(1, z)); list(est = unname(f$coef[2]), se = unname(f$se[2]))
}

## ---- data blocks --------------------------------------------------------------------------------
cov_params <- function() list(
  n = 40000L, cells = 1:3, P = c(0.5, 0.3, 0.2), pz = c(0.2, 0.8, 0.3),
  a0 = c(-0.8, -0.2, 0.4), a1 = c(1.2, 1.0, 0.8), b0 = c(55, 62, 65),
  g0 = 12, t0 = 6, t1 = 8, sd_e0 = 3, sd_tau = 1.5)

# Draw order (fixed): tier, Z, U, e0, e_tau.
gen_cov_block <- function(n, prm) {
  x <- sample(prm$cells, n, replace = TRUE, prob = prm$P)
  z <- stats::rbinom(n, 1, prm$pz[x])
  u <- stats::runif(n)
  e0 <- stats::rnorm(n, 0, prm$sd_e0); etau <- stats::rnorm(n, 0, prm$sd_tau)
  P0 <- stats::pnorm(prm$a0[x]); P1 <- stats::pnorm(prm$a0[x] + prm$a1[x])
  d0 <- as.integer(u < P0); d1 <- as.integer(u < P1)
  d <- ifelse(z == 1, d1, d0)
  y0 <- prm$b0[x] - prm$g0 * u + e0
  tau <- prm$t0 - prm$t1 * u + etau
  type <- ifelse(d0 == 1, "always", ifelse(d1 == 1, "complier", "never"))
  data.frame(x = x, z = z, d = d, y = y0 + d * tau, u = u, d0 = d0, d1 = d1, y0 = y0, tau = tau,
             type = factor(type, levels = c("always", "complier", "never")))
}

cov_truth <- function(prm) {
  P0 <- stats::pnorm(prm$a0); P1 <- stats::pnorm(prm$a0 + prm$a1); pic <- P1 - P0
  late <- prm$t0 - prm$t1 * (P0 + P1) / 2
  EY0 <- prm$b0 - prm$g0 / 2
  mY <- function(P) EY0 + prm$t0 * P - prm$t1 * P^2 / 2                # E[Y | x, z] with P = P_x(z)
  mYm <- cbind(mY(P0), mY(P1)); mDm <- cbind(P0, P1)
  dc <- lin2sls_decomp(prm$P, prm$pz, prm$cells, mYm, mDm)
  w_sat <- prm$P * prm$pz * (1 - prm$pz) * pic^2; w_sat <- w_sat / sum(w_sat)
  w_dum <- prm$P * prm$pz * (1 - prm$pz) * pic; w_dum <- w_dum / sum(w_dum)
  w_kap <- prm$P * pic / sum(prm$P * pic)
  list(P0 = P0, P1 = P1, complier = pic, always = P0, never = 1 - P1, late_cells = late,
       late = sum(w_kap * late), late_sat_weighted = sum(w_sat * late), late_dummies_weighted = sum(w_dum * late),
       w_sat = w_sat, w_dummies = w_dum, w_kappa = w_kap, unsat_pop = dc$beta, decomp = dc, mY = mYm, mD = mDm)
}

ineq_params <- function() list(n = 5000L, a0 = -0.20, a1 = 1.40, b_y0 = 60, b_w = 5, g0 = 12, t0 = 6, t1 = 8,
                               sd_e0 = 3, sd_tau = 1.5, rho_wu = -0.70, pz = 0.5,
                               delta = -3, delta_half = -1.5, n_bins = 10L, B = 999L)

# The chapter's Meridian equations (01_dgp.R), one fresh sample; draw order U, xi, e0, e_tau, Z.
gen_ineq <- function(prm) {
  n <- prm$n
  U <- stats::runif(n); W <- prm$rho_wu * stats::qnorm(U) + sqrt(1 - prm$rho_wu^2) * stats::rnorm(n)
  Y0 <- prm$b_y0 + prm$b_w * W - prm$g0 * U + stats::rnorm(n, 0, prm$sd_e0)
  tau <- prm$t0 - prm$t1 * U + stats::rnorm(n, 0, prm$sd_tau)
  Z <- stats::rbinom(n, 1, prm$pz)
  d0 <- as.integer(stats::pnorm(prm$a0) > U); d1 <- as.integer(stats::pnorm(prm$a0 + prm$a1) > U)
  D <- ifelse(Z == 1, d1, d0)
  data.frame(y = Y0 + D * tau, d = D, z = Z, d0 = d0, d1 = d1)
}

ss_params <- function() list(N = 1000L, K = 100L, KA = 25L, share_shape = 0.3, mu = 1, Delta = 3, sd_g = 3,
                             beta = 0.5, pi1 = 1, gam = 5, rho = 0.8, M = c(100L, 1000L), R = 500L)

# Draw order within a replication (fixed): shares, eta, nu, shock deviations e_k, then the M re-draws.
gen_ss_units <- function(prm) {
  S <- matrix(stats::rgamma(prm$N * prm$K, shape = prm$share_shape), prm$N); S <- S / rowSums(S)
  sA <- rowSums(S[, seq_len(prm$KA), drop = FALSE])
  eta <- stats::rnorm(prm$N); nu <- stats::rnorm(prm$N)
  list(S = S, sA = sA, eps = prm$gam * (sA - mean(sA)) + eta, v = prm$rho * eta + sqrt(1 - prm$rho^2) * nu)
}
ss_means <- function(prm, case) prm$mu + if (case == "exo") rep(0, prm$K) else prm$Delta * (seq_len(prm$K) <= prm$KA)

# Exposure-robust inference (Borusyak, Hull and Jaravel 2022, Review of Economic Studies 89, 181-213):
# Proposition 1 (p. 188, eqs. 6-7): the shift-share IV estimate equals the s_n-weighted shock-level IV regression of
# ybar_n = sum_l s_ln y_l / sum_l s_ln on xbar_n (y, x residualised on the unit-level controls, here a constant),
# instrumented by the shock g_n, with s_n = mean_l s_ln (equal unit weights). Proposition 5 (p. 197, eq. 10): the
# conventional heteroskedasticity-robust standard error of that shock-level regression is valid ("exposure-robust");
# with complete shares the unit-level constant is the shift-share control with q_n = 1, i.e. the shock-level intercept.
# Weighted 2SLS by rows scaled with sqrt(s_n); HC1 factor K / (K - 2). g: the shock-level instrument (for the
# recentred instrument z - S mu, pass g - mu).
ss_shock_iv <- function(y, x, S, g) {
  yp <- y - mean(y); xp <- x - mean(x)
  cs <- colSums(S); sn <- cs / nrow(S)
  ybar <- drop(crossprod(S, yp)) / cs; xbar <- drop(crossprod(S, xp)) / cs
  w <- sqrt(sn)
  f <- tsls(w * ybar, cbind(w, w * xbar), cbind(w, w * g))
  list(est = unname(f$coef[2]), se = unname(f$se[2]))
}
