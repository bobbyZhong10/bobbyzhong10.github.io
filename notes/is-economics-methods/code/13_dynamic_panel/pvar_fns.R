# ------------------------------------------------------------------
# pvar_fns.R -- the panel VAR of chapter 13 (Sections 3.9, 4.4 and 6.7, block D6), written in base R.
# Source dyn_fns.R first (.demean, .stack, .panel_key).
#
# Model (chapter Section 3.9): V_it = A_1 V_{i,t-1} + ... + A_p V_{i,t-p} + alpha_i + lambda_t + eps_it, V_it an
# M-vector, eps_it with variance Sigma, eps_it = B e_it with uncorrelated structural shocks e_it of variance one.
# Data: an array V[i, s, m], merchant i, month s = 1..T_obs, variable m; month s is period t = s - 1 of the text
# (t = 0, ..., T, T = T_obs - 1). A coefficient matrix `coef` has one column per equation and one row per regressor
# (all variables at lag 1, then at lag 2, ...), so coef = t(cbind(A_1, ..., A_p)).
# Both estimators subtract the mean over merchants month by month, which removes the common month effects lambda_t.
#
#   gen_D6(P, world)            data of block D6 or of one of its two variants, data frame (id, t, x, y)
#   pvar_array(d, vars)         the array V of a balanced panel
#   pvar_fe(V, p)               within estimator, equation by equation, CR0 by merchant
#   pvar_gmm(V, p, ...)         one-step difference GMM (Theorem 9 (ii)), robust variance by merchant
#   wald_zero(fit, k)           Wald test that the coefficients named k are zero; granger(fit, cause, eq): every lag of
#                               `cause` has coefficient zero in equation `eq`
#   chol_B(Sigma, order)        impact matrix B of the recursive ordering `order` (Theorem 11)
#   irf(coef, B, H)             responses at horizons 0..H to the columns of B
#   fevd(resp)                  shares of the forecast-error variance
#   boot_irf(V, orders, H, R)   draws of the responses, merchants resampled with replacement
#   gmm_cov(C, u, N)            the point estimates of pvar_gmm from second moments alone (fast)
# Exact values: lyap, long-run limits fe_plim_var (closed form of Theorem 9 (i)), fe_plim_obs (second moments, any
# observed subset of a VAR(1)), gmm_asd (asymptotic SD of the one-step estimator), het_limit (pooled within limit when
# the coefficients differ across merchants, T large).
# ------------------------------------------------------------------

## ---- data generator ------------------------------------------------------------------------
#' Variance Gamma of the stationary VAR(1) V_t = A V_{t-1} + eps_t, Var(eps_t) = S: Gamma = A Gamma A' + S.
lyap <- function(A, S) matrix(solve(diag(length(A)) - kronecker(A, A), as.vector(S)), nrow(A))

#' Block D6 (world "main") and its variants ("null": promotion has no effect on GMV; "driver": no effect either, an
#' unrecorded variable F raises promotion now and GMV next month). Every world is a VAR(1) in the state
#' (X, Y) or (X, Y, F), P$worlds[[world]] = list(A, B). Long-run levels normal (P$mu, P$sd_m, correlation P$cor_m),
#' stationary start, month effects lambda_t ~ N(0, diag(P$sd_lambda^2)) common to all merchants (none on F).
#' Draw order: levels (N x 2), start (N x K), shocks month by month (N x K), month effects (T_obs x 2).
gen_D6 <- function(P, world = "main") {
  A <- P$worlds[[world]]$A; B <- P$worlds[[world]]$B; K <- nrow(A); N <- P$N
  z <- function(n, k) matrix(stats::rnorm(n * k), n)
  m <- sweep(z(N, 2) %*% chol(diag(P$sd_m) %*% matrix(c(1, P$cor_m, P$cor_m, 1), 2) %*% diag(P$sd_m)), 2, P$mu, "+")
  D <- z(N, K) %*% chol(lyap(A, B %*% t(B)))                         # deviations from the long-run level
  X <- Y <- matrix(0, N, P$T); X[, 1] <- D[, 1]; Y[, 1] <- D[, 2]
  for (s in 2:P$T) { D <- D %*% t(A) + z(N, K) %*% t(B); X[, s] <- D[, 1]; Y[, s] <- D[, 2] }
  lam <- sweep(z(P$T, 2), 2, P$sd_lambda, "*"); f <- lam             # f: the month component, f_t = A f_{t-1} + lambda_t
  for (s in 2:P$T) f[s, ] <- A[1:2, 1:2] %*% f[s - 1, ] + lam[s, ]
  .stack(N, P$T, list(x = sweep(X + m[, 1], 2, f[, 1], "+"), y = sweep(Y + m[, 2], 2, f[, 2], "+")))
}

## ---- estimators ----------------------------------------------------------------------------
pvar_array <- function(d, vars) {
  d <- d[order(d$id, d$t), ]; N <- length(unique(d$id)); Tobs <- length(unique(d$t))
  if (nrow(d) != N * Tobs || anyDuplicated(.panel_key(d$id, d$t))) stop("pvar_array: the panel must be balanced")
  V <- array(0, c(N, Tobs, length(vars)), dimnames = list(NULL, NULL, vars))
  for (v in vars) V[, , v] <- matrix(d[[v]], N, Tobs, byrow = TRUE)
  V
}
.month_demean <- function(V) sweep(V, 2:3, colMeans(V))               # subtract the mean over merchants, month by month

# Collect a fit: coef (regressors x equations), psi (N x length(coef): merchant i's contribution to vec(coef) - truth)
.pvar_fit <- function(coef, psi, Sigma, vars, p, r) {
  M <- length(vars)
  dimnames(coef) <- list(paste0(vars, "_l", rep(seq_len(p), each = M)), vars); dimnames(Sigma) <- list(vars, vars)
  Vc <- crossprod(psi); nm <- paste(rep(vars, each = M * p), rownames(coef), sep = ":"); dimnames(Vc) <- list(nm, nm)
  list(coef = coef, se = matrix(sqrt(diag(Vc)), M * p, M, dimnames = dimnames(coef)), vcov = Vc,
       Sigma = Sigma, p = p, r = r)
}

#' Within estimator of the panel VAR(p), month and merchant effects removed; each column of coef is one equation.
pvar_fe <- function(V, p = 1L) {
  V <- .month_demean(V); N <- dim(V)[1]; S <- dim(V)[2]; M <- dim(V)[3]; tt <- (p + 1):S; g <- rep(seq_len(N), S - p)
  lagk <- function(k) .demean(matrix(V[, tt - k, ], ncol = M), g)
  Y <- lagk(0); R <- do.call(cbind, lapply(seq_len(p), lagk))
  Q <- solve(crossprod(R)); b <- Q %*% crossprod(R, Y); E <- Y - R %*% b
  psi <- do.call(cbind, lapply(seq_len(M), function(m) rowsum(R * E[, m], g) %*% Q))
  .pvar_fit(b, psi, crossprod(E) / (N * (S - p - 1)), dimnames(V)[[3]], p, NA)
}

#' One-step difference GMM of the panel VAR(p): in every equation the regressors are the differenced lags and the
#' instruments of month s are the levels of all variables in months s - 2, ..., s - max_lag (block diagonal, or one
#' column per lag when collapse = TRUE), weight (sum_i Z_i' H Z_i)^{-1}. Sigma from the differenced residuals, whose
#' variance is 2 Sigma. Returns r, the number of instruments per equation.
pvar_gmm <- function(V, p = 1L, max_lag = Inf, collapse = FALSE) {
  V <- .month_demean(V); N <- dim(V)[1]; S <- dim(V)[2]; M <- dim(V)[3]
  D <- V[, -1, , drop = FALSE] - V[, -S, , drop = FALSE]                # D[, s, ]: change from month s to month s + 1
  tt <- (p + 2):S; lags <- lapply(tt, function(s) 2:min(max_lag, s - 1))
  Z <- Map(function(s, l) matrix(V[, s - l, ], N), tt, lags)              # columns: variable by variable, lags within
  Y <- lapply(tt, function(s) matrix(D[, s - 1, ], N))
  R <- lapply(tt, function(s) do.call(cbind, lapply(seq_len(p), function(k) matrix(D[, s - 1 - k, ], N))))
  n <- lengths(lags); L <- if (collapse) max(n) else sum(n)
  cols <- lapply(seq_along(tt), function(k) {                             # month k's instruments among the r columns
    first <- if (collapse) 0 else sum(n[seq_len(k - 1)])
    as.vector(outer(first + seq_len(n[k]), L * (seq_len(M) - 1), "+"))
  })
  r <- L * M; ZHZ <- matrix(0, r, r); ZR <- matrix(0, r, M * p); ZY <- matrix(0, r, M)
  for (k in seq_along(tt)) {
    a <- cols[[k]]; ZHZ[a, a] <- ZHZ[a, a] + 2 * crossprod(Z[[k]])
    ZR[a, ] <- ZR[a, ] + crossprod(Z[[k]], R[[k]]); ZY[a, ] <- ZY[a, ] + crossprod(Z[[k]], Y[[k]])
    if (k < length(tt)) {
      b <- cols[[k + 1]]; off <- crossprod(Z[[k]], Z[[k + 1]])
      ZHZ[a, b] <- ZHZ[a, b] - off; ZHZ[b, a] <- ZHZ[b, a] - t(off)
    }
  }
  WZR <- solve(ZHZ, ZR); Q <- solve(crossprod(ZR, WZR)); b <- Q %*% crossprod(WZR, ZY)
  E <- Map(function(y, x) y - x %*% b, Y, R)                              # differenced residuals, month by month
  ZP <- Map(function(z, a) z %*% WZR[a, , drop = FALSE] %*% Q, Z, cols)   # projected instruments: b - truth = sum ZP * error
  psi <- do.call(cbind, lapply(seq_len(M), function(m) Reduce("+", Map(function(z, e) z * e[, m], ZP, E))))
  .pvar_fit(b, psi, Reduce("+", lapply(E, crossprod)) / (2 * N * length(tt)), dimnames(V)[[3]], p, r)
}

## ---- Granger test, impulse responses -------------------------------------------------------
#' Wald test of H0: the coefficients named k (names of vcov, "equation:regressor") are zero; chi-squared, length(k) df.
wald_zero <- function(fit, k) {
  b <- stats::setNames(as.vector(fit$coef), colnames(fit$vcov))[k]; w <- drop(b %*% solve(fit$vcov[k, k], b))
  c(wald = w, df = length(k), p = stats::pchisq(w, length(k), lower.tail = FALSE))
}
#' Granger test: every lag of `cause` has coefficient zero in equation `eq`.
granger <- function(fit, cause, eq) wald_zero(fit, paste0(eq, ":", cause, "_l", seq_len(fit$p)))

#' Impact matrix of a recursive ordering: `order` lists the variables, the first one reacts to its own shock only.
chol_B <- function(Sigma, order = colnames(Sigma)) {
  B <- Sigma; B[order, order] <- t(chol(Sigma[order, order])); B
}

#' Responses resp[h + 1, variable, shock] at horizons h = 0..H to one-SD shocks: (A^h)[1:M, 1:M] B, A the companion matrix.
irf <- function(coef, B, H = 12L) {
  M <- ncol(coef); k <- nrow(coef); A <- rbind(t(coef), diag(k)[seq_len(k - M), , drop = FALSE]); P <- diag(k)
  resp <- array(0, c(H + 1, M, M), dimnames = list(0:H, colnames(coef), colnames(coef)))
  for (h in 0:H) { resp[h + 1, , ] <- P[1:M, 1:M] %*% B; P <- A %*% P }
  resp
}

#' Shares of the h-step-ahead forecast-error variance: share[h, variable, shock], h = 1..H + 1 months ahead.
fevd <- function(resp) {
  cum <- apply(resp^2, 2:3, cumsum); sweep(cum, 1:2, apply(cum, 1:2, sum), "/")
}

#' R draws of the responses: merchants resampled with replacement, the whole procedure (month means, GMM, Sigma, B)
#' repeated in every draw. Returns draws[h + 1, variable, shock, ordering, draw].
boot_irf <- function(V, orders, H = 12L, R = 1000L, p = 1L, max_lag = Inf, collapse = FALSE) {
  N <- dim(V)[1]; M <- dim(V)[3]
  replicate(R, {
    f <- pvar_gmm(V[sample.int(N, N, replace = TRUE), , ], p, max_lag, collapse)
    vapply(orders, function(o) irf(f$coef, chol_B(f$Sigma, o), H), array(0, c(H + 1, M, M)))
  })
}

#' Point estimates of pvar_gmm (VAR(1)) from second moments alone: with month means removed, the one-step estimator and
#' Sigma depend on the data only through C = sum_i v_i v_i', v_i the months of merchant i side by side (all variables of
#' month 1, then of month 2, ...). gmm_cov_setup prepares the positions, gmm_cov(C, u, N) returns coef and Sigma.
#' About ten times as fast as pvar_gmm; used for the Monte Carlo of the bands (12_panel_var_mc.R).
gmm_cov_setup <- function(Tobs, M, max_lag = Inf, collapse = FALSE) {
  lab <- do.call(rbind, lapply(3:Tobs, function(s) expand.grid(m = seq_len(M), lag = 2:min(max_lag, s - 1), s = s)))
  at <- function(month) outer(M * (month - 1), seq_len(M), "+")            # one row per instrument, one column per variable
  list(M = M, months = 3:Tobs, z = M * (lab$s - lab$lag - 1) + lab$m, y1 = at(lab$s), y0 = at(lab$s - 1), y00 = at(lab$s - 2),
       H = outer(lab$s, lab$s, function(a, b) 2 * (a == b) - (abs(a - b) == 1)),
       J = if (collapse) outer((lab$lag - 2) * M + lab$m, seq_len(M * (max(lab$lag) - 1)), "==") * 1)
}
gmm_cov <- function(C, u, N) {
  M <- u$M; I <- diag(M); C <- (C + t(C)) / 2
  zv <- function(idx) matrix(C[cbind(rep(u$z, M), as.vector(idx))], ncol = M)
  ZHZ <- u$H * C[u$z, u$z]; ZY <- zv(u$y1) - zv(u$y0); ZR <- zv(u$y0) - zv(u$y00)
  if (!is.null(u$J)) { ZHZ <- crossprod(u$J, ZHZ %*% u$J); ZY <- crossprod(u$J, ZY); ZR <- crossprod(u$J, ZR) }
  WZR <- solve(ZHZ, ZR); b <- solve(crossprod(ZR, WZR), crossprod(WZR, ZY))
  K <- cbind(I, -I - t(b), t(b)); S <- matrix(0, M, M)                      # residual V_s - V_{s-1} - A (V_{s-1} - V_{s-2})
  for (s in u$months) { j <- c(M * (s - 1) + 1:M, M * (s - 2) + 1:M, M * (s - 3) + 1:M); S <- S + K %*% C[j, j] %*% t(K) }
  list(coef = b, Sigma = S / (2 * N * length(u$months)))
}

## ---- exact values ---------------------------------------------------------------------------
#' Theorem 9 (i): limit (N -> infinity, T fixed) of the within estimator of A in the VAR(1) with stationary start:
#' A - Sigma [(I - zeta_T / T)(I - A)^{-1}]' Q_T^{-1}, zeta_T = (I - A^T)(I - A)^{-1}, T the number of regression periods,
#' Q_T = (T - 1) Gamma - T^{-1} sum_{k=1}^{T-1} (T - k)(A^k Gamma + Gamma A'^k). For M = 1: rho + nickell_bias(rho, T).
fe_plim_var <- function(A, Sigma, T) {
  M <- nrow(A); I <- diag(M); G <- lyap(A, Sigma); IA <- solve(I - A); Ak <- I; Q <- (T - 1) * G
  for (k in seq_len(T - 1)) { Ak <- Ak %*% A; Q <- Q - (T - k) / T * (Ak %*% G + G %*% t(Ak)) }
  zeta <- (I - Ak %*% A) %*% IA
  out <- A - Sigma %*% t((I - zeta / T) %*% IA) %*% solve(Q); dimnames(out) <- dimnames(A)
  out
}

#' The same limit from the second moments of the stationary process, for the variables `obs` of a VAR(1) (A, B): the
#' within regression of V_t[obs] on V_{t-1}[obs], t = 1..T, whatever the reduced form of the observed variables is.
fe_plim_obs <- function(A, B, T, obs = seq_len(nrow(A))) {
  G <- lyap(A, B %*% t(B)); K <- nrow(A); pow <- Reduce(function(P, k) A %*% P, seq_len(T), diag(K), accumulate = TRUE)
  C <- function(k) { X <- pow[[abs(k) + 1]] %*% G; (if (k >= 0) X else t(X))[obs, obs, drop = FALSE] } # E[V_t V_{t-k}']
  S <- function(d) {                                                      # sum_t (V_t - mean)(V_{t-d} - mean)', d = 0 or 1
    all <- Reduce("+", lapply(seq_len(T), function(s) Reduce("+", lapply(seq_len(T), function(u) C(s - u + d)))))
    T * C(d) - all / T
  }
  S(1) %*% solve(S(0))
}

#' Asymptotic SD of the one-step GMM estimator (rows: regressors, columns: equations) for N merchants, VAR(1) in the
#' variables obs = 1:M of the VAR(1) (A, B), long-run levels with variance Vm. With homoskedastic, serially uncorrelated
#' errors the variance in equation m is Sigma_mm (G' W G)^{-1} / N, W^{-1} = E[Z_i' H Z_i], G = E[Z_i' dV_{i,-1}].
gmm_asd <- function(A, B, Vm, Sigma, N, Tobs, max_lag = Inf) {
  M <- ncol(Sigma); obs <- seq_len(M); G0 <- lyap(A, B %*% t(B))
  pow <- Reduce(function(P, k) A %*% P, seq_len(Tobs), diag(nrow(A)), accumulate = TRUE)
  C <- function(k) { X <- pow[[abs(k) + 1]] %*% G0; (if (k >= 0) X else t(X))[obs, obs] + Vm }  # months s, s - k
  tt <- 3:Tobs; months <- lapply(tt, function(s) s - 2:min(max_lag, s - 1))
  lab <- do.call(rbind, lapply(seq_along(tt), function(k) data.frame(eqm = tt[k], mo = months[[k]])))
  n <- nrow(lab); W1 <- matrix(0, n * M, n * M); Gm <- matrix(0, n * M, M); at <- function(a) (a - 1) * M + obs
  H <- function(a, b) if (a == b) 2 else if (abs(a - b) == 1) -1 else 0
  for (a in seq_len(n)) {
    s <- lab$eqm[a]; Gm[at(a), ] <- C(lab$mo[a] - (s - 1)) - C(lab$mo[a] - (s - 2))    # E[V_mo (V_{s-1} - V_{s-2})']
    for (b in seq_len(n)) if (H(s, lab$eqm[b]) != 0) W1[at(a), at(b)] <- H(s, lab$eqm[b]) * C(lab$mo[a] - lab$mo[b])
  }
  sqrt(outer(diag(solve(crossprod(Gm, solve(W1, Gm)))), diag(Sigma)) / N)
}

#' Limit (N -> infinity, then T -> infinity) of the pooled within estimator when merchant type g has VAR(1) coefficients
#' As[[g]] and share w[g], common Sigma: (sum_g w_g A_g Gamma_g)(sum_g w_g Gamma_g)^{-1}.
het_limit <- function(As, Sigma, w) {
  G <- lapply(As, lyap, S = Sigma)
  Reduce("+", Map(function(A, g, u) u * A %*% g, As, G, w)) %*% solve(Reduce("+", Map("*", G, w)))
}
