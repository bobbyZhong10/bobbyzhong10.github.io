# ------------------------------------------------------------------
# selection_fns.R -- functions for block C5 of chapter 8 (sample selection, Sections 3.10, 4.3 and 6.7).
#
# Model (Heckman 1979; assumption SEL.1 of the chapter). For subscriber i
#     y_i* = x_i'beta + eps_i,                 r_i = 1{z_i'gamma + v_i > 0},      v_i ~ N(0, 1),
#     E[eps_i | v_i] = rho v_i,                Var(eps_i) = sigma^2,
# (eps_i, v_i) independent of z_i, the elements of x_i are among those of z_i, and y_i = y_i* is recorded
# only when r_i = 1. rho is the coefficient of v_i (= Cov(eps_i, v_i), because Var(v_i) = 1); the error
# CORRELATION is rho / sigma. Statistical software usually prints the correlation as "rho" and this file's
# rho as "lambda" (the coefficient of the inverse Mills ratio).
#
# Inverse Mills ratio: mills(a) = lambda(a) = phi(a) / Phi(a) = E[v | v > -a], with derivative
# dmills(a) = lambda'(a) = -lambda(a) {a + lambda(a)}, between -1 and 0.
#
# Convention of ml_fns.R: estimators minimise the mean of q_i; s_i is the gradient of q_i.
#
#   mills, dmills
#   probit_mle(r, Z)                  probit CMLE (Fisher scoring), influence function psi_i, information
#   heckit(y, r, X, Z)                the two-step estimator with three variance estimators
#   selection_parts(par, y, r, X, Z)  q_i, scores and Hessian of the joint likelihood (4.3 of the chapter)
#   nll_selection(par, y, r, X, Z)    the same objective written directly (checked against selection_parts)
#   fit_selection(y, r, X, Z)         full MLE (Newton, three starting correlations)
#   gen_C5(par)                       the Sorrel C5 data generator (parameters and seeds in 08_selection.R)
#   c5_xz(d)                          the matrices X = (1, hh_size, fee_usd) and Z = (X, reward_usd)
#   c5_cells, c5_nodes, c5_population exact population quantities: all covariates of C5 are discrete, so the
#                                     probability limits and asymptotic variances are finite sums over the
#                                     covariate cells (with a quadrature over the two errors for the MLE)
# Needs ml_fns.R (two_step_vcov, gauss_legendre). Packages: stats only.
# ------------------------------------------------------------------

mills  <- function(a) exp(dnorm(a, log = TRUE) - pnorm(a, log.p = TRUE))
dmills <- function(a) { l <- mills(a); -l * (a + l) }

#' Probit CMLE of r on Z by Fisher scoring. r may be a fraction in [0, 1] with weights w (used for population
#' cells, where r is the selection probability of the cell). info is the expected Hessian of the mean of q_i,
#' psi the n x k matrix with rows psi_i' = {info^-1 z_i phi_i (r_i - Phi_i) / (Phi_i (1 - Phi_i))}'.
probit_mle <- function(r, Z, w = rep(1, length(r)), start = NULL) {
  g <- if (is.null(start)) c(qnorm(sum(w * r) / sum(w)), rep(0, ncol(Z) - 1L)) else start
  conv <- FALSE
  for (it in 1:100) {
    a <- drop(Z %*% g)
    l1 <- mills(a); l0 <- mills(-a)                                   # phi / Phi and phi / (1 - Phi)
    step <- solve(crossprod(Z * (w * l1 * l0), Z), crossprod(Z, w * (r * l1 - (1 - r) * l0)))   # Fisher scoring
    g <- g + drop(step)
    if (max(abs(step)) < 1e-10 * (1 + max(abs(g)))) { conv <- TRUE; break }
  }
  a <- drop(Z %*% g); l1 <- mills(a); l0 <- mills(-a)
  info <- crossprod(Z * (w * l1 * l0), Z) / sum(w)
  list(gamma = unname(g), index = a, info = info, psi = (Z * (r * l1 - (1 - r) * l0)) %*% solve(info), converged = conv, iter = it)
}

#' The two-step estimator: probit of r on Z (all units), OLS of y on (x, lambda(z'gamma_hat)) (units with
#' r = 1). y may be NA where r = 0. Variances of (beta', rho)':
#'   V_naive      what an OLS routine prints: s^2 (M'M)^-1, homoskedastic, lambda_hat treated as data;
#'   V_corrected  two_step_vcov (Theorem 6 of chapter 7) with s_i = -r_i m_i xi_i, Gamma = rho E[r lambda' m z']
#'                and the probit influence function: heteroskedasticity and first step both accounted for;
#'   V_model      the same variance with the model's own filling, sigma^2 + rho^2 lambda'(z'gamma) for the
#'                conditional variance of xi_i and Gamma info^-1 Gamma' for the first step (Theorem 12).
heckit <- function(y, r, X, Z, start_gamma = NULL) {
  n <- length(r); s <- which(r == 1); k <- ncol(X) + 1L
  p1 <- probit_mle(r, Z, start = start_gamma)
  M <- cbind(X[s, , drop = FALSE], mills(p1$index[s]))
  MMi <- solve(crossprod(M))
  th <- drop(MMi %*% crossprod(M, y[s]))
  xi <- y[s] - drop(M %*% th)
  rho <- th[k]; dl <- dmills(p1$index[s])
  sigma2 <- mean(xi^2) - rho^2 * mean(dl)                            # E[xi^2 | r = 1] = sigma^2 + rho^2 lambda'
  A2 <- crossprod(M) / n
  F2 <- rho * crossprod(M * dl, Z[s, , drop = FALSE]) / n            # Gamma_hat, k x k_gamma
  S2 <- matrix(0, n, k); S2[s, ] <- -M * xi
  Ai <- MMi * n
  V_model <- Ai %*% (crossprod(M * (sigma2 + rho^2 * dl), M) / n + F2 %*% solve(p1$info) %*% t(F2)) %*% Ai / n
  list(gamma = p1$gamma, par = unname(th), beta = unname(th[-k]), rho = unname(rho), sigma = sqrt(sigma2), index = p1$index,
       S2 = S2, A2 = A2, F2 = F2, R1 = p1$psi, info1 = p1$info, n = n, n_sel = length(s),
       V_naive = MMi * sum(xi^2) / (length(s) - k), V_corrected = two_step_vcov(S2, A2, F2, p1$psi), V_model = V_model,
       converged = p1$converged)
}

#' The joint normal selection likelihood: q_i, its scores and its summed Hessian.
#' par = (beta', gamma', log sigma, atanh(rho / sigma))'. With u = (y - x'beta) / sigma, g = z'gamma and
#' t = atanh(rho / sigma), a recorded unit contributes log phi(u) - log sigma + log Phi(g cosh t + u sinh t)
#' and any other unit log Phi(-g). w: observation weights (the quadrature nodes of c5_nodes). Returns
#' value = sum w_i q_i, grad = sum w_i s_i, H = sum w_i (Hessian of q_i) and, with by_obs = TRUE, the n-vector q
#' and the n x k matrix S with rows s_i' (both unweighted).
selection_parts <- function(par, y, r, X, Z, w = NULL, by_obs = FALSE) {
  kx <- ncol(X); kz <- ncol(Z); s <- which(r == 1); o <- which(r != 1)
  ws <- if (is.null(w)) rep(1, length(s)) else w[s]
  wo <- if (is.null(w)) rep(1, length(o)) else w[o]
  sg <- exp(par[kx + kz + 1L]); t <- par[kx + kz + 2L]; ch <- cosh(t); sh <- sinh(t)
  g <- drop(Z %*% par[kx + seq_len(kz)])
  Xs <- X[s, , drop = FALSE] / sg; Zs <- Z[s, , drop = FALSE]; Zo <- Z[o, , drop = FALSE]
  u <- y[s] / sg - drop(Xs %*% par[seq_len(kx)])
  A <- g[s] * ch + u * sh; At <- g[s] * sh + u * ch
  lP <- pnorm(A, log.p = TRUE); L <- exp(dnorm(A, log = TRUE) - lP); dL <- -L * (A + L)
  lQ <- pnorm(-g[o], log.p = TRUE); L0 <- exp(dnorm(g[o], log = TRUE) - lQ)
  qs <- log(2 * pi) / 2 + u^2 / 2 + log(sg) - lP
  lu <- -u + L * sh                                                  # derivative of l_i in u, recorded units
  Ss <- cbind(Xs * lu, -Zs * (L * ch), 1 + u * lu, -L * At)          # minus the gradient of l_i
  So <- Zo * L0
  grad <- colSums(Ss * ws); jz <- kx + seq_len(kz); grad[jz] <- grad[jz] + colSums(So * wo)
  luu <- -1 + dL * sh^2; lug <- dL * sh * ch; lut <- dL * sh * At + L * ch
  D <- cbind(Xs, Zs)
  XZ <- crossprod(D, cbind(Xs * (ws * luu) , -Xs * (ws * lug), Zs * (ws * dL * ch^2)))
  ix <- seq_len(kx); iz <- jz
  bb <- XZ[ix, ix, drop = FALSE]; gb <- XZ[iz, kx + ix, drop = FALSE]
  gg <- XZ[iz, 2L * kx + seq_len(kz), drop = FALSE] + crossprod(Zo, Zo * (wo * -L0 * (L0 - g[o])))
  bs <- crossprod(Xs, ws * (u * luu + lu)); bt <- -crossprod(Xs, ws * lut)
  gs <- -crossprod(Zs, ws * u * lug); gt <- crossprod(Zs, ws * (dL * ch * At + L * sh))
  ss <- sum(ws * (u * lu + u^2 * luu)); st <- -sum(ws * u * lut); tt <- sum(ws * (dL * At^2 + L * A))
  H <- -rbind(cbind(bb, t(gb), bs, bt), cbind(gb, gg, gs, gt), c(bs, gs, ss, st), c(bt, gt, st, tt))
  dimnames(H) <- NULL
  out <- list(value = sum(ws * qs) - sum(wo * lQ), grad = unname(grad), H = H)
  if (by_obs) {
    out$q <- numeric(length(r)); out$q[s] <- qs; out$q[o] <- -lQ
    out$S <- matrix(0, length(r), kx + kz + 2L); out$S[s, ] <- Ss; out$S[o, jz] <- So
  }
  out
}

#' The same negative log likelihood written with sigma and rho as on the page (Section 4.3).
nll_selection <- function(par, y, r, X, Z, by_obs = FALSE) {
  kx <- ncol(X); kz <- ncol(Z)
  g <- drop(Z %*% par[kx + seq_len(kz)]); sg <- exp(par[kx + kz + 1L]); rho <- sg * tanh(par[kx + kz + 2L])
  e <- ifelse(r == 1, y, 0) - drop(X %*% par[seq_len(kx)])
  q <- -ifelse(r == 1, dnorm(e, sd = sg, log = TRUE) +
                 pnorm((g + rho * e / sg^2) / sqrt(1 - rho^2 / sg^2), log.p = TRUE), pnorm(-g, log.p = TRUE))
  if (by_obs) q else sum(q)
}

#' Newton-Raphson with step halving on selection_parts (one evaluation gives value, gradient and Hessian). Where
#' the Hessian is not positive definite the step uses the absolute values of its eigenvalues, which keeps it a descent
#' direction.
.newton_selection <- function(p, f, maxit = 200) {
  cur <- f(p); conv <- FALSE; it <- 0L
  for (it in seq_len(maxit)) {
    R <- tryCatch(chol(cur$H), error = function(e) NULL)
    if (is.null(R)) {
      ev <- eigen(cur$H, symmetric = TRUE)
      step <- drop(ev$vectors %*% (crossprod(ev$vectors, cur$grad) / pmax(abs(ev$values), 1e-10 * max(abs(ev$values)))))
    } else step <- drop(backsolve(R, forwardsolve(t(R), cur$grad)))
    m <- min(1, 2 / max(abs(step)))                                  # no coordinate moves by more than 2
    repeat {
      new <- f(p - m * step)
      if (is.finite(new$value) && new$value <= cur$value + 1e-12 * abs(cur$value)) break
      m <- m / 2
      if (m < 2^-30) return(list(par = p, cur = cur, converged = FALSE, iter = it))
    }
    p <- p - m * step; cur <- new
    if (!is.null(R) && max(abs(m * step)) < 1e-8) { conv <- TRUE; break }
  }
  list(par = p, cur = cur, converged = conv, iter = it)
}

#' Start values of the likelihood for a given error correlation co: probit gamma; sigma and beta from the OLS fit on
#' the recorded units, corrected for a selection term with rho = co sigma.
.start_selection <- function(co, y, r, X, Z, gamma, w = NULL) {
  s <- r == 1; ws <- if (is.null(w)) rep(1, sum(s)) else w[s]
  a <- drop(Z[s, , drop = FALSE] %*% gamma); l <- mills(a); Xs <- X[s, , drop = FALSE]
  ols <- function(v) drop(solve(crossprod(Xs * ws, Xs), crossprod(Xs * ws, v)))
  s2 <- sum(ws * (y[s] - drop(Xs %*% ols(y[s])))^2) / sum(ws)
  sg <- sqrt(s2 / (1 + co^2 * sum(ws * dmills(a)) / sum(ws)))        # E[xi^2 | r = 1] = sigma^2 + rho^2 lambda'
  c(ols(y[s] - co * sg * l), gamma, log(sg), atanh(co))
}

#' Full MLE. Starts: `start` when given; otherwise .start_selection at correlations -0.8, 0 and 0.8, and the fit with the
#' highest likelihood is kept: without an exclusion restriction the likelihood is nearly flat in the correlation
#' and can have more than one local maximum, so one start is not enough.
#' V_hess = Hessian^-1, V_sand = sandwich; the standard error of rho = sigma tanh(t) by the delta method.
fit_selection <- function(y, r, X, Z, start = NULL, w = NULL) {
  y <- ifelse(r == 1, y, 0)
  kx <- ncol(X); kz <- ncol(Z); k <- kx + kz + 2L
  if (is.null(start)) {
    g1 <- probit_mle(r, Z, w = if (is.null(w)) rep(1, length(r)) else w)$gamma
    start <- lapply(c(-0.8, 0, 0.8), function(co) .start_selection(co, y, r, X, Z, g1, w))
  } else start <- list(start)
  f <- function(p) selection_parts(p, y, r, X, Z, w)
  tries <- lapply(start, function(p) .newton_selection(p, f))
  ok <- vapply(tries, function(o) o$converged, logical(1)); val <- vapply(tries, function(o) o$cur$value, numeric(1))
  o <- tries[[if (any(ok)) which(ok)[which.min(val[ok])] else which.min(val)]]
  p <- o$par; a <- selection_parts(p, y, r, X, Z, w, by_obs = TRUE)
  sg <- exp(p[k - 1L]); co <- tanh(p[k])
  Vh <- solve(a$H); Vs <- Vh %*% crossprod(if (is.null(w)) a$S else a$S * sqrt(w)) %*% Vh
  J <- c(rep(0, k - 2L), sg * co, sg * (1 - co^2))                   # d rho / d par
  list(par = p, beta = p[seq_len(kx)], gamma = p[kx + seq_len(kz)], sigma = sg, corr = co, rho = sg * co,
       V_hess = Vh, V_sand = Vs, se_rho = sqrt(drop(t(J) %*% Vh %*% J)), se_rho_sand = sqrt(drop(t(J) %*% Vs %*% J)),
       loglik = -a$value, converged = o$converged, iter = o$iter, grad_max = max(abs(o$cur$grad)))
}

## =================================================================
## Block C5: the data
## =================================================================
#' par: n, hh_sizes, p_hh, fees, p_fee, rewards (offered with equal probability; one value = everyone gets the
#' same offer), beta, gamma, rho, sigma, shape (Inf: v_i is N(0, 1); a number: v_i = (G - shape) / sqrt(shape) with
#' G ~ Gamma(shape, 1), mean 0, variance 1, skewness 2 / sqrt(shape)), direct (0 unless the exclusion restriction is
#' violated: the effect of one USD of reward on y_i* itself). eps_i = rho v_i + e_i, e_i normal.
gen_C5 <- function(par, n = par$n) {
  hh <- sample(par$hh_sizes, n, replace = TRUE, prob = par$p_hh)
  fee <- sample(par$fees, n, replace = TRUE, prob = par$p_fee)
  reward <- par$rewards[sample.int(length(par$rewards), n, replace = TRUE)]
  v <- if (is.finite(par$shape)) (rgamma(n, par$shape) - par$shape) / sqrt(par$shape) else rnorm(n)
  y <- par$beta[1] + par$beta[2] * hh + par$beta[3] * fee + par$direct * reward + par$rho * v +
    rnorm(n, sd = sqrt(par$sigma^2 - par$rho^2))
  linked <- as.numeric(par$gamma[1] + par$gamma[2] * hh + par$gamma[3] * fee + par$gamma[4] * reward + v > 0)
  data.frame(id = seq_len(n), hh_size = hh, fee_usd = fee, reward_usd = reward, linked = linked,
             log_spend = ifelse(linked == 1, y, NA), log_spend_true = y)
}

#' X = (1, hh_size, fee_usd); Z adds reward_usd when the reward varies in the data.
c5_xz <- function(d) {
  X <- cbind(1, d$hh_size, d$fee_usd)
  list(X = X, Z = if (length(unique(d$reward_usd)) > 1L) cbind(X, d$reward_usd) else X)
}

## =================================================================
## Block C5: exact population quantities
## =================================================================
#' Covariate cells with their probabilities w, the index a = z'gamma, the selection probability P, and the mean m1 and
#' variance v1 of v given r = 1 in the cell (lambda(a) and 1 + lambda'(a) for normal v; truncated gamma moments otherwise).
c5_cells <- function(par) {
  g <- expand.grid(hh_size = par$hh_sizes, fee_usd = par$fees, reward_usd = par$rewards)
  g$w <- par$p_hh[match(g$hh_size, par$hh_sizes)] * par$p_fee[match(g$fee_usd, par$fees)] / length(par$rewards)
  g$a <- par$gamma[1] + par$gamma[2] * g$hh_size + par$gamma[3] * g$fee_usd + par$gamma[4] * g$reward_usd
  if (is.finite(par$shape)) {
    k <- par$shape; cc <- pmax(0, k - sqrt(k) * g$a)                  # v > -a  <=>  G > cc
    g$P <- pgamma(cc, k, lower.tail = FALSE)
    g$m1 <- sqrt(k) * (pgamma(cc, k + 1, lower.tail = FALSE) / g$P - 1)
    G2 <- k * (k + 1) * pgamma(cc, k + 2, lower.tail = FALSE) / g$P     # E[G^2 | G > cc]
    g$v1 <- (G2 - (sqrt(k) * g$m1 + k)^2) / k
  } else {
    g$P <- pnorm(g$a); g$m1 <- mills(g$a); g$v1 <- 1 + dmills(g$a)
  }
  g
}

#' Quadrature nodes for expectations of the likelihood: recorded units as (cell, v, e) nodes, the others as one
#' row per cell. Weights sum to one. v: Gauss-Legendre on the truncated range; e: Gauss-Legendre on +/- 8 sd.
c5_nodes <- function(par, n_v = 60, n_e = 60) {
  g <- c5_cells(par)
  gl <- gauss_legendre(n_v); ge <- gauss_legendre(n_e)
  sde <- sqrt(par$sigma^2 - par$rho^2)
  e <- 8 * ge$x; we <- 8 * ge$w * dnorm(e)
  sel <- lapply(seq_len(nrow(g)), function(i) {
    if (is.finite(par$shape)) {
      k <- par$shape; lo <- max(0, k - sqrt(k) * g$a[i]); hi <- lo + 45
      G <- (hi - lo) / 2 * gl$x + (hi + lo) / 2
      v <- (G - k) / sqrt(k); wv <- (hi - lo) / 2 * gl$w * dgamma(G, k)
    } else {
      lo <- max(-9, -g$a[i]); hi <- 9
      v <- (hi - lo) / 2 * gl$x + (hi + lo) / 2; wv <- (hi - lo) / 2 * gl$w * dnorm(v)
    }
    cbind(i, par$rho * rep(v, each = n_e) + sde * rep(e, n_v), g$w[i] * rep(wv, each = n_e) * rep(we, n_v))
  })
  sel <- do.call(rbind, sel); i <- sel[, 1]
  x <- rbind(as.matrix(g[i, c("hh_size", "fee_usd", "reward_usd")]), as.matrix(g[, c("hh_size", "fee_usd", "reward_usd")]))
  d <- data.frame(hh_size = x[, 1], fee_usd = x[, 2], reward_usd = x[, 3], linked = rep(1:0, c(nrow(sel), nrow(g))))
  d$log_spend <- par$beta[1] + par$beta[2] * d$hh_size + par$beta[3] * d$fee_usd + par$direct * d$reward_usd +
    c(sel[, 2], rep(0, nrow(g)))
  d$w <- c(sel[, 3], g$w * (1 - g$P))
  d
}

#' Exact probability limits and asymptotic standard deviations at sample size par$n: OLS on the recorded units, the
#' two-step estimator and the MLE. The standard deviations of OLS and of the two-step estimator come from the sandwich
#' G^-1 Omega G^-1' of the stacked estimating equations at the limit, which needs no assumption on the errors beyond the
#' design; sd_two_thm12 is the formula of Theorem 12, for normal errors only, together with the standard deviation for
#' known gamma and the limit of the standard error an OLS routine prints.
c5_population <- function(par, mle = TRUE) {
  g <- c5_cells(par); m <- c5_xz(g); X <- m$X; Z <- m$Z
  ws <- g$w * g$P; tot <- sum(ws); k <- ncol(X) + 1L; kz <- ncol(Z)
  ey <- drop(X %*% par$beta) + par$direct * g$reward_usd + par$rho * g$m1   # E[y | cell, r = 1]
  vy <- par$rho^2 * g$v1 + par$sigma^2 - par$rho^2                         # Var(y | cell, r = 1)
  wls <- function(M, y) unname(drop(solve(crossprod(M * ws, M), crossprod(M * ws, y))))
  sdv <- function(V) unname(sqrt(diag(V) / par$n))
  ## OLS of y, and of lambda, on x among the recorded units
  ols <- wls(X, ey); XXi <- solve(crossprod(X * ws, X)); b2 <- ey - drop(X %*% ols)
  p1 <- probit_mle(g$P, Z, w = g$w); l <- mills(p1$index); M <- cbind(X, l)
  pl <- wls(X, l); vl <- sum(ws * l^2) / tot - (sum(ws * l) / tot)^2
  ## two-step: stacked equations (probit score, second-step score) at the limit
  two <- wls(M, ey); mu <- ey - drop(M %*% two); dl <- dmills(p1$index); l0 <- mills(-p1$index)
  O12 <- crossprod(Z, M * (ws * l * mu))
  Om <- rbind(cbind(crossprod(Z * (g$w * (g$P * l^2 + (1 - g$P) * l0^2)), Z), O12), cbind(t(O12), crossprod(M * (ws * (vy + mu^2)), M)))
  G21 <- two[k] * crossprod(M * (ws * dl), Z); G21[k, ] <- G21[k, ] - colSums(Z * (ws * dl * mu))
  G <- rbind(cbind(-crossprod(Z * (g$w * (g$P * dl + (1 - g$P) * dmills(-p1$index))), Z), matrix(0, kz, k)), cbind(G21, crossprod(M * ws, M)))
  Gi <- solve(G); V2 <- (Gi %*% Om %*% t(Gi))[kz + seq_len(k), kz + seq_len(k)]
  out <- list(share = tot, share_range = range(g$P), index_range = range(g$a), ols = ols, sd_ols = sdv(XXi %*% crossprod(X * (ws * (vy + b2^2)), X) %*% XXi),
              lambda_slope = pl, r2_lambda_x = 1 - sum(ws * (l - drop(X %*% pl))^2) / tot / vl,   # R^2 of lambda on x, recorded units
              gamma_star = p1$gamma, two = two, sd_two = sdv(V2),
              mean_pop = sum(g$w * (drop(X %*% par$beta) + par$direct * g$reward_usd)), mean_sel = sum(ws * ey) / tot,
              mean_two = sum(g$w * drop(X %*% two[-k])))
  if (!is.finite(par$shape)) {
    A <- crossprod(M * ws, M); Ai <- solve(A); vx <- par$sigma^2 + par$rho^2 * dl
    B <- crossprod(M * (ws * vx), M); Ga <- par$rho * crossprod(M * (ws * dl), Z)
    out$sd_two_thm12 <- sdv(Ai %*% (B + Ga %*% solve(p1$info) %*% t(Ga)) %*% Ai)
    out$sd_two_known_gamma <- sdv(Ai %*% B %*% Ai)
    out$se_two_naive <- sdv(Ai * sum(ws * vx) / tot)
    out$cover_two_naive <- 2 * pnorm(qnorm(0.975) * out$se_two_naive / out$sd_two) - 1
  }
  if (mle) {
    nd <- c5_nodes(par); mz <- c5_xz(nd)
    f <- fit_selection(nd$log_spend, nd$linked, mz$X, mz$Z, w = nd$w)
    kx <- ncol(X)
    out <- c(out, list(mle = f$beta, mle_gamma = f$gamma, mle_rho = f$rho, mle_sigma = f$sigma, mle_corr = f$corr,
                       mle_converged = f$converged, weight_total = sum(nd$w), mean_mle = sum(g$w * drop(X %*% f$beta)),
                       sd_mle = sdv(f$V_sand)[seq_len(kx)], sd_mle_hess = sdv(f$V_hess)[seq_len(kx)], sd_mle_rho = f$se_rho_sand / sqrt(par$n)))
  }
  out
}
