# ============================================================================
# surrogate_fns.R  --  helpers of the surrogate block of chapter 28 (Sections 3.10, 4.9 and 6.8)
#   sourced by 09_surrogate.R, 10_surrogate_page.R, 11_figure_surrogate.R and the tests. Base R only.
#
# The world. Vela gives a random half of the users of an experiment a two-week free-delivery pass. One row
# per user:
#   x   spend in the two weeks before the experiment (USD), N(50, 12^2)
#   w1  spend in the two weeks of the experiment (USD)          = 10 + 0.8 x + eta1 d + phi u + sd_e1 e1
#   w2  satisfaction score of the two weeks (0 to 100)          = 70 + eta2 d + 7.5 e2
#   y   spend in weeks 3 to 12, after the pass has ended (USD)  = 20 + x + 1.5 w1 + 2 w2 + theta u + 40 e
#   d   1 = pass; u, e1, e2, e independent N(0, 1); users do not interfere with one another
# The history is an earlier cohort of users without the pass (d = 0) with x, w1, w2 and y recorded.
# The long-run effect is tau = 1.5 eta1 + 2 eta2. Cases (all with eta1 = 5):
#   1  the pass moves w1 only                               eta2 =  0,   phi = theta = 0    tau =  7.5
#   2  a second channel: satisfaction falls                 eta2 = -1.5                     tau =  4.5
#   3  an unobserved cause u of w1 and y                    phi = 6, sd_e1 = 8, theta = 12  tau =  7.5
#   4  the second channel dominates (surrogate paradox)     eta2 = -5                       tau = -2.5
# Var(w1 | x, d) = phi^2 + sd_e1^2 = 100 in every case.
#
#   SUR_PAR, SUR_CASES                 design constants
#   sur_moments(case)                  population mean of (x, w1, w2, y) without the pass, covariance given d, effects, tau
#   sur_base(seed)                     base draws of the registered experiment and history
#   surrogate_case(base, case)         list(E, H): the two data frames of a case (all cases share the base draws)
#   index_est(E, H, vars)              surrogate index by OLS on the history: est, se (both samples), se_fixed (index
#                                      treated as known), psi, eta
#   direct_est(y, d)                   difference in means with the Neyman standard error
#   corrected_est(E, f)                prediction f averaged by arm plus the mean of y - f among the followed users
#                                      (lab = 1), Theorem 6; followed_est(E): the followed users alone
#   index_boot(E, H, vars, B, seed)    bootstrap standard error, resampling each arm and the history separately
#   sur_exact(case, vars)              exact bias and standard deviation of every estimator over repeated samples
#   sur_mc(case, R, seed, chunk)       coverage by drawing the sample means and covariance matrices directly
#   two_type()                         the page's two-type example of the surrogate paradox (Section 3.10)
# Seeds: none here (sur_base, index_boot and sur_mc take theirs as arguments).
# ============================================================================

SUR_PAR <- list(N1 = 10000L, N0 = 10000L, n_lab = 1000L, n_his = 5000L, x_mean = 50, x_sd = 12, w1_0 = 10, w1_x = 0.8,
                w2_0 = 70, w2_sd = 7.5, y_0 = 20, y_x = 1, psi1 = 1.5, psi2 = 2, y_sd = 40)
SUR_CASES <- data.frame(case = 1:4, eta1 = 5, eta2 = c(0, -1.5, 0, -5), phi = c(0, 0, 6, 0), sd_e1 = c(10, 10, 8, 10), theta = c(0, 0, 12, 0))

.sur_eff <- function(k, P = SUR_PAR) c(x = 0, w1 = k$eta1, w2 = k$eta2, y = P$psi1 * k$eta1 + P$psi2 * k$eta2)

sur_moments <- function(case, P = SUR_PAR) {
  k <- SUR_CASES[case, ]
  # loadings of (x, w1, w2, y) on the independent standard normals (x, u, e1, e2, e)
  w1 <- c(P$w1_x * P$x_sd, k$phi, k$sd_e1, 0, 0); w2 <- c(0, 0, 0, P$w2_sd, 0); x <- c(P$x_sd, 0, 0, 0, 0)
  y <- P$y_x * x + P$psi1 * w1 + P$psi2 * w2 + c(0, k$theta, 0, 0, P$y_sd)
  A <- rbind(x = x, w1 = w1, w2 = w2, y = y)
  m_w1 <- P$w1_0 + P$w1_x * P$x_mean
  mu <- c(x = P$x_mean, w1 = m_w1, w2 = P$w2_0, y = P$y_0 + P$y_x * P$x_mean + P$psi1 * m_w1 + P$psi2 * P$w2_0)
  eff <- .sur_eff(k, P)
  list(mu0 = mu, Sigma = A %*% t(A), eff = eff, tau = eff[["y"]])
}

sur_base <- function(seed, P = SUR_PAR) {
  set.seed(seed)
  draw <- function(n) data.frame(x = rnorm(n), u = rnorm(n), e1 = rnorm(n), e2 = rnorm(n), e = rnorm(n))
  N <- P$N1 + P$N0
  E <- draw(N); d <- integer(N); d[sample.int(N, P$N1)] <- 1L
  lab <- integer(N); for (a in 0:1) { i <- which(d == a); lab[i[sample.int(length(i), P$n_lab)]] <- 1L }
  E$d <- d; E$lab <- lab
  H <- draw(P$n_his)
  list(E = E, H = H, seed = seed)
}

surrogate_case <- function(base, case, P = SUR_PAR) {
  k <- SUR_CASES[case, ]
  build <- function(z, d) {
    x <- P$x_mean + P$x_sd * z$x
    w1 <- P$w1_0 + P$w1_x * x + k$eta1 * d + k$phi * z$u + k$sd_e1 * z$e1
    w2 <- P$w2_0 + k$eta2 * d + P$w2_sd * z$e2
    data.frame(d = d, x = x, w1 = w1, w2 = w2, y = P$y_0 + P$y_x * x + P$psi1 * w1 + P$psi2 * w2 + k$theta * z$u + P$y_sd * z$e)
  }
  E <- build(base$E, base$E$d); E$lab <- base$E$lab
  H <- build(base$H, 0L); H$d <- NULL
  list(E = E, H = H)
}

## ---- estimators on user-level data --------------------------------------------------------------------
index_est <- function(E, H, vars) {
  fit <- lm(reformulate(vars, "y"), H)
  psi <- coef(fit)[-1]; V_psi <- vcov(fit)[-1, -1, drop = FALSE]
  W1 <- as.matrix(E[E$d == 1, vars, drop = FALSE]); W0 <- as.matrix(E[E$d == 0, vars, drop = FALSE])
  eta <- colMeans(W1) - colMeans(W0); V_eta <- var(W1) / nrow(W1) + var(W0) / nrow(W0)
  v1 <- drop(psi %*% V_eta %*% psi); v2 <- drop(eta %*% V_psi %*% eta)
  list(est = sum(eta * psi), se = sqrt(v1 + v2), se_fixed = sqrt(v1), psi = psi, eta = eta, r2 = summary(fit)$r.squared)
}

direct_est <- function(y, d) {
  a <- y[d == 1]; b <- y[d == 0]
  list(est = mean(a) - mean(b), se = sqrt(var(a) / length(a) + var(b) / length(b)))
}

followed_est <- function(E) { i <- E$lab == 1; direct_est(E$y[i], E$d[i]) }

corrected_est <- function(E, f) {
  arm <- function(a) {
    i <- E$d == a; L <- i & E$lab == 1; U <- i & E$lab == 0; q <- sum(L) / sum(i)
    c(est = mean(f[i]) + mean(E$y[L] - f[L]), var = var(E$y[L] - (1 - q) * f[L]) / sum(L) + (1 - q)^2 * var(f[U]) / sum(U))
  }
  a1 <- arm(1); a0 <- arm(0)
  list(est = a1[["est"]] - a0[["est"]], se = sqrt(a1[["var"]] + a0[["var"]]))
}

index_boot <- function(E, H, vars, B, seed) {
  set.seed(seed)
  W1 <- as.matrix(E[E$d == 1, vars, drop = FALSE]); W0 <- as.matrix(E[E$d == 0, vars, drop = FALSE])
  Z <- cbind(1, as.matrix(H[, vars, drop = FALSE])); y <- H$y; n <- nrow(Z); out <- numeric(B)
  for (b in seq_len(B)) {
    i <- sample.int(n, replace = TRUE); Zb <- Z[i, , drop = FALSE]
    psi <- solve(crossprod(Zb), crossprod(Zb, y[i]))[-1]
    eta <- colMeans(W1[sample.int(nrow(W1), replace = TRUE), , drop = FALSE]) - colMeans(W0[sample.int(nrow(W0), replace = TRUE), , drop = FALSE])
    out[b] <- sum(psi * eta)
  }
  c(se = sd(out), mcse = sd(out) / sqrt(2 * (B - 1)))
}

## ---- exact bias and standard deviation -------------------------------------------------------------------
# Repeated sampling draws both samples anew. The regressors and y are jointly normal given d, with the same
# covariance in both arms and in the history, so (i) the OLS slope psi_hat is unbiased for the population slope psi
# and Var(psi_hat) = s2 Sigma_w^{-1} / (n_his - p - 2), the mean of an inverse Wishart matrix; (ii) eta_hat and
# psi_hat are independent, so Var(eta_hat' psi_hat) = psi' V_eta psi + eta' V_psi eta + tr(V_eta V_psi).
sur_exact <- function(case, vars, P = SUR_PAR, n_his = P$n_his) {
  m <- sur_moments(case, P); p <- length(vars); S <- m$Sigma[vars, vars, drop = FALSE]; c_y <- m$Sigma[vars, "y"]; vy <- m$Sigma["y", "y"]
  psi <- drop(solve(S, c_y)); eta <- m$eff[vars]; s2 <- vy - sum(c_y * psi)
  h <- 1 / P$N1 + 1 / P$N0
  V_psi <- if (is.infinite(n_his)) 0 * S else s2 * solve(S) / (n_his - p - 2)
  v1 <- h * drop(psi %*% S %*% psi); v2 <- drop(eta %*% V_psi %*% eta); v3 <- h * sum(diag(S %*% V_psi))
  qs <- P$n_lab / P$N1; tr <- sum(diag(S %*% V_psi))
  stopifnot(P$N1 == P$N0)                                     # the corrected formula below uses the same share in both arms
  corr <- 2 / P$n_lab * (vy - (1 - qs) * (drop(psi %*% S %*% psi) - tr))
  list(tau = m$tau, psi = psi, eta = eta, limit = sum(eta * psi), bias = sum(eta * psi) - m$tau, sd = sqrt(v1 + v2 + v3),
       sd_fixed = sqrt(v1), sd_history = sqrt(v2), sd_direct = sqrt(h * vy), sd_followed = sqrt(2 * vy / P$n_lab), sd_corrected = sqrt(corr),
       # sd of index minus corrected estimate = minus the difference in means of y - psi_hat' w among the followed users: given
       # psi_hat the variance is 2 / n_lab (s2 + (psi_hat - psi)' S (psi_hat - psi)) and the mean moves with psi_hat' eta (v2)
       sd_gap = sqrt(2 / P$n_lab * (s2 + tr) + v2),
       r2 = 1 - s2 / vy, s2 = s2, quad = drop(eta %*% solve(S) %*% eta),
       n_break_even = drop(eta %*% solve(S) %*% eta) / h)
}

## ---- coverage: Monte Carlo on sufficient statistics ------------------------------------------------------
# Every estimator above is a function of sample means and covariance matrices; for normal data these are independent,
# normal and Wishart. Arrays are p x p x R; .vinv inverts R symmetric positive definite matrices at once (Gauss-Jordan).
.vinv <- function(S) {
  p <- dim(S)[1]; R <- dim(S)[3]; A <- S; B <- array(0, dim(S)); for (i in 1:p) B[i, i, ] <- 1
  for (i in 1:p) {
    pv <- A[i, i, ]
    for (j in 1:p) { A[i, j, ] <- A[i, j, ] / pv; B[i, j, ] <- B[i, j, ] / pv }
    for (l in setdiff(1:p, i)) { g <- A[l, i, ]; for (j in 1:p) { A[l, j, ] <- A[l, j, ] - g * A[i, j, ]; B[l, j, ] <- B[l, j, ] - g * B[i, j, ] } }
  }
  B
}
.quad <- function(a, S, b = a) {                              # sum_ij a_i S_ij b_j for each draw (a, b: R x p)
  p <- ncol(a); v <- 0; for (i in 1:p) for (j in 1:p) v <- v + a[, i] * S[i, j, ] * b[, j]; v
}
.group <- function(R, n, mu, Sigma) {
  p <- length(mu); list(n = n, m = sweep(matrix(rnorm(R * p), R) %*% chol(Sigma / n), 2, mu, "+"), S = rWishart(R, n - 1, Sigma) / (n - 1))
}
.pool <- function(a, b) {                                     # means and covariance of the union of two groups
  n <- a$n + b$n; m <- (a$n * a$m + b$n * b$m) / n; dm <- a$m - b$m; p <- ncol(dm)
  S <- ((a$n - 1) * a$S + (b$n - 1) * b$S)
  for (i in 1:p) for (j in 1:p) S[i, j, ] <- S[i, j, ] + a$n * b$n / n * dm[, i] * dm[, j]
  list(n = n, m = m, S = S / (n - 1))
}
sur_from_stats <- function(g1L, g1U, g0L, g0U, h, vars, psi_known = NULL) {
  nm <- c("x", "w1", "w2", "y"); v <- match(vars, nm); y <- 4L; p <- length(v); R <- nrow(h$m)
  a1 <- .pool(g1L, g1U); a0 <- .pool(g0L, g0U)
  Si <- .vinv(h$S[v, v, , drop = FALSE]); psi <- matrix(0, R, p)
  for (i in 1:p) for (j in 1:p) psi[, i] <- psi[, i] + Si[i, j, ] * h$S[v[j], y, ]
  cy <- 0; for (j in 1:p) cy <- cy + psi[, j] * h$S[v[j], y, ]
  s2 <- (h$n - 1) * (h$S[y, y, ] - cy) / (h$n - p - 1)
  eta <- a1$m[, v, drop = FALSE] - a0$m[, v, drop = FALSE]
  V_eta <- a1$S[v, v, , drop = FALSE] / a1$n + a0$S[v, v, , drop = FALSE] / a0$n
  v1 <- .quad(psi, V_eta); v2 <- s2 * .quad(eta, Si) / (h$n - 1)
  arm <- function(L, U, A) {                                  # Theorem 6, one arm
    q <- L$n / A$n; f <- function(g) rowSums(psi * g$m[, v, drop = FALSE])
    cLy <- 0; for (j in 1:p) cLy <- cLy + psi[, j] * L$S[v[j], y, ]
    list(est = f(A) + L$m[, y] - f(L), var = (L$S[y, y, ] - 2 * (1 - q) * cLy + (1 - q)^2 * .quad(psi, L$S[v, v, , drop = FALSE])) / L$n +
           (1 - q)^2 * .quad(psi, U$S[v, v, , drop = FALSE]) / U$n)
  }
  c1 <- arm(g1L, g1U, a1); c0 <- arm(g0L, g0U, a0)
  out <- list(index = rowSums(eta * psi), index_se = sqrt(v1 + v2), index_se_fixed = sqrt(v1),
              direct = a1$m[, y] - a0$m[, y], direct_se = sqrt(a1$S[y, y, ] / a1$n + a0$S[y, y, ] / a0$n),
              followed = g1L$m[, y] - g0L$m[, y], followed_se = sqrt(g1L$S[y, y, ] / g1L$n + g0L$S[y, y, ] / g0L$n),
              corrected = c1$est - c0$est, corrected_se = sqrt(c1$var + c0$var))
  if (!is.null(psi_known)) {                                  # the index known, not estimated: nothing left for se_fixed to miss
    k <- matrix(psi_known, R, p, byrow = TRUE); out$known <- rowSums(eta * k); out$known_se <- sqrt(.quad(k, V_eta))
  }
  out
}
sur_mc <- function(case, R, seed, chunk = 50000L, P = SUR_PAR) {
  set.seed(seed)
  m <- sur_moments(case, P); z <- qnorm(0.975); sets <- list(w1 = c("x", "w1"), w12 = c("x", "w1", "w2"))
  acc <- list(); done <- 0L
  while (done < R) {
    r <- min(chunk, R - done); mu1 <- m$mu0 + m$eff
    g1L <- .group(r, P$n_lab, mu1, m$Sigma); g1U <- .group(r, P$N1 - P$n_lab, mu1, m$Sigma)
    g0L <- .group(r, P$n_lab, m$mu0, m$Sigma); g0U <- .group(r, P$N0 - P$n_lab, m$mu0, m$Sigma)
    h <- .group(r, P$n_his, m$mu0, m$Sigma)
    for (s in names(sets)) {
      o <- sur_from_stats(g1L, g1U, g0L, g0U, h, sets[[s]], sur_exact(case, sets[[s]], P)$psi)
      o$index_naive <- o$index; o$index_naive_se <- o$index_se_fixed
      for (e in c("index", "index_naive", "known", "corrected", if (s == "w1") c("direct", "followed"))) {
        x <- o[[e]]; se <- o[[paste0(e, "_se")]]; key <- if (e %in% c("direct", "followed")) e else paste0(e, "_", s)
        target <- m$tau                                       # coverage of the long-run effect
        lim <- if (e %in% c("index", "index_naive", "known")) sur_exact(case, sets[[s]], P)$limit else m$tau   # and of the estimator's own limit
        new <- c(n = r, sx = sum(x - m$tau), sxx = sum((x - m$tau)^2), hit = sum(abs(x - target) <= z * se), hit_lim = sum(abs(x - lim) <= z * se), sse = sum(se))
        acc[[key]] <- if (is.null(acc[[key]])) new else acc[[key]] + new
      }
    }
    done <- done + r
  }
  t(sapply(acc, function(a) {
    n <- a[["n"]]; b <- a[["sx"]] / n; s <- sqrt((a[["sxx"]] - n * b^2) / (n - 1)); cv <- a[["hit"]] / n; cl <- a[["hit_lim"]] / n
    c(bias = b, bias_mcse = s / sqrt(n), sd = s, sd_mcse = s / sqrt(2 * (n - 1)), mean_se = a[["sse"]] / n,
      cover = cv, cover_mcse = sqrt(cv * (1 - cv) / n), cover_limit = cl, cover_limit_mcse = sqrt(cl * (1 - cl) / n))
  }))
}

## ---- the two-type example of Section 3.10 ------------------------------------------------------------------
# Vela replaces the list of usual restaurants on the home screen by a page of new restaurants. Explorers (60%) order
# during the window only with the new page; regulars (40%) only with the old one. Orders in weeks 3 to 12: 2 for an
# explorer whatever happens; 10 for a regular who ordered in the window, 4 for one who did not. No direct effect:
# later orders depend on the page only through the user's own surrogate.
two_type <- function() {
  sh <- c(explorer = 0.6, regular = 0.4)
  W <- rbind(explorer = c(w0 = 0, w1 = 1), regular = c(w0 = 1, w1 = 0))        # surrogate without and with the new page
  y_of <- rbind(explorer = c(no = 2, yes = 2), regular = c(no = 4, yes = 10))  # orders in weeks 3 to 12 by surrogate
  Y <- sapply(1:2, function(j) y_of[cbind(1:2, 1 + W[, j])])
  mean_w <- colSums(sh * W); mean_y <- colSums(sh * Y)
  nu <- function(j) sapply(0:1, function(w) { i <- W[, j] == w; sum((sh * Y[, j])[i]) / sum(sh[i]) })  # E[Y | W = w] in an arm
  nu0 <- nu(1); nu1 <- nu(2); pw1 <- c(1 - mean_w[2], mean_w[2])
  index <- (nu0[2] - nu0[1]) * (mean_w[2] - mean_w[1])
  list(mean_w = unname(mean_w), mean_y = unname(mean_y), nu0 = nu0, nu1 = nu1, effect_w = unname(mean_w[2] - mean_w[1]),
       effect_y = unname(mean_y[2] - mean_y[1]), index = unname(index), bias = unname(index - (mean_y[2] - mean_y[1])),
       bias_formula = -sum(pw1 * (nu1 - nu0)))
}
