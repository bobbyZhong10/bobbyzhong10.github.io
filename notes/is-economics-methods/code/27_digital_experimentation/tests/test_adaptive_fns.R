# tests/test_adaptive_fns.R
# Unit tests of adaptive_fns.R (chapter 27, scripts 13 to 15) against closed forms, brute force and direct computation.
# Test-only seeds 273901-273909 (no registered block uses them). Run from the code directory:
#   Rscript tests/test_adaptive_fns.R
source("adaptive_fns.R")
near <- function(a, b, tol = 1e-12) all(abs(unname(a) - unname(b)) < tol)

## ---- best_prob: two arms with integer parameters, closed form; four arms, numerical integration ------------------
# P(Beta(a1, b1) > Beta(a0, b0)) = sum_{i < a1} B(a0 + i, b0 + b1) / ((b1 + i) B(1 + i, b1) B(a0, b0))
cf <- function(a0, b0, a1, b1) { i <- 0:(a1 - 1); sum(exp(lbeta(a0 + i, b0 + b1) - log(b1 + i) - lbeta(1 + i, b1) - lbeta(a0, b0))) }
for (v in list(c(12, 90, 20, 95), c(40, 300, 35, 310), c(130, 900, 700, 4300)))
  stopifnot(near(best_prob(v[c(1, 3)], v[c(2, 4)])[2], cf(v[1], v[2], v[3], v[4]), 1e-6))
bp <- function(a, b) sapply(seq_along(a), function(d) integrate(function(x) {
  q <- dbeta(x, a[d], b[d]); for (j in seq_along(a)[-d]) q <- q * pbeta(x, a[j], b[j]); q }, 0, 1, rel.tol = 1e-9, subdivisions = 2000)$value)
A <- rbind(c(12, 15, 9, 20), c(30, 40, 120, 900)); B <- rbind(c(90, 100, 95, 88), c(300, 330, 900, 5500))
P <- best_prob(A, B)
stopifnot(near(P[1, ], bp(A[1, ], B[1, ]), 1e-6), near(P[2, ], bp(A[2, ], B[2, ]), 1e-6), near(rowSums(P), 1),
          near(best_prob(rep(7, 4), rep(60, 4)), 0.25), near(best_prob(A[1, c(3, 1, 4, 2)], B[1, c(3, 1, 4, 2)]), P[1, c(3, 1, 4, 2)], 1e-12))

## ---- sim_adaptive: with R = 1 it is the scalar loop of 13_adaptive.R, and its sums are the user-level estimators ------
mu <- c(0.10, 0.11, 0.12, 0.14)
for (fl in c(0, 0.05)) {
  z <- sim_adaptive(mu, 1L, 12L, 200L, fl, seed = 273901)
  set.seed(273901); n <- S <- numeric(4); U <- NULL
  for (b in 1:12) {
    p <- if (b == 1) rep(1 / 4, 4) else drop(best_prob(1 + S, 1 + n - S)); e <- fl + (1 - 4 * fl) * p
    nb <- drop(rmultinom(1, 200, e)); yb <- rbinom(4, nb, mu); cc <- ifelse(n > 0, S / pmax(n, 1), 0)
    U <- rbind(U, data.frame(d = rep(1:4, nb), y = unlist(lapply(1:4, function(k) rep(1:0, c(yb[k], nb[k] - yb[k])))),
                             rbind(e)[rep(1, 200), ], rbind(cc)[rep(1, 200), ], row.names = NULL))
    n <- n + nb; S <- S + yb
  }
  names(U)[3:10] <- c(paste0("e", 1:4), paste0("c", 1:4))
  stopifnot(identical(as.numeric(z$n), as.numeric(n)), identical(as.numeric(z$S), as.numeric(S)))
  for (d in 1:4) {                                             # one row per user: the formulas of Sections 3.10 and 4.5
    ed <- U[[paste0("e", d)]]; cd <- U[[paste0("c", d)]]; D <- U$d == d
    q <- ifelse(D, U$y / ed, 0); g <- cd + ifelse(D, (U$y - cd) / ed, 0); w <- sqrt(ed); a <- sum(w * g) / sum(w)
    stopifnot(near(z$ipw[d], mean(q), 1e-10), near(z$ipw_se[d], sqrt((mean(q^2) - mean(q)^2) / nrow(U)), 1e-10),
              near(z$aw[d], a, 1e-10), near(z$aw_se[d], sqrt(sum(w^2 * (g - a)^2)) / sum(w), 1e-10))
  }
  gp <- max(mu) - mu; stopifnot(near(z$reg_path[12], sum(n * gp), 1e-9), near(z$reg_path[1], sum(table(factor(U$d[1:200], 1:4)) * gp), 1e-9))
}

## ---- Theorem 3 (i) and the unbiasedness of the inverse-probability estimator, by exact enumeration -----------------
# two arms, rates 0.3 and 0.5, users 1 and 2 to arms 1 and 2, then ten users one by one under Thompson sampling; the state
# (n1, S1, n2, S2) and, for the inverse-probability sums over the ten users, their expected value carried along the states
m2 <- c(0.3, 0.5); st <- new.env(); key <- function(v) paste(v, collapse = ",")
add <- function(env, v, pr, q) { k <- key(v); o <- env[[k]]; env[[k]] <- if (is.null(o)) list(v = v, p = pr, q = q) else list(v = v, p = o$p + pr, q = o$q + q) }
for (y1 in 0:1) for (y2 in 0:1) add(st, c(1, y1, 1, y2), dbinom(y1, 1, m2[1]) * dbinom(y2, 1, m2[2]), c(0, 0))
for (i in 1:10) {
  nx <- new.env()
  for (k in ls(st)) { z <- st[[k]]; v <- z$v; p2 <- cf(1 + v[2], 1 + v[1] - v[2], 1 + v[4], 1 + v[3] - v[4]); e <- c(1 - p2, p2)
    for (d in 1:2) for (y in 0:1) { w <- v; w[2 * d - 1] <- w[2 * d - 1] + 1; w[2 * d] <- w[2 * d] + y
      pr <- e[d] * dbinom(y, 1, m2[d]); inc <- c(0, 0); inc[d] <- y / e[d]; add(nx, w, z$p * pr, z$q * pr + z$p * pr * inc) } }
  st <- nx
}
Z <- lapply(ls(st), function(k) st[[k]]); pr <- sapply(Z, `[[`, "p"); V <- t(sapply(Z, `[[`, "v")); Q <- t(sapply(Z, `[[`, "q"))
stopifnot(near(sum(pr), 1), near(colSums(Q) / 10, m2))                       # E[(1/N) sum 1{D = d} Y / e(d)] = mu_d
for (d in 1:2) { nd <- V[, 2 * d - 1]; yb <- V[, 2 * d] / nd; E <- function(x) sum(pr * x)
  stopifnot(near(E(yb) - m2[d], -(E(nd * yb) - E(nd) * E(yb)) / E(nd)), E(yb) < m2[d]) }

## ---- etc_exact: brute force over all outcomes of three arms with six users each -------------------------------------
m3 <- c(0.2, 0.35, 0.4); G <- expand.grid(0:6, 0:6, 0:6); pr <- apply(G, 1, function(s) prod(dbinom(s, 6, m3)))
win <- sapply(1:3, function(d) sum(pr * apply(G, 1, function(s) (s[d] == max(s)) / sum(s == max(s)))))
stopifnot(near(etc_exact(m3, 6), win, 1e-12), near(sum(etc_exact(mu, 500)), 1, 1e-12), near(etc_exact(rep(0.1, 4), 50), 0.25, 1e-12))

## ---- wald_cover_exact: full enumeration ------------------------------------------------------------------------------
for (n in c(30, 250, 2500)) { s <- 0:n; yb <- s / n; ok <- abs(yb - 0.1) <= qnorm(0.975) * sqrt(yb * (1 - yb) / n)
  stopifnot(near(wald_cover_exact(n, 0.1), sum(dbinom(s, n, 0.1)[ok]), 1e-12)) }

## ---- two_period_exact: Monte Carlo with 2 million draws, and the total tail probability of the symmetric example ------
set.seed(273902); M <- 2e6; r <- 9; Z1 <- rnorm(M); Z2 <- rnorm(M); Zp <- rnorm(M)
lead <- Z1 > Z2; t <- ifelse(lead, (Z1 + sqrt(r) * Zp) / sqrt(1 + r), Z1); dev <- ifelse(lead, (Z1 + sqrt(r) * Zp) / (1 + r), Z1)
x <- two_period_exact(r)
stopifnot(abs(mean(dev) - x[["bias"]]) < 4 * sd(dev) / sqrt(M), abs(mean(t < -qnorm(0.975)) - x[["t_lo"]]) < 4 * sqrt(0.03 / M),
          abs(mean(t > qnorm(0.975)) - x[["t_hi"]]) < 4 * sqrt(0.02 / M), near(x[["t_lo"]] + x[["t_hi"]], 0.05, 1e-8))

## ---- ope_design and ope_exact ------------------------------------------------------------------------------------------
g <- ope_design(8)
stopifnot(near(g$value, 5.375), near(mean(g$mu[, 1]), 5), near(mean(g$mu[, 2] - g$mu[, 1]), 0), near(rowSums(g$e), 1),
          near(g$e[1, 2], plogis(-3.6)))
# with the right probabilities the doubly robust limit is the value for any outcome model; with wrong probabilities the
# bias is the mean of (1 - e / ehat)(muhat - mu) (Theorem 4)
set.seed(273903); mh <- matrix(rnorm(20, 5, 3), 10); eh <- matrix(runif(20, 0.1, 0.9), 10)
stopifnot(near(ope_formula(g, mh)[["limit"]], g$value, 1e-12), near(ope_formula(g, g$mu, eh)[["limit"]], g$value, 1e-12))
ix <- cbind(1:10, g$pol + 1)
stopifnot(near(ope_formula(g, mh, eh)[["limit"]] - g$value, mean((1 - g$e[ix] / eh[ix]) * (mh[ix] - g$mu[ix])), 1e-12))
# the variance formula of Theorem 4 (ii) as printed
v <- function(mh) var(g$mu[ix]) * 9 / 10 + mean(g$sigma^2 / g$e[ix]) + mean((1 - g$e[ix]) / g$e[ix] * (mh[ix] - g$mu[ix])^2)
stopifnot(near(ope_formula(g, mh)[["nvar"]], v(mh), 1e-10), near(ope_formula(g, 0 * mh)[["nvar"]], v(0 * mh), 1e-10))
# population least squares: lm with one row per cell and the cell probabilities as weights
for (sl in c(1, 8)) {
  h <- ope_design(sl); x <- ope_exact(h)
  cells <- data.frame(x = rep(h$x, 2), d = rep(0:1, each = 10), y = c(h$mu), w = c(h$px * h$e[, 1], h$px * h$e[, 2]))
  b <- unname(coef(lm(y ~ d + x, data = cells, weights = w)))
  stopifnot(near(x$beta, b, 1e-10), near(x$limit[["dm"]], b[1] + b[2] * 0.5 + b[3] * 0.5, 1e-10),
            near(x$limit[["ipw"]], h$value, 1e-12), near(x$limit[["sn"]], h$value, 1e-12), near(x$limit[["dr"]], h$value, 1e-12),
            near(x$value_logging, sum(cells$w * cells$y), 1e-12))
}

## ---- the gain over no coupons: exact variance against the scores of a log of 2 million users ------------------------------
for (sl in c(1, 8)) {
  h <- ope_design(sl); L <- ope_sample(h, 2e6, 273905); x <- ope_exact(h); pol <- as.integer(L$x < 0.5)
  gm <- function(d) { m <- x$beta[1] + x$beta[2] * d + x$beta[3] * L$x; m + (L$d == d) / L$e * (L$y - m) }
  z <- pol * (gm(1) - gm(0))
  stopifnot(near(x$gain, 0.375), abs(mean(z) - x$gain) < 4 * sqrt(x$gain_nvar / 2e6), abs(var(z) / x$gain_nvar - 1) < 0.03)
}

## ---- ope_est: hand formulas on a log; ope_from_cells gives the same numbers from cell counts, means and sums of squares --
for (sl in c(1, 8)) {
  h <- ope_design(sl); L <- ope_sample(h, 5000L, 273904); pol <- as.integer(L$x < 0.5); r <- ope_est(L, pol)
  X <- cbind(1, L$d, L$x); b <- solve(crossprod(X), crossprod(X, L$y)); mt <- drop(cbind(1, pol, L$x) %*% b); w <- (L$d == pol) / L$e
  stopifnot(near(r$est, c(mean(w * L$y), weighted.mean(L$y, w), mean(mt), mean(mt + w * (L$y - drop(X %*% b)))), 1e-9))
  cl <- factor(paste(round(L$x, 2), L$d), levels = paste(round(rep(h$x, 2), 2), rep(0:1, each = 10)))
  nc <- as.numeric(table(cl)); yb <- as.numeric(tapply(L$y, cl, mean)); ss <- as.numeric(tapply(L$y, cl, function(v) sum((v - mean(v))^2)))
  yb[is.na(yb)] <- 0; ss[is.na(ss)] <- 0
  z <- ope_from_cells(t(nc), t(yb), t(ss), h)
  stopifnot(near(z$est, r$est, 1e-9), near(z$se, r$se, 1e-9))
}
cat("test_adaptive_fns: OK\n")
