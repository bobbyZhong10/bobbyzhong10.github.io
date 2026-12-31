# ============================================================================
# moderator_missing_fns.R  --  estimators and data of blocks X (interaction terms, Sections 3.10,
# 4.9 and 6.8) and R (missing data, Sections 3.11, 4.10 and 6.9) of chapter 18. Base R only,
# except the HC2 covariance of lm() fits in block X (sandwich::vcovHC).
#
# Block X, a randomized tool whose effect varies with tenure (months on the platform):
#   tau_x(x)                     true effect at tenure x, USD
#   gen_X(N)                     tenure, tool (complete randomization), y0 (sales without the tool), sales
#   effect_at(f, x)              b1 + b3 x and its standard error from lm(sales ~ tool * tenure)
#   bin_effects(y, d, x, breaks) one interaction regression per bin, x centred at the bin's midpoint;
#                                NA where an arm has fewer than two merchants
#   linearity_test(y, d, x, breaks)  Wald test (HC2) of a linear effect function: the baseline has its own
#                                line in every bin, the 2 (bins - 1) extra terms of the effect are tested
#   limits_X()                   exact probability limits of the regressions of 10_interaction.R
#
# Block R, a covariate x recorded only when r = 1 (thousand USD):
#   miss                         list of recording probabilities: mcar, mar, on_x, both
#   gen_R(n, pr)                 y, d, x (NA when not recorded), r, x_full
#   ols(y, X)                    OLS: coefficient of the second column and its HC2 standard error
#   ipw(z)                       complete cases weighted by 1 / Pr(r = 1 | y, d), logit; se: with the
#                                estimated probabilities accounted for; se_known: weights taken as known
#   mi(z, M, use_y)              multiple imputation of x from a normal linear regression on d (and y),
#                                combined over M completed data sets; also the first completed data set alone
#   simple_fits(z)               full data, complete cases, x left out, mean imputation, missing indicator
#   limits_R(pr)                 exact probability limit of every estimator of the coefficient on d, by
#                                integration over a fine grid of the two normal errors
#   theorem7(q)                  the closed forms of Theorem 7 for recording probability q
# Seeds: none here (10_interaction.R, 11_missing.R and 12_missing_mc.R set them).
# ============================================================================

## ---- block X --------------------------------------------------------------------------
X_PAR <- list(N = 12000L, max_tenure = 60, base = 18000, slope = 60, sd = 3000, top = 1500, curve = 1.5,
              peak = 20, breaks = c(0, 20, 40, 60), limit_tenure = 40)

tau_x <- function(x) 1500 - 1.5 * (x - 20)^2             # true effect at tenure x, USD

gen_X <- function(N = 12000) {
  tenure <- runif(N, 0, 60)                              # months on the platform
  tool   <- sample(rep(0:1, N / 2))                      # half get the tool, at random
  y0     <- 18000 + 60 * tenure + rnorm(N, sd = 3000)    # monthly sales without the tool, USD
  data.frame(tenure, tool, y0, sales = y0 + tool * tau_x(tenure))
}

effect_at <- function(f, x) {                            # b1 + b3 x and its standard error
  b <- coef(f); V <- sandwich::vcovHC(f, type = "HC2"); d <- "tool"; dx <- "tool:tenure"
  data.frame(x, est = b[[d]] + b[[dx]] * x,
             se = sqrt(V[d, d] + x^2 * V[dx, dx] + 2 * x * V[d, dx]))
}

bin_effects <- function(y, d, x, breaks) {
  k <- cut(x, breaks, include.lowest = TRUE, labels = FALSE)
  t(sapply(seq_len(length(breaks) - 1), function(q) {
    s <- k == q; mid <- mean(breaks[q + 0:1]); n <- c(sum(d[s]), sum(1 - d[s]))
    if (min(n) < 2) return(c(mid = mid, treated = n[1], control = n[2], est = NA, se = NA))
    f <- lm(y ~ d * z, data = data.frame(y = y[s], d = d[s], z = x[s] - mid))
    c(mid = mid, treated = n[1], control = n[2], est = coef(f)[["d"]],
      se = sqrt(sandwich::vcovHC(f, type = "HC2")["d", "d"]))
  }))
}

linearity_test <- function(y, d, x, breaks) {
  k <- factor(cut(x, breaks, include.lowest = TRUE, labels = FALSE))
  f <- lm(y ~ k * x + d + d:x + d:k + d:k:x)             # d:k and d:k:x are zero when the effect is linear
  j <- grep("^k[0-9]+:(d|x:d)$", names(coef(f))); b <- coef(f)[j]
  W <- drop(b %*% solve(sandwich::vcovHC(f, type = "HC2")[j, j], b))
  c(wald = W, df = length(j), p = pchisq(W, length(j), lower.tail = FALSE))
}

# Exact limits. Tenure is uniform on (lo, hi) in the arm, so the arm's line has slope Cov(x, g) / Var(x) and
# passes through the means. The integrands are polynomials of degree three at most, for which Simpson's rule on
# one interval is exact.
limits_X <- function(p = X_PAR) {
  line <- function(g, lo, hi) {
    mx <- (lo + hi) / 2; m <- function(h) (h(lo) + 4 * h(mx) + h(hi)) / 6
    b <- m(function(x) (x - mx) * g(x)) / ((hi - lo)^2 / 12)
    c(at0 = m(g) - b * mx, slope = b)
  }
  bins <- function(q) { l <- line(tau_x, p$breaks[q], p$breaks[q + 1]); unname(l[1] + l[2] * mean(p$breaks[q + 0:1])) }
  lin <- line(tau_x, 0, p$max_tenure); v <- line(tau_x, 0, p$limit_tenure)
  list(linear = lin, variant = v, bins = sapply(1:3, bins), ate = unname(lin[1] + 30 * lin[2]),
       no_tenure_slope = unname(p$slope + lin[2]))
}

## ---- block R --------------------------------------------------------------------------
R_PAR <- list(n = 2000L, gap = 0.8, b0 = 20, bd = 1, bx = 2, sd = 3, M = 20L)

miss <- list(mcar = function(y, x) rep(0.6, length(y)),              # Pr(r = 1 | y, d, x)
             mar  = function(y, x) plogis(0.5 + 0.4 * (y - 20.5)),
             on_x = function(y, x) plogis(0.5 + x),
             both = function(y, x) plogis(0.5 + 0.4 * (y - 20.5) + x))

gen_R <- function(n, pr) {
  d <- rbinom(n, 1, 0.5)                                 # took part in the onboarding
  x <- 0.8 * (d - 0.5) + rnorm(n)                        # score; equivalent to Pr(d = 1 | x) = plogis(0.8 * x)
  y <- 20 + 1 * d + 2 * x + rnorm(n, sd = 3)             # sales in the month after, thousand USD
  r <- rbinom(n, 1, pr(y, x))
  data.frame(y, d, x = ifelse(r == 1, x, NA), r, x_full = x)
}

ols <- function(y, X) {                                  # coefficient of column 2 and its HC2 standard error
  A <- solve(crossprod(X)); b <- drop(A %*% crossprod(X, y)); e <- drop(y - X %*% b)
  h <- rowSums((X %*% A) * X)
  c(est = b[2], se = sqrt((A %*% crossprod(X * (e / sqrt(1 - h))) %*% A)[2, 2]))
}

ipw <- function(z) {
  Q <- cbind(1, z$y, z$d); p <- glm.fit(Q, z$r, family = binomial())$fitted.values   # Pr(r = 1 | y, d)
  w <- z$r / p; X <- cbind(1, z$d, ifelse(z$r == 1, z$x, 0))
  A <- solve(crossprod(X * w, X)); b <- drop(A %*% crossprod(X * w, z$y))
  g <- X * (w * drop(z$y - X %*% b))                     # weighted normal equations, zero when r = 0
  u <- lm.fit(Q * (z$r - p), g)$residuals                # residual on the score of the logit
  V <- function(m) sqrt((A %*% crossprod(m) %*% A)[2, 2])
  c(est = b[2], se = V(u), se_known = V(g))
}

mi <- function(z, M, use_y = TRUE) {
  k <- z$r == 1; Q <- cbind(1, z$d, if (use_y) z$y)
  G <- solve(crossprod(Q[k, ])); g <- drop(G %*% crossprod(Q[k, ], z$x[k]))
  rss <- sum((z$x[k] - Q[k, ] %*% g)^2); C <- t(chol(G)); df <- sum(k) - ncol(Q)
  one <- function(l) {
    s <- sqrt(rss / rchisq(1, df)); gl <- g + s * drop(C %*% rnorm(ncol(Q)))   # draw the parameters
    x <- z$x; x[!k] <- drop(Q[!k, ] %*% gl) + s * rnorm(sum(!k))               # then the missing scores
    ols(z$y, cbind(1, z$d, x))
  }
  a <- sapply(seq_len(M), one); W <- mean(a["se", ]^2); B <- var(a["est", ])   # within, between
  c(est = mean(a["est", ]), se = sqrt(W + (1 + 1 / M) * B), within = W, between = B,
    single = a[["est", 1]], single_se = a[["se", 1]])
}

simple_fits <- function(z) {
  k <- z$r == 1; xm <- ifelse(k, z$x, mean(z$x[k]))
  rbind(full = ols(z$y, cbind(1, z$d, z$x_full)), no_x = ols(z$y, cbind(1, z$d)),
        cc = ols(z$y[k], cbind(1, z$d, z$x)[k, ]), mean = ols(z$y, cbind(1, z$d, xm)),
        indicator = ols(z$y, cbind(1, z$d, xm, !k)))
}

# Exact probability limits of the coefficient on d. The grid holds d and the two standard normal errors; sums
# over an equally spaced grid integrate a smooth function times the normal density to about machine precision.
grid_R <- function(step = 0.05, reach = 9) {
  a <- seq(-reach, reach, by = step); g <- expand.grid(d = 0:1, u = a, e = a)
  g$p <- 0.5 * dnorm(g$u) * dnorm(g$e) * step^2
  g$x <- 0.8 * (g$d - 0.5) + g$u; g$y <- 20 + g$d + 2 * g$x + 3 * g$e
  g
}
limits_R <- function(pr, g = grid_R()) {
  w <- g$p; r <- pr(g$y, g$x); q <- sum(w * r)
  fit <- function(X, wt) solve(crossprod(X * wt, X), crossprod(X * wt, g$y))[2]
  # least squares on a mixture: weight w r with x recorded, weight w (1 - r) with x replaced
  mix <- function(X1, X0) solve(crossprod(X1 * (w * r), X1) + crossprod(X0 * (w * (1 - r)), X0),
                                crossprod(X1 * (w * r), g$y) + crossprod(X0 * (w * (1 - r)), g$y))[2]
  X <- cbind(1, g$d, g$x); xbar <- sum(w * r * g$x) / q
  Z <- cbind(1, g$y - 20.5, g$d); b <- c(0, 0, 0)                    # logit of r on y and d in the population
  for (i in 1:100) {
    ph <- plogis(drop(Z %*% b)); st <- solve(crossprod(Z * (w * ph * (1 - ph)), Z), crossprod(Z, w * (r - ph)))
    b <- b + drop(st); if (max(abs(st)) < 1e-12) break
  }
  impute <- function(Q) {                                # limit of multiple imputation from a regression of x on Q
    c1 <- solve(crossprod(Q * (w * r), Q), crossprod(Q * (w * r), g$x)); m <- drop(Q %*% c1)
    s2 <- sum(w * r * (g$x - m)^2) / q                   # imputed x = m + noise with variance s2
    X0 <- cbind(1, g$d, m); add <- diag(c(0, 0, s2 * (1 - q)))
    solve(crossprod(X * (w * r), X) + crossprod(X0 * (w * (1 - r)), X0) + add,
          crossprod(X * (w * r), g$y) + crossprod(X0 * (w * (1 - r)), g$y))[2]
  }
  c(share = q, full = fit(X, w), no_x = solve(crossprod(X[, 1:2] * w, X[, 1:2]), crossprod(X[, 1:2] * w, g$y))[2],
    cc = fit(X, w * r), mean = mix(X, cbind(1, g$d, xbar)),
    indicator = mix(cbind(X, 0), cbind(1, g$d, 0, 1)), ipw = fit(X, w * r / plogis(drop(Z %*% b))),
    mi_no_y = impute(cbind(1, g$d)), mi = impute(cbind(1, g$d, g$y)))
}

theorem7 <- function(q, p = R_PAR) {
  rho2 <- (p$gap^2 / 4) / (1 + p$gap^2 / 4)              # squared correlation of d and x
  c(mean = p$bd + p$bx * p$gap * (1 - q) / (1 - q * rho2), mi_no_y = p$bd + p$bx * p$gap * (1 - q),
    mean_bx = p$bx * (1 - rho2) / (1 - q * rho2), mi_no_y_bx = p$bx * q, rho2 = rho2)
}
