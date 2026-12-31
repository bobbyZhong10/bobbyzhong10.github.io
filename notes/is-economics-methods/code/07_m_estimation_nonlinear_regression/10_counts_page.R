# ------------------------------------------------------------------
# 10_counts_page.R -- block M5: the code printed in Section 6.7, line for line, and nothing else.
#
# It shows, in the compact form of the page, what 08_counts.R registers: the generator of M5d, the losses and scores of
# the NB2 and the zero-inflated models, one sample of M5a and M5d, and the same five estimators applied to the population.
# The lines that start with "# " in column 1 below the header are the output lines printed on the page;
# tests/test_counts.R runs this script and compares them with what it prints.
# The functions defined here repeat those of count_fns.R (gen_M5d without the unobserved open indicator).
# Reads no file and writes none; the registered numbers come from 08_counts.R. Seeds as there (5106, 5136).
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("m_fns.R"); source("count_fns.R")

## ---- printed in Section 6.7 ----------------------------------------------------------------------
b <- c(1.4, 0.45); mom <- function(k) exp(k * b[1] + k^2 * b[2]^2 / 2)      # E[mu^k], mu = exp(1.4 + 0.45 x), x ~ N(0, 1)
P5 <- list(M5a = list(n = 2000, beta = b, variance = "quadratic", eta2 = 1 / 3),                     # mu + eta2 mu^2, as M4
           M5b = list(n = 2000, beta = b, variance = "linear", d = mom(2) / mom(1) / 3),             # (1 + d) mu
           M5c = list(n = 2000, beta = b, variance = "cubic", c = mom(2) / mom(3) / 3),              # mu + c mu^3
           M5d = list(n = 5000, beta = c(1.4, -0.15, 0.45), kappa = c(-0.4, 0.8, 0.5), eta2 = 1 / 3))
gen_M5d <- function(par, n = par$n) {
  x <- rnorm(n); D <- rbinom(n, 1, 0.5); X <- cbind(1, D, x)
  open <- rbinom(n, 1, plogis(drop(X %*% par$kappa)))                       # a closed shop has no orders (the generator also returns open)
  data.frame(x = x, D = D, y = open * as.numeric(rnbinom(n, size = 1 / par$eta2, mu = exp_mean(X, par$beta))))
}
set.seed(5106); M5a <- gen_M5(P5$M5a); set.seed(5136); M5d <- gen_M5d(P5$M5d)

count_parts <- function(y, m, a) {                 # q = -log f; m = log(mu), a = log(eta^2)
  mu <- exp(m); at_y <- function(f) f(0:max(y))[y + 1]                      # gamma functions, once per distinct count
  if (a == -Inf) return(list(q = mu - y * m + at_y(function(j) lgamma(j + 1)), dm = mu - y, da = 0 * y))   # Poisson
  h <- exp(-a); v <- 1 + mu / h; dm <- (mu - y) / v                         # h = 1 / eta^2
  list(q = at_y(function(j) lgamma(h) - lgamma(j + h) + lgamma(j + 1)) + (y + h) * log(v) - y * (m + a),
       dm = dm, da = h * (at_y(function(j) digamma(j + h) - digamma(h)) - log(v)) + dm)
}
nb2_parts <- function(p, y, X) {                   # p = (theta, a)
  k <- ncol(X); f <- count_parts(y, drop(X %*% p[1:k]), p[k + 1])
  list(q = f$q, S = cbind(f$dm * X, f$da))
}
zi_parts <- function(p, y, X, pois = FALSE) {      # p = (kappa, beta, a); zero-inflated Poisson when pois = TRUE
  k <- ncol(X); pr <- plogis(drop(X %*% p[1:k]))                            # probability of being open
  f <- count_parts(y, drop(X %*% p[k + 1:k]), if (pois) -Inf else p[2 * k + 1])
  l0 <- log1p(pr * expm1(-f$q))                                             # y = 0: log(1 - pr + pr f(0))
  r <- ifelse(y > 0, 1, pr * exp(-f$q - l0))                                # probability of being open given y
  list(q = ifelse(y > 0, f$q - log(pr), -l0), S = cbind((pr - r) * X, r * f$dm * X, if (!pois) r * f$da))
}
X <- cbind(1, M5a$x); w <- rep(1 / nrow(X), nrow(X))
bp <- glm.fit(X, M5a$y, family = poisson(), control = list(epsilon = 1e-12, maxit = 100))$coefficients
pp <- poisson_parts(M5a$y, X, bp); nb <- fit_q(function(p) nb2_parts(p, M5a$y, X), c(bp, 0), w); se <- nb2_se(M5a$y, X, nb$est)
cat(sprintf("# M5a, slope (truth 0.45): Poisson %.4f (default SE %.4f, robust %.4f); NB2 %.4f (default %.4f, robust %.4f), eta2 %.3f\n",
            bp[2], sqrt(solve(pp$A)[2, 2] / nrow(X)), sqrt(m_vcov(pp$S, pp$A)[2, 2]), nb$est[2], se$default[2], se$robust[2], exp(nb$est[3])))
# M5a, slope (truth 0.45): Poisson 0.4321 (default SE 0.0109, robust 0.0196); NB2 0.4313 (default 0.0173, robust 0.0176), eta2 0.316

fit_d <- function(y, X, w, n, start, b0) {                     # the five estimators of M5d on data or cells with weights w
  mu <- exp_mean(X, b0); Ai <- solve(crossprod(X * (w * mu), X))
  out <- rbind(ppml = c(NA, b0[2], b0[2], sqrt((Ai %*% crossprod((mu - y) * X * sqrt(w)) %*% Ai)[2, 2] / n)))
  f <- fit_q(function(p) nb2_parts(p, y, X), c(b0, 0), w); out <- rbind(out, nb2 = c(NA, f$est[2], f$est[2], sqrt(vcov_q(f, n)[2, 2])))
  parts <- list(zip = function(p) zi_parts(p, y, X, TRUE), zinb = function(p) zi_parts(p, y, X), hurdle = function(p) hurdle_parts(p, y, X))
  for (m in names(parts)) {
    f <- fit_q(parts[[m]], if (m == "zip") start[1:6] else start, w); e <- log_ratio(f, X, if (m == "hurdle") "hurdle" else "zi", n)
    out <- rbind(out, c(f$est[2], f$est[5], e$est, e$se)); rownames(out)[nrow(out)] <- m
  }
  colnames(out) <- c("kappa_D", "beta_D", "effect", "se"); round(out, 4)
}
y <- M5d$y; X <- cbind(1, M5d$D, M5d$x); n <- nrow(X); pos <- y > 0
pois <- function(y, X) unname(glm.fit(X, y, family = poisson(), control = list(epsilon = 1e-12, maxit = 100))$coefficients)
start <- c(unname(glm.fit(X, as.numeric(pos), family = binomial())$coefficients), pois(y[pos], X[pos, ]), 0)
fit_d(y, X, rep(1 / n, n), n, start, pois(y, X))               # one sample
#        kappa_D  beta_D effect     se
# ppml        NA  0.2858 0.2858 0.0428
# nb2         NA  0.3033 0.3033 0.0437
# zip     0.7410 -0.0590 0.2714 0.0412
# zinb    0.8081 -0.0747 0.2627 0.0403
# hurdle  0.7180 -0.0727 0.2597 0.0405
g <- m5d_cells(P5$M5d); w <- g$w / sum(g$w); Xg <- cbind(1, g$D, g$x)      # the population: cells (x, D, y) and their probabilities
c(log_ratio = log(weighted.mean(g$y, w * (g$D == 1)) / weighted.mean(g$y, w * (g$D == 0))))
fit_d(g$y, Xg, w, 5000, with(P5$M5d, c(kappa, beta, log(eta2))), wglm(g$y, Xg, w))
# log_ratio
#  0.188464
#        kappa_D  beta_D effect     se
# ppml        NA  0.1885 0.1885 0.0427
# nb2         NA  0.2374 0.2374 0.0435
# zip     0.7256 -0.1393 0.1880 0.0410
# zinb    0.8000 -0.1500 0.1885 0.0403
# hurdle  0.6921 -0.1500 0.1829 0.0404
