# ------------------------------------------------------------------
# 08_counts.R -- block M5: what the negative binomial, zero-inflated and hurdle models add to Poisson PML.
#
# Four designs (seed of the sample in brackets):
#   M5a (5106)  2,000 merchants, monthly orders with mean exp(1.4 + 0.45 x) as in M4, NB2 variance mu + mu^2 / 3
#   M5b (5116)  same mean, variance (1 + d) mu
#   M5c (5126)  same mean, variance mu + c mu^3
#               d and c give the same E[Var(y | x)] / E[y] = 2.83 as in M5a and M4
#   M5d (5136)  5,000 merchants, half of them offered Quick Open (D): open with probability plogis(-0.4 + 0.8 D + 0.5 x);
#               orders of an open shop NB2 with mean exp(1.4 - 0.15 D + 0.45 x) and eta^2 = 1/3; a closed shop has none.
# For every design: the estimates in one sample, and the probability limits and asymptotic standard deviations of the
# estimators, computed exactly: the estimator is applied to the population, a finite set of cells (x on a grid with
# normal weights, y = 0, 1, ...). No simulation error enters the limits. The Monte Carlo is 09_counts_mc.R (seeds 5146,
# 5156, 5166, 5176). The seeds were fixed before any result was seen.
#
# Output: larkspur_M5.rds (the four samples; columns ending in _true are not observable), res_counts.rds
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("m_fns.R"); source("count_fns.R")
z <- qnorm(0.975)

## ---- parameters ------------------------------------------------------------------------------
b <- c(1.4, 0.45); eta2 <- 1 / 3
mom <- function(k) exp(k * b[1] + k^2 * b[2]^2 / 2)                       # E[mu^k], mu = exp(b0 + b1 x), x ~ N(0, 1)
d <- eta2 * mom(2) / mom(1)                                              # E[d mu] = E[eta2 mu^2]
P5 <- list(M5a = list(n = 2000, beta = b, variance = "quadratic", eta2 = eta2, seed = 5106, seed_mc = 5146),
           M5b = list(n = 2000, beta = b, variance = "linear", d = d, seed = 5116, seed_mc = 5156),
           M5c = list(n = 2000, beta = b, variance = "cubic", c = eta2 * mom(2) / mom(3), seed = 5126, seed_mc = 5166),
           M5d = list(n = 5000, beta = c(1.4, -0.15, 0.45), kappa = c(-0.4, 0.8, 0.5), eta2 = eta2, seed = 5136, seed_mc = 5176))
abc <- c("M5a", "M5b", "M5c")

## ---- one sample of every design ------------------------------------------------------------------
M5 <- lapply(P5[abc], function(p) { set.seed(p$seed); gen_M5(p) })
set.seed(P5$M5d$seed); M5$M5d <- gen_M5d(P5$M5d)
saveRDS(M5, "larkspur_M5.rds")

pois_b <- function(y, X) unname(glm.fit(X, y, family = poisson(), control = list(epsilon = 1e-12, maxit = 100))$coefficients)
fit_abc <- function(dat) {
  y <- dat$y; X <- cbind(1, dat$x); n <- length(y); w <- rep(1 / n, n)
  bp <- pois_b(y, X); pp <- poisson_parts(y, X, bp)
  nb <- fit_q(function(p) nb2_parts(p, y, X), c(bp, 0), w); se <- nb2_se(y, X, nb$est); stopifnot(nb$converged)
  list(pois = list(est = bp, se_default = sqrt(diag(solve(pp$A)) / n), se_robust = sqrt(diag(m_vcov(pp$S, pp$A)))),
       nb2 = list(est = nb$est, se_default = se$default, se_robust = se$robust), mean_y = mean(y), share_zero = mean(y == 0))
}
start_two <- function(y, X, a = 0) c(unname(glm.fit(X, as.numeric(y > 0), family = binomial())$coefficients), pois_b(y[y > 0], X[y > 0, ]), a)
fit_d <- function(y, X, w, n, start = start_two(y, X), b0 = pois_b(y, X)) {      # all five estimators of M5d; w: weights
  k <- ncol(X); est <- list()
  mu <- exp_mean(X, b0); A <- crossprod(X * (w * mu), X); S <- (mu - y) * X
  est$ppml <- list(est = b0, se = sqrt(diag(solve(A) %*% crossprod(S * sqrt(w)) %*% solve(A) / n)))
  one <- function(parts, st, model) {
    f <- fit_q(parts, st, w); stopifnot(f$converged)
    out <- list(est = f$est, se = sqrt(diag(vcov_q(f, n))), se_default = sqrt(diag(solve(f$A)) / n), A = f$A, Q = f$Q)
    if (!is.null(model)) out$effect <- log_ratio(f, X, model, n)
    out
  }
  est$nb2 <- one(function(p) nb2_parts(p, y, X), c(b0, 0), NULL)
  est$zip <- one(function(p) zi_parts(p, y, X, TRUE), start[1:(2 * k)], "zi")
  est$zinb <- one(function(p) zi_parts(p, y, X), start, "zi")
  est$hurdle <- one(function(p) hurdle_parts(p, y, X), start, "hurdle")
  est
}
sample <- lapply(M5[abc], fit_abc)
dd <- M5$M5d; Xd <- cbind(1, dd$D, dd$x)
sample$M5d <- c(fit_d(dd$y, Xd, rep(1 / nrow(dd), nrow(dd)), nrow(dd)),
                list(mean1 = mean(dd$y[dd$D == 1]), mean0 = mean(dd$y[dd$D == 0]), zero1 = mean(dd$y[dd$D == 1] == 0),
                     zero0 = mean(dd$y[dd$D == 0] == 0), open1 = mean(dd$open_true[dd$D == 1]), open0 = mean(dd$open_true[dd$D == 0])))

## ---- the population: probability limits and asymptotic standard deviations (exact) ------------------
cover <- function(ratio) 2 * pnorm(z * ratio) - 1                         # coverage when the standard error is ratio x sd
pop_abc <- function(p) {
  g <- m5_cells(p); y <- g$y; X <- cbind(1, g$x); w <- g$w / sum(g$w); n <- p$n
  bp <- wglm(y, X, w); mu <- exp_mean(X, bp); Ai <- solve(crossprod(X * (w * mu), X))
  V <- function(Ai, S) sqrt(diag(Ai %*% crossprod(S * sqrt(w)) %*% Ai) / n)
  nb <- fit_q(function(q) nb2_parts(q, y, X), c(bp, -1), w); th <- nb$est[1:2]; mu2 <- exp_mean(X, th); v <- 1 + exp(nb$est[3]) * mu2
  Ani <- solve(crossprod(X * (w * mu2 / v), X))
  n1 <- fit_q(function(q) nb1_parts(q, y, X), c(bp, 0.5), w); stopifnot(nb$converged, n1$converged)
  # the bound: the best estimator that solves sum g(x)(y - mu) = 0 has variance (E[mu^2 / Var(y | x) x x'])^-1 / n
  xg <- seq(-8, 8, by = 0.05); wx <- dnorm(xg) / sum(dnorm(xg)); mg <- exp(p$beta[1] + p$beta[2] * xg); vg <- mg + mg^2 / m5_shape(p, mg)
  bound <- sqrt(diag(solve(crossprod(cbind(1, xg) * (wx * mg^2 / vg), cbind(1, xg)))) / n)
  sp <- V(Ai, (mu - y) * X); sn <- V(Ani, (mu2 - y) / v * X); dp <- sqrt(diag(Ai) / n); dn <- sqrt(diag(Ani) / n)
  list(pois = list(limit = bp, sd = sp, default = dp, cover_default = cover(dp / sp)),
       nb2 = list(limit = th, eta2 = exp(nb$est[3]), A = nb$A, sd = sn, default = dn, cover_default = cover(dn / sn)),
       nb1 = list(limit = n1$est[1:2], d = exp(n1$est[3])), bound = bound, var_ratio = (sp / sn)^2,
       avg_cond_var_to_mean = sum(wx * vg) / sum(wx * mg), share_zero = sum(w[y == 0]),
       share_zero_poisson = sum(wx * exp(-mg)), mean_y = sum(w * y))
}
pop <- lapply(P5[abc], pop_abc)

pd <- P5$M5d; g <- m5d_cells(pd); wd <- g$w / sum(g$w); Xg <- cbind(1, g$D, g$x)
truth_m <- function(D, x) { X <- cbind(1, D, x); plogis(drop(X %*% pd$kappa)) * exp_mean(X, pd$beta) }       # E[y | D, x]
xg <- seq(-8, 8, by = 0.05); wx <- dnorm(xg) / sum(dnorm(xg))
m1 <- truth_m(1, xg); m0 <- truth_m(0, xg); op <- function(D) plogis(pd$kappa[1] + pd$kappa[2] * D + pd$kappa[3] * xg)
slope <- (m1 * (pd$beta[3] + (1 - op(1)) * pd$kappa[3]) + m0 * (pd$beta[3] + (1 - op(0)) * pd$kappa[3])) / 2    # d E[y | D, x] / dx
truth <- list(effect = log(sum(wx * m1) / sum(wx * m0)), mean1 = sum(wx * m1), mean0 = sum(wx * m0), open1 = sum(wx * op(1)), open0 = sum(wx * op(0)),
              ape_x_over_mean = sum(wx * slope) / sum(wx * (m1 + m0) / 2),
              effect_at = function(x) log(truth_m(1, x) / truth_m(0, x)), semi_at = function(D, x) pd$beta[3] + (1 - plogis(sum(pd$kappa * c(1, D, x)))) * pd$kappa[3])
truth$effect_lo <- truth$effect_at(-2); truth$effect_hi <- truth$effect_at(2); truth$effect_mid <- truth$effect_at(0)
truth$effect_at <- NULL; truth$semi_at <- NULL
bp <- wglm(g$y, Xg, wd)
popd <- fit_d(g$y, Xg, wd, pd$n, start = c(pd$kappa, pd$beta, log(pd$eta2)), b0 = bp)
zero <- function(D) sum(wd[g$y == 0 & g$D == D]) / sum(wd[g$D == D])
nbm <- exp_mean(Xg, popd$nb2$est[1:3]); nb_zero <- sum(wd * (1 + exp(popd$nb2$est[4]) * nbm)^(-exp(-popd$nb2$est[4])))
popd$more <- list(zero1 = zero(1), zero0 = zero(0), zero = sum(wd[g$y == 0]), nb2_zero = nb_zero, pois_zero = sum(wd * exp(-exp_mean(Xg, bp))),
                  zinb_zero = sum(wd[g$y == 0]))

## ---- a skewed regressor: does the PPML slope still equal E[dm / dx] / E[m]? ------------------------
## x = (G - 2) / sqrt(2), G ~ gamma(2): mean 0, variance 1, skewness 1.41; otherwise the design of M5d
G <- seq(0.0005, 60, by = 0.001); wg <- dgamma(G, 2); wg <- wg / sum(wg); xs <- (G - 2) / sqrt(2)
Xs <- rbind(cbind(1, 0, xs), cbind(1, 1, xs)); ws <- c(wg, wg) / 2; ms <- c(truth_m(0, xs), truth_m(1, xs))
pr <- plogis(drop(Xs %*% pd$kappa)); bs <- wglm(ms, Xs, ws)
skew <- list(slope = bs[3], ape_over_mean = sum(ws * ms * (pd$beta[3] + (1 - pr) * pd$kappa[3])) / sum(ws * ms), effect = bs[2],
             effect_truth = log(sum(wg * truth_m(1, xs)) / sum(wg * truth_m(0, xs))))

## ---- one process with many zeros: the zero share of an NB2 count with mean 1 and eta^2 = 4 -----------
zero_nb2 <- (1 + 4 * 1)^(-1 / 4)

res <- list(params = P5, sample = sample, pop = pop, popd = popd, truth = truth, skew = skew, zero_nb2 = zero_nb2)
saveRDS(res, "res_counts.rds")

for (nm in abc) {
  s <- sample[[nm]]; p <- pop[[nm]]
  cat(sprintf("%s sample: Poisson %.4f (default %.4f, robust %.4f); NB2 %.4f (default %.4f, robust %.4f), eta2 %.3f; zeros %.3f, mean %.2f\n", nm,
              s$pois$est[2], s$pois$se_default[2], s$pois$se_robust[2], s$nb2$est[2], s$nb2$se_default[2], s$nb2$se_robust[2], exp(s$nb2$est[3]), s$share_zero, s$mean_y))
  cat(sprintf("%s limits: Poisson %.4f (sd %.4f, default %.4f -> cover %.3f); NB2 %.4f (sd %.4f, default %.4f -> cover %.3f), eta2 %.3f; NB1 %.4f; bound %.4f; var ratio %.3f; OD %.3f; zeros %.3f\n", nm,
              p$pois$limit[2], p$pois$sd[2], p$pois$default[2], p$pois$cover_default[2], p$nb2$limit[2], p$nb2$sd[2], p$nb2$default[2], p$nb2$cover_default[2],
              p$nb2$eta2, p$nb1$limit[2], p$bound[2], p$var_ratio[2], p$avg_cond_var_to_mean, p$share_zero))
}
show <- function(e, lab) for (m in c("ppml", "nb2", "zip", "zinb", "hurdle")) cat(sprintf("M5d %s %-7s est %s | se %s | effect %s\n", lab, m,
  paste(sprintf("%.4f", e[[m]]$est), collapse = " "), paste(sprintf("%.4f", e[[m]]$se), collapse = " "),
  if (is.null(e[[m]]$effect)) sprintf("%.4f (%.4f)", e[[m]]$est[2], e[[m]]$se[2]) else sprintf("%.4f (%.4f)", e[[m]]$effect$est, e[[m]]$effect$se)))
show(sample$M5d, "sample"); show(popd, "limit")
str(truth); str(popd$more); str(skew); cat("Saved larkspur_M5.rds and res_counts.rds\n")
