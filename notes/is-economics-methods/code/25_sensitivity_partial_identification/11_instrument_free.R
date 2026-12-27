# =====================================================================
# 25_sensitivity_partial_identification / 11_instrument_free.R
# Corrections for an endogenous regressor without an excluded instrument (Sections 3.10, 4.9, 6.11):
# the Gaussian copula correction (Park and Gupta 2012) and the instrument built from
# heteroskedasticity (Rigobon 2003; Lewbel 2012), each in worlds where its assumption holds and in
# worlds where the assumption fails. Functions in noiv_fns.R.
#
# DGP (PAR, draw() below). Merchants i; D = usage of the AI assistant in standard-deviation units
# (mean 0, variance 1 except for the exogenous part in h1, h2); U = management capability, unobserved;
#   Y = 2 + 0.20 D + 0.45 x + 0.65 U + e_Y [- 0.10 H in h1, h2],  e_Y ~ N(0, 0.75^2), x ~ N(0, 1)
# so eps = 0.65 U + e_Y. The loading of U is 0.60 (0 in c0): in the normal score of D in c1 and c2, in
# D's error elsewhere. The product 0.39 is cov(D's error, eps) in c2n, c3, c4, h1, h2; in c1 and c2 it is
# rho sigma_eps = cov(score, eps), and cov(D, eps) = 0.39 r with r = corr(D, score).
#   Copula worlds, x independent of (D, eps); score = the normal score of D:
#     c1   score = 0.6 U + 0.8 e, U and e standard normal; D = exp(score), standardized: the
#          copula assumptions hold (log usage has sd 1)
#     c1s  c1 with 500 merchants
#     c2   D = exp(0.1 score), standardized: they hold, D is nearly normal
#     c2n  D = score: D is exactly normal, tau is not identified
#     c3   D = 0.6 U + 0.8 (E - 1), E ~ Exp(1), U normal: normal error, skewed D, but the dependence
#          of D and eps is not a Gaussian copula
#     c4   U = E - 1, D = 0.6 U + 0.8 e, e normal: the skewness of D comes from the confounder itself
#     c0   score = e (U does not enter D): no endogeneity, for the size of the t test on the added term
#   Heteroskedasticity worlds: H = 1 for merchants that use the assistant through a third-party system
#   (probability 1/2), D = 0.5 x + 0.3 H + v, v = 0.6 U + e_D, all normal given H:
#     h1   var(U | H) = 1, var(e_D | H) = 0.36 (H = 0), 0.92 (H = 1): cov(H, v eps) = 0 holds
#     h2   var(U | H) = 0.08 / 0.36, 0.64 / 0.36, var(e_D) = 0.64: all the heteroskedasticity of v comes
#          from U, the restriction fails
#   var(v | H) = 0.72 and 1.28 in both, so (D, x, H) has the same distribution in h1 and h2.
# Large-sample limits (exact): OLS tau + cov(v, eps) / var(v); the copula correction by numerical
#   integration (proj_limit()); the heteroskedasticity-based instrument tau + cov(H, v eps) / cov(H, v^2).
# Monte Carlo: R = 100,000 samples per world: mean and sd of OLS and of the correction, mean standard
#   errors, coverage of 0.20 by the intervals estimate +- 1.96 se, rejection rates of the 5% t test on
#   the added score (add) and on the squared score when it is added as well (sq: under the copula
#   assumptions E[Y | D, x] is linear in D, the score and x, so its coefficient is 0), first-stage F.
#   Bootstrap study in c1 and c1s: RB samples, B draws each: mean
#   bootstrap standard error (root mean square as well) and coverage of estimate +- 1.96 bootstrap se.
# Writes:
#   nova_noiv.rds             $c1, $h1, $h2: one sample of 8,000 merchants each (merchant_id, x, usage,
#                             log_sales, third_party in h1 and h2, and the simulation's u_management)
#   res_instrument_free.rds   $par, $limits (by world), $curves (for the figure), $sample (estimates on the three samples), $mc (by
#                             world; every mean, sd and rate with its Monte Carlo standard error), $boot
# Seeds: set.seed(233031) for the three samples, set.seed(233131) for their bootstrap; Monte Carlo
#   233231 (c1), 233232 (c1s), 233233 (c2), 233234 (c2n), 233235 (c3), 233236 (c4), 233237 (c0),
#   233238 (h1), 233239 (h2); bootstrap study 233241 (c1), 233242 (c1s).
# Run from this directory:  Rscript 11_instrument_free.R   (about 45 minutes)
# =====================================================================
source("noiv_fns.R")
PAR <- list(tau = 0.20, mu = 2, bx = 0.45, lambda = 0.65, sd_ey = 0.75, lambda_d = 0.60, n = 8000L, n_small = 500L,
            s_log = 1, s_log_near = 0.1, pi_x = 0.5, pi_h = 0.3, b_h = -0.10, ved0 = 0.36, ved1 = 0.92, ved_h2 = 0.64)
PAR$vv0 <- PAR$lambda_d^2 + PAR$ved0; PAR$vv1 <- PAR$lambda_d^2 + PAR$ved1            # var(v | H): 0.72, 1.28
PAR$vu0 <- (PAR$vv0 - PAR$ved_h2) / PAR$lambda_d^2; PAR$vu1 <- (PAR$vv1 - PAR$ved_h2) / PAR$lambda_d^2
stdexp <- function(z, s) (exp(s * z) - exp(s^2 / 2)) / (exp(s^2 / 2) * sqrt(exp(s^2) - 1))   # exp(s z), mean 0, variance 1

draw <- function(world, n = PAR$n) {
  P <- PAR; a <- P$lambda_d; b <- sqrt(1 - a^2)
  x <- rnorm(n); H <- NULL
  if (world %in% c("h1", "h2")) {
    H <- as.numeric(runif(n) < 0.5)
    if (world == "h1") { u <- rnorm(n); ed <- rnorm(n) * sqrt(ifelse(H == 1, P$ved1, P$ved0)) }
    else { u <- rnorm(n) * sqrt(ifelse(H == 1, P$vu1, P$vu0)); ed <- rnorm(n) * sqrt(P$ved_h2) }
    d <- P$pi_x * x + P$pi_h * H + a * u + ed
  } else {
    u <- if (world == "c4") rexp(n) - 1 else rnorm(n)
    d <- switch(world, c1 = , c1s = stdexp(a * u + b * rnorm(n), P$s_log), c2 = stdexp(a * u + b * rnorm(n), P$s_log_near),
                c2n = , c4 = a * u + b * rnorm(n), c3 = a * u + b * (rexp(n) - 1), c0 = stdexp(rnorm(n), P$s_log))
  }
  y <- P$mu + P$tau * d + P$bx * x + P$lambda * u + rnorm(n) * P$sd_ey
  if (!is.null(H)) y <- y + P$b_h * H
  list(y = y, d = d, x = x, H = H, u = u)
}

## ---- exact large-sample limits -----------------------------------------------------------------
corr_ln <- function(s) s / sqrt(exp(s^2) - 1)                 # corr(exp(s z), z)
re <- PAR$lambda * PAR$lambda_d                                # rho sigma_eps in c1, c2; cov(v, eps) in c2n, c3, c4, h1, h2
lim <- list()
for (w in c("c1", "c2")) { r <- corr_ln(if (w == "c1") PAR$s_log else PAR$s_log_near); lim[[w]] <- list(ols = PAR$tau + re * r, cor = PAR$tau, add = re, r = r) }
g3 <- emg(PAR$lambda_d, sqrt(1 - PAR$lambda_d^2)); g4 <- emg(sqrt(1 - PAR$lambda_d^2), PAR$lambda_d)
m3 <- function(d) PAR$lambda * g3$EN(d) / PAR$lambda_d                                 # E[eps | D = d], c3
m4 <- function(d) PAR$lambda * ((d + PAR$lambda_d - g4$EN(d)) / PAR$lambda_d - 1)      # E[eps | D = d], c4
p3 <- proj_limit(m3, identity, g3$score, g3$dens, -7, 30); p4 <- proj_limit(m4, identity, g4$score, g4$dens, -9, 25)
lim$c3 <- list(ols = PAR$tau + p3$ols_bias, cor = PAR$tau + p3$bias, add = p3$add, r = p3$r, skew = g3$skew, var_d = p3$var_d)
lim$c4 <- list(ols = PAR$tau + p4$ols_bias, cor = PAR$tau + p4$bias, add = p4$add, r = p4$r, skew = g4$skew, var_d = p4$var_d)
lim$c2n <- list(ols = PAR$tau + re, r = 1)
cov_hv2 <- 0.25 * (PAR$vv1 - PAR$vv0)
lim$h1 <- list(ols = PAR$tau + re / mean(c(PAR$vv0, PAR$vv1)), cor = PAR$tau, cov_hv2 = cov_hv2)
lim$h2 <- list(ols = PAR$tau + PAR$lambda * PAR$lambda_d * mean(c(PAR$vu0, PAR$vu1)) / mean(c(PAR$vv0, PAR$vv1)),
               cor = PAR$tau + 0.25 * PAR$lambda * PAR$lambda_d * (PAR$vu1 - PAR$vu0) / cov_hv2, cov_hv2 = cov_hv2)
# the curves of fig_25_copula_score.svg: E[eps | D = d] (m), the normal score of d, the density of D
dn <- seq(-3, 4, by = 0.02); lnz <- function(d) log(d * sqrt(exp(1) - 1) * exp(0.5) + exp(0.5))         # c1: the score of d
d1 <- dn[dn > -1 / sqrt(exp(1) - 1) + 1e-3]
curves <- rbind(data.frame(world = "c1", d = d1, m = re * lnz(d1), score = lnz(d1)),
                data.frame(world = "c3", d = dn, m = m3(dn), score = g3$score(dn)),
                data.frame(world = "c4", d = dn, m = m4(dn), score = g4$score(dn)))
print(do.call(rbind, lapply(lim, function(l) round(unlist(l[c("ols", "cor")]), 5))))

## ---- one replication ---------------------------------------------------------------------------
one_c <- function(w, n) {
  G <- draw(w, n); f <- copula_fit(G$y, G$d, cbind(1, G$x)); o <- .ols_fast(G$y, cbind(G$d, 1, G$x))
  s <- normal_score(G$d); q <- .ols_fast(G$y, cbind(s^2, G$d, s, 1, G$x))               # squared score added
  c(ols = o$b[1], est = f$est, se = f$se, add = f$add, add_t = f$add / f$add_se, sq_t = q$b[1] / q$se[1], r = f$r)
}
one_h <- function(w, n) {
  G <- draw(w, n); X <- cbind(1, G$x, G$H); f <- het_iv(G$y, G$d, X, G$H); o <- .ols_fast(G$y, cbind(G$d, X))
  c(ols = o$b[1], est = f$est, se = f$se, se_usual = f$se_usual, F = f$F, bp_t = f$bp_t)
}

## ---- the three stored samples and their estimates ------------------------------------------------
set.seed(233031)  # block I
S <- lapply(c(c1 = "c1", h1 = "h1", h2 = "h2"), draw)
B_SAMPLE <- 2000L
smp <- lapply(names(S), function(w) {
  G <- S[[w]]; X <- cbind(1, G$x, G$H); o <- .ols_fast(G$y, cbind(G$d, X))
  c(list(ols = o$b[1], ols_se = o$se[1]), if (is.null(G$H)) copula_fit(G$y, G$d, X) else het_iv(G$y, G$d, X, G$H))
})
names(smp) <- names(S)
set.seed(233131)  # bootstrap of the c1 sample
bs <- copula_boot(S$c1$y, S$c1$d, cbind(1, S$c1$x), B_SAMPLE)
smp$c1$boot_se <- sd(bs); smp$c1$boot_b <- B_SAMPLE
as_df <- function(G) { D <- data.frame(merchant_id = sprintf("I%04d", seq_along(G$x)), x = G$x, usage = G$d, log_sales = G$y)
  if (!is.null(G$H)) D$third_party <- G$H; D$u_management <- G$u; D }
saveRDS(lapply(S, as_df), "nova_noiv.rds")

## ---- Monte Carlo -------------------------------------------------------------------------------
R <- 100000L
MC_SEED <- c(c1 = 233231, c1s = 233232, c2 = 233233, c2n = 233234, c3 = 233235, c4 = 233236, c0 = 233237, h1 = 233238, h2 = 233239)
z <- qnorm(0.975)
moments <- function(D) {                                     # mean and sd of every column, each with its Monte Carlo se
  out <- list(); k <- nrow(D)
  for (v in colnames(D)) { m <- mean(D[, v]); s <- sd(D[, v]); out[[paste0(v, "_mean")]] <- m; out[[paste0(v, "_mean_mcse")]] <- s / sqrt(k)
    out[[paste0(v, "_sd")]] <- s; out[[paste0(v, "_sd_mcse")]] <- sqrt(max(mean((D[, v] - m)^4) - s^4, 0) / k) / (2 * s) }
  out
}
rate <- function(name, v) setNames(list(mean(v), sqrt(mean(v) * (1 - mean(v)) / length(v))), paste0(name, c("", "_mcse")))
mc <- list()
for (w in names(MC_SEED)) {
  t0 <- proc.time()[["elapsed"]]; n <- if (w == "c1s") PAR$n_small else PAR$n; one <- if (w %in% c("h1", "h2")) one_h else one_c
  set.seed(MC_SEED[[w]])  # Monte Carlo of world w
  D <- t(replicate(R, one(w, n)))
  m <- c(moments(D), rate("cover", abs(D[, "est"] - PAR$tau) <= z * D[, "se"]))
  if (w %in% c("h1", "h2")) m <- c(m, rate("cover_usual", abs(D[, "est"] - PAR$tau) <= z * D[, "se_usual"]))
  else m <- c(m, rate("add_reject", abs(D[, "add_t"]) > z), rate("sq_reject", abs(D[, "sq_t"]) > z))
  mc[[w]] <- c(list(R = R, n = n, seed = MC_SEED[[w]]), m)
  cat(sprintf("%-4s n %5d: OLS %.4f (sd %.4f) | corrected %.4f (mcse %.5f, sd %.4f) | mean se %.4f | cover %.4f | %.0f s\n", w, n, m$ols_mean, m$ols_sd,
              m$est_mean, m$est_mean_mcse, m$est_sd, m$se_mean, m$cover, proc.time()[["elapsed"]] - t0))
}

## ---- bootstrap study: the standard error that re-estimates the distribution function -----------------
RB <- c(c1 = 10000L, c1s = 100000L); BOOT_SEED <- c(c1 = 233241, c1s = 233242); B <- 200L
boot <- list()
for (w in names(RB)) {
  t0 <- proc.time()[["elapsed"]]; n <- if (w == "c1s") PAR$n_small else PAR$n
  set.seed(BOOT_SEED[[w]])  # bootstrap study in world w
  D <- t(replicate(RB[[w]], { G <- draw(w, n); X <- cbind(1, G$x); f <- copula_fit(G$y, G$d, X); c(est = f$est, se = f$se, boot_se = sd(copula_boot(G$y, G$d, X, B))) }))
  boot[[w]] <- c(list(R = RB[[w]], B = B, n = n, seed = BOOT_SEED[[w]]), moments(D), rate("cover_boot", abs(D[, "est"] - PAR$tau) <= z * D[, "boot_se"]))
  m <- boot[[w]]
  cat(sprintf("boot %-4s: sd %.4f | mean OLS se %.4f | mean bootstrap se %.4f | cover %.4f | %.0f s\n", w, m$est_sd, m$se_mean, m$boot_se_mean, m$cover_boot,
              proc.time()[["elapsed"]] - t0))
}
saveRDS(list(par = PAR, limits = lim, curves = curves, sample = smp, mc = mc, boot = boot, seeds = list(sample = 233031, sample_boot = 233131)), "res_instrument_free.rds")
