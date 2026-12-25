# =====================================================================
# 19_measurement_digital_traces / 04_two_measures.R
# Two noisy measures of the same construct (Lyra): OLS on one measure is attenuated by a known
# factor; the second measure as an instrument for the first recovers the slope when the two
# measurement errors are independent, and fails when they are correlated.
#
# Reads only lyra_labels.rds (stored by 01_dgp.R) and added_fns.R;
# it relies on no object in the global environment. Run from this directory:
#   Rscript 04_two_measures.R
# Writes lyra_two_measures.rds (the data block) and res_two_measures.rds (the results).
#
# Case: Lyra, the customer-service platform of sections 1 and 6. The latent construct is the
# true satisfaction score of a conversation (the column true_satisfaction of lyra_labels.rds,
# N = 20,000, scale of 01_dgp.R). The outcome is the customer's 90-day spend in USD:
#   x*   = true_satisfaction                        (latent regressor, population variance sx2)
#   y    = 40 + beta x* + eps,  beta = 12 USD per satisfaction point,  eps ~ N(0, 25^2) USD
#   m1   = x* + u1,  sd(u1) = 0.70                  (the LLM-coded satisfaction, the regressor)
#   m2   = x* + u2,  sd(u2) = 0.55                  (a human-coded score, the instrument)
# with u1, u2, x*, eps mutually independent (classical errors) in the main variant, and
#   m2c  = x* + u2c, u2c = sd(u2) (rho z1 + sqrt(1 - rho^2) e2), z1 = u1 / sd(u1), rho = 0.6
# in the correlated-errors variant (the two coders share a blind spot, for example both read
# the same sarcastic message the same wrong way). This block does not use the
# nonclassical LLM label of 01_dgp.R: its error depends on treatment and x, and a classical
# error is the case of the theory.
#
# Seeds: 173001 for the registered sample (the independent and the correlated variant share it:
# they use the same eps, u1 and the same independent draw e2, so they differ only in how u2 is
# built from them); 173100 + r, r = 1..1000, for the Monte Carlo (x* resampled with replacement
# from the 20,000 stored values, then the same generator). None of them is a seed
# of 01_dgp.R (1111) or 02_naive_validation_correction.R (1112).
#
# Theory (classical errors-in-variables, y = a + beta x* + eps, m = x* + u):
#   OLS slope plim = cov(m, y) / var(m) = beta var(x*) / (var(x*) + var(u1)) = lambda beta,
#   lambda = attenuation(sx2, var(u1)) in (0, 1): the slope shrinks towards zero.
#   Instrument m2 for m1: plim = cov(m2, y) / cov(m2, m1). With cov(u2, eps) = 0 and u2 independent
#   of x*: cov(m2, y) = beta sx2. cov(m2, m1) = sx2 + cov(u1, u2). Independent errors: cov(u1, u2) = 0,
#   so plim = beta (consistent).
#   Correlated errors, cov(u1, u2) = s12 = rho sd(u1) sd(u2):
#     plim(IV) = beta sx2 / (sx2 + s12) = beta / (1 + s12 / sx2),
#   below beta whenever rho > 0: the instrument inherits the shared part of the errors. It is still
#   closer to beta than OLS iff s12 < var(u1), that is rho sd(u2) < sd(u1) (true here: 0.33 < 0.70).
#   Attenuation as estimated from the data: under independent errors the ratio of the OLS slope to
#   the instrumented slope converges to cov(m1, m2) / var(m1) = lambda; under correlated errors it
#   converges to (sx2 + s12) / var(m1), not to lambda. Its standard error is the delta method:
#   r = b_ols / b_iv, gradient (1 / b_iv, -b_ols / b_iv^2) applied to the stacked influence
#   functions of the two slopes (ratio_delta in added_fns.R).
# Intervals: estimate +/- 1.96 HC1 standard error.
# =====================================================================

# Rscript writes spaces in --file= as "~+~"; decode them so paths with spaces work.
here <- dirname(gsub("~+~", " ", sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE))
if (length(here) == 0 || here == "") here <- "."
source(file.path(here, "added_fns.R"))

lyra <- readRDS(file.path(here, "lyra_labels.rds"))
x_star <- lyra$true_satisfaction
N <- length(x_star)
sx2 <- mean((x_star - mean(x_star))^2)          # population variance of the latent construct

par <- list(beta = 12, sd_eps = 25, sd_u1 = 0.70, sd_u2 = 0.55, rho = 0.60, intercept = 40)
ci <- function(f) c(f[c("est", "se")], list(lo = f$est - 1.96 * f$se, hi = f$est + 1.96 * f$se))
simulate <- function(x, seed = NULL)
  gen_two_measures(x, par$beta, par$sd_eps, par$sd_u1, par$sd_u2, par$rho, seed, par$intercept)

# ---- the registered sample ------------------------------------------------------------
d <- simulate(x_star, seed = 173001)
est <- function(d, m2 = "m2") list(
  ols = ci(ols_hc(d$y, d$m1)),
  iv = ci(iv_two_measures(d$y, d$m1, d[[m2]])),
  ratio = ci(ratio_delta(d$y, d$m1, d[[m2]])))
e <- est(d); ec <- est(d, "m2_corr")

lambda <- attenuation(sx2, par$sd_u1^2)
fs <- ols_hc(d$m1, d$m2)                         # first stage: m1 on m2
res <- list(
  n = N, params = par, var_x = sx2, truth = par$beta, lambda = lambda,
  ols = e$ols, iv = e$iv, iv_corr = ec$iv,
  lambda_hat = e$ratio, lambda_hat_corr = ec$ratio,
  plim = list(ols = lambda * par$beta,
              iv_corr = plim_iv_corr(par$beta, sx2, par$sd_u1^2, par$sd_u2^2, par$rho)),
  lambda_corr_dgp = (sx2 + par$rho * par$sd_u1 * par$sd_u2) / (sx2 + par$sd_u1^2),
  fs = list(slope = fs$est, se = fs$se, F = (fs$est / fs$se)^2, cor = cor(d$m1, d$m2),
            cor_corr = cor(d$m1, d$m2_corr),
            cor_dgp = sx2 / sqrt((sx2 + par$sd_u1^2) * (sx2 + par$sd_u2^2)),
            F_corr = (ols_hc(d$m1, d$m2_corr)$est / ols_hc(d$m1, d$m2_corr)$se)^2),
  err = list(cor_indep = cor(d$u1, d$u2), cor_corr = cor(d$u1, d$u2_corr)))

# ---- Monte Carlo: what each estimator does over repeated samples ---------------------------
R <- 1000L; seed0 <- 173100L
draw <- function(r) {
  set.seed(seed0 + r)
  dr <- simulate(x_star[sample.int(N, N, replace = TRUE)])
  a <- est(dr); b <- est(dr, "m2_corr")
  c(a$ols$est, a$ols$se, a$iv$est, a$iv$se, b$iv$est, b$iv$se, a$ratio$est, a$ratio$se, b$ratio$est)
}
mc_raw <- t(vapply(seq_len(R), draw, numeric(9)))
colnames(mc_raw) <- c("ols_est", "ols_se", "iv_est", "iv_se", "ivc_est", "ivc_se", "lam_est", "lam_se", "lamc_est")
summ <- function(est, se, truth) {
  p <- mean(est - 1.96 * se <= truth & truth <= est + 1.96 * se)
  list(mean = mean(est), sd = sd(est), mcse = sd(est) / sqrt(R), cover = p, cover_mcse = sqrt(p * (1 - p) / R),
       se_mean = mean(se), bias = mean(est) - truth)
}
res$mc <- list(
  R = R, seed0 = seed0,
  ols = summ(mc_raw[, "ols_est"], mc_raw[, "ols_se"], par$beta),
  iv = summ(mc_raw[, "iv_est"], mc_raw[, "iv_se"], par$beta),
  iv_corr = summ(mc_raw[, "ivc_est"], mc_raw[, "ivc_se"], par$beta),
  lambda_hat = summ(mc_raw[, "lam_est"], mc_raw[, "lam_se"], lambda),
  lambda_hat_corr = list(mean = mean(mc_raw[, "lamc_est"]), mcse = sd(mc_raw[, "lamc_est"]) / sqrt(R),
                         sd = sd(mc_raw[, "lamc_est"])))

saveRDS(d, file.path(here, "lyra_two_measures.rds"))
saveRDS(res, file.path(here, "res_two_measures.rds"))

f <- function(l) sprintf("%.3f (se %.3f) [%.3f, %.3f]", l$est, l$se, l$lo, l$hi)
cat(sprintf("N = %d | sx2 = %.4f | beta = %g USD | lambda = %.4f | plim OLS %.3f | plim IV corr %.3f\n",
            N, sx2, par$beta, lambda, res$plim$ols, res$plim$iv_corr))
cat("OLS on m1        ", f(res$ols), "\n")
cat("IV, indep errors ", f(res$iv), "\n")
cat("IV, corr errors  ", f(res$iv_corr), "\n")
cat(sprintf("first stage: slope %.3f F %.0f cor(m1, m2) %.3f | lambda_hat %s\n",
            res$fs$slope, res$fs$F, res$fs$cor, f(res$lambda_hat)))
cat(sprintf("Monte Carlo (R = %d): OLS %.3f (%.3f) cover %.3f | IV %.3f (%.3f) cover %.3f | IV corr %.3f (%.3f) cover %.3f\n",
            R, res$mc$ols$mean, res$mc$ols$mcse, res$mc$ols$cover, res$mc$iv$mean, res$mc$iv$mcse, res$mc$iv$cover,
            res$mc$iv_corr$mean, res$mc$iv_corr$mcse, res$mc$iv_corr$cover))
