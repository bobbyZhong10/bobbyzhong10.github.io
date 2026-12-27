# ------------------------------------------------------------------
# 08_selection.R -- block C5: sample selection and the Heckman model (Sections 3.10, 4.3 and 6.7).
#
# Sorrel wants to know how much subscribing households spend on groceries elsewhere, and invites 5,000 subscribers to
# link their grocery-store loyalty account in the app. The outcome y* is the log of monthly grocery spending outside
# Sorrel (USD); it is recorded only for households that link the account (r = 1).
#     y* = 5.00 + 0.25 hh_size - 0.004 fee_usd + eps,
#     r  = 1{ -2.00 + 0.30 hh_size + 0.005 fee_usd + 0.06 reward_usd + v > 0 },
# eps = rho v + e, rho = 0.5, sigma = sd(eps) = 0.6 (error correlation 0.83): at a given size and plan, households
# that spend a lot elsewhere are keener to link. The reward for linking (0, 5, 10 or 15 USD) is drawn at random and is
# the excluded variable. The coefficient of interest is that of hh_size, 0.25.
# Variants with the same outcome equation:
#   flat       everyone is offered the same 7.5 USD: no excluded variable, SEL.1 still true;
#   skew       v (and with it eps) is skewed: v = (G - 2) / sqrt(2), G ~ Gamma(2, 1), skewness 1.41; E[eps | v] = rho v
#              still holds, normality does not;
#   skew_flat  both.
# One violation of the exclusion restriction is computed exactly as well: a reward paid in grocery vouchers, which
# raises spending itself by 0.4% per USD of reward (direct = 0.004).
# All covariates are discrete, so the probability limits of OLS, the two-step estimator and the MLE, and their asymptotic
# standard deviations at n = 5,000, are computed exactly (c5_population in selection_fns.R). The finite sample is checked
# by the Monte Carlo of 09_selection_mc.R, which reads the designs and seeds stored here.
#
# Seeds, fixed before any result was seen: sample C5 6105, sample of the flat variant 6115; Monte Carlo C5 6125, flat 6135,
# skew 6145, skew_flat 6155. None is used elsewhere in the chapter, and nothing here reads or changes the random streams of
# blocks C1 to C4.
#
# Output: sorrel_C5.rds (the C5 sample), res_selection.rds
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("ml_fns.R")
source("selection_fns.R")

seed <- list(C5 = 6105, C5_flat = 6115, mc = c(C5 = 6125, flat = 6135, skew = 6145, skew_flat = 6155))
P5 <- list(n = 5000, hh_sizes = 1:5, p_hh = c(0.15, 0.35, 0.20, 0.20, 0.10), fees = c(45, 60, 75, 90),
           p_fee = c(0.30, 0.35, 0.20, 0.15), rewards = c(0, 5, 10, 15), beta = c(5, 0.25, -0.004),
           gamma = c(-2, 0.3, 0.005, 0.06), rho = 0.5, sigma = 0.6, shape = Inf, direct = 0, R_mc = 50000)
design <- list(C5 = P5, flat = modifyList(P5, list(rewards = 7.5)), skew = modifyList(P5, list(shape = 2)),
               skew_flat = modifyList(P5, list(rewards = 7.5, shape = 2)))
j <- 2L                                                                # hh_size in (1, hh_size, fee_usd)
z <- qnorm(0.975)

## ---- one sample: OLS on the linked households, two-step, MLE --------------------------------------
analyse <- function(d) {
  m <- c5_xz(d); s <- d$linked == 1; mean_x <- colMeans(m$X)
  ls <- lm.fit(m$X[s, ], d$log_spend[s]); XXi <- solve(crossprod(m$X[s, ]))
  V_ols <- XXi %*% crossprod(m$X[s, ] * ls$residuals) %*% XXi            # HC0
  full <- lm.fit(m$X, d$log_spend_true); XXf <- solve(crossprod(m$X))
  h <- heckit(d$log_spend, d$linked, m$X, m$Z)
  f <- fit_selection(d$log_spend, d$linked, m$X, m$Z)
  stopifnot(h$converged, f$converged)
  se <- function(V) sqrt(diag(V))
  k <- length(h$par)
  list(n = nrow(d), n_sel = sum(s), share = mean(s), mean_sel = mean(d$log_spend[s]), mean_all = mean(d$log_spend_true),
       ols = unname(ls$coefficients), ols_se = se(V_ols),
       latent = unname(full$coefficients), latent_se = se(XXf %*% crossprod(m$X * full$residuals) %*% XXf),   # infeasible
       gamma = h$gamma, gamma_se = sqrt(diag(solve(h$info1)) / nrow(d)),
       two = h$par, two_sigma = h$sigma, two_corr = h$rho / h$sigma, two_se_naive = se(h$V_naive), two_se = se(h$V_corrected),
       two_se_model = se(h$V_model), two_mean = sum(mean_x * h$beta), t_rho_naive = h$rho / se(h$V_naive)[k],
       r2_lambda_x = summary(lm(mills(h$index[s]) ~ m$X[s, -1]))$r.squared,
       mle = f$beta, mle_se = se(f$V_hess)[seq_along(f$beta)], mle_se_sand = se(f$V_sand)[seq_along(f$beta)], mle_rho = f$rho,
       mle_rho_se = f$se_rho, mle_sigma = f$sigma, mle_corr = f$corr, mle_loglik = f$loglik, mle_mean = sum(mean_x * f$beta),
       mle_grad_max = f$grad_max)
}
set.seed(seed$C5); C5 <- gen_C5(design$C5)
set.seed(seed$C5_flat); C5f <- gen_C5(design$flat)
s_main <- analyse(C5); s_flat <- analyse(C5f)
show_sample <- function(nm, s) {
  cat(sprintf("%s: %d of %d linked (%.4f); hh_size: OLS on the linked %.4f (%.4f); two-step %.4f (naive %.4f, corrected %.4f); MLE %.4f (%.4f)\n",
              nm, s$n_sel, s$n, s$share, s$ols[j], s$ols_se[j], s$two[j], s$two_se_naive[j], s$two_se[j], s$mle[j], s$mle_se[j]))
  cat(sprintf("   rho: two-step %.4f (naive %.4f, corrected %.4f), MLE %.4f (%.4f); R2 of lambda on x %.4f; mean of y*: linked %.3f, all %.3f, two-step %.3f, MLE %.3f\n",
              s$two[4], s$two_se_naive[4], s$two_se[4], s$mle_rho, s$mle_rho_se, s$r2_lambda_x, s$mean_sel, s$mean_all, s$two_mean, s$mle_mean))
}
show_sample("C5", s_main); show_sample("C5, same reward for all", s_flat)

## ---- exact probability limits and asymptotic standard deviations ----------------------------------
pop <- lapply(design, c5_population)
stopifnot(all(vapply(pop, function(p) p$mle_converged, logical(1))))
voucher_direct <- 0.004
voucher <- c5_population(modifyList(P5, list(direct = voucher_direct)))  # the reward moves spending itself
# how close to a straight line is lambda(a) between selection probabilities of 10% and 90%? (a uniform on that range)
lin_r2 <- local({
  lo <- qnorm(0.1); hi <- qnorm(0.9); m <- function(f) integrate(f, lo, hi, rel.tol = 1e-12)$value / (hi - lo)
  ml <- m(mills); va <- (hi - lo)^2 / 12
  m(function(a) a * mills(a))^2 / va / (m(function(a) mills(a)^2) - ml^2)   # mean of a is zero on this range
})
for (nm in names(pop)) {
  p <- pop[[nm]]
  cat(sprintf("%-9s exact: share %.4f; hh_size OLS %.4f, two-step %.4f, MLE %.4f; rho two-step %.4f, MLE %.4f; mean %.4f / %.4f / %.4f; R2 %.4f\n",
              nm, p$share, p$ols[j], p$two[j], p$mle[j], p$two[4], p$mle_rho, p$mean_sel, p$mean_two, p$mean_mle, p$r2_lambda_x))
  cat(sprintf("          asymptotic sd at n = %d: OLS %.5f, two-step %.5f, MLE %.5f; rho %.4f / %.4f\n",
              design[[nm]]$n, p$sd_ols[j], p$sd_two[j], p$sd_mle[j], p$sd_two[4], p$sd_mle_rho))
  if (!is.null(p$sd_two_thm12))
    cat(sprintf("          two-step, Theorem 12 %.5f; gamma known %.5f; limit of the OLS standard error %.5f, coverage %.4f\n",
                p$sd_two_thm12[j], p$sd_two_known_gamma[j], p$se_two_naive[j], p$cover_two_naive[j]))
}
cat(sprintf("exclusion violated (0.4%% per USD of reward): two-step hh_size %.4f, rho %.4f, mean %.4f (truth %.4f); MLE hh_size %.4f\n",
            voucher$two[j], voucher$two[4], voucher$mean_two, voucher$mean_pop, voucher$mle[j]))
cat(sprintf("lambda(a) on a straight line in a, selection probability 10%% to 90%%: R2 %.4f\n", lin_r2))

saveRDS(C5, "sorrel_C5.rds")
saveRDS(list(params = P5, design = design, seed = seed, sample = list(C5 = s_main, flat = s_flat), pop = pop, voucher = voucher,
             voucher_direct = voucher_direct, lin_r2 = lin_r2), "res_selection.rds")
cat("Saved sorrel_C5.rds, res_selection.rds\n")
