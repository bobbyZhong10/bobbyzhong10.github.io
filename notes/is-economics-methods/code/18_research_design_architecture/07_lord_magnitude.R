# =====================================================================
# 18_research_design_architecture / 07_lord_magnitude.R
# Block L, Lord's paradox (DGP: LORD_PAR, sim_lord() below): 600 Gold and 600 Standard
# merchants, monthly sales in month 1 and month 2 (USD); the platform changes its fee
# schedule for everyone in month 2. Two analyses of the same data:
#   gain score   lm(sales_m2 - sales_m1 ~ gold): did the Gold-Standard gap change?
#                target in the DGP: truth.rds $lord$change (0)
#   covariance   lm(sales_m2 ~ gold + sales_m1): among merchants with equal month-1 sales, how
#                much higher are Gold merchants' month-2 sales?  target $lord$ancova
# Block M, the magnitude check (DGP: MAG_PAR, sim_magnitude() below): a randomized offer of the
# AI listing assistant to half of 20,000 merchants. The intention-to-treat effect on monthly
# sales (regression on the offer and month-1 sales, HC2 se) divided by the share of offered
# merchants who switched the assistant on gives the implied effect per user.
#   Assumption under which the ratio is the average effect on users: the offer changes sales
#   only through use (no effect of the offer on merchants who do not use the tool), and take-up
#   is one-sided (merchants not offered cannot use it), so ITT = share x (effect on users). The
#   DGP below satisfies both by construction (sales_post adds used * tau and nothing else
#   depends on the offer; used = offered * would_use).
#   Uncertainty: delta method for the ratio, with the covariance of the ITT estimate and the
#   share, which come from the same offered merchants:
#     se^2 = itt_se^2 / share^2 + itt^2 share_se^2 / share^4 - 2 itt cov(itt, share) / share^3;
#   95% Wald bounds. The covariance is the sum over merchants of the product of their influences
#   on the two estimates.
# The data-generating processes and parameters of blocks L and M live in this script only;
# design_fns.R holds just smd() and implied_effect().
# Writes:
#   res_lord.rds        $gain, $ancova: list(est, se) (classical OLS se); $slope (coefficient on
#                       sales_m1); $means (by tier and month); $n_per_tier; $data (for 08)
#   res_magnitude.rds   $itt, $share, $implied, $itt_se, $itt_unadj, $itt_unadj_se,
#                       $share_se, $itt_share_cov, $implied_se, $implied_lo, $implied_hi,
#                       $mean_sales_pre_users, $implied_rel (implied / that mean), $n, $n_offered,
#                       $tau_users_sample (sample mean of the true effect among users: a truth)
#   truth.rds           adds $lord (change, ancova, reliability, par) and $magnitude
#                       (effect_users, par) to the file 04_obs_dgp.R wrote ($obs is kept)
# Seeds: set.seed(161201) for block L and set.seed(161301) for block M (the
# randomized experiment of 01_dgp.R uses 1010, block O uses 161101).
# Run from this directory:  Rscript 07_lord_magnitude.R
# =====================================================================
source("design_fns.R")
suppressPackageStartupMessages({ library(randomizr); library(sandwich) })

## ---- block L: Lord's paradox -----------------------------------------------------------------
# Two tiers of merchants that existed before the period, Gold (managed accounts) and Standard.
# In month 2 the platform changes its fee schedule for everyone. Each merchant has a stable
# sales level mu_tier + a_i; each month adds independent noise e. Nothing differs between the
# tiers in how sales move from month 1 to month 2 (both tiers' means stay put), so:
#   gain-score analysis   E[post - pre | Gold] - E[post - pre | Std]           target 0
#   covariance analysis   E[post | Gold, pre = s] - E[post | Std, pre = s]     target (1 - r)(mu_gold - mu_std)
# the second is the same for every s because within each tier E[post | pre] = mu + r (pre - mu).
# The reliability is r = 0.67114 and the targets are 0 and 2,959.73 USD; on the fixed seed
# every merchant's sales are positive in both months.
LORD_PAR <- list(n_per_tier = 600L, mu_std = 20000, mu_gold = 29000, sd_a = 4000, sd_e = 2800)

sim_lord <- function(n_per_tier = LORD_PAR$n_per_tier, par = LORD_PAR) {
  gold <- rep(0:1, each = n_per_tier)
  mu <- ifelse(gold == 1, par$mu_gold, par$mu_std)
  a <- rnorm(2 * n_per_tier, sd = par$sd_a)
  sales_m1_usd <- mu + a + rnorm(2 * n_per_tier, sd = par$sd_e)
  sales_m2_usd <- mu + a + rnorm(2 * n_per_tier, sd = par$sd_e)
  data.frame(merchant_id = sprintf("L%04d", seq_along(gold)), gold, sales_m1_usd, sales_m2_usd)
}

lord_truth <- function(par = LORD_PAR) {
  r <- par$sd_a^2 / (par$sd_a^2 + par$sd_e^2)
  list(change = 0, ancova = (1 - r) * (par$mu_gold - par$mu_std), reliability = r)
}

## ---- block M: the magnitude check --------------------------------------------------------------
# Aurora offers its AI listing assistant to a randomly chosen half of N merchants (complete
# random assignment). Only some offered merchants switch it on (more often the larger ones);
# merchants not offered cannot use it. Using it raises monthly sales by tau_i, mean 1200 USD,
# independent of size; the offer does nothing to a merchant who does not use it.
MAG_PAR <- list(N = 20000L, sales_median = 20000, sales_logsd = 0.35, take_up = c(a = -1.9, sales = 0.5),
                drift = 300, sd_e = 3000, tau_mean = 1200, tau_sd = 400)

sim_magnitude <- function(N = MAG_PAR$N, par = MAG_PAR) {
  offered <- randomizr::complete_ra(N = N, m = N %/% 2)
  z_sales <- rnorm(N)
  sales_pre_usd <- exp(log(par$sales_median) + par$sales_logsd * z_sales)
  would_use <- rbinom(N, 1, plogis(par$take_up[["a"]] + par$take_up[["sales"]] * z_sales))
  used <- offered * would_use
  tau <- rnorm(N, par$tau_mean, par$tau_sd)
  sales_post_usd <- sales_pre_usd + par$drift + rnorm(N, sd = par$sd_e) + used * tau
  data.frame(merchant_id = sprintf("A%05d", seq_len(N)), offered, used, sales_pre_usd, sales_post_usd, tau)
}

## ---- truths of blocks L and M, added to truth.rds (written by 04_obs_dgp.R) ---------------
tr <- readRDS("truth.rds"); stopifnot(!is.null(tr$obs))
lt <- lord_truth()
tr$lord <- list(change = lt$change, ancova = lt$ancova, reliability = lt$reliability, par = LORD_PAR)
tr$magnitude <- list(effect_users = MAG_PAR$tau_mean, par = MAG_PAR)
saveRDS(tr[c("obs", "lord", "magnitude")], "truth.rds")

## ---- block L ------------------------------------------------------------------------
set.seed(161201)   # block L
L <- sim_lord()
f_gain <- lm(I(sales_m2_usd - sales_m1_usd) ~ gold, data = L)
f_anc <- lm(sales_m2_usd ~ gold + sales_m1_usd, data = L)
cf <- function(f, v) list(est = coef(summary(f))[v, "Estimate"], se = coef(summary(f))[v, "Std. Error"])
means <- rbind(m1 = tapply(L$sales_m1_usd, L$gold, mean), m2 = tapply(L$sales_m2_usd, L$gold, mean))
colnames(means) <- c("standard", "gold")
saveRDS(list(gain = cf(f_gain, "gold"), ancova = cf(f_anc, "gold"), slope = cf(f_anc, "sales_m1_usd"),
             means = means, n_per_tier = LORD_PAR$n_per_tier, data = L), "res_lord.rds")

## ---- block M ------------------------------------------------------------------------
set.seed(161301)   # block M
M <- sim_magnitude()
f_itt <- lm(sales_post_usd ~ offered + sales_pre_usd, data = M)
f_unadj <- lm(sales_post_usd ~ offered, data = M)
hc2 <- function(f) sqrt(vcovHC(f, type = "HC2")["offered", "offered"])
itt <- coef(f_itt)[["offered"]]
share <- mean(M$used[M$offered == 1])
stopifnot(all(M$used[M$offered == 0] == 0))          # one-sided: not offered, not used
users <- M$used == 1
mag <- list(itt = itt, itt_se = hc2(f_itt), itt_unadj = coef(f_unadj)[["offered"]], itt_unadj_se = hc2(f_unadj),
            share = share, share_se = sqrt(share * (1 - share) / sum(M$offered == 1)),
            implied = implied_effect(itt, share),
            implied_se = NA_real_, implied_lo = NA_real_, implied_hi = NA_real_,
            mean_sales_pre_users = mean(M$sales_pre_usd[users]), n = nrow(M), n_offered = sum(M$offered == 1),
            tau_users_sample = mean(M$tau[users]))
mag$implied_rel <- mag$implied / mag$mean_sales_pre_users
# influence of each merchant on the coefficient on the offer; the share is that coefficient in a
# regression of use on the offer, because no merchant without the offer uses the assistant
infl <- function(m) (estfun(m) %*% bread(m) / nobs(m))[, "offered"]
mag$itt_share_cov <- sum(infl(f_itt) * infl(lm(used ~ offered, data = M)))
mag$implied_se <- sqrt(mag$itt_se^2 / share^2 + itt^2 * mag$share_se^2 / share^4 -
                       2 * itt * mag$itt_share_cov / share^3)                              # delta method
# cross-check: the HC2 se of the offer in a regression of sales - implied * used, over the share
M$net <- M$sales_post_usd - mag$implied * M$used
stopifnot(abs(hc2(lm(net ~ offered + sales_pre_usd, data = M)) / share / mag$implied_se - 1) < 1e-3)
mag$implied_lo <- mag$implied - qnorm(0.975) * mag$implied_se
mag$implied_hi <- mag$implied + qnorm(0.975) * mag$implied_se
saveRDS(mag, "res_magnitude.rds")

cat(sprintf("Lord: gain %.1f (se %.1f) | ancova %.1f (se %.1f), slope %.4f\n", f_gain$coefficients[["gold"]],
            cf(f_gain, "gold")$se, cf(f_anc, "gold")$est, cf(f_anc, "gold")$se, cf(f_anc, "sales_m1_usd")$est))
cat(sprintf("magnitude: ITT %.1f USD (se %.1f) | share %.4f | implied %.1f USD per user (se %.1f, [%.1f, %.1f]; %.2f%% of users' month-1 sales)\n",
            mag$itt, mag$itt_se, mag$share, mag$implied, mag$implied_se, mag$implied_lo, mag$implied_hi, 100 * mag$implied_rel))
