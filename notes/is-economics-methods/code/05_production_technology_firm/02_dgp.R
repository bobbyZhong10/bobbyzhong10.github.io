# ------------------------------------------------------------------
# 02_dgp.R -- the Heron data for chapter 5: blocks F1 and F1c (production panel), F2
# (computer prices) and F3 (market values). Generators: firm_fns.R (sim_heron_panel, sim_heron_prices,
# sim_heron_value; equations in their headers). Every parameter is the executor's choice (design section 10),
# illustrative and internally consistent; none is a published estimate.
#
# Heron: 1,500 mid-sized firms observed for 10 years. Amounts in thousand USD (prices of computers in USD).
#   F1   production panel. Log value added y depends on productivity omega (the firm sees it, the researcher
#        does not), ordinary capital k, labour l, IT capital kit and organisation capital korg (unobserved):
#            y = y0 + omega + 0.25 k + 0.55 l + 0.05 kit + 0.15 korg + eps.
#        Organisation capital moves towards kit + c_i but closes only 15% of the gap a year, so a lasting rise
#        in IT capital raises output by 0.05 at once and by 0.05 + 0.15 = 0.20 once organisation capital has
#        caught up. IT capital is set a year ahead and rises with the productivity the firm knew then.
#        How the design's mechanisms hold by construction:
#          (a) the puzzle: levels OLS loads the omitted organisation capital (which moves with IT capital across
#              firms) and the productivity that IT capital follows onto the IT coefficient, so it lands far above
#              IT's factor share (user cost times IT stock over value added, about 0.05 by the choice of mu_kit);
#          (b) differences remove the firm-specific level of organisation capital and of productivity; over l
#              years organisation capital has made up only part of an IT change (the share
#              f(l) = 1 - 0.85 (1 - 0.85^l) / (0.15 l) = 0.15, 0.27, 0.37, 0.45 for l = 1, 3, 5, 7), so the
#              coefficient rises with l from near 0.05 towards 0.20 (plus a small productivity term, zero at l = 1);
#          (c) F1c is the same draw with organisation capital switched off; there productivity is the only omitted
#              variable, the proxy m is strictly increasing in it, and the control function's target is 0.05.
#   F2   computer prices (redesigned in fix rounds 1 and 2): 40 new models a year; each cohort's speed, memory and
#        storage are 0.2 log points better than the last. A new model is priced at the frontier, whose price for
#        given characteristics falls 20% a year; an incumbent's price falls 0.07 log points a year more slowly
#        (log price = year effect + characteristics + 0.07 x age + noise). Models leave at random (20% a year)
#        or at age 6, whatever their price. Four indexes: the hedonic regression on models in their entry year
#        recovers the 20%; the same regression on all models falls about 17% (no vintage control); the
#        matched-model index about 14% (it misses the cuts that come with new models); the unit value about 5%
#        (no quality adjustment).
#   F3   market value in year 10: each asset is valued at one USD per USD, organisation capital (about 8 USD
#        per USD of IT capital, from F1's korg) is not on the balance sheet, so a regression of market value on
#        the recorded assets gives IT capital a coefficient far above one.
#
# Seeds (H9; each simulated block sets its own): F1 3601 (F1 and F1c come from this one draw, a paired variant:
# the generator returns both panels from the same shocks, so F1c differs from F1 only in elas_org), F2 3602,
# F3 3603. The Monte Carlo scripts use their own seeds: 03_production.R 3611, 04_hedonic_accounting.R 3612,
# 05_market_value.R 3613. Fix round 1 adds: the measurement-error variant F1me (03_production.R, report only)
# 3604 for its registered draw and 3614 for its Monte Carlo; the unconditional F3 Monte Carlo (05) 3615. The
# parameters were calibrated on throw-away seeds (9001 to 9801, outside this directory) before these seeds were
# fixed; the seeds were not tuned. F2's price process was redesigned by a controller ruling after review (fix
# round 1), not after a failed assertion; its seeds stayed 3602 and 3612.
#
# Outputs (in this directory):
#   heron_panel.rds     F1: firm year y k l kit m va wage_bill k_cost it_cost (logs: y k l kit m; thousand USD:
#                       va wage_bill k_cost it_cost); no productivity, no organisation capital
#   heron_panel_cf.rds  F1c: the same columns
#   heron_prices.rds    F2: model year entry speed (GHz) memory (GB) storage (GB) price (USD)
#   heron_value.rds     F3: firm value k_usd it_usd other_usd (thousand USD)
#   truth36.rds         elas_it, share_it, elas_it_longrun, cf_target, price_decline, params, the hidden
#                       productivity and organisation capital, F1's last year, F3's organisation capital
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("firm_fns.R")

P <- list(
  seed = list(F1 = 3601, F2 = 3602, F3 = 3603, F1_mc = 3611, F2_mc = 3612, F3_mc = 3613,
              F1me = 3604, F1me_mc = 3614, F3_mc_uncond = 3615),
  F1 = list(
    n_firm = 1500, n_year = 10, burn = 20,
    elas_it = 0.05, elas_org = 0.15,              # direct IT elasticity; organisation capital's elasticity
    beta_k = 0.25, beta_l = 0.55,                 # ordinary capital and labour
    adj_org = 0.15,                               # share of the organisation-capital gap closed per year
    g_it = 0.25, sd_u = 0.15,                     # real IT capital: drift and adoption shocks (log points a year)
    kappa = 1,                                    # response of IT capital to last year's productivity
    sd_xi = 0.02, sd_omega0 = 0.20,               # productivity innovations; initial spread across firms
    sd_size = 0.5, sd_s0 = 0.6, sd_c = 0.3, sd_eorg = 0.02,
    g_k = 0.03, sd_k = 0.05, sd_a0 = 0.3,         # ordinary capital path
    g_l = 0.01, sd_l = 0.04, sd_b0 = 0.3,         # employment path
    sd_eps = 0.05,                                # transitory output noise
    mu_k = log(60000), mu_l = log(250), mu_kit = log(3000) - 0.25, va_mean = 30000,
    m0 = log(8000), m_kit = 0.6, m_omega = 1.5, m_omega2 = 0.4,   # the proxy's demand
    user_cost_it = 0.40,                          # USD of user cost per USD of IT capital per year
    dlambda = log(0.80)),                         # quality-adjusted IT price change per year (shared with F2)
  F2 = list(
    n_year = 10, burn_m = 6, n_new = 40,
    x0 = c(0, 1, 4), g_x = c(0.2, 0.2, 0.2), sd_x = 0.5,   # log speed, log memory, log storage; cohorts improve 0.2 a year
    gamma = c(0.45, 0.25, 0.15), sd_eps = 0.15,
    lambda1 = log(1000) - 0.25 * 1 - 0.15 * 4, dlambda = log(0.80),
    age_premium = 0.07,                              # incumbents' prices fall 0.07 log points a year more slowly
    p_exit = 0.20, max_age = 6),                     # exit at random (not on price) or at age 6
  # measurement-error variant F1me (report only): F1 with elas_org = 0 and kappa = 0, error sd in measured kit
  F1me = list(sd_me = c(0.10, 0.20)),
  F3 = list(org_per_it = 8, other_ratio = 0.4, sd_other = 0.5, sd_nu = 0.25))
P$F3$gap <- P$F1$g_it * (1 - P$F1$adj_org) / P$F1$adj_org          # steady-state lag of korg (log points)

## ---- F1 and F1c -------------------------------------------------------------------------------
set.seed(P$seed$F1)
f1 <- sim_heron_panel(P$F1)
saveRDS(f1$panel, "heron_panel.rds")
saveRDS(f1$panel_cf, "heron_panel_cf.rds")

## ---- F2 ---------------------------------------------------------------------------------------
set.seed(P$seed$F2)
prices <- sim_heron_prices(P$F2)
saveRDS(prices, "heron_prices.rds")

## ---- F3 (stocks from F1's last year) ----------------------------------------------------------
yT <- P$F1$n_year
hid <- f1$hidden
last <- data.frame(firm = f1$panel$firm[f1$panel$year == yT], k = f1$panel$k[f1$panel$year == yT],
                   kit = f1$panel$kit[f1$panel$year == yT], korg = hid$korg[hid$year == yT],
                   p_it = exp(P$F1$dlambda * (yT - 1)))
set.seed(P$seed$F3)
f3 <- sim_heron_value(P$F3, last)
saveRDS(f3$value, "heron_value.rds")

## ---- truth ------------------------------------------------------------------------------------
a <- P$F1$adj_org
lens <- c(1, 3, 5, 7)
truth <- list(
  elas_it = P$F1$elas_it,
  share_it = sum(f1$panel$it_cost) / sum(f1$panel$va),     # IT user cost over value added, all firm-years
  elas_it_longrun = P$F1$elas_it + P$F1$elas_org,
  cf_target = P$F1$elas_it,                                 # F1c's IT elasticity (organisation capital off)
  price_decline = exp(P$F2$dlambda) - 1,
  matched_expected = exp(P$F2$dlambda + P$F2$age_premium) - 1,   # expected change of a continuing model's price
  # approximate decomposition of the l-year difference coefficient (DGP algebra; used by the text, not by tests):
  # organisation part elas_org f(l), productivity part kappa (l - 1) sd_xi^2 / (l (sd_u^2 + kappa^2 sd_xi^2))
  approx = list(len = lens,
                f_org = 1 - (1 - a) * (1 - (1 - a)^lens) / (a * lens),
                omega_part = P$F1$kappa * (lens - 1) * P$F1$sd_xi^2 /
                  (lens * (P$F1$sd_u^2 + P$F1$kappa^2 * P$F1$sd_xi^2))),
  params = P,
  hidden = hid,
  F1c_omega = hid$omega,                                    # F1c has the same productivity draw
  F1_last_year = last,
  F3 = list(org_usd = f3$org_usd))
truth$approx$b_pred <- P$F1$elas_it + P$F1$elas_org * truth$approx$f_org + truth$approx$omega_part
saveRDS(truth, "truth36.rds")
cat(sprintf("02_dgp.R: wrote heron_panel.rds (%d rows), heron_panel_cf.rds, heron_prices.rds (%d rows), heron_value.rds, truth36.rds\n",
            nrow(f1$panel), nrow(prices)))
