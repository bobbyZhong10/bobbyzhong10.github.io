# ------------------------------------------------------------------
# 05_market_value.R -- block F3: market value of the Heron firms in year 10 on their recorded assets.
#   b_it         OLS of market value on ordinary capital, IT capital and other assets: the coefficient on IT capital
#   oracle_b_it  the same regression with organisation capital added (possible only in a simulation: truth36)
# Conventional OLS standard errors. Monte Carlo: R = 1000 fresh draws of other assets and valuation noise with the
# firms' capital stocks held at the registered F1 values (so the ranges show valuation noise, not a new panel);
# 2.5% and 97.5% quantiles. Seed of this Monte Carlo block: 3613 (truth36$params$seed$F3_mc).
# Fix round 1 adds: implied_b_it, the coefficient the DGP implies on the registered stocks (1 + the partial slope of
# organisation capital on IT capital given the other regressors; value_implied); and an UNCONDITIONAL Monte Carlo
# (R = 1000, seed 3615) that redraws the whole F1 panel (with its own seed stream) as well as the valuation, so its
# range shows how far a fresh Heron sample can land. Conventional standard errors here understate the spread (the
# noise is heteroskedastic and other assets are redrawn): the text quotes the replication sd and ranges.
# Reads heron_value.rds, truth36.rds; writes res_value.rds.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("firm_fns.R")
v <- readRDS("heron_value.rds"); tr <- readRDS("truth36.rds")
P <- tr$params
org <- tr$F3$org_usd

fit <- value_ols(v)
oracle <- value_ols(v, org)
implied <- value_implied(v, org)

R <- 1000L
stopifnot(P$seed$F3_mc == 3613)
set.seed(3613)
mc <- t(vapply(seq_len(R), function(r) {
  s <- sim_heron_value(P$F3, tr$F1_last_year)
  c(b = value_ols(s$value)$b_it, oracle = value_ols(s$value, s$org_usd)$b_it)
}, numeric(2)))
q <- function(x) unname(quantile(x, c(0.025, 0.975), type = 7))

## ---- fix round 1: unconditional Monte Carlo (new panel and new valuation in every replication) --------------
stopifnot(P$seed$F3_mc_uncond == 3615)
set.seed(3615)
yT <- P$F1$n_year
mcu <- t(vapply(seq_len(R), function(r) {
  s <- sim_heron_panel(P$F1)
  pn <- s$panel; h <- s$hidden
  last <- data.frame(firm = pn$firm[pn$year == yT], k = pn$k[pn$year == yT], kit = pn$kit[pn$year == yT],
                     korg = h$korg[h$year == yT], p_it = exp(P$F1$dlambda * (yT - 1)))
  vv <- sim_heron_value(P$F3, last)
  c(b = value_ols(vv$value)$b_it, oracle = value_ols(vv$value, vv$org_usd)$b_it, implied = value_implied(vv$value, vv$org_usd))
}, numeric(3)))

res <- list(
  b_it = fit$b_it, se_it = fit$se_it, b_k = fit$b_k, se_k = fit$se_k, b_other = fit$b_other, se_other = fit$se_other,
  oracle_b_it = oracle$b_it, oracle_se_it = oracle$se_it, oracle_b_k = oracle$b_k, oracle_se_k = oracle$se_k,
  oracle_b_other = oracle$b_other, oracle_se_other = oracle$se_other, oracle_b_org = oracle$b_org, oracle_se_org = oracle$se_org,
  n = fit$n,
  means = c(value = mean(v$value), k_usd = mean(v$k_usd), it_usd = mean(v$it_usd), other_usd = mean(v$other_usd),
            org_usd = mean(org)),
  org_per_it_mean = mean(org / v$it_usd),                    # organisation capital per USD of IT capital, firm average
  org_per_it_agg = sum(org) / sum(v$it_usd),                 # the same, aggregate
  mc = list(reps = R, range = q(mc[, "b"]), oracle_range = q(mc[, "oracle"]),
            mean = mean(mc[, "b"]), sd = sd(mc[, "b"]), mcse = sd(mc[, "b"]) / sqrt(R),
            oracle_mean = mean(mc[, "oracle"]), oracle_sd = sd(mc[, "oracle"]), oracle_mcse = sd(mc[, "oracle"]) / sqrt(R),
            pctile = mean(mc[, "b"] <= fit$b_it), oracle_pctile = mean(mc[, "oracle"] <= oracle$b_it)),
  mc_draws = mc,
  implied_b_it = implied,
  uncond = list(reps = R, range = q(mcu[, "b"]), mean = mean(mcu[, "b"]), sd = sd(mcu[, "b"]), mcse = sd(mcu[, "b"]) / sqrt(R),
                pctile = mean(mcu[, "b"] <= fit$b_it),
                oracle_range = q(mcu[, "oracle"]), oracle_mean = mean(mcu[, "oracle"]), oracle_sd = sd(mcu[, "oracle"]),
                implied_mean = mean(mcu[, "implied"]), implied_range = q(mcu[, "implied"])),
  uncond_draws = mcu)
saveRDS(res, "res_value.rds")
cat(sprintf("05_market_value.R: b_it %.3f (se %.3f), oracle %.3f (se %.3f); wrote res_value.rds\n",
            fit$b_it, fit$se_it, oracle$b_it, oracle$se_it))
