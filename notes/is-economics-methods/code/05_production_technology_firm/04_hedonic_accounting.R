# ------------------------------------------------------------------
# 04_hedonic_accounting.R -- block F2: four price indexes for computers and industry growth accounting for the
# Heron firms with IT capital deflated by each. (Fix round 2, Ruling (F2, second): cohorts improve, and the chapter's
# hedonic index is the brief's regression run on the models in their year of entry; the caller selects those rows.)
#   hedonic   (the chapter's index; fields adj_decline, adj_ci, hedonic) OLS of log price on log speed, log memory,
#             log storage and year dummies (hedonic_index) on the ENTRY-YEAR rows: every model there sits on the
#             frontier at age 0, so the omitted age term vanishes; average annual quality-adjusted price change with a
#             conventional 95% interval
#   all       the same regression on ALL model-years: the version that fails without a vintage control (older
#             cohorts are worse, so age and characteristics are correlated within a year); age (report only): the
#             all-model regression with the model's age added, which removes the bias
#   matched   chained mean log price change of the models sold in both adjacent years (matched_model_index); it holds
#             the model fixed but misses the decline that arrives with new models. The brief's "unadjusted" fields
#             and keys (ga$contrib_unadjusted, *_unadjusted) mean DEFLATED BY THE MATCHED-MODEL INDEX
#   unit value  the change in the mean log price of all models on sale: no quality adjustment at all (unit_value_change;
#             growth accounting with it: ga$*_unitvalue, report only)
#   residuals mean residual of entrants (models in their first year) and of continuing models in the ALL-model
#             regression: the vintage premium shows up as residuals (entrants below, continuing models above)
#   organisation capital (fix round 1) its contribution to output growth implied by the DGP, elas_org times the
#             average annual growth of the aggregate organisation capital (sum of exp(korg), hidden in truth36),
#             beside the accounting residual
#   accounting  the 1,500 Heron firms summed (industry_growth, growth_accounting): average annual growth of value
#             added and of each input over years 1 to 10, average cost shares; contributions share x growth and
#             the residual, with nominal IT capital deflated by the hedonic, matched-model and unit-value indexes
# Monte Carlo: R = 1000 fresh price data sets (the panel stays the registered one), the 2.5% and 97.5%
# quantiles of each estimate, the share of replications whose 95% interval (entrant regression) covers the true decline.
# Seed of this Monte Carlo block: 3612 (truth36$params$seed$F2_mc).
# Reads heron_prices.rds, heron_panel.rds, truth36.rds; writes res_hedonic.rds.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("../../tools/R/chapter_kit.R")                    # covers()
source("firm_fns.R")
prices <- readRDS("heron_prices.rds"); d <- readRDS("heron_panel.rds"); tr <- readRDS("truth36.rds")
P <- tr$params

## ---- the four price indexes on the registered data ----------------------------------------------
entrant <- prices$entry == prices$year
hed <- hedonic_index(prices[entrant, ])                      # the chapter's hedonic index: entrants only
hed_all <- hedonic_index(prices)                             # all models, no vintage control
hed_age <- hedonic_index(prices, with_age = TRUE)            # all models, age added (report only)
mm <- matched_model_index(prices)                            # matched model; also the unit-value series
resid_entrants <- mean(hed_all$resid[entrant]); resid_continuing <- mean(hed_all$resid[!entrant])

## ---- growth accounting under each deflator ------------------------------------------------------
ga_with <- function(deflator) {
  ig <- industry_growth(d, deflator, P$F1$dlambda)
  c(ig, growth_accounting(ig$dy, ig$dx, ig$share))
}
g_h <- ga_with(hed$index); g_m <- ga_with(mm$index); g_u <- ga_with(mm$unit_index)
hid <- tr$hidden
korg_agg <- tapply(exp(hid$korg), hid$year, sum)
nT <- length(korg_agg)
org_contrib_dgp <- P$F1$elas_org * (log(korg_agg[[nT]]) - log(korg_agg[[1]])) / (nT - 1)

## ---- Monte Carlo: R fresh price data sets ------------------------------------------------------
R <- 1000L
stopifnot(P$seed$F2_mc == 3612)
set.seed(3612)
mc <- t(vapply(seq_len(R), function(r) {
  pr <- sim_heron_prices(P$F2)
  ent <- pr$entry == pr$year
  h <- hedonic_index(pr[ent, ]); ha <- hedonic_index(pr); hg <- hedonic_index(pr, with_age = TRUE)
  m <- matched_model_index(pr)
  c(adj = h$adj_decline, all = ha$adj_decline, age = hg$adj_decline, matched = m$matched_decline,
    cover = covers(h$ci, tr$price_decline), unit = m$unit_value_change,
    it_h = ga_with(h$index)$contrib[["IT"]], it_m = ga_with(m$index)$contrib[["IT"]],
    it_u = ga_with(m$unit_index)$contrib[["IT"]],
    res_ent = mean(ha$resid[ent]), res_cont = mean(ha$resid[!ent]))
}, numeric(11)))
q <- function(x) unname(quantile(x, c(0.025, 0.975), type = 7))
st <- function(x) list(range = q(x), mean = mean(x), sd = sd(x), mcse = sd(x) / sqrt(length(x)))

res <- list(
  adj_decline = hed$adj_decline, matched_decline = mm$matched_decline, adj_ci = hed$ci,
  unit_value_change = mm$unit_value_change,
  resid_entrants = resid_entrants, resid_continuing = resid_continuing,
  n_entrants = sum(entrant), n_continuing = sum(!entrant), n_matched = mm$n_matched,
  hedonic = hed, all = hed_all, age = hed_age, matched = mm,
  n_models = length(unique(prices$model)), n_obs = nrow(prices),
  ga = list(dy = g_h$dy, share = g_h$share, dx = g_h$dx, dx_unadjusted = g_m$dx, dx_unitvalue = g_u$dx,
            contrib = g_h$contrib, residual = g_h$residual,
            contrib_unadjusted = g_m$contrib, residual_unadjusted = g_m$residual,
            contrib_unitvalue = g_u$contrib, residual_unitvalue = g_u$residual,
            it_contrib_hedonic = g_h$contrib[["IT"]], it_contrib_unadjusted = g_m$contrib[["IT"]],
            it_contrib_unitvalue = g_u$contrib[["IT"]],
            it_nominal_growth = g_h$it_nominal_growth, org_contrib_dgp = org_contrib_dgp),
  mc = list(reps = R,
            adj_range = q(mc[, "adj"]), matched_range = q(mc[, "matched"]),
            adj = st(mc[, "adj"]), all = st(mc[, "all"]), age = st(mc[, "age"]), matched = st(mc[, "matched"]),
            unit = st(mc[, "unit"]),
            gap = st(mc[, "adj"] - mc[, "matched"]),
            ci_cover_share = mean(mc[, "cover"]),
            adj_pctile = mean(mc[, "adj"] <= hed$adj_decline), matched_pctile = mean(mc[, "matched"] <= mm$matched_decline),
            all_pctile = mean(mc[, "all"] <= hed_all$adj_decline), unit_pctile = mean(mc[, "unit"] <= mm$unit_value_change),
            it_h = st(mc[, "it_h"]), it_m = st(mc[, "it_m"]), it_u = st(mc[, "it_u"]), it_gap = st(mc[, "it_h"] - mc[, "it_m"]),
            res_ent = st(mc[, "res_ent"]), res_cont = st(mc[, "res_cont"]), res_gap = st(mc[, "res_ent"] - mc[, "res_cont"])),
  mc_draws = mc)
saveRDS(res, "res_hedonic.rds")
cat(sprintf("04_hedonic_accounting.R: hedonic (entrants) %.4f [%.4f, %.4f], all-model %.4f, with age %.4f, matched %.4f, unit value %.4f; IT contribution %.5f / %.5f / %.5f; wrote res_hedonic.rds\n",
            hed$adj_decline, hed$ci[1], hed$ci[2], hed_all$adj_decline, hed_age$adj_decline, mm$matched_decline,
            mm$unit_value_change, g_h$contrib[["IT"]], g_m$contrib[["IT"]], g_u$contrib[["IT"]]))
