# =====================================================================
# 28_interference_marketplace_experiments / 04_analysis_level.R
# Block "level" (seed 263001): firm-level against market-level analysis of one experiment, and
# business stealing built into the market structure (chapter 18, section 2.1, points here).
#
# Vela features restaurants on its home page. 100 markets of 40 restaurants. A restaurant's weekly
# GMV (USD) is a loyal part plus a share of the market's browsing pool:
#   Y_i(d, s) = L_i w_i + (B_c psi_c / 40) (1 + delta s) r(d, s),
#   r(1, s) = e / (1 - s + s e),   r(0, s) = 1 / (1 - s + s e),
# d = 1 when the restaurant is featured, s the market's featured share (saturation), e = 1.6 the
# browsing attention of a featured restaurant relative to a non-featured one, delta = 0.20 the
# growth of the pool when every restaurant is featured. With exactly 40 s restaurants featured the
# r's sum to 40, so the market's total weekly GMV is sum_i L_i w_i + B_c psi_c (1 + delta s) whoever
# is featured: featuring moves sales between restaurants of the same market (business stealing),
# and only delta changes the market total. The exposure mapping (own d, market saturation s) is
# exact, and interference stops at the market boundary (partial interference).
# Pre-period week (nobody featured): x_i = L_i w'_i + B_c psi'_c / 40, fixed before assignment.
#
# Design: two-stage. Complete randomization of 50 of the 100 markets to saturation 0.5 and 50 to 0;
# inside a 0.5 market, exactly 20 of 40 restaurants featured. Exposure probabilities 0.25, 0.25 and
# 0.5 for (featured, 0.5), (not featured, 0.5), (not featured, 0), the same for every restaurant.
#
# Estimands (finite population: the 4,000 restaurants and their potential outcomes are fixed):
#   tau_firm = mean_i [Y_i(1, 0.5) - Y_i(0, 0.5)]                    firm-level (direct) effect
#   tau_mkt  = mean_i [0.5 Y_i(1, 0.5) + 0.5 Y_i(0, 0.5) - Y_i(0, 0)] / 0.5
#              change in a market's weekly GMV per featured restaurant, saturation 0.5 against 0
#   spill    = mean_i [Y_i(0, 0.5) - Y_i(0, 0)]   (effect on non-featured restaurants)
#   total    = mean_i [Y_i(1, 0.5) - Y_i(0, 0)]
#   identity tau_mkt = tau_firm + spill / 0.5, so tau_firm - tau_mkt = -spill / 0.5
# Estimators (outcome: gain = Y - x; x is fixed, so each stays design-unbiased): firm = mean over
# the 0.5 markets of (featured mean - non-featured mean); total, spill = mean over the 0.5 markets
# of the featured (non-featured) mean minus the mean of the 0-market means; mkt = (mean of the
# 0.5-market means - mean of the 0-market means) / 0.5; gap = firm - mkt (= -spill / 0.5 exactly).
# Standard errors from the market-level means (Neyman form, no finite-population correction:
# conservative): firm sd(Delta_c) / sqrt(50); the others sqrt(var_a / 50 + var_b / 50), divided by
# 0.5 for mkt and gap. firm_raw and mkt_raw use Y instead of the gain (the cost in precision of
# not using the pre-period week). The firm, total and spillover estimators equal differences of
# two-stage Horvitz-Thompson means (ht_exposure with rule "saturation"): checked and stored.
# Monte Carlo: 1,000 redraws of the two-stage assignment of the same population (stream 263002).
#
# Writes:
#   vela_level.rds   $units (restaurant_id, market, x_usd, y_d1s, y_d0s, y_d00 (potential outcomes),
#                    d, sat, exposure, y_usd for the registered assignment), $markets (pool_usd,
#                    pool_week_post, pool_week_pre), $par, $design (without the market vector)
#   res_level.rds    $est (firm, mkt, total, spill, gap, firm_raw, mkt_raw: list(est, se, lo, hi)),
#                    $ht (firm, total, spill by ht_exposure), $pi, $pi_rows_equal, $icc and $de
#                    (gain and raw, market clusters of 40), $market_total_check, $n,
#                    $mc (R, draws: one row per redraw)
#   truth26.rds      $firm, $mkt and $level (firm, mkt, spill, total, gap, share_stolen, ratio,
#                    design values, par); written afresh here, 05 and 06 add $exposure, $switchback
# Seeds: set.seed(263001) for the population and the registered assignment; set.seed(263002) for
# the Monte Carlo stream (new; the chapter's inherited seed is 1818).
# Run from this directory:  Rscript 04_analysis_level.R   (a few seconds)
# =====================================================================
source("int_fns.R")

LEVEL_PAR <- list(n_markets = 100L, n_per_market = 40L, sbar = 0.5, n_markets_sat = 50L,
                  loyal_mean_usd = 2500, loyal_sdlog = 0.6, pool_mean_usd = 60000, pool_sdlog = 0.25,
                  week_sdlog = 0.15, pool_week_sdlog = 0.05, feature_mult = 1.6, expansion = 0.20, R_mc = 1000L)

sim_level_pop <- function(P) {
  M <- P$n_markets; n <- P$n_per_market; N <- M * n
  market <- rep(seq_len(M), each = n)
  lnorm1 <- function(k, sdlog) exp(rnorm(k, 0, sdlog) - sdlog^2 / 2)             # mean-one lognormal factor
  L <- P$loyal_mean_usd * lnorm1(N, P$loyal_sdlog)
  B <- P$pool_mean_usd * lnorm1(M, P$pool_sdlog)
  w_post <- lnorm1(N, P$week_sdlog); w_pre <- lnorm1(N, P$week_sdlog)
  psi_post <- lnorm1(M, P$pool_week_sdlog); psi_pre <- lnorm1(M, P$pool_week_sdlog)
  e <- P$feature_mult; Dn <- function(s) 1 - s + s * e
  pool <- function(s) B[market] * psi_post[market] * (1 + P$expansion * s) / n
  s <- P$sbar
  units <- data.frame(restaurant_id = sprintf("R%04d", seq_len(N)), market = market,
                      x_usd = L * w_pre + B[market] * psi_pre[market] / n,
                      y_d1s = L * w_post + pool(s) * e / Dn(s), y_d0s = L * w_post + pool(s) / Dn(s),
                      y_d00 = L * w_post + pool(0))
  list(units = units, loyal = L * w_post,
       markets = data.frame(market = seq_len(M), pool_usd = B, pool_week_post = psi_post, pool_week_pre = psi_pre))
}

observe <- function(U, d) {
  s <- ave(d, U$market, FUN = mean)
  ifelse(s > 0, ifelse(d == 1, U$y_d1s, U$y_d0s), U$y_d00)
}

ci <- function(est, se) list(est = est, se = se, lo = est - qnorm(0.975) * se, hi = est + qnorm(0.975) * se)

est_level <- function(U, d, sbar) {
  y <- observe(U, d); s <- ave(d, U$market, FUN = mean)
  out <- list()
  for (v in c("gain", "raw")) {
    z <- if (v == "gain") y - U$x_usd else y
    ms <- sort(unique(U$market[s > 0])); m0 <- sort(unique(U$market[s == 0]))
    Tc <- tapply(z[d == 1], U$market[d == 1], mean)[as.character(ms)]
    Uc <- tapply(z[d == 0 & s > 0], U$market[d == 0 & s > 0], mean)[as.character(ms)]
    Ac <- tapply(z, U$market, mean); As <- Ac[as.character(ms)]; A0 <- Ac[as.character(m0)]
    n1 <- length(ms); n0 <- length(m0)
    firm <- ci(mean(Tc - Uc), sd(Tc - Uc) / sqrt(n1))
    mkt <- ci((mean(As) - mean(A0)) / sbar, sqrt(var(As) / n1 + var(A0) / n0) / sbar)
    if (v == "gain") {
      total <- ci(mean(Tc) - mean(A0), sqrt(var(Tc) / n1 + var(A0) / n0))
      spill <- ci(mean(Uc) - mean(A0), sqrt(var(Uc) / n1 + var(A0) / n0))
      gap <- ci(firm$est - mkt$est, spill$se / sbar)
      out <- c(out, list(firm = firm, mkt = mkt, total = total, spill = spill, gap = gap))
    } else out <- c(out, list(firm_raw = firm, mkt_raw = mkt))
  }
  out
}

## ---- population and the registered assignment ------------------------------------------------
set.seed(263001)   # block level: population, then the registered assignment
P <- LEVEL_PAR
pop <- sim_level_pop(P); U <- pop$units; N <- nrow(U); sbar <- P$sbar
design <- list(type = "two_stage", market = U$market, sat = c(sbar, 0), n_markets = c(P$n_markets_sat, P$n_markets - P$n_markets_sat))
d <- draw_assignment(design)
U$d <- d; U$sat <- ave(d, U$market, FUN = mean); U$exposure <- as.character(exposure_map(d, U$market, "saturation"))
U$y_usd <- observe(U, d)
stopifnot(sum(U$sat > 0) == P$n_markets_sat * P$n_per_market, all(U$sat %in% c(0, sbar)))

## ---- truths from the potential outcomes ------------------------------------------------------
t_firm <- mean(U$y_d1s - U$y_d0s)
t_mkt <- mean(sbar * U$y_d1s + (1 - sbar) * U$y_d0s - U$y_d00) / sbar
t_spill <- mean(U$y_d0s - U$y_d00); t_total <- mean(U$y_d1s - U$y_d00)
e <- P$feature_mult; D5 <- 1 - sbar + sbar * e
pool_pr <- P$pool_mean_usd / P$n_per_market
truth_level <- list(firm = t_firm, mkt = t_mkt, spill = t_spill, total = t_total, gap = t_firm - t_mkt,
                    share_stolen = (t_firm - t_mkt) / t_firm, ratio_firm_to_mkt = t_firm / t_mkt,
                    design_firm = pool_pr * (1 + P$expansion * sbar) * (e - 1) / D5, design_mkt = pool_pr * P$expansion,
                    design_spill = pool_pr * ((1 + P$expansion * sbar) / D5 - 1),
                    mean_pool_per_restaurant = mean(pop$markets$pool_usd * pop$markets$pool_week_post) / P$n_per_market,
                    mean_loyal = mean(pop$loyal), mean_y_d00 = mean(U$y_d00), par = P)

## ---- estimates on the registered assignment --------------------------------------------------
est <- est_level(U, d, sbar)
pi <- exposure_prob(design, "saturation")
pi_rows_equal <- all(abs(sweep(pi, 2, pi[1, ])) < 1e-12)
gain <- U$y_usd - U$x_usd; ex <- factor(U$exposure, levels = colnames(pi))
# each contrast as a difference of two-stage HT means over all 4,000 restaurants, e.g. firm =
# (1/N) sum_i [1{E_i = d1s0.5} g_i / 0.25 - 1{E_i = d0s0.5} g_i / 0.25]; with 1,000 restaurants in each of
# these two conditions this is the featured mean minus the non-featured mean of the 0.5 markets
ht <- list(firm = ht_exposure(gain, ex, pi, "d1s0.5", "d0s0.5")$est, total = ht_exposure(gain, ex, pi, "d1s0.5", "d0s0")$est,
           spill = ht_exposure(gain, ex, pi, "d0s0.5", "d0s0")$est)
# intracluster correlation of the outcome without any featuring (potential outcome Y_i(0, 0), and its
# change from the pre-period week) across the 100 markets, and the design effect of a market mean of
# 40 restaurants: the variance cost of comparing markets rather than restaurants
icc <- c(gain = icc_anova(U$y_d00 - U$x_usd, U$market), raw = icc_anova(U$y_d00, U$market))
de <- c(gain = design_effect(P$n_per_market, icc[["gain"]]), raw = design_effect(P$n_per_market, icc[["raw"]]))
# structural business stealing: market totals at saturation 0.5 under the registered featured set and
# under its complement inside each 0.5 market
d_comp <- ifelse(U$sat > 0, 1 - d, 0)
tot_a <- tapply(observe(U, d), U$market, sum); tot_b <- tapply(observe(U, d_comp), U$market, sum)
market_total_check <- max(abs(tot_a - tot_b) / tot_a)

## ---- Monte Carlo over redrawn assignments ----------------------------------------------------
set.seed(263002)   # block level: Monte Carlo stream (1,000 redraws in sequence)
cols <- c("firm", "mkt", "total", "spill", "gap", "firm_raw", "mkt_raw")
draws <- matrix(NA_real_, P$R_mc, 2 * length(cols), dimnames = list(NULL, c(rbind(cols, paste0(cols, "_se")))))
for (r in seq_len(P$R_mc)) {
  er <- est_level(U, draw_assignment(design), sbar)
  draws[r, ] <- c(rbind(vapply(er[cols], `[[`, 0, "est"), vapply(er[cols], `[[`, 0, "se")))
}

## ---- save ------------------------------------------------------------------------------------
des_save <- design; des_save$market <- NULL
saveRDS(list(units = U, markets = pop$markets, par = P, design = des_save), "vela_level.rds")
saveRDS(list(est = est, ht = ht, pi = pi[1, ], pi_rows_equal = pi_rows_equal, icc = icc, de = de,
             market_total_check = market_total_check,
             n = list(markets = P$n_markets, per_market = P$n_per_market, restaurants = N, featured = sum(d),
                      markets_sat = P$n_markets_sat),
             mc = list(R = P$R_mc, draws = draws)), "res_level.rds")
saveRDS(list(firm = t_firm, mkt = t_mkt, level = truth_level), "truth26.rds")

f0 <- function(v) sprintf("%.1f", v)
cat(sprintf("block level: %d markets x %d restaurants, %d featured | truths firm %s mkt %s gap %s spill %s\n",
            P$n_markets, P$n_per_market, sum(d), f0(t_firm), f0(t_mkt), f0(t_firm - t_mkt), f0(t_spill)))
for (k in c("firm", "mkt", "gap", "spill", "total", "firm_raw", "mkt_raw"))
  cat(sprintf("  %-9s %8s (se %6s) [%s, %s]\n", k, f0(est[[k]]$est), f0(est[[k]]$se), f0(est[[k]]$lo), f0(est[[k]]$hi)))
cat(sprintf("  MC (R = %d): firm mean %s sd %s cover %.3f | mkt mean %s sd %s cover %.3f | icc gain %.4f raw %.4f\n", P$R_mc,
            f0(mean(draws[, "firm"])), f0(sd(draws[, "firm"])), mean(abs(draws[, "firm"] - t_firm) <= qnorm(0.975) * draws[, "firm_se"]),
            f0(mean(draws[, "mkt"])), f0(sd(draws[, "mkt"])), mean(abs(draws[, "mkt"] - t_mkt) <= qnorm(0.975) * draws[, "mkt_se"]),
            icc[["gain"]], icc[["raw"]]))
