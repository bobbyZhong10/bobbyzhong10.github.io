# ------------------------------------------------------------------
# numbers_def.R -- the number registry of chapter 28.
#
# collect_numbers26(dir = ".") -> named list of finite numeric scalars, read from
#   meridian_results.rds and meridian_marketplace.rds (the inherited Vela block, keys legacy_*),
#   the constants of the inherited 01_dgp.R read from the lines that use them (the stored truth
#   holds the direct, overall and spillover effects but not the congestion effect or the two noise
#   SDs; G23 (c)), truth26.rds, res_level.rds, res_exposure.rds, res_switchback.rds, and the seeds
#   read from the set.seed() lines of 04 to 06.
# Nothing is estimated here and no random numbers are drawn: the list is a pure function of those
# files (Monte Carlo summaries are means, SDs and rates of the stored draws). 08_summary.R writes
# it to numbers.json; tests/test_numbers_fresh.R recomputes it.
#
# Key scheme: <block>_<object>_<field>, block in legacy (inherited Vela experiment, seed 1818),
# lvl (analysis level, seed 263001), exp (exposure mapping, seed 263011), sw (switchback, 263021).
#   *_est, *_se, *_lo, *_hi     estimate, standard error, 95% interval bounds (registered assignment)
#   *_covers, *_error_in_se     1 if the registered interval contains the truth; (est - truth) / se
#   *_truth_* / *_design_*      truth from the potential outcomes / value implied by the DGP parameters
#   *_dgp_*, *_seed, *_n_*      design facts
#   *_mc_<est>_<stat>           Monte Carlo over 1,000 redrawn assignments of the same population:
#                               mean, bias (mean - truth), sd, mean_se (mean of the estimated SEs),
#                               cover (share of 95% intervals containing the truth), bias_z (bias / its MC SE),
#                               se_to_sd (mean estimated SE / MC SD);
#                               each with *_mcse (G22): sd/sqrt(R) for means and biases,
#                               sqrt(c(1-c)/R) for a rate, delta method for an SD or a ratio of SDs
# USD amounts in dollars, delivery times in minutes.
# ------------------------------------------------------------------

collect_numbers26 <- function(dir = ".") {
  rd <- function(f) {
    p <- file.path(dir, f)
    if (!file.exists(p)) stop("collect_numbers26: ", f, " is missing (run 01 to 06 first)", call. = FALSE)
    readRDS(p)
  }
  code <- function(file, pattern) {
    src <- readLines(file.path(dir, file), warn = FALSE)
    hit <- Filter(length, regmatches(src, regexec(pattern, src)))
    if (length(hit) != 1L) stop("collect_numbers26: ", file, " has ", length(hit), " lines matching ", pattern, call. = FALSE)
    as.numeric(hit[[1]][-1])
  }
  out <- list()
  put <- function(k, v) {
    if (is.logical(v)) v <- as.numeric(v)
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v)) stop("collect_numbers26: ", k, " is not one finite number", call. = FALSE)
    if (!is.null(out[[k]])) stop("collect_numbers26: duplicate key ", k, call. = FALSE)
    out[[k]] <<- unname(as.numeric(v))
  }
  put_ci <- function(pre, ci, truth = NULL) {
    for (f in c("est", "se", "lo", "hi")) put(paste0(pre, "_", f), ci[[f]])
    if (!is.null(truth)) {
      put(paste0(pre, "_covers"), ci$lo <= truth && truth <= ci$hi)
      put(paste0(pre, "_error_in_se"), (ci$est - truth) / ci$se)
    }
  }
  z <- qnorm(0.975)
  put_mc <- function(pre, x, se, truth) {
    R <- length(x); m <- mean(x); s <- sd(x); hit <- abs(x - truth) <= z * se; cv <- mean(hit)
    put(paste0(pre, "_mean"), m); put(paste0(pre, "_mean_mcse"), s / sqrt(R))
    put(paste0(pre, "_bias"), m - truth); put(paste0(pre, "_bias_mcse"), s / sqrt(R))
    put(paste0(pre, "_bias_z"), (m - truth) / (s / sqrt(R)))
    put(paste0(pre, "_sd"), s); put(paste0(pre, "_sd_mcse"), sd((x - m)^2) / sqrt(R) / (2 * s))
    put(paste0(pre, "_mean_se"), mean(se)); put(paste0(pre, "_mean_se_mcse"), sd(se) / sqrt(R))
    put(paste0(pre, "_cover"), cv); put(paste0(pre, "_cover_mcse"), sqrt(cv * (1 - cv) / R))
    # mean estimated SE over the Monte Carlo SD (above 1: conservative), delta method on the paired draws
    ms <- mean(se); v <- mean((x - m)^2); rr <- ms / s
    put(paste0(pre, "_se_to_sd"), rr); put(paste0(pre, "_se_to_sd_mcse"), rr * sd((se - ms) / ms - 0.5 * ((x - m)^2 - v) / v) / sqrt(R))
  }
  put_sd_ratio <- function(key, a, b) {      # SD(a) / SD(b) on the same draws, delta method
    R <- length(a); ea <- (a - mean(a))^2; eb <- (b - mean(b))^2; va <- mean(ea); vb <- mean(eb)
    r <- sd(a) / sd(b)
    put(key, r); put(paste0(key, "_mcse"), r * sd(ea / va - eb / vb) / (2 * sqrt(R)))
  }

  ## ---- inherited Vela block (01 to 03, seed 1818; files untouched) --------------------------
  R0 <- rd("meridian_results.rds"); D0 <- rd("meridian_marketplace.rds"); tab <- R0$table
  stopifnot(identical(tab$design, c("individual", "market-period cluster", "switchback")))
  put("legacy_seed", code("01_dgp.R", "^set\\.seed\\(([0-9]+)\\)$"))
  mtn <- code("01_dgp.R", "^M <- ([0-9]+); Tm <- ([0-9]+); n <- ([0-9]+)$")
  put("legacy_n_markets", mtn[1]); put("legacy_n_periods", mtn[2]); put("legacy_n_per_cell", mtn[3])
  put("legacy_n_cells", mtn[1] * mtn[2]); put("legacy_n_obs", nrow(D0$individual))
  dc <- code("01_dgp.R", "^direct <- ([0-9.]+); congestion <- (-[0-9.]+)$")
  put("legacy_dgp_direct", dc[1]); put("legacy_dgp_congestion", dc[2])
  fe <- code("01_dgp.R", "^market_fe <- rnorm\\(M, sd=([0-9.]+)\\); time_fe <- rnorm\\(Tm, sd=([0-9.]+)\\)$")
  put("legacy_dgp_sd_market", fe[1]); put("legacy_dgp_sd_time", fe[2])
  put("legacy_dgp_sd_shock", code("01_dgp.R", "^market_time_shock <- matrix\\(rnorm\\(M\\*Tm, sd=([0-9.]+)\\), M, Tm\\)$"))
  put("legacy_dgp_sd_noise", code("01_dgp.R", "^ +rnorm\\(nrow\\(dat\\), sd=([0-9.]+)\\)$"))
  # G23 (c): the recomputed constants round to the printed values (-0.060, 0.12, 0.45)
  stopifnot(round(out$legacy_dgp_congestion, 3) == -0.060, round(out$legacy_dgp_sd_shock, 2) == 0.12, round(out$legacy_dgp_sd_noise, 2) == 0.45)
  lab <- c("individual", "cluster", "switchback")
  for (i in 1:3) put_ci(paste0("legacy_", lab[i]), list(est = tab$estimate[i], se = tab$se[i], lo = tab$estimate[i] - z * tab$se[i],
                                                         hi = tab$estimate[i] + z * tab$se[i]))
  put("legacy_truth_direct", R0$truth[["direct"]]); put("legacy_truth_overall", R0$truth[["overall"]])
  put("legacy_truth_spillover", R0$truth[["spillover"]])
  stopifnot(abs(out$legacy_truth_overall - (out$legacy_dgp_direct + out$legacy_dgp_congestion)) < 1e-12)
  icc <- out$legacy_dgp_sd_shock^2 / (out$legacy_dgp_sd_shock^2 + out$legacy_dgp_sd_noise^2)
  put("legacy_icc", icc); put("legacy_design_effect", 1 + (out$legacy_n_per_cell - 1) * icc)   # = design_effect(80, icc), int_fns.R
  put("legacy_sqrt_design_effect", sqrt(out$legacy_design_effect))
  stopifnot(round(icc, 3) == 0.066, round(out$legacy_design_effect, 1) == 6.2, round(out$legacy_sqrt_design_effect, 1) == 2.5)
  put("legacy_ratio_se_cluster_to_individual", tab$se[2] / tab$se[1]); put("legacy_ratio_se_switchback_to_individual", tab$se[3] / tab$se[1])
  for (i in 1:3) {
    put(paste0("legacy_", lab[i], "_minus_overall"), tab$estimate[i] - R0$truth[["overall"]])
    put(paste0("legacy_", lab[i], "_minus_overall_in_se"), (tab$estimate[i] - R0$truth[["overall"]]) / tab$se[i])
  }
  put("legacy_individual_minus_direct_in_se", (tab$estimate[1] - R0$truth[["direct"]]) / tab$se[1])

  ## ---- block level (04, seed 263001) ----------------------------------------------------------
  tr <- rd("truth26.rds"); lv <- rd("res_level.rds"); TL <- tr$level; PL <- TL$par
  put("lvl_seed", code("04_analysis_level.R", "^set\\.seed\\(([0-9]+)\\) +# block level: population"))
  put("lvl_mc_seed", code("04_analysis_level.R", "^set\\.seed\\(([0-9]+)\\) +# block level: Monte Carlo"))
  put("lvl_n_markets", lv$n$markets); put("lvl_n_per_market", lv$n$per_market); put("lvl_n_restaurants", lv$n$restaurants)
  put("lvl_n_featured", lv$n$featured); put("lvl_n_markets_sat", lv$n$markets_sat); put("lvl_sbar", PL$sbar); put("lvl_R_mc", lv$mc$R)
  put("lvl_dgp_loyal_mean_usd", PL$loyal_mean_usd); put("lvl_dgp_loyal_sdlog", PL$loyal_sdlog)
  put("lvl_dgp_pool_mean_usd", PL$pool_mean_usd); put("lvl_dgp_pool_per_restaurant_usd", PL$pool_mean_usd / PL$n_per_market)
  put("lvl_dgp_pool_sdlog", PL$pool_sdlog); put("lvl_dgp_week_sdlog", PL$week_sdlog); put("lvl_dgp_pool_week_sdlog", PL$pool_week_sdlog)
  put("lvl_dgp_feature_mult", PL$feature_mult); put("lvl_dgp_expansion", PL$expansion)
  put("lvl_pi_d1s", lv$pi[["d1s0.5"]]); put("lvl_pi_d0s", lv$pi[["d0s0.5"]]); put("lvl_pi_d00", lv$pi[["d0s0"]])
  put("lvl_truth_firm", tr$firm); put("lvl_truth_mkt", tr$mkt); put("lvl_truth_spill", TL$spill); put("lvl_truth_total", TL$total)
  put("lvl_truth_gap", TL$gap); put("lvl_truth_share_stolen", TL$share_stolen); put("lvl_truth_ratio_firm_to_mkt", TL$ratio_firm_to_mkt)
  put("lvl_truth_mean_pool_per_restaurant", TL$mean_pool_per_restaurant); put("lvl_truth_mean_loyal", TL$mean_loyal)
  put("lvl_truth_mean_y_d00", TL$mean_y_d00)
  put("lvl_design_firm", TL$design_firm); put("lvl_design_mkt", TL$design_mkt); put("lvl_design_spill", TL$design_spill)
  put("lvl_design_gap", TL$design_firm - TL$design_mkt)
  truths_l <- c(firm = tr$firm, mkt = tr$mkt, total = TL$total, spill = TL$spill, gap = TL$gap, firm_raw = tr$firm, mkt_raw = tr$mkt)
  for (k in names(truths_l)) put_ci(paste0("lvl_", k), lv$est[[k]], truths_l[[k]])
  put("lvl_ratio_firm_to_mkt_est", lv$est$firm$est / lv$est$mkt$est)
  put("lvl_ratio_se_mkt_raw_to_gain", lv$est$mkt_raw$se / lv$est$mkt$se); put("lvl_ratio_se_firm_raw_to_gain", lv$est$firm_raw$se / lv$est$firm$se)
  put("lvl_icc_gain", lv$icc[["gain"]]); put("lvl_icc_raw", lv$icc[["raw"]]); put("lvl_de_gain", lv$de[["gain"]]); put("lvl_de_raw", lv$de[["raw"]])
  put("lvl_market_total_maxreldiff", lv$market_total_check)
  L <- lv$mc$draws
  for (k in names(truths_l)) put_mc(paste0("lvl_mc_", k), L[, k], L[, paste0(k, "_se")], truths_l[[k]])
  put_sd_ratio("lvl_mc_ratio_sd_mkt_raw_to_gain", L[, "mkt_raw"], L[, "mkt"])

  ## ---- block exposure (05, seed 263011, redraws 263100 + r) -------------------------------------
  ex <- rd("res_exposure.rds"); TE <- tr$exposure; PE <- TE$par
  put("exp_seed", code("05_exposure_ht.R", "^set\\.seed\\(([0-9]+)\\) +# block exposure: population"))
  put("exp_redraw_seed_base", code("05_exposure_ht.R", "redraw_seed_base = ([0-9]+)L\\)$"))
  stopifnot(out$exp_redraw_seed_base == ex$mc$seed_base)
  put("exp_R_mc", ex$mc$R)
  put("exp_n_restaurants", ex$n$restaurants); put("exp_n_cells", ex$n$cells); put("exp_n_markets", ex$n$markets)
  put("exp_n_cuisines", PE$n_cuisines); put("exp_n_featured", ex$n$featured); put("exp_n_cells_single", ex$n$cells_single)
  put("exp_n_zero", ex$prob$n_zero); put("exp_share_zero", ex$prob$share_zero); put("exp_n_used_spill", TE$n_used_spill)
  put("exp_max_cell_size", ex$prob$max_cell_size)
  put("exp_dgp_p", PE$p); put("exp_dgp_boost", PE$boost); put("exp_dgp_displace", PE$displace); put("exp_dgp_base_usd", PE$base_usd)
  put("exp_dgp_size_elasticity", PE$size_elasticity); put("exp_dgp_sdlog_rest", PE$sdlog_rest); put("exp_dgp_week_sdlog", PE$week_sdlog)
  for (k in names(ex$prob$min_pi_used)) { put(paste0("exp_pi_min_", k), ex$prob$min_pi_used[[k]]); put(paste0("exp_pi_max_", k), ex$prob$max_pi_used[[k]]) }
  put("exp_max_weight_d0g0", ex$prob$max_weight_d0g0); put("exp_share_spill_pi00_below_05", ex$prob$share_spill_pi00_below_05)
  put("exp_prob_max_z", ex$prob$max_z)
  put("exp_mean_y_d0g0_w_exposed", ex$prob$mean_y_d0g0_w_exposed); put("exp_mean_y_d0g0_w_unexposed", ex$prob$mean_y_d0g0_w_unexposed)
  put("exp_truth_mean_y_d0g0", TE$mean_y_d0g0); put("exp_truth_mean_y_d0g0_used", TE$mean_y_d0g0_used)
  X <- ex$mc$draws
  for (cn in c("spill", "direct")) {
    C <- ex$contrast[[cn]]; t0 <- C$truth; pre <- if (cn == "spill") "sp_" else "di_"
    put(paste0("exp_truth_", cn), t0); put(paste0("exp_", cn, "_n_units"), C$n_units)
    put(paste0("exp_", cn, "_n_e1"), C$n1); put(paste0("exp_", cn, "_n_e0"), C$n0)
    put(paste0("exp_", cn, "_n_pairs"), C$n_pairs); put(paste0("exp_", cn, "_n_pair_terms"), C$n_pair_terms)
    put(paste0("exp_", cn, "_n_pair_terms_zero"), C$n_pair_terms_zero)
    for (m in c("ht", "ht_change", "naive", "naive_change")) put_ci(paste0("exp_", cn, "_", m), C[[m]], t0)
    for (m in c("ht", "ht_change")) {
      sdd <- C$design[[paste0(m, "_sd")]]; sex <- C$design[[paste0(m, "_se_expected")]]
      put(paste0("exp_", cn, "_", m, "_sd_design"), sdd); put(paste0("exp_", cn, "_", m, "_se_expected"), sex)
      put(paste0("exp_", cn, "_", m, "_ratio_se_expected_to_sd"), sex / sdd)
    }
    mm <- c(ht = "ht", ht_change = "htc", naive = "nv", naive_change = "nvc")
    for (m in names(mm)) put_mc(paste0("exp_mc_", cn, "_", m), X[, paste0(pre, mm[[m]])], X[, paste0(pre, mm[[m]], "_se")], t0)
    put_sd_ratio(paste0("exp_mc_", cn, "_ratio_sd_ht_to_ht_change"), X[, paste0(pre, "ht")], X[, paste0(pre, "htc")])
  }
  put("exp_truth_spill_rel_to_mean", TE$spill / TE$mean_y_d0g0_used); put("exp_truth_direct_rel_to_mean", TE$direct / TE$mean_y_d0g0)

  ## ---- block switchback (06, seed 263021) -----------------------------------------------------
  sw <- rd("res_switchback.rds"); TS <- tr$switchback; PS <- TS$par
  put("sw_seed", code("06_switchback_carryover.R", "^set\\.seed\\(([0-9]+)\\) +# block switchback: population"))
  put("sw_mc_seed", code("06_switchback_carryover.R", "^set\\.seed\\(([0-9]+)\\) +# block switchback: Monte Carlo"))
  put("sw_R_mc", sw$mc$R)
  put("sw_n_markets", sw$n$markets); put("sw_n_periods", sw$n$periods); put("sw_n_periods_used", sw$n$periods_used)
  put("sw_block", sw$n$block); put("sw_kappa", TS$kappa); put("sw_n_cells", sw$drop$n_cells); put("sw_n_dropped", sw$drop$n_dropped)
  put("sw_n_kept", sw$drop$n_cells - sw$drop$n_dropped)
  put("sw_drop_share", sw$drop$share); put("sw_drop_share_expected", sw$drop$expected_share); put("sw_n_switches", sw$n$switches)
  put("sw_dgp_base_min", PS$base_min); put("sw_dgp_market_sd", PS$market_sd); put("sw_dgp_period_sd", PS$period_sd)
  put("sw_dgp_direct", PS$direct); put("sw_dgp_direct_sd", PS$direct_sd); put("sw_dgp_carryover", PS$carryover)
  put("sw_dgp_noise_sd", PS$noise_sd); put("sw_dgp_noise_rho", PS$noise_rho); put("sw_dgp_week_period_sd", PS$week_period_sd)
  put("sw_truth_tau", TS$tau); put("sw_truth_beta_mean", TS$beta_mean); put("sw_truth_mean_y_l0d0", TS$mean_y_l0d0)
  for (m in c("naive", "washout", "lag", "ht")) put_ci(paste0("sw_", m), sw$est[[m]], TS$tau)
  put("sw_ratio_se_washout_to_naive", sw$est$washout$se / sw$est$naive$se)
  put("sw_ratio_se_ht_to_washout", sw$est$ht$se / sw$est$washout$se)
  S <- sw$mc$draws
  for (m in c("naive", "washout", "lag", "ht")) put_mc(paste0("sw_mc_", m), S[, m], S[, paste0(m, "_se")], TS$tau)
  put_sd_ratio("sw_mc_ratio_sd_washout_to_naive", S[, "washout"], S[, "naive"])
  put_sd_ratio("sw_mc_ratio_sd_ht_to_washout", S[, "ht"], S[, "washout"])
  put_sd_ratio("sw_mc_ratio_sd_lag_to_washout", S[, "lag"], S[, "washout"])
  put("sw_mc_drop_share_mean", mean(S[, "drop"])); put("sw_mc_drop_share_mean_mcse", sd(S[, "drop"]) / sqrt(nrow(S)))
  put("sw_mc_max_abs_lag_minus_washout", max(abs(S[, "lag"] - S[, "washout"])))
  out
}
