# ------------------------------------------------------------------
# numbers_def.R -- collect_numbers36(dir = "."): every quotable number of chapter 5 as a
# flat named list of finite numeric scalars (the chapter's summary script, written in Task 12, passes it to
# chapter_kit.R's write_numbers_json).
#
# Reads res_f0.rds, res_task.rds and res_hierarchy.rds in `dir` (written by 01_theory.R). Task 12 adds
# further prefixes for blocks F1 to F3 below the marked line.
#
# Name scheme: <prefix>_<block or object>_<field>. Prefixes: f0 (hand block F0), f4 (block F4, task model),
# f5 (block F5, knowledge hierarchy). Conventions:
#   amounts      thousand USD unless the key ends in _musd (million USD). Exception: the f0_delegation_* amounts
#                (b_small, b_large, b_del, b_informative) are in million USD and the f0_delegation_loss_* values
#                in million USD squared, although those keys lack the _musd suffix (names kept, fix round 1)
#   thr          range thresholds found by root-finding in 01_theory.R (fix round 1; f0_thr_*, f4_thr_*)
#   p            decimal point in a parameter value inside a key (I0p40 is I = 0.40)
#   flags        0/1 numbers (f0_delegation_delegate_small_bias, ...)
#   ownership    holdup keys use none, B, S, fb for the structures written non, B, S, fb in the text
#   symbols      the text's symbols for the code names are in notation_additions.md 5.15, row E17
# A non-finite value or a duplicate key is an error (put() stops).
# ------------------------------------------------------------------
collect_numbers36 <- function(dir = ".") {
  rd <- function(f) {
    p <- file.path(dir, f)
    if (!file.exists(p)) stop(f, " is missing: run 01_theory.R first")
    readRDS(p)
  }
  f0 <- rd("res_f0.rds"); tk <- rd("res_task.rds"); kh <- rd("res_hierarchy.rds")

  nums <- list()
  put <- function(name, value) {
    if (name %in% names(nums)) stop("collect_numbers36: duplicate key ", name)
    value <- as.numeric(value)
    if (length(value) != 1L) stop("collect_numbers36: ", name, " is not a scalar")
    if (!is.finite(value)) stop("collect_numbers36: ", name, " is not finite (", value, ")")
    nums[[name]] <<- value
    invisible(NULL)
  }
  pid <- function(x) gsub("\\.", "p", formatC(x, format = "f", digits = 2))
  P <- f0$params

  ## ---- f0: 3.1 shares (Theorem 1) ----------------------------------------------------------
  put("f0_shares_a_K", P$shares$a_K)
  put("f0_shares_kl_lo", P$shares$kl_lo); put("f0_shares_kl_hi", P$shares$kl_hi)
  put("f0_shares_sigma_lo", P$shares$sigma_lo); put("f0_shares_sigma_hi", P$shares$sigma_hi)
  for (k in names(f0$shares)) put(paste0("f0_shares_", k), f0$shares[[k]])

  ## ---- f0: 3.2 growth accounting (Theorem 3) -----------------------------------------------
  G <- P$growth
  put("f0_growth_M", G$M); put("f0_growth_e_org", G$e_org); put("f0_growth_g_org", G$g_org)
  for (j in names(G$s)) { put(paste0("f0_growth_s_", j), G$s[[j]]); put(paste0("f0_growth_dx_", j), G$dx[[j]]) }
  for (k in names(f0$growth)) put(paste0("f0_growth_", k), f0$growth[[k]])

  ## ---- f0: 3.3 task-model threshold example (Theorem 4) -------------------------------------
  for (k in names(f0$task)) put(paste0("f0_task_", k), f0$task[[k]])
  put("f0_task_dY", f0$task$Y1 - f0$task$Y0); put("f0_task_dw", f0$task$w1 - f0$task$w0)

  ## ---- f0: 4.1 hold-up (Theorem 5) -----------------------------------------------------------
  H <- f0$holdup; HP <- P$holdup
  put("f0_holdup_mu_none", HP$mu[["none"]]); put("f0_holdup_mu_own", HP$mu[["own"]]); put("f0_holdup_mu_both", HP$mu[["both"]])
  put("f0_holdup_x_base", HP$x_base[["B"]]); put("f0_holdup_x_imp_hi", HP$x_B_imp[["B"]]); put("f0_holdup_x_imp_lo", HP$x_B_imp[["S"]])
  lab <- c(none = "none", B = "B", S = "S", first_best = "fb")
  for (o in names(lab)) {
    put(paste0("f0_holdup_e_B_", lab[[o]]), H$e_B[[o]]); put(paste0("f0_holdup_e_S_", lab[[o]]), H$e_S[[o]])
    put(paste0("f0_holdup_W_", lab[[o]]), H$surplus[[o]])
    put(paste0("f0_holdup_Bimp_W_", lab[[o]]), H$B_important$surplus[[o]])
    put(paste0("f0_holdup_Simp_W_", lab[[o]]), H$S_important$surplus[[o]])
  }
  put("f0_holdup_ratio_threshold", H$ratio_threshold)
  put("f0_holdup_best_is_none_base", as.integer(H$best_owner_base == "none"))
  put("f0_holdup_best_is_B_when_B_important", as.integer(H$best_owner_B_important == "B"))
  put("f0_holdup_best_is_S_when_S_important", as.integer(H$best_owner_S_important == "S"))

  ## ---- f0: 4.2 relational contract (Theorem 6) ----------------------------------------------
  R <- f0$relational; RP <- P$relational
  put("f0_relational_QL", RP$QL); put("f0_relational_QH", RP$QL + RP$dQ)
  put("f0_relational_PL", RP$PL); put("f0_relational_PH", RP$PL + RP$dP); put("f0_relational_bonus", RP$bonus)
  for (k in c("a_rel", "S_rel", "S_SO", "S_SE", "gain", "T_int", "T_mkt", "delta_min_integrated", "delta_min_market"))
    put(paste0("f0_relational_", k), R[[k]])

  ## ---- f0: 4.3 multitask (Theorem 7) --------------------------------------------------------
  Mt <- f0$multitask; MP <- P$multitask
  put("f0_multitask_A", MP$A); put("f0_multitask_C12", MP$C[1, 2]); put("f0_multitask_Sigma11", MP$Sigma11)
  put("f0_multitask_Sigma22_lo", MP$Sigma22_lo); put("f0_multitask_Sigma22_hi", MP$Sigma22_hi)
  for (k in c("rates_low", "rates_high", "rates_sep_low", "rates_sep_high", "effort_low", "effort_high")) {
    put(paste0("f0_multitask_", k, "_1"), Mt[[k]][1]); put(paste0("f0_multitask_", k, "_2"), Mt[[k]][2])
  }
  put("f0_multitask_single_task", Mt$single_task)

  ## ---- f0: 4.3 delegation (Theorem 8) -------------------------------------------------------
  D <- f0$delegation
  for (k in names(D)) put(paste0("f0_delegation_", k), D[[k]])

  ## ---- f0: 4.4 span of control (Theorem 9, hand version) -------------------------------------
  for (k in names(f0$span)) put(paste0("f0_span_", k), f0$span[[k]])

  ## ---- f0: 4.5 training (Theorem 10) --------------------------------------------------------
  TP <- P$training
  put("f0_training_y1", TP$y1); put("f0_training_c2", TP$c2); put("f0_training_p_sep", TP$p_sep)
  put("f0_training_beta", TP$beta); put("f0_training_phi_compressed", TP$phi_compressed)
  for (k in names(f0$training)) put(paste0("f0_training_", k), f0$training[[k]])

  ## ---- f0: model cards ---------------------------------------------------------------------
  GP <- P$gpt
  put("f0_gpt_kappa", GP$kappa); put("f0_gpt_theta", GP$theta_G)
  for (k in names(f0$gpt)) put(paste0("f0_gpt_", k), f0$gpt[[k]])
  MB <- P$make_or_buy
  put("f0_make_or_buy_m0", MB$m0); put("f0_make_or_buy_m1", MB$m1); put("f0_make_or_buy_h0", MB$h0)
  put("f0_make_or_buy_h1", MB$h1); put("f0_make_or_buy_coord_low", MB$coord_low)
  for (k in names(f0$make_or_buy)) put(paste0("f0_make_or_buy_", k), f0$make_or_buy[[k]])
  SP <- P$spillover
  put("f0_spillover_y0_musd", SP$y0_musd); put("f0_spillover_ext0_musd", SP$ext0_musd); put("f0_spillover_ext1_musd", SP$ext1_musd)
  for (k in names(f0$spillover)) put(paste0("f0_spillover_", k), f0$spillover[[k]])

  ## ---- f4: task model table and so-so versus brilliant -------------------------------------
  TK <- tk$params
  put("f4_g", TK$g); put("f4_A_K", TK$A_K); put("f4_A_K_so_so", TK$A_K_so_so); put("f4_A_K_brilliant", TK$A_K_brilliant)
  put("f4_K", TK$K); put("f4_L", TK$L); put("f4_I0", TK$I0); put("f4_I1", TK$I1)
  for (r in seq_len(nrow(tk$table))) {
    id <- paste0("I", pid(tk$table$I[r]))
    put(paste0("f4_table_", id, "_labor_share"), tk$table$labor_share[r])
    put(paste0("f4_table_", id, "_wage"), tk$table$wage[r])
    put(paste0("f4_table_", id, "_output"), tk$table$output[r])
  }
  # argmax of the wage on the 0.05 grid of the F4 table; the continuous peak is f4_thr_I_wage_peak
  put("f4_table_I_max_wage", tk$table$I[which.max(tk$table$wage)])
  for (cs in c("so_so", "brilliant")) for (k in c("dY", "dw", "dshare", "Y0", "w0", "gap0", "gap1"))
    put(paste0("f4_", cs, "_", k), tk[[cs]][[k]])
  put("f4_so_so_dw_pct", 100 * tk$so_so$dw / tk$so_so$w0); put("f4_brilliant_dw_pct", 100 * tk$brilliant$dw / tk$brilliant$w0)

  ## ---- f5: knowledge hierarchy ---------------------------------------------------------------
  put("f5_c", kh$params$c); put("f5_h", kh$params$h); put("f5_rate", kh$params$rate)
  for (cs in c("base", "half_c", "half_h")) for (k in c("z_worker", "span", "z_solver", "net_output", "F_worker"))
    put(paste0("f5_", cs, "_", k), kh[[cs]][[k]])

  ## ---- range thresholds (fix round 1; appended, no existing key changed) -------------------------
  th <- f0$thresholds
  put("f0_thr_relational_dP_min_gap05", th$relational_dP_min_gap05)   # smallest Delta P (thousand USD/month) with cutoff gap >= 0.05
  put("f0_thr_relational_dP_gt_dQ", th$relational_dP_gt_dQ)           # flag: Delta P > Delta Q (integration lowers the cutoff at b = dQ)
  put("f0_thr_multitask_Sigma22_e2_zero", th$multitask_Sigma22_e2_zero) # Sigma22 above which e_2 < 0 in the F0 case
  tt <- tk$thresholds
  put("f4_thr_A_K_dw_zero_step", tt$A_K_dw_zero_step)       # A_K with zero wage change for the step I 0.40 -> 0.45 (this step only)
  put("f4_thr_A_K_dlnw_zero_I0p40", tt$A_K_dlnw_zero_I0)    # A_K with d ln w / dI = 0 at I = 0.40 (marginal, Proposition 3)
  put("f4_thr_A_K_min_constrained_I0p45", tt$A_K_min_constrained_I1)  # below it, automation does not bind at I = 0.45
  put("f4_thr_A_K_max_assumption3_I0p40", tt$A_K_max_assumption3_I0)  # above it, Assumption 3 fails at I = 0.40
  put("f4_thr_A_K_table_lo", tt$A_K_table_lo)               # every F4 row constrained and Assumption 3 for A_K in (lo, hi)
  put("f4_thr_A_K_table_hi", tt$A_K_table_hi)
  put("f4_thr_I_wage_peak", tt$I_wage_peak)                 # continuous peak of the wage at base A_K = 40
  put("f4_thr_wage_at_peak", tt$w_at_peak)                  # wage at that peak, thousand USD per worker-year

  ## ---- Task 12 adds f1_, f2_, f3_ below this line ---------------------------------------------
  ## Task 12 (appended): blocks F1, F1c, F2, F3. Prefixes dgp (DGP parameters and truth, 02_dgp.R), f1 (03), f2 (04),
  ## f3 (05). Conventions for these keys:
  ##   fractions   price changes, shares and elasticities are fractions (-0.2 = a 20% fall); keys ending _pct are
  ##               100 x the fraction (percent), keys ending _pp are percentage points (100 x a log-growth or share
  ##               difference)
  ##   _conv       (fix round 1) marks every key built on a conventional OLS standard error: _se..._conv is the
  ##               standard error, _ci_conv_lo/_hi = estimate -/+ 1.96 se, _ci_conv_cover_share the share of replications
  ##               whose conventional interval covers the target. Conventional; understates the spread where a firm's
  ##               years are dependent (F1) or the noise is heteroskedastic (F3). The text quotes _sd and _range_* as
  ##               precision (controller ruling), never a _conv key; no clustered standard error is registered (H10)
  ##   _range_lo/_hi  simulation range: 2.5% and 97.5% quantiles over the block's Monte Carlo replications (_reps)
  ##   _mean, _sd, _mcse   replication mean, standard deviation, Monte Carlo standard error sd / sqrt(reps)
  ##   _pctile     share of replications at or below the registered estimate (where the one data set falls)
  ##   lenN        N-year difference
  ##   derived quantities (ratios, gaps) carry a simulation range computed from the same replications, named in
  ##   the comment; a ratio's _se, where given, is the coefficient's se over the (computed, not estimated) divisor
  tr <- rd("truth36.rds"); pr <- rd("res_prod.rds"); hd <- rd("res_hedonic.rds"); mv <- rd("res_value.rds")
  qr2 <- function(x) unname(quantile(x, c(0.025, 0.975), type = 7))
  putr <- function(stem, r) { put(paste0(stem, "_range_lo"), r[1]); put(paste0(stem, "_range_hi"), r[2]) }
  z975 <- qnorm(0.975)
  TP <- tr$params; F1 <- TP$F1
  # every f1/f2/f3 key built on a conventional standard error gets the _conv marker (fix round 1): put() below is
  # wrapped so that the names written in this block are mapped once, here
  conv_name <- function(k) {
    if (!grepl("^(f1|f2|f3)_", k)) return(k)
    k <- sub("_ci_", "_ci_conv_", k)
    if (grepl("_se$", k) || grepl("_se_(it|k|l|other|org)$", k)) k <- paste0(k, "_conv")
    k
  }
  put_base <- put
  put <- function(name, value) put_base(conv_name(name), value)

  ## ---- dgp: seeds, parameters and targets ------------------------------------------------------
  for (k in names(TP$seed)) put(paste0("dgp_seed_", k), TP$seed[[k]])
  for (k in c("n_firm", "n_year", "burn", "elas_it", "elas_org", "beta_k", "beta_l", "adj_org", "g_it", "sd_u", "kappa",
              "sd_xi", "sd_omega0", "sd_size", "sd_s0", "sd_c", "sd_eps", "g_k", "g_l", "m_kit", "m_omega", "m_omega2",
              "user_cost_it", "dlambda"))
    put(paste0("dgp_F1_", k), F1[[k]])
  put("dgp_elas_it", tr$elas_it); put("dgp_elas_it_longrun", tr$elas_it_longrun); put("dgp_share_it", tr$share_it)
  put("dgp_cf_target", tr$cf_target); put("dgp_price_decline", tr$price_decline)
  put("dgp_price_decline_pct", 100 * tr$price_decline)
  put("dgp_longrun_over_direct", tr$elas_it_longrun / tr$elas_it)          # the long-run elasticity is k times the direct one
  put("dgp_direct_over_share", tr$elas_it / tr$share_it)                   # direct elasticity over IT's factor share
  put("dgp_longrun_over_share", tr$elas_it_longrun / tr$share_it)
  for (i in seq_along(tr$approx$len)) {                                    # DGP algebra for the l-year coefficient
    L <- paste0("len", tr$approx$len[i])
    put(paste0("dgp_approx_", L, "_f_org"), tr$approx$f_org[i])             # slope of the l-year change of korg on the l-year change of kit, kit a random walk
    put(paste0("dgp_approx_", L, "_org_part"), F1$elas_org * tr$approx$f_org[i])
    put(paste0("dgp_approx_", L, "_omega_part"), tr$approx$omega_part[i])
    put(paste0("dgp_approx_", L, "_b_pred"), tr$approx$b_pred[i])
  }
  dpan <- rd("heron_panel.rds"); y1 <- dpan$year == 1
  put("dgp_panel_n_obs", nrow(dpan))
  put("dgp_y1_mean_va", mean(dpan$va[y1])); put("dgp_y1_mean_employment", mean(exp(dpan$l[y1])))
  put("dgp_y1_mean_capital", mean(exp(dpan$k[y1]))); put("dgp_y1_mean_it_capital", mean(exp(dpan$kit[y1])))
  put("dgp_labour_share", sum(dpan$wage_bill) / sum(dpan$va)); put("dgp_capital_share", sum(dpan$k_cost) / sum(dpan$va))
  F2p <- TP$F2
  for (k in c("n_new", "burn_m", "sd_x", "sd_eps", "age_premium", "p_exit", "max_age", "dlambda")) put(paste0("dgp_F2_", k), F2p[[k]])
  put("dgp_matched_expected", tr$matched_expected); put("dgp_matched_expected_pct", 100 * tr$matched_expected)  # continuing models' expected change
  put("dgp_F2_gamma_speed", F2p$gamma[1]); put("dgp_F2_gamma_memory", F2p$gamma[2]); put("dgp_F2_gamma_storage", F2p$gamma[3])
  put("dgp_F2_g_x_speed", F2p$g_x[1]); put("dgp_F2_g_x_memory", F2p$g_x[2]); put("dgp_F2_g_x_storage", F2p$g_x[3])
  for (k in c("org_per_it", "other_ratio", "sd_other", "sd_nu", "gap")) put(paste0("dgp_F3_", k), TP$F3[[k]])

  ## ---- f1: production panel (03_production.R) ----------------------------------------------------
  lv <- pr$levels; mcp <- pr$mc; th <- tr$elas_it; thL <- tr$elas_it_longrun
  for (k in c("b_it", "se_it", "b_k", "se_k", "b_l", "se_l", "n", "reps", "mean", "sd", "mcse", "pctile"))
    put(paste0("f1_levels_", k), lv[[k]])
  putr("f1_levels", lv$range)
  put("f1_levels_ci_lo", lv$b_it - z975 * lv$se_it); put("f1_levels_ci_hi", lv$b_it + z975 * lv$se_it)
  # levels coefficient over IT's factor share = b_lev / share_it; _se = se(b_lev) / share_it; range: per replication
  # b_lev / share of that replication
  put("f1_levels_over_share", pr$ratio$value); put("f1_levels_over_share_se", pr$ratio$se)
  put("f1_levels_over_share_mean", pr$ratio$mean); putr("f1_levels_over_share", pr$ratio$range)
  # levels coefficient over the direct and over the long-run elasticity (divisors are DGP constants)
  put("f1_levels_over_direct", lv$b_it / th); put("f1_levels_over_direct_se", lv$se_it / th)
  putr("f1_levels_over_direct", lv$range / th)
  put("f1_levels_over_longrun", lv$b_it / thL); put("f1_levels_over_longrun_se", lv$se_it / thL)
  putr("f1_levels_over_longrun", lv$range / thL)
  put("f1_share_mean", pr$share$mean); putr("f1_share", pr$share$range)
  for (l in c("1", "3", "5", "7")) {
    s <- paste0("f1_diff_len", l)
    put(paste0(s, "_b_it"), pr$diff$b_it[[l]]); put(paste0(s, "_se_it"), pr$diff$se_it[[l]])
    put(paste0(s, "_b_k"), pr$diff$b_k[[l]]); put(paste0(s, "_b_l"), pr$diff$b_l[[l]]); put(paste0(s, "_n"), pr$diff$n[[l]])
    put(paste0(s, "_ci_lo"), pr$diff$b_it[[l]] - z975 * pr$diff$se_it[[l]])
    put(paste0(s, "_ci_hi"), pr$diff$b_it[[l]] + z975 * pr$diff$se_it[[l]])
    putr(s, pr$diff$range[[l]])
    for (k in c("mean", "sd", "mcse", "pctile")) put(paste0(s, "_", k), pr$diff[[k]][[l]])
    # share of the way from the direct to the long-run elasticity, (b - elas_it) / (elas_it_longrun - elas_it);
    # range from the replications
    put(paste0(s, "_gap_closed"), (pr$diff$b_it[[l]] - th) / (thL - th))
    putr(paste0(s, "_gap_closed"), qr2((mcp[, paste0("d", l)] - th) / (thL - th)))
    # coefficient over the direct elasticity (se: coefficient se over the constant), and over IT's factor share
    put(paste0(s, "_over_direct"), pr$diff$b_it[[l]] / th); put(paste0(s, "_over_direct_se"), pr$diff$se_it[[l]] / th)
    put(paste0(s, "_over_share"), pr$diff$b_it[[l]] / tr$share_it); put(paste0(s, "_over_share_se"), pr$diff$se_it[[l]] / tr$share_it)
  }
  put("f1_diff_reps", pr$diff$reps); put("f1_diff_share_increasing", pr$diff$share_increasing)
  # 7-year over 1-year coefficient and 7-year minus 1-year coefficient; ranges from the replications
  put("f1_diff_len7_over_len1", pr$diff$b_it[["7"]] / pr$diff$b_it[["1"]]); putr("f1_diff_len7_over_len1", qr2(mcp[, "d7"] / mcp[, "d1"]))
  put("f1_diff_len7_minus_len1", pr$diff$b_it[["7"]] - pr$diff$b_it[["1"]]); putr("f1_diff_len7_minus_len1", qr2(mcp[, "d7"] - mcp[, "d1"]))
  # levels over the 1-year coefficient; range from the replications
  put("f1_levels_over_len1", lv$b_it / pr$diff$b_it[["1"]]); putr("f1_levels_over_len1", qr2(mcp[, "lev"] / mcp[, "d1"]))
  lc <- pr$levels_c
  for (k in c("b_it", "se_it", "n", "mean", "sd", "mcse", "pctile", "ci_cover_share")) put(paste0("f1_levels_c_", k), lc[[k]])
  putr("f1_levels_c", lc$range)
  put("f1_levels_c_ci_lo", lc$b_it - z975 * lc$se_it); put("f1_levels_c_ci_hi", lc$b_it + z975 * lc$se_it)
  put("f1_levels_c_bias", lc$b_it - tr$cf_target)                           # registered levels OLS on F1c minus target
  put("f1_levels_c_bias_mean", lc$mean - tr$cf_target)                      # replication mean minus target (mcse as f1_levels_c_mcse)
  put("f1_levels_c_over_target", lc$b_it / tr$cf_target); putr("f1_levels_c_over_target", lc$range / tr$cf_target)
  cf <- pr$cf
  for (k in c("elas_it", "objective", "beta_k", "beta_l", "n_step1", "n_step2", "degree", "reps", "mean", "sd", "mcse",
              "pctile", "cover_share", "closer_share"))
    put(paste0("f1_cf_", k), cf[[k]])
  putr("f1_cf", cf$range)
  put("f1_cf_bias", cf$elas_it - tr$cf_target)                              # registered estimate minus target
  put("f1_cf_bias_mean", cf$mean - tr$cf_target)                            # replication mean minus target (mcse as f1_cf_mcse)
  put("f1_cf_sd_over_levels_c_sd", cf$sd / lc$sd)                           # spread of the control function relative to levels OLS

  ## ---- f2: price indexes and growth accounting (04_hedonic_accounting.R) -------------------------
  H <- hd$hedonic; MM <- hd$matched; MC2 <- hd$mc; G <- hd$ga
  # fix round 2 (Ruling (F2, second)): the f2_adj_*, f2_gamma_*, f2_lambda_T*, f2_index_hedonic_* keys are now the brief's
  # regression on the models IN THEIR ENTRY YEAR (the chapter's hedonic index; meaning changed from fix round 1, where
  # it used all models); the all-model regression is f2_all_*; f2_resid_* come from the all-model regression
  put("f2_adj_decline", hd$adj_decline); put("f2_adj_decline_pct", 100 * hd$adj_decline)
  put("f2_adj_ci_lo", hd$adj_ci[1]); put("f2_adj_ci_hi", hd$adj_ci[2])
  put("f2_adj_ci_lo_pct", 100 * hd$adj_ci[1]); put("f2_adj_ci_hi_pct", 100 * hd$adj_ci[2])
  put("f2_matched_decline", hd$matched_decline); put("f2_matched_decline_pct", 100 * hd$matched_decline)
  # the truly unadjusted series: change in the mean log price of all models on sale (no quality adjustment at all)
  put("f2_unit_value_change", hd$unit_value_change); put("f2_unit_value_change_pct", 100 * hd$unit_value_change)
  # hedonic minus matched-model annual change, percentage points; range from the replications
  put("f2_gap_pp", 100 * (hd$adj_decline - hd$matched_decline)); putr("f2_gap_pp", 100 * MC2$gap$range)
  put("f2_lambda_T", H$lambda_T); put("f2_lambda_T_se", H$se_lambda_T)
  for (j in c("speed", "memory", "storage")) {
    put(paste0("f2_gamma_", j), H$gamma[[paste0("log_", j)]]); put(paste0("f2_gamma_", j, "_se"), H$se_gamma[[paste0("log_", j)]])
  }
  for (t in seq_along(H$index)) { put(paste0("f2_index_hedonic_y", t), H$index[[t]]); put(paste0("f2_index_matched_y", t), MM$index[t]) }
  put("f2_n_obs", hd$n_obs); put("f2_n_models", hd$n_models)
  put("f2_n_matched_min", min(MM$n_matched)); put("f2_n_matched_max", max(MM$n_matched)); put("f2_n_matched_mean", mean(MM$n_matched))
  put("f2_mc_reps", MC2$reps); put("f2_ci_cover_share", MC2$ci_cover_share)
  put("f2_adj_pctile", MC2$adj_pctile); put("f2_matched_pctile", MC2$matched_pctile)
  for (s in c("adj", "all", "age", "matched", "unit")) {
    put(paste0("f2_", s, "_mean"), MC2[[s]]$mean); put(paste0("f2_", s, "_sd"), MC2[[s]]$sd); put(paste0("f2_", s, "_mcse"), MC2[[s]]$mcse)
    putr(paste0("f2_", s), MC2[[s]]$range); putr(paste0("f2_", s, "_pct"), 100 * MC2[[s]]$range)
  }
  put("f2_ga_dy", G$dy); put("f2_ga_dy_pct", 100 * G$dy)
  put("f2_ga_it_nominal_growth", G$it_nominal_growth); put("f2_ga_it_nominal_growth_pct", 100 * G$it_nominal_growth)
  for (j in c("K", "L", "IT")) {
    put(paste0("f2_ga_share_", j), G$share[[j]])
    put(paste0("f2_ga_dx_", j), G$dx[[j]]); put(paste0("f2_ga_dx_", j, "_pct"), 100 * G$dx[[j]])
    put(paste0("f2_ga_contrib_", j), G$contrib[[j]]); put(paste0("f2_ga_contrib_", j, "_pp"), 100 * G$contrib[[j]])
  }
  # every f2_ga_*_unadjusted* key (brief's name, kept): IT capital DEFLATED BY THE MATCHED-MODEL INDEX, not free of quality
  # adjustment; the series with no quality adjustment at all is f2_unit_value_change, and growth accounting with it is
  # f2_ga_*_unitvalue (fix round 2)
  put("f2_ga_dx_IT_unadjusted", G$dx_unadjusted[["IT"]]); put("f2_ga_dx_IT_unadjusted_pct", 100 * G$dx_unadjusted[["IT"]])
  put("f2_ga_contrib_IT_unadjusted", G$it_contrib_unadjusted); put("f2_ga_contrib_IT_unadjusted_pp", 100 * G$it_contrib_unadjusted)
  put("f2_ga_residual", G$residual); put("f2_ga_residual_pp", 100 * G$residual)
  put("f2_ga_residual_unadjusted", G$residual_unadjusted); put("f2_ga_residual_unadjusted_pp", 100 * G$residual_unadjusted)
  put("f2_ga_sum_contrib", sum(G$contrib)); put("f2_ga_sum_contrib_unadjusted", sum(G$contrib_unadjusted))
  put("f2_ga_sum_shares", sum(G$share))
  # hedonic minus matched-model IT contribution, percentage points; range from the replications
  put("f2_ga_it_gap_pp", 100 * (G$it_contrib_hedonic - G$it_contrib_unadjusted)); putr("f2_ga_it_gap_pp", 100 * MC2$it_gap$range)
  # hedonic over matched-model IT contribution; range from the replications
  put("f2_ga_it_ratio", G$it_contrib_hedonic / G$it_contrib_unadjusted)
  putr("f2_ga_it_ratio", qr2(hd$mc_draws[, "it_h"] / hd$mc_draws[, "it_m"]))
  putr("f2_ga_contrib_IT_pp", 100 * MC2$it_h$range); putr("f2_ga_contrib_IT_unadjusted_pp", 100 * MC2$it_m$range)
  # IT contribution and residual as shares of output growth
  put("f2_ga_it_share_of_dy", G$it_contrib_hedonic / G$dy); put("f2_ga_it_share_of_dy_unadjusted", G$it_contrib_unadjusted / G$dy)
  put("f2_ga_residual_share_of_dy", G$residual / G$dy)

  ## ---- f3: market value (05_market_value.R) ------------------------------------------------------
  for (k in c("b_it", "se_it", "b_k", "se_k", "b_other", "se_other", "oracle_b_it", "oracle_se_it", "oracle_b_k",
              "oracle_se_k", "oracle_b_other", "oracle_se_other", "oracle_b_org", "oracle_se_org", "n",
              "org_per_it_mean", "org_per_it_agg"))
    put(paste0("f3_", k), mv[[k]])
  for (k in names(mv$means)) put(paste0("f3_mean_", k), mv$means[[k]])
  put("f3_ci_lo", mv$b_it - z975 * mv$se_it); put("f3_ci_hi", mv$b_it + z975 * mv$se_it)
  put("f3_oracle_ci_lo", mv$oracle_b_it - z975 * mv$oracle_se_it)
  put("f3_oracle_ci_hi", mv$oracle_b_it + z975 * mv$oracle_se_it)
  for (k in c("reps", "mean", "sd", "mcse", "oracle_mean", "oracle_sd", "oracle_mcse", "pctile", "oracle_pctile"))
    put(paste0("f3_mc_", k), mv$mc[[k]])
  putr("f3", mv$mc$range); putr("f3_oracle", mv$mc$oracle_range)
  # coefficient over the oracle coefficient; range from the replications
  put("f3_b_over_oracle", mv$b_it / mv$oracle_b_it)   # no range: the oracle's replications cross zero (fix round 1)
  # value per IT dollar above one USD (b - 1); its se is f3_se_it; range from the replications
  put("f3_b_minus_one", mv$b_it - 1); putr("f3_b_minus_one", mv$mc$range - 1)

  ## ---- fix round 1 additions ----------------------------------------------------------------------
  # F1 decompositions: exact Frisch-Waugh split of the IT coefficient, b = elas_it + org + prod + noise (fw_decompose):
  # org = omitted organisation capital, prod = productivity followed by IT capital (transmission), noise = output noise
  DC <- pr$decomp
  for (k in c("direct", "org", "prod", "noise")) put(paste0("f1_dec_levels_", k), DC$levels[[k]])
  for (k in c("org", "prod", "noise")) put(paste0("f1_dec_levels_", k, "_mean"), DC$levels_mc[[k]])   # replication means
  put("f1_dec_levels_org_sd", DC$levels_mc$org_sd); put("f1_dec_levels_prod_sd", DC$levels_mc$prod_sd)
  exc <- lv$b_it - th                                                       # excess of the levels coefficient over elas_it
  put("f1_dec_levels_excess", exc)
  put("f1_dec_levels_org_share_of_excess", DC$levels$org / exc); put("f1_dec_levels_prod_share_of_excess", DC$levels$prod / exc)
  exc_m <- lv$mean - th
  put("f1_dec_levels_org_share_of_excess_mean", DC$levels_mc$org / exc_m); put("f1_dec_levels_prod_share_of_excess_mean", DC$levels_mc$prod / exc_m)
  for (l in c("1", "3", "5", "7")) for (k in c("org", "prod", "noise")) {
    put(paste0("f1_dec_len", l, "_", k), DC$diff[[k]][[l]]); put(paste0("f1_dec_len", l, "_", k, "_mean"), DC$diff_mc[[k]][[l]])
  }
  # the rise from 1 to 7 years, b(7) - b(1), and the share of it due to each part: (part(7) - part(1)) / rise
  put("f1_dec_rise", DC$rise)
  for (k in c("org", "prod", "noise")) put(paste0("f1_dec_rise_share_", k), DC[[paste0("rise_share_", k)]])
  put("f1_dec_rise_mean", DC$rise_mc)                                       # same with replication means
  put("f1_dec_rise_share_org_mean", DC$rise_mc_share_org); put("f1_dec_rise_share_prod_mean", DC$rise_mc_share_prod)
  # control function on the MAIN panel (organisation capital on): removes productivity, keeps organisation capital
  CM <- pr$cf_main
  for (k in c("elas_it", "objective", "reps", "mean", "sd", "mcse", "pctile")) put(paste0("f1_cf_main_", k), CM[[k]])
  putr("f1_cf_main", CM$range)
  # measurement-error variant F1me (report only; elas_org = 0, kappa = 0, true elasticity 0.05): difference coefficients
  # with error sd 0.10 (sd010) and 0.20 (sd020); _pred = 0.05 l sd_u^2 / (l sd_u^2 + 2 sd_me^2)
  ME <- pr$me
  put("f1_me_reps", ME$reps); put("f1_me_sd_me_small", ME$sd_me[1]); put("f1_me_sd_me_large", ME$sd_me[2])
  for (sz in names(ME$b)) for (l in c("1", "3", "5", "7")) {
    s0 <- paste0("f1_me_", sz, "_len", l)
    put(paste0(s0, "_b"), ME$b[[sz]][[l]]); put(paste0(s0, "_mean"), ME$mean[[sz]][[l]]); put(paste0(s0, "_sd"), ME$sd[[sz]][[l]])
    put(paste0(s0, "_mcse"), ME$mcse[[sz]][[l]]); putr(s0, ME$range[[sz]][[l]]); put(paste0(s0, "_pred"), ME$pred[[sz]][[l]])
  }
  # F2 (redesigned process): residuals of entrants and continuing models in the ALL-model hedonic regression (fix round
  # 2; the vintage premium); entrants minus continuing, with the replication mean, sd and range
  put("f2_resid_entrants", hd$resid_entrants); put("f2_resid_continuing", hd$resid_continuing)
  put("f2_resid_gap", hd$resid_entrants - hd$resid_continuing)
  for (k in c("res_ent", "res_cont", "res_gap")) {
    put(paste0("f2_", k, "_mean"), MC2[[k]]$mean); put(paste0("f2_", k, "_sd"), MC2[[k]]$sd); putr(paste0("f2_", k), MC2[[k]]$range)
  }
  put("f2_n_entrants", hd$n_entrants); put("f2_n_continuing", hd$n_continuing)
  for (t in seq_along(hd$n_matched)) put(paste0("f2_n_matched_y", t, "_y", t + 1), hd$n_matched[t])   # models in both years
  # organisation capital's contribution to output growth implied by the DGP (elas_org x growth of aggregate korg),
  # beside the accounting residual (hedonic deflator)
  put("f2_ga_org_contrib_dgp", G$org_contrib_dgp); put("f2_ga_org_contrib_dgp_pp", 100 * G$org_contrib_dgp)
  put("f2_ga_org_share_of_residual", G$org_contrib_dgp / G$residual)
  # fix round 2: the all-model hedonic regression (no vintage control) and, report only, with age added
  put("f2_all_decline", hd$all$adj_decline); put("f2_all_decline_pct", 100 * hd$all$adj_decline)
  put("f2_age_decline", hd$age$adj_decline); put("f2_age_decline_pct", 100 * hd$age$adj_decline)
  put("f2_all_pctile", MC2$all_pctile); put("f2_unit_pctile", MC2$unit_pctile)
  # all-model minus entrant hedonic annual change, percentage points (the vintage bias); range from the replications
  put("f2_all_bias_pp", 100 * (hd$all$adj_decline - hd$adj_decline))
  putr("f2_all_bias_pp", 100 * qr2(hd$mc_draws[, "all"] - hd$mc_draws[, "adj"]))
  for (t in seq_along(hd$all$index)) {
    put(paste0("f2_index_all_y", t), hd$all$index[[t]]); put(paste0("f2_index_unitvalue_y", t), MM$unit_index[t])
  }
  put("f2_n_obs_entrant_regression", H$n)                                   # rows of the chapter's hedonic regression
  # growth accounting with IT capital deflated by the unit-value index (no quality adjustment; report only)
  put("f2_ga_dx_IT_unitvalue", G$dx_unitvalue[["IT"]]); put("f2_ga_dx_IT_unitvalue_pct", 100 * G$dx_unitvalue[["IT"]])
  put("f2_ga_contrib_IT_unitvalue", G$it_contrib_unitvalue); put("f2_ga_contrib_IT_unitvalue_pp", 100 * G$it_contrib_unitvalue)
  putr("f2_ga_contrib_IT_unitvalue_pp", 100 * MC2$it_u$range)
  put("f2_ga_residual_unitvalue", G$residual_unitvalue); put("f2_ga_residual_unitvalue_pp", 100 * G$residual_unitvalue)
  # F3: coefficient implied by the DGP on the registered stocks; unconditional Monte Carlo (new panel each replication)
  put("f3_implied_b_it", mv$implied_b_it); put("f3_b_minus_implied", mv$b_it - mv$implied_b_it)
  U <- mv$uncond
  for (k in c("reps", "mean", "sd", "mcse", "pctile", "oracle_mean", "oracle_sd", "implied_mean")) put(paste0("f3_uncond_", k), U[[k]])
  putr("f3_uncond", U$range); putr("f3_uncond_oracle", U$oracle_range); putr("f3_uncond_implied", U$implied_range)
  put <- put_base


  nums
}
