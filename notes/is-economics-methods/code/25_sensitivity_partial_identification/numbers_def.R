# ------------------------------------------------------------------
# numbers_def.R -- the number registry of chapter 25.
#
# collect_numbers(dir = ".") -> named list of finite numeric scalars, read from
#   nova_sensitivity.rds and nova_results.rds (keys legacy_*; the DGP constants come from
#   truth.rds$nova$dgp, which 04_sensemakr.R reads off the lines of 01_dgp.R), and from
#   res_sensemakr.rds (sm_*), res_benchmarks.rds (bm_*), res_falsification.rds (fal_*),
#   res_lee_rosenbaum.rds (lee_*: attrition block, Lee and Manski bounds; ros_*: Rosenbaum),
#   res_oster_conley.rds (ost_*, con_*), res_instrument_free.rds (ifr_*: corrections without an
#   instrument) and truth.rds; block seeds are read from the set.seed()
#   lines of 06, 07, 08 and 11 (bootstrap seeds from res_benchmarks.rds and res_lee_rosenbaum.rds).
# Nothing is estimated here and no random numbers are drawn: the list is a pure function of those
# files. 10_summary.R writes it to numbers.json; tests/test_numbers_fresh.R recomputes it.
#
# Key scheme: <block>_<object>_<field>.
#   *_est, *_se, *_lo, *_hi   estimate, standard error, 95% interval ends
#   *_err                     estimate minus the simulation truth
#   *_truth_* / *_dgp_*       simulation truth and DGP constants;  *_seed*  seeds;  *_n*  counts
#   *_mc_*                    Monte Carlo: a rate (cover, reject, bracket, narrower) or a mean (*_mean)
#                             or sd (*_sd), each with its Monte Carlo standard error *_mcse
#                             (binomial for a rate, sd / sqrt(R) for a mean, sd / sqrt(2 (R - 1))
#                             for an sd); *_mc_r is the number of replicates
#   *_log10p_*                log10 of a p-value (some are far below what a plain decimal shows)
# Blocks: fal_a_* / fal_b_* variant A (selection on observables holds) / B (fails); ctrl1 = control I
#   (offered decliners), ctrl2 = control II (not offered), plac1/plac2 = lagged-outcome placebo with
#   control I/II, ctrldiff = control II minus control I, did1/did2 = change from last year.
#   bm_boot_k1_* / k2 / k3: bootstrap of the merchants for the adjusted estimate at 1x, 2x, 3x x
#   (standard error, 95% percentile interval); bm_boot_b is the number of draws.
#   ost_r13_* / ost_oracle_* / ost_one_*: Oster's quantities at R2max = 1.3 r1, the simulation's
#   oracle R2, and 1. con_uci_010_* / con_uci_003_* / con_uci_sym010_*: union intervals over gamma in
#   [0, 0.10], [0, 0.03], [-0.10, 0.10].
#   ifr_lim_<world>_*: exact large-sample limits of OLS (ols), of the correction (cor) and of the
#   coefficient on the added score (add), r = correlation of usage and its normal score, vif =
#   1 / (1 - r^2); ifr_<world>_*: the stored sample; ifr_mc_<world>_*, ifr_boot_<world>_*: Monte Carlo and
#   bootstrap study. Worlds c1, c1s, c2, c2n, c3, c4, c0, h1, h2: header of 11_instrument_free.R.
# ------------------------------------------------------------------

collect_numbers <- function(dir = ".") {
  rd <- function(f) {
    p <- file.path(dir, f)
    if (!file.exists(p)) stop("collect_numbers: ", f, " is missing (run 01 to 08 and 11 first)", call. = FALSE)
    readRDS(p)
  }
  code <- function(file, pattern) {
    src <- readLines(file.path(dir, file), warn = FALSE)
    hit <- Filter(length, regmatches(src, regexec(pattern, src)))
    if (length(hit) != 1L) stop("collect_numbers: ", file, " has ", length(hit), " lines matching ", pattern, call. = FALSE)
    as.numeric(hit[[1]][-1])
  }
  out <- list()
  put <- function(k, v) {
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v)) stop("collect_numbers: ", k, " is not one finite number", call. = FALSE)
    if (!is.null(out[[k]])) stop("collect_numbers: duplicate key ", k, call. = FALSE)
    out[[k]] <<- unname(as.numeric(v))
  }
  put_list <- function(prefix, L) for (k in names(L)) put(paste0(prefix, k), L[[k]])

  ## ---- the Nova data and results of 01 to 03 (seed 1515) ---------------------------------------
  D <- rd("nova_sensitivity.rds"); R <- rd("nova_results.rds"); tr <- rd("truth.rds"); dg <- tr$nova$dgp
  put("legacy_seed", code("01_dgp.R", "^set\\.seed\\(([0-9]+)\\)$")); put("legacy_n", nrow(D$data))
  put("legacy_adopt_share", mean(D$data$adopt)); put("legacy_truth", R$truth)
  put("legacy_naive_est", R$naive[["est"]]); put("legacy_naive_se", R$naive[["se"]]); put("legacy_naive_t", R$naive[["est"]] / R$naive[["se"]])
  put("legacy_oracle_est", R$oracle[["Estimate"]]); put("legacy_oracle_se", R$oracle[["Std. Error"]])
  put("legacy_nc_est", R$negative_control[["Estimate"]]); put("legacy_nc_se", R$negative_control[["Std. Error"]])
  put("legacy_rv", R$rv)
  put("legacy_breakdown_zero", abs(R$naive[["est"]])); put("legacy_breakdown_truth", R$naive[["est"]] - R$truth)
  put("legacy_region_cap_max", max(R$region$bias_cap)); put("legacy_region_lower_at_max", min(R$region$lower))
  put("legacy_grid_max", max(R$grid$r2_d_u_x))
  for (k in c("adopt_a0", "adopt_x", "adopt_u", "sales_mu", "sales_x", "sales_u", "sales_sd", "nc_u", "nc_x", "nc_sd")) put(paste0("legacy_dgp_", k), dg[[k]])

  ## ---- sensemakr on Nova (04) -----------------------------------------------------------------
  S <- rd("res_sensemakr.rds")
  put("sm_est", S$est); put("sm_se", S$se); put("sm_t", S$t); put("sm_df", S$df)
  put("sm_rv", S$rv); put("sm_rv_hand", S$hand$rv); put("sm_rv_absdiff", abs(S$rv - S$hand$rv))
  put("sm_rv_alpha", S$rv_alpha); put("sm_rv_alpha_hand", S$hand$rv_alpha)
  put("sm_r2yd_x", S$r2yd_x); put("sm_r2yd_x_hand", S$hand$r2yd_x); put("sm_r2yd_x_absdiff", abs(S$r2yd_x - S$hand$r2yd_x))
  put("sm_f2yd_x", S$f2yd_x); put("sm_rv_minus_legacy", S$rv - R$rv)
  put("sm_true_r2dz", S$true$r2dz); put("sm_true_r2yz", S$true$r2yz)
  put("sm_true_bias_formula", S$true$bias_formula); put("sm_true_bias_actual", S$true$bias_actual)
  put("sm_true_bias_absdiff", abs(S$true$bias_formula - S$true$bias_actual))
  put("sm_oracle_est", S$true$oracle_est); put("sm_oracle_se", S$true$oracle_se)

  ## ---- benchmarks (05) ------------------------------------------------------------------------
  B <- rd("res_benchmarks.rds")
  put("bm_r2dxj", B$r2dxj); put("bm_r2yxj", B$r2yxj); put("bm_max_abs_diff", B$max_abs_diff)
  for (i in 1:3) {
    b <- B$bounds[i, ]; p <- paste0("bm_k", b$kd, "_")
    for (f in c("r2dz", "r2yz", "adj_est", "adj_se", "adj_t", "adj_lo", "adj_hi")) put(paste0(p, f), b[[f]])
    put(paste0(p, "bias"), S$est - b$adj_est)
  }
  put("bm_boot_seed", B$boot$seed); put("bm_boot_b", B$boot$B)
  for (i in 1:3) for (f in c("se", "lo", "hi")) put(paste0("bm_boot_k", B$boot$table$k[i], "_", f), B$boot$table[[f]][i])
  tk <- B$truek
  for (f in c("kd", "ky", "r2dz", "r2yz", "adj_est", "adj_se", "adj_lo", "adj_hi")) put(paste0("bm_truek_", f), tk[[f]])
  put("bm_truek_adj_est_sensemakr", tk$adj_est_sensemakr); put("bm_truek_minus_oracle", tk$adj_est - S$true$oracle_est)
  for (i in seq_along(B$extreme$r2yz)) put(sprintf("bm_extreme_r2dz_r2yz%03d", round(100 * B$extreme$r2yz[i])), B$extreme$r2dz_cross[i])

  ## ---- falsification block (06) ---------------------------------------------------------------
  Fa <- rd("res_falsification.rds"); P <- tr$fal$par; tau_f <- tr$fal$tau
  put("fal_seed", code("06_falsification.R", "^set\\.seed\\(([0-9]+)\\) +# block F$"))
  put("fal_seed_mc", code("06_falsification.R", "^set\\.seed\\(([0-9]+)\\) +# Monte Carlo of block F$"))
  put("fal_n", P$n); put("fal_truth_tau", tau_f)
  for (k in c("mu_pre", "mu", "bx", "bu", "bu_pre", "bv", "sd_e", "a0", "gx", "gu", "kappa", "p_offer_a")) put(paste0("fal_dgp_", k), P[[k]])
  est_names <- c(I = "ctrl1", II = "ctrl2", pool = "pool", plac_I = "plac1", plac_II = "plac2", ctrldiff = "ctrldiff", did_I = "did1", did_II = "did2")
  for (v in c("a", "b")) {
    r <- Fa[[v]]
    put(paste0("fal_", v, "_n_t"), r$n[["T"]]); put(paste0("fal_", v, "_n_ctrl1"), r$n[["I"]]); put(paste0("fal_", v, "_n_ctrl2"), r$n[["II"]])
    for (e in names(est_names)) {
      for (f in c("est", "se", "lo", "hi")) put(paste0("fal_", v, "_", est_names[[e]], "_", f), r[[e]][[f]])
      if (e %in% c("I", "II", "pool", "did_I", "did_II")) put(paste0("fal_", v, "_", est_names[[e]], "_err"), r[[e]]$est - tau_f)
    }
  }
  put("fal_a_plac1_covers0", Fa$a$plac_I_covers0); put("fal_b_bracket", Fa$b$bracket)
  put("fal_b_bracket_width", Fa$b$I$est - Fa$b$II$est)
  put("fal_mc_r", Fa$mc$R)
  ren <- function(k) { k <- sub("plac_II", "plac2", k); k <- sub("plac_I", "plac1", k); k <- sub("did_I", "did1", k)
    k <- sub("^II_", "ctrl2_", k); sub("^I_", "ctrl1_", k) }
  for (v in c("a", "b")) { m <- Fa$mc[[v]]; for (k in names(m)) put(paste0("fal_mc_", v, "_", ren(k)), m[[k]]) }

  ## ---- attrition block: Lee and Manski (07, part 1) ----------------------------------------------
  LR <- rd("res_lee_rosenbaum.rds"); A <- LR$att; TA <- tr$att
  put("lee_seed", code("07_lee_rosenbaum.R", "^set\\.seed\\(([0-9]+)\\) +# block L$"))
  put("lee_seed_mc", code("07_lee_rosenbaum.R", "^set\\.seed\\(([0-9]+)\\) +# Monte Carlo of block L$"))
  put("lee_seed_boot", A$boot[[1]]$seed)
  for (i in 2:4) put(paste0("lee_seed_boot_extra", i - 1), A$boot[[i]]$seed)
  put("lee_boot_b", A$boot[[1]]$B)
  put("lee_n", A$n); put("lee_n_t", A$n_arm[["t"]]); put("lee_n_c", A$n_arm[["c"]])
  put("lee_n_rec_t", A$n_rec[["t"]]); put("lee_n_rec_c", A$n_rec[["c"]])
  put("lee_q1", A$q1); put("lee_q0", A$q0); put("lee_p_trim", A$p_trim)
  for (f in c("est", "se", "lo", "hi")) put(paste0("lee_cc_", f), A$cc[[f]])
  put("lee_cc_err", A$cc$est - TA$tau)
  put("lee_lo", A$lee[["lo"]]); put("lee_hi", A$lee[["hi"]]); put("lee_width", A$lee[["hi"]] - A$lee[["lo"]])
  put("lee_manski_lo", A$manski[["lo"]]); put("lee_manski_hi", A$manski[["hi"]]); put("lee_manski_width", A$manski[["hi"]] - A$manski[["lo"]])
  put("lee_width_ratio", (A$lee[["hi"]] - A$lee[["lo"]]) / (A$manski[["hi"]] - A$manski[["lo"]]))
  for (arm in c("1", "0")) for (f in c("lo", "hi")) put(paste0("lee_manski_arm", arm, "_", f), A$manski_arms[arm, f])
  put("lee_se_lo", A$se_lo); put("lee_se_hi", A$se_hi); put("lee_im_lo", A$im[["lo"]]); put("lee_im_hi", A$im[["hi"]]); put("lee_im_c", A$im_c)
  put("lee_set_lo", A$set_ci[["lo"]]); put("lee_set_hi", A$set_ci[["hi"]])
  over_seeds <- function(f) vapply(A$boot, function(b) b[[f]], numeric(1))
  over_seeds_end <- function(f, s) vapply(A$boot, function(b) b[[f]][[s]], numeric(1))
  for (f in c("se_lo", "se_hi")) { put(paste0("lee_boot_", f, "_min"), min(over_seeds(f))); put(paste0("lee_boot_", f, "_max"), max(over_seeds(f))) }
  for (s in c("lo", "hi")) { put(paste0("lee_boot_im_", s, "_min"), min(over_seeds_end("im", s))); put(paste0("lee_boot_im_", s, "_max"), max(over_seeds_end("im", s))) }
  put("lee_full_diff", A$full_diff)          # difference in means with no outcome lost (the effect is 0.20 for every merchant)
  put("lee_truth_tau", TA$tau); put("lee_truth_q0", TA$q0); put("lee_truth_q1", TA$q1); put("lee_truth_p_trim", TA$p_trim)
  put("lee_truth_ymin", TA$ymin); put("lee_truth_ymax", TA$ymax)
  for (k in c("mu", "bx", "bu", "a", "bnu", "c0", "c1")) put(paste0("lee_dgp_", k), TA$par[[k]])
  put("lee_mc_r", A$mc$R)
  for (k in setdiff(names(A$mc), c("R", "seed", "seconds"))) put(paste0("lee_mc_", k), A$mc[[k]])

  ## ---- Rosenbaum on Nova's pairs (07, part 2) ---------------------------------------------------
  ro <- LR$ros
  for (k in c("caliper", "n_adopters", "n_pairs", "n_unmatched", "n_pos", "share_pos", "n_pos_truth", "share_pos_truth",
              "mean_diff", "mean_diff_se", "max_abs_dx", "gamma_bd_0", "gamma_bd_truth", "or_u_share_above_bd0", "or_u_share_above_bdtruth"))
    put(paste0("ros_", k), ro[[k]])
  put("ros_log10p_g100", ro$p_g1_log10); put("ros_log10p_truth_g100", ro$p_g1_truth_log10)
  for (k in names(ro$log10p_0)) put(paste0("ros_log10p_", k), ro$log10p_0[[k]])
  put("ros_prob_at_bd0", ro$gamma_bd_0 / (1 + ro$gamma_bd_0)); put("ros_prob_at_bdtruth", ro$gamma_bd_truth / (1 + ro$gamma_bd_truth))
  for (k in names(ro$or_u_q)) put(paste0("ros_or_u_", k), ro$or_u_q[[k]])
  put("ros_bench_logit_x", ro$bench$logit_x); put("ros_bench_logit_x_se", ro$bench$logit_x_se); put("ros_bench_or_x_1sd", ro$bench$or_x_1sd)
  put("ros_truth_or_u_1sd", tr$ros$or_u_1sd); put("ros_truth_or_x_1sd", tr$ros$or_x_1sd)

  ## ---- Oster on Nova (08, part 1) --------------------------------------------------------------
  OC <- rd("res_oster_conley.rds"); O <- OC$ost
  for (k in c("b0", "r0", "b1", "r1", "var_y", "var_x", "tau_x", "r_oracle", "delta_dgp", "delta_sample", "rmax_delta1_zero")) put(paste0("ost_", k), O[[k]])
  put("ost_coef_move", O$b0 - O$b1); put("ost_r2_move", O$r1 - O$r0)
  for (i in seq_len(nrow(O$table))) {
    row <- O$table[i, ]
    for (f in c("rmax", "delta_bd", "delta_bd_exact", "beta_delta1", "delta_truth", "delta_truth_exact")) put(paste0("ost_", row$choice, "_", f), row[[f]])
  }

  ## ---- IV block and Conley's union (08, part 2) -------------------------------------------------
  iv <- OC$iv; TI <- tr$iv
  put("con_seed", code("08_oster_conley.R", "^set\\.seed\\(([0-9]+)\\) +# IV block$"))
  put("con_seed_mc", code("08_oster_conley.R", "^set\\.seed\\(([0-9]+)\\) +# Monte Carlo of the IV block$"))
  put("con_n", nrow(iv$data)); put("con_n_called", sum(iv$data$called)); put("con_share_adopt", mean(iv$data$adopt))
  put("con_truth_tau", TI$tau); put("con_truth_beta_z", TI$beta_z)
  for (k in c("a0", "pz", "gx", "gu", "bx", "bu", "sd_e")) put(paste0("con_dgp_", k), TI$par[[k]])
  for (f in c("est", "se", "lo", "hi")) put(paste0("con_tsls_", f), iv$tsls[[f]])
  put("con_tsls_err", iv$tsls$est - TI$tau)
  put("con_fs_est", iv$tsls$fs_est); put("con_fs_se", iv$tsls$fs_se); put("con_fs_f", iv$tsls$fs_F)
  put("con_ols_est", iv$ols$est); put("con_ols_se", iv$ols$se); put("con_itt_est", iv$itt$est); put("con_itt_se", iv$itt$se)
  for (k in names(iv$uci)) {
    u <- iv$uci[[k]]
    put(paste0("con_uci_", k, "_glo"), u$range[1]); put(paste0("con_uci_", k, "_ghi"), u$range[2])
    put(paste0("con_uci_", k, "_lo"), u$lo); put(paste0("con_uci_", k, "_hi"), u$hi)
  }
  put("con_gamma_bd", iv$gamma_bd)
  put("con_mc_r", iv$mc$R)
  for (k in setdiff(names(iv$mc), c("R", "seed", "seconds"))) put(paste0("con_mc_", k), iv$mc[[k]])

  ## ---- corrections without an instrument (11) ---------------------------------------------------
  IF <- rd("res_instrument_free.rds"); PI <- IF$par
  put("ifr_seed", code("11_instrument_free.R", "^set\\.seed\\(([0-9]+)\\) +# block I$"))
  put("ifr_seed_boot", code("11_instrument_free.R", "^set\\.seed\\(([0-9]+)\\) +# bootstrap of the c1 sample$"))
  put("ifr_n", PI$n); put("ifr_n_small", PI$n_small); put("ifr_truth_tau", PI$tau)
  for (k in setdiff(names(PI), c("n", "n_small", "tau"))) put(paste0("ifr_dgp_", k), PI[[k]])
  put("ifr_dgp_e_load", sqrt(1 - PI$lambda_d^2)); put("ifr_dgp_cov_v_eps", PI$lambda * PI$lambda_d)
  put("ifr_dgp_load_ratio", PI$lambda / PI$lambda_d); put("ifr_dgp_share_var", PI$lambda_d^2)
  for (w in names(IF$limits)) {
    L <- IF$limits[[w]]; p <- paste0("ifr_lim_", w, "_")
    put_list(p, L[setdiff(names(L), if (w == "c2n") "r")]); put(paste0(p, "ols_bias"), L$ols - PI$tau)
    if (!is.null(L$cor)) put(paste0(p, "cor_bias"), L$cor - PI$tau)
    if (!is.null(L$r) && L$r < 1) put(paste0(p, "vif"), 1 / (1 - L$r^2))
  }
  for (w in names(IF$sample)) put_list(paste0("ifr_", w, "_"), IF$sample[[w]])
  put("ifr_mc_r", IF$mc$c1$R)
  for (w in names(IF$mc)) {
    m <- IF$mc[[w]]; put(paste0("ifr_seed_", w, "_mc"), m$seed); stopifnot(m$R == IF$mc$c1$R)
    for (k in setdiff(names(m), c("R", "n", "seed"))) put(paste0("ifr_mc_", w, "_", k), m[[k]])
  }
  for (w in names(IF$boot)) put_list(paste0("ifr_boot_", w, "_"), IF$boot[[w]])
  out
}
