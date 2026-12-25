# ------------------------------------------------------------------
# numbers_def_added.R -- the number registry of chapter 20.
#
# collect_numbers_added(dir = ".") -> named list of finite numeric scalars, read from res_cov_iv.rds,
# truth_added.rds (08), res_ineq.rds (09), res_diag.rds (10), res_shiftshare.rds (11) and, for the
# legacy_ keys, meridian_data.rds (01), res_ols.rds (02), res_iv.rds (03), res_mte.rds (04) and res_weak.rds (05). No random numbers are drawn: the list is a pure function of those files.
# 13_summary_added.R writes it to numbers_added.json; tests/test_numbers_added_fresh.R recomputes it.
#
# Key scheme (outcome in engagement points; shift-share treatment in weekly dashboard hours):
#   cov_*    block 08, stratified encouragement (n = 40,000, seed 183001). Tiers g = 1 small, 2 medium, 3 large.
#            Estimators (each _est, _se, _ci_lo, _ci_hi; HC1 for 2SLS, delta method for kappa):
#              unsat    2SLS with the tier entering linearly;    dummies  tier dummies + Z alone;
#              sat      saturated 2SLS (Z x tier dummies);        kappa    kappa-weighted complier LATE;
#              ols / olsx  OLS of Y on D, and on D and the linear tier (est, se only).
#            Targets: cov_late_pop (complier LATE, kappa's target), cov_sat_target, cov_dummies_target,
#            cov_unsat_pop (population value of unsat, analytic), cell LATEs cov_late_true_g, their range.
#            *_dist_*_se: (estimate - value) / own se.
#            Cells: cov_cell<g>_{n, px, pz, fs, fs_se, rf, rf_se, wald, wald_se, F, late_sample, complier_sample},
#            design shares cov_{P0, P1, complier, always, never}_true_<g>.
#            Weights: cov_w_{sat, dum, kap}_<g> (sample) and _pop_<g>; linear-tier decomposition
#            beta = sum_g omega_g LATE_g + B: cov_omega_pop_<g>, cov_omega_sample_<g>, cov_B_pop, cov_B_sample;
#            weights on the six (tier, z) cell means cov_lambda{0,1}_pop_<g>; net weight on each tier's outcome
#            level cov_netlevel_pop_<g> (zero under any saturated specification), cov_r_pop_<g>.
#   ineq_*   block 09, density-inequality test (n = 5,000, 10 bins, B = 999). _valid_ / _viol_: single sample
#            (data seed 183011, bootstrap seed 183501): stat, p, p under bootstrap seeds 183101/183201/183301
#            (_p_s1.._s3) and the range over all four (_p_lo, _p_hi); Monte Carlo (R = 200): _mc_<k>_rate and
#            _mc_<k>_mcse for k = valid, viol, half (delta / 2), valid10 (valid DGP at the 10% level).
#   diag_*   block 10, the Meridian data of 01_dgp.R: balance regression (HC1) coefficients diag_bal_<term>_{est, se, p},
#            joint Wald diag_bal_wald, _df, _p_joint (chi-square), _F, _p_F; SMD of size; quintile rows
#            diag_q<k>_*; first-stage F (diag_F_iid, diag_F_hc1); visual IV slope = saturated 2SLS.
#   ss_*     block 11, shift-share Monte Carlo (R = 500): for k in exo, nonrandom, rc (recentred, M = 1,000),
#            rc_small (M = 100), rc_exact (recentred with the true expected instrument), ols_nonrandom:
#            ss_<k>_{mean, mcse, sd, truth, bias, bias_mcse}; coverage ss_<k>_cover_{rate, mcse}.
#            Monte Carlo over fresh samples (R = 500, seeds 18340000 + r): cov_mc_<k>_{mean, mcse, sd, target,
#            dist, dist_mcse, cover_rate, cover_mcse, avg_se} for k = unsat, dummies, sat, kappa. The chapter quotes
#            these; the single sample (seed 183001) is an illustration.
#            NOTE (ineq_): the test is conservative by construction (bootstrap at the least-favourable
#            null, most inequalities slack in the valid design), so ineq_mc_valid_rate near 0 shows no over-rejection,
#            not a calibrated 5 % size. Not rejecting does not establish the LATE assumptions.
#            NOTE (diag_bal_*): the Meridian data hold ONE pre-treatment covariate (firm size W); the joint test on
#            W and its quintile indicators is a test on one covariate's shape, not balance on several characteristics.
#            NOTE (ss_): unit-level HC1 intervals (ss_<k>_cover_rate, about 0.8) are too narrow in shift-share designs
#            and are not valid there; the exposure-robust standard error of the shock-level regression
#            (Borusyak, Hull and Jaravel 2022, Proposition 5, p. 197; coefficient equivalence Proposition 1, p. 188)
#            gives ss_<k>_cover_er_rate. ss_<k>_bias_share = bias / beta. Runs: main R = 500 (seeds 183600 + r),
#            ss_r2000_* R = 2,000 (seeds 18320000 + r), ss_k4_* with K = 400 industries (seeds 18330000 + r, no
#            test asserts it). What remains after recentring (ss_rc_bias_share, about -2 to -4 %) is the ordinary
#            finite-sample bias of an IV ratio estimator, the same as with the exact expected instrument (ss_rc_exact_*).
#   legacy_* the main, continuous-instrument and weak-instrument designs (scripts 01 to 05): values stored in
#            their .rds files, or recomputed from meridian_data.rds where no script stores them (adoption at
#            Z = 0 and Z = 1 and the sample never-taker share); each asserted to round to the value the chapter
#            prints. legacy_mte_{liv,cf}_{t0,t1} are the coefficients of the estimated line t0 - t1 u (local IV,
#            control function); legacy_weak_* is the weak design: _tsls_* the single sample, _ar_left_hi and
#            _ar_right_lo the finite ends of the two Anderson-Rubin rays, _mc_* the 1,000 redraws (_mc_average is
#            the average of the draws: the just-identified 2SLS estimator has no finite mean, so no standard error).
# Integers (sample sizes, seeds, counts) are registered too.
# ------------------------------------------------------------------

collect_numbers_added <- function(dir = ".") {
  rd <- function(f) {
    p <- file.path(dir, f)
    if (!file.exists(p)) stop("collect_numbers_added: ", f, " is missing (run 08 to 11 first)", call. = FALSE)
    readRDS(p)
  }
  cv <- rd("res_cov_iv.rds"); tr <- rd("truth_added.rds"); iq <- rd("res_ineq.rds")
  dg <- rd("res_diag.rds"); ss <- rd("res_shiftshare.rds")
  old <- rd("meridian_data.rds"); oiv <- rd("res_iv.rds"); ools <- rd("res_ols.rds"); omte <- rd("res_mte.rds"); owk <- rd("res_weak.rds")
  n <- list()
  put <- function(key, v) {
    v <- unname(v)
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v)) stop("collect_numbers_added: ", key, " is not a finite number", call. = FALSE)
    if (!is.null(n[[key]])) stop("collect_numbers_added: duplicate key ", key, call. = FALSE)
    n[[key]] <<- v
  }
  est_block <- function(k, e) {
    put(paste0(k, "_est"), e$est); put(paste0(k, "_se"), e$se)
    if (!is.null(e$lo)) { put(paste0(k, "_ci_lo"), e$lo); put(paste0(k, "_ci_hi"), e$hi) }
  }

  ## ==== cov_ : block 08 ====================================================================
  p <- cv$params
  put("cov_n", cv$n); put("cov_seed", 183001)
  for (g in 1:3) {
    put(paste0("cov_P_", g), p$P[g]); put(paste0("cov_pz_", g), p$pz[g])
    put(paste0("cov_a0_", g), p$a0[g]); put(paste0("cov_a1_", g), p$a1[g]); put(paste0("cov_b0_", g), p$b0[g])
  }
  put("cov_t0", p$t0); put("cov_t1", p$t1); put("cov_g0", p$g0); put("cov_sd_e0", p$sd_e0); put("cov_sd_tau", p$sd_tau)
  for (g in 1:3) {
    put(paste0("cov_late_true_", g), tr$late_cells[g])
    put(paste0("cov_P0_true_", g), tr$P0[g]); put(paste0("cov_P1_true_", g), tr$P1[g])
    put(paste0("cov_complier_true_", g), tr$complier[g]); put(paste0("cov_always_true_", g), tr$always[g])
    put(paste0("cov_never_true_", g), tr$never[g])
  }
  put("cov_late_range_lo", min(tr$late_cells)); put("cov_late_range_hi", max(tr$late_cells))
  put("cov_late_pop", tr$late); put("cov_late_sample", tr$late_sample)
  put("cov_sat_target", tr$late_sat_weighted); put("cov_dummies_target", tr$late_dummies_weighted)
  put("cov_unsat_pop", cv$unsat_pop)
  put("cov_unsat_pop_above_max", cv$unsat_pop - max(tr$late_cells))
  est_block("cov_unsat", cv$unsat); est_block("cov_dummies", cv$dummies); est_block("cov_sat", cv$sat)
  est_block("cov_kappa", cv$kappa); est_block("cov_ols", cv$ols); est_block("cov_olsx", cv$ols_x)
  put("cov_unsat_dist_pop_se", (cv$unsat$est - cv$unsat_pop) / cv$unsat$se)
  put("cov_unsat_dist_max_se", (cv$unsat$est - max(tr$late_cells)) / cv$unsat$se)
  put("cov_sat_dist_target_se", (cv$sat$est - tr$late_sat_weighted) / cv$sat$se)
  put("cov_dummies_dist_target_se", (cv$dummies$est - tr$late_dummies_weighted) / cv$dummies$se)
  put("cov_kappa_dist_late_se", (cv$kappa$est - tr$late) / cv$kappa$se)
  put("cov_unsat_minus_sat", cv$unsat$est - cv$sat$est)
  cl <- cv$cells
  for (g in 1:3) {
    pre <- paste0("cov_cell", g, "_")
    keys <- c(n = "n", px = "px_sample", pz = "pz", fs = "fs", fs_se = "fs_se", rf = "rf", rf_se = "rf_se",
              wald = "wald", wald_se = "wald_se", late_sample = "late_sample", complier_sample = "complier_sample",
              F = "fs_F")
    for (k in names(keys)) put(paste0(pre, k), cl[[keys[[k]]]][g])
  }
  w <- cv$weights
  for (g in 1:3) {
    put(paste0("cov_w_sat_", g), w$sat_w[g]); put(paste0("cov_w_sat_pop_", g), w$sat_w_pop[g])
    put(paste0("cov_w_dum_", g), w$dummies_w[g]); put(paste0("cov_w_dum_pop_", g), w$dummies_w_pop[g])
    put(paste0("cov_w_kap_", g), w$kappa_w[g]); put(paste0("cov_w_kap_pop_", g), w$kappa_w_pop[g])
    put(paste0("cov_omega_pop_", g), w$omega_unsat_pop[g]); put(paste0("cov_omega_sample_", g), w$omega_unsat_sample[g])
    put(paste0("cov_lambda0_pop_", g), w$lambda0_pop[g]); put(paste0("cov_lambda1_pop_", g), w$lambda1_pop[g])
    put(paste0("cov_netlevel_pop_", g), w$net_level_pop[g]); put(paste0("cov_netlevel_sample_", g), w$net_level_sample[g])
    put(paste0("cov_r_pop_", g), w$r_pop[g])
  }
  put("cov_B_pop", cv$decomp_pop$B); put("cov_B_sample", cv$decomp_sample$B)
  put("cov_omega_sum_pop", sum(cv$decomp_pop$omega)); put("cov_omega_late_pop", sum(cv$decomp_pop$omega * tr$late_cells))
  put("cov_den_pop", cv$decomp_pop$den)
  put("cov_defiers", cv$defiers)
  put("cov_share_always", cv$shares[["always"]]); put("cov_share_complier", cv$shares[["complier"]])
  put("cov_share_never", cv$shares[["never"]])
  put("cov_mc_R", cv$mc$R); put("cov_mc_seed0", cv$mc$seed0)
  for (k in c("unsat", "dummies", "sat", "kappa")) {
    m <- cv$mc[[k]]; pre <- paste0("cov_mc_", k, "_")
    put(paste0(pre, "mean"), m$mean); put(paste0(pre, "mcse"), m$mcse); put(paste0(pre, "sd"), m$sd)
    put(paste0(pre, "target"), m$target); put(paste0(pre, "dist"), m$dist); put(paste0(pre, "dist_mcse"), m$dist_mcse_units)
    put(paste0(pre, "cover_rate"), m$cover); put(paste0(pre, "cover_mcse"), m$cover_mcse); put(paste0(pre, "avg_se"), m$avg_se)
  }
  put("cov_mc_unsat_above_max", cv$mc$unsat$mean - max(tr$late_cells))

  ## ==== ineq_ : block 09 ===================================================================
  ip <- iq$params
  put("ineq_n", ip$n); put("ineq_bins", ip$n_bins); put("ineq_B", ip$B); put("ineq_moments", 2 * ip$n_bins)
  put("ineq_delta", ip$delta); put("ineq_delta_half", ip$delta_half); put("ineq_sd_y0", iq$sd_y0)
  put("ineq_delta_in_sd", abs(ip$delta) / iq$sd_y0)
  put("ineq_seed_data", 183011); put("ineq_seed_boot", 183501)
  for (k in c("valid", "viol")) {
    s <- iq[[k]]; pre <- paste0("ineq_", k, "_")
    put(paste0(pre, "stat"), s$stat); put(paste0(pre, "p"), s$p)
    for (j in 1:3) put(paste0(pre, "p_s", j), s$p_seeds[j])
    put(paste0(pre, "p_lo"), s$p_min); put(paste0(pre, "p_hi"), s$p_max)
    put(paste0(pre, "n_neg"), s$n_neg); put(paste0(pre, "min_theta"), s$min_theta)
  }
  m <- iq$mc
  put("ineq_mc_R", m$R)
  put("ineq_mc_valid_rate", m$valid_rate); put("ineq_mc_valid_mcse", m$valid_mcse)
  put("ineq_mc_viol_rate", m$viol_rate); put("ineq_mc_viol_mcse", m$viol_mcse)
  put("ineq_mc_half_rate", m$viol_half_rate); put("ineq_mc_half_mcse", m$viol_half_mcse)
  put("ineq_mc_valid10_rate", m$valid_rate10); put("ineq_mc_valid10_mcse", m$valid_rate10_mcse)
  put("ineq_mc_viol_p_median", m$viol_p_median)
  put("ineq_wald_valid_est", iq$wald$valid$est); put("ineq_wald_valid_se", iq$wald$valid$se)
  put("ineq_wald_viol_est", iq$wald$viol$est); put("ineq_wald_viol_se", iq$wald$viol$se)
  put("ineq_late_pop", iq$wald$late_pop); put("ineq_fs", iq$wald$fs)
  put("ineq_wald_viol_shift", iq$wald$viol$est - iq$wald$valid$est)      # = delta / first stage, exactly

  ## ==== diag_ : block 10 ==================================================================
  b <- dg$balance; cf <- b$coef
  for (i in seq_len(nrow(cf))) {
    term <- if (cf$term[i] == "(intercept)") "int" else cf$term[i]
    put(paste0("diag_bal_", term, "_est"), cf$est[i]); put(paste0("diag_bal_", term, "_se"), cf$se[i])
    put(paste0("diag_bal_", term, "_p"), cf$p[i])
  }
  put("diag_bal_wald", b$wald); put("diag_bal_df", b$df); put("diag_bal_p_joint", b$p_joint)
  put("diag_bal_F", b$F); put("diag_bal_p_F", b$p_F); put("diag_bal_smd_W", b$smd_W)
  put("diag_bal_W_z1", b$mean_W_z1); put("diag_bal_W_z0", b$mean_W_z0); put("diag_share_z1", b$share_z1)
  put("diag_bal_Wonly_wald", b$W_only$wald); put("diag_bal_Wonly_p", b$W_only$p_joint)
  q <- dg$fs_rf
  for (k in 1:5) {
    pre <- paste0("diag_q", k, "_")
    put(paste0(pre, "n"), q$n[k]); put(paste0(pre, "Wavg"), q$W_mean[k]); put(paste0(pre, "pz"), q$pz[k])
    put(paste0(pre, "fs"), q$fs[k]); put(paste0(pre, "fs_se"), q$fs_se[k]); put(paste0(pre, "rf"), q$rf[k])
    put(paste0(pre, "rf_se"), q$rf_se[k]); put(paste0(pre, "wald"), q$wald[k]); put(paste0(pre, "wald_se"), q$wald_se[k])
    put(paste0(pre, "F"), q$fs_F[k]); put(paste0(pre, "late_sample"), q$late_true[k])
    put(paste0(pre, "complier_sample"), q$complier_true[k]); put(paste0(pre, "w_sat"), dg$visual_iv$weights[k])
  }
  for (k in 1:4) put(paste0("diag_qbreak_", k), dg$quintile_breaks[k])
  put("diag_fs_coef", dg$F$coef); put("diag_fs_se_hc1", dg$F$se_hc1); put("diag_fs_se_iid", dg$F$se_iid)
  put("diag_F_iid", dg$F$iid); put("diag_F_hc1", dg$F$hc1)
  put("diag_visual_slope", dg$visual_iv$slope); put("diag_visual_unweighted", dg$visual_iv$unweighted_slope)
  put("diag_sat2sls_est", dg$visual_iv$sat2sls); put("diag_sat2sls_se", dg$visual_iv$sat2sls_se)
  put("diag_n", dg$n)

  ## ==== ss_ : block 11 ======================================================================
  sp <- ss$params
  put("ss_N", sp$N); put("ss_K", sp$K); put("ss_KA", sp$KA); put("ss_mu", sp$mu); put("ss_Delta", sp$Delta)
  put("ss_sd_g", sp$sd_g); put("ss_beta", sp$beta); put("ss_gam", sp$gam); put("ss_rho", sp$rho)
  put("ss_share_shape", sp$share_shape); put("ss_M_small", min(sp$M)); put("ss_M_main", max(sp$M))
  put("ss_seed0", 183600)
  ss_run <- function(x, tag) {
    blocks <- list(exo = x$exo, nonrandom = x$nonrandom, rc = x$recentered, rc_small = x$recentered_small,
                   rc_exact = x$recentered_exact, ols_nonrandom = x$ols_nonrandom)
    for (k in names(blocks)) {
      s <- blocks[[k]]; if (is.null(s)) next
      pre <- paste0("ss_", tag, k, "_")
      put(paste0(pre, "mean"), s$mean); put(paste0(pre, "mcse"), s$mcse); put(paste0(pre, "sd"), s$sd)
      put(paste0(pre, "truth"), s$truth); put(paste0(pre, "bias"), s$bias); put(paste0(pre, "bias_mcse"), s$bias_mcse_units)
      put(paste0(pre, "bias_share"), s$bias_share)
      if (!is.null(s$cover)) { put(paste0(pre, "cover_rate"), s$cover$rate); put(paste0(pre, "cover_mcse"), s$cover$mcse) }
      if (!is.null(s$cover_shock)) { put(paste0(pre, "cover_er_rate"), s$cover_shock$rate); put(paste0(pre, "cover_er_mcse"), s$cover_shock$mcse) }
    }
    put(paste0("ss_", tag, "R"), x$R)
    put(paste0("ss_", tag, "rc_bias_over_nonrandom_bias"), x$recentered$bias / x$nonrandom$bias)
    put(paste0("ss_", tag, "exo_bias_over_nonrandom_bias"), x$exo$bias / x$nonrandom$bias)
  }
  ss_run(ss, ""); ss_run(ss$r2000, "r2000_"); ss_run(ss$more_shocks, "k4_")
  put("ss_r2000_seed0", 18320000); put("ss_k4_seed0", 18330000); put("ss_k4_K", ss$more_shocks$params$K)
  put("ss_k4_KA", ss$more_shocks$params$KA); put("ss_k4_cor_mu_eps", ss$more_shocks$cor_mu_eps)
  put("ss_shock_equiv_maxdiff", max(ss$shock_equiv_maxdiff, ss$r2000$shock_equiv_maxdiff, ss$more_shocks$shock_equiv_maxdiff))
  put("ss_exo_F_median", ss$exo$F_median); put("ss_nonrandom_F_median", ss$nonrandom$F_median)
  put("ss_rc_F_median", ss$recentered$F_median)
  put("ss_rc_mu_rmse", ss$recentered$mu_rmse); put("ss_rc_small_mu_rmse", ss$recentered_small$mu_rmse)
  put("ss_gapM_mean", ss$rc_gap_M$mean); put("ss_gapM_mcse", ss$rc_gap_M$mcse)
  put("ss_cor_mu_eps", ss$cor_mu_eps)

  ## ==== legacy_ : scripts 01 to 05; each rounds to the printed value ================================
  chk <- function(key, v, printed, digits = 3) {
    v <- unname(v)
    if (abs(round(v, digits) - printed) > 1e-9) stop("collect_numbers_added: ", key, " = ", v, " does not round to ", printed, call. = FALSE)
    put(key, v)
  }
  ot <- old$truth; op <- old$params; od <- old$dat
  chk("legacy_late", ot$LATE, 0.784); chk("legacy_ate", ot$ATE, 2.018); chk("legacy_att", ot$ATT, 3.056)
  chk("legacy_tsls_est", oiv$b_2sls, 0.792); chk("legacy_tsls_se", oiv$se_2sls, 0.247)
  chk("legacy_wald_est", oiv$wald, 0.792); chk("legacy_wald_se", oiv$wald_se, 0.247)
  chk("legacy_fs_est", oiv$fs_coef, 0.466); chk("legacy_fs_se", oiv$fs_se, 0.005)
  chk("legacy_itt_est", oiv$itt, 0.369); chk("legacy_itt_se", oiv$itt_se, 0.117)
  chk("legacy_F_iid", oiv$F_iid, 9483, 0); chk("legacy_eff_F", oiv$eff_F, 9486, 0)
  chk("legacy_ols_est", ools$b_ols, 12.104); chk("legacy_ols_se", ools$se_ols, 0.102)
  chk("legacy_adj_est", ools$b_adj, 5.285); chk("legacy_adj_se", ools$se_adj, 0.063)
  chk("legacy_sel_bias", ools$sel_bias, 9.048)
  chk("legacy_always_share", op$always_share, 0.421); chk("legacy_complier_share", op$complier_share, 0.464)
  chk("legacy_never_share", op$never_share, 0.115)
  chk("legacy_adj_minus_att", ools$b_adj - ot$ATT, 2.230); chk("legacy_tsls_minus_late", oiv$b_2sls - ot$LATE, 0.008)
  chk("legacy_mte_slope_liv", omte$mte_a_slope, -7.098)
  chk("legacy_mte_ate_int", omte$ate_int, 2.043); chk("legacy_mte_att_int", omte$att_int, 2.970)
  chk("legacy_mte_late_int", omte$late_int, 0.792)
  chk("legacy_late_minus_ate", ot$LATE - ot$ATE, -1.234)
  chk("legacy_w_complier", oiv$w_complier, -0.299); chk("legacy_w_complier_oracle", oiv$w_complier_oracle, -0.296)
  chk("legacy_w_all", oiv$w_all, 0.006)
  chk("legacy_mte_liv_t0", omte$mte_a_int, 5.661); chk("legacy_mte_liv_t1", -omte$mte_a_slope, 7.098)
  chk("legacy_mte_liv_slope_se", omte$mte_a_slope_se, 1.346)
  chk("legacy_mte_cf_t0", omte$cf_t0, 6.135); chk("legacy_mte_cf_t1", omte$cf_t1, 8.184)
  chk("legacy_mte_cf_ate_se", omte$cf_ate_se, 0.079); chk("legacy_mte_att_oracle", omte$att_oracle_cont, 2.922)
  chk("legacy_weak_fs_est", owk$fs_w_coef, 0.011); chk("legacy_weak_F_iid", owk$F_w_iid, 3.77, 2)
  chk("legacy_weak_eff_F", owk$F_w_hc, 3.77, 2)
  chk("legacy_weak_tsls_est", owk$b_w, 2.817); chk("legacy_weak_tsls_se", owk$se_w, 9.480)
  chk("legacy_weak_tsls_ci_lo", owk$ci_w[[1]], -15.764); chk("legacy_weak_tsls_ci_hi", owk$ci_w[[2]], 21.398)
  chk("legacy_weak_ar_left_hi", owk$ar_ci[1, 2], 15.870); chk("legacy_weak_ar_right_lo", owk$ar_ci[2, 1], 1317.636)
  chk("legacy_weak_ols_est", owk$b_ols_w, 15.9, 1); chk("legacy_weak_late_pop", owk$LATE_weak, 2.59, 2)
  chk("legacy_weak_mc_median", owk$mc_median, 3.382); chk("legacy_weak_mc_average", owk$mc_mean, 29.133)
  chk("legacy_weak_mc_cov", owk$mc_cov, 0.931)
  chk("legacy_z975", qnorm(0.975), 1.96, 2)                       # normal critical value of a 5% two-sided test
  chk("legacy_weak_mc_median_mcse", owk$mc_median_se, 0.36, 2); chk("legacy_weak_mc_cov_mcse", owk$mc_cov_se, 0.008)
  chk("legacy_mte_zero", op$t0 / op$t1, 0.75, 2)
  chk("legacy_one_minus_rho2", 1 - op$rho_wu^2, 0.51, 2)
  # recomputed (no script stores them; 01_dgp.R prints only the difference of the two adoption rates)
  a0 <- mean(od$D[od$Z == 0]); a1 <- mean(od$D[od$Z == 1])
  chk("legacy_adopt_z0", a0, 0.422); chk("legacy_adopt_z1", a1, 0.888); chk("legacy_never_sample", 1 - a1, 0.112)
  chk("legacy_adopt_z0_pct", 100 * a0, 42.2, 1); chk("legacy_adopt_z1_pct", 100 * a1, 88.8, 1)
  chk("legacy_never_sample_pct", 100 * (1 - a1), 11.2, 1)
  n
}
