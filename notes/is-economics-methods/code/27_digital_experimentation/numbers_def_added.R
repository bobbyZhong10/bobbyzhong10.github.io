# ------------------------------------------------------------------
# numbers_def_added.R -- the number registry of chapter 27.
#
# collect_numbers_added(dir = ".") -> named list of finite numeric scalars, read from res_rerand.rds (07),
# res_strat_adjust.rds (08), res_noncompliance.rds (09), res_ri_strat.rds (10) and, for the legacy_ keys,
# lumen_params.rds, res_cuped.rds, res_power.rds, res_peek.rds, res_interf.rds, the target power in 02_power_mde.R and the
# four pmin(..., 0.95) lines of 05_interference.R. No random numbers are drawn: the list is a pure function of those files.
# 12_summary_added.R writes it to numbers_added.json; tests/test_numbers_added_fresh.R recomputes it.
#
# Units: revenue per user over 14 days in the currency of 01_dgp.R. Estimands: rr_, st_, adj_, ri_ finite population
# (the 4,000 users of lumen_design.rds; randomness from the assignment); nc_ super-population (fresh samples).
# Key scheme (every Monte Carlo mean or rate X_mean / X_rate has X_mcse; every simulated variance or variance ratio
# has <key>_mcse):
#   rr_*   07 rerandomization (n = 4,000, n1 = 2,000, k = 4 covariates, p_a = 0.10, a = qchisq(0.10, 4)).
#          rr_va = v_a(k, a) (Morgan and Rubin 2012, Theorem 3.1, p. 1271); rr_R2 finite-population R^2 of y0 on the
#          four covariates; rr_var_ratio_x (average of the four covariate ratios) and per covariate rr_var_ratio_<cov>,
#          theory rr_var_ratio_x_theory = rr_va; rr_var_ratio_y, theory rr_var_ratio_y_theory = 1 - (1 - va) R^2
#          (ibid., Theorem 3.2, p. 1273); *_dist = (simulation - theory) / mcse. Percent reductions in variance
#          rr_reduction_x_pct_theory = 100 (1 - va) (eq. 11), rr_reduction_y_pct_theory = 100 (1 - va) R^2 (eq. 12) and
#          their simulated counterparts. rr_acc_rate: share of complete-randomization candidates with M <= a.
#          rr_crcheck_*: complete-randomization Monte Carlo against the exact Neyman variance (should be 1).
#          rr_sd_*: true SD of tau_hat under rerandomization (sqrt of the Monte Carlo variance), exact SD under complete
#          randomization, mean Neyman SE under each design. Coverage of 95 % intervals over 2,000 accepted assignments:
#          rr_cover_neyman (usual Neyman), rr_cover_ri (randomization test, reference = 2,000 assignments with the same
#          acceptance rule), rr_cover_ri_cr (randomization test, reference = complete randomization), rr_cover_ri_inverted
#          (the inverted interval contains tau), rr_cover_neyman_cr (Neyman under complete randomization). Widths
#          rr_width_*. Single registered experiment rr_run_* (seed 253002): estimate, Neyman SE and interval, randomization
#          intervals, p-values of tau = 0, M and number of candidates; range of the randomization interval over the
#          reference seeds 253004, 253101-253103 (rr_run_ri_lo_min ... _hi_max).
#          rr_fail_*: constructed failure case (n = 100, one account with x1 = 80): acceptance rate against p_a, ratios
#          against v_a and the theory value of the outcome ratio, coverage, skewness of x1.
#   st_*   08 stratification: complete randomization (DIM) against stratified randomization (stratified estimator), and
#          post-stratification on the complete-randomization draws; exact randomization variances st_var_*_exact.
#   adj_*  08 regression adjustment on the same complete-randomization draws: DIM (unadj), Lin with x_pre, CUPED with
#          x_pre, Lin with all covariates and segment dummies (lin_all / linall); variance ratios to DIM (paired delta
#          method), coverage, mean SE; adj_lin_cuped_gap = |var(Lin) - var(CUPED)| / var(DIM) and the tolerance
#          adj_tol_lc. adj_run_*: one complete randomization (seed 253011) analysed four ways.
#          NOTE for the prose: CUPED with one pre-period covariate is adjustment without interactions; with equal arms and
#          an additive effect it and Lin's estimator coincide up to O(1/n) (Lin 2013, p. 301, item (3)).
#   nc_*   09 non-compliance: analytic truths nc_truth_*; single sample (seed 253021) nc_itt_, nc_fs_, nc_cace_ (Wald),
#          nc_tsls_, nc_pp_ (per-protocol), nc_at_ (as-treated); Monte Carlo over 1,000 samples nc_mc_*.
#   ri_*   10 randomization inference: registered experiment (seed 253031) with shares (0.5, 0.5, 0.5, 0.25); p-values
#          within / across strata for the stratified statistic and for the difference in means (B = 4,999); size on the
#          placebo outcome x_pre over 200 replications (ri_size_*).
#   legacy_* the numbers of scripts 01 to 06 from the stored .rds files (asserted against the printed values in
#          tests/test_reproduce.R).
#          legacy_rho, legacy_rho2, legacy_one_minus_rho2 exact from the DGP parameters. legacy_msprt_fprK: type I error
#          of mSPRT with K equally spaced looks, exact (numerical integration over the looks in 04_peeking.R).
#          legacy_mde_run, _mde_run_rel, _power_run: 80 % MDE in currency units and relative to the mean, analytic power of
#          the opening run; legacy_power_run_sim: its rejection rate over 2,000 simulated experiments; legacy_power_nN:
#          analytic power at N users per arm (02_power_mde.R). legacy_power_sim_plain, _cuped: rejection rates of the two
#          tests over 3,000 simulated experiments (03_cuped.R). legacy_peek_fprK: type I error of the fixed 0.05 threshold
#          with K looks, legacy_msprt_power: power of mSPRT, each over 4,000 simulated experiments (04_peeking.R).
#          legacy_order_p0, _p1: probability of ordering under the old and the new page (05_interference.R).
#          legacy_alpha, legacy_power_target and what follows from them: legacy_z_alpha, legacy_z_beta (normal quantiles
#          of the MDE formula), legacy_fwer_20 = 1 - (1 - alpha)^20 (20 independent tests of true nulls).
#          legacy_cuped_bias: mean of the 3,000 simulated CUPED estimates minus the true effect (03_cuped.R).
# Integers (sample sizes, seeds, counts) are registered too.
# ------------------------------------------------------------------

collect_numbers_added <- function(dir = ".") {
  rd <- function(f) {
    p <- file.path(dir, f)
    if (!file.exists(p)) stop("collect_numbers_added: ", f, " is missing (run 07 to 10 first)", call. = FALSE)
    readRDS(p)
  }
  r <- rd("res_rerand.rds"); sa <- rd("res_strat_adjust.rds"); nc <- rd("res_noncompliance.rds"); ri <- rd("res_ri_strat.rds")
  lp <- rd("lumen_params.rds"); cu <- rd("res_cuped.rds"); pw <- rd("res_power.rds"); pk <- rd("res_peek.rds")
  it <- rd("res_interf.rds")
  n <- list()
  put <- function(key, v) {
    v <- unname(v)
    if (!is.numeric(v) && !is.logical(v)) stop("collect_numbers_added: ", key, " is not numeric", call. = FALSE)
    v <- as.numeric(v)
    if (length(v) != 1L || !is.finite(v)) stop("collect_numbers_added: ", key, " is not a finite number", call. = FALSE)
    if (!is.null(n[[key]])) stop("collect_numbers_added: duplicate key ", key, call. = FALSE)
    n[[key]] <<- v
  }
  pm <- function(key, est, mcse) { put(key, est); put(sub("_(mean|rate)$", "_mcse", key), mcse) }

  ## ==== rr_ : block 07 ==========================================================================================
  p <- r$params
  for (k in names(p$seeds)) put(paste0("rr_seed_", k), p$seeds[[k]])
  put("rr_n", p$n); put("rr_n1", p$n1); put("rr_k", p$k); put("rr_pa", p$pa); put("rr_a", p$a); put("rr_tau", p$tau)
  put("rr_R", p$R); put("rr_B", p$B); put("rr_va", r$va); put("rr_R2", r$R2)
  pm("rr_acc_rate", r$acc_rate, r$acc_rate_mcse); put("rr_n_candidates", r$n_candidates)
  put("rr_acc_dist", (r$acc_rate - p$pa) / r$acc_rate_mcse)
  pm("rr_M_cr_mean", r$M_cr_mean, r$M_cr_mean_mcse)
  put("rr_var_ratio_x", r$var_ratio_x); put("rr_var_ratio_x_mcse", r$var_ratio_x_mcse); put("rr_var_ratio_x_theory", r$va)
  put("rr_var_ratio_x_dist", (r$var_ratio_x - r$va) / r$var_ratio_x_mcse)
  cvk <- c(x_pre = "xpre", eng = "eng", tenure = "tenure", ltv = "ltv")
  for (cv in names(cvk)) {
    put(paste0("rr_var_ratio_", cvk[[cv]]), r$var_ratio_x_each[[cv]])
    put(paste0("rr_var_ratio_", cvk[[cv]], "_mcse"), r$var_ratio_x_each_mcse[[cv]])
  }
  put("rr_var_ratio_y", r$var_ratio_y); put("rr_var_ratio_y_mcse", r$var_ratio_y_mcse)
  put("rr_var_ratio_y_theory", r$var_ratio_y_theory)
  put("rr_var_ratio_y_dist", (r$var_ratio_y - r$var_ratio_y_theory) / r$var_ratio_y_mcse)
  put("rr_reduction_x_pct_theory", 100 * (1 - r$va)); put("rr_reduction_x_pct_sim", 100 * (1 - r$var_ratio_x))
  put("rr_reduction_y_pct_theory", 100 * (1 - r$va) * r$R2); put("rr_reduction_y_pct_sim", 100 * (1 - r$var_ratio_y))
  put("rr_crcheck_var_ratio_x", r$cr_check$var_ratio_x); put("rr_crcheck_var_ratio_x_mcse", r$cr_check$var_ratio_x_mcse)
  put("rr_crcheck_var_ratio_y", r$cr_check$var_ratio_y); put("rr_crcheck_var_ratio_y_mcse", r$cr_check$var_ratio_y_mcse)
  put("rr_sd_true", r$sd$rr_true); put("rr_sd_cr_exact", r$sd$cr_exact)
  put("rr_neyman_se_rr", r$sd$neyman_se_rr); put("rr_neyman_se_cr", r$sd$neyman_se_cr)
  put("rr_neyman_se_over_true_sd", r$sd$neyman_se_rr / r$sd$rr_true)
  cv <- r$cover
  pm("rr_cover_neyman_rate", cv$neyman_rate, cv$neyman_mcse); pm("rr_cover_ri_rate", cv$ri_rate, cv$ri_mcse)
  pm("rr_cover_ri_cr_rate", cv$ri_cr_rate, cv$ri_cr_mcse); pm("rr_cover_neyman_cr_rate", cv$neyman_cr_rate, cv$neyman_cr_mcse)
  pm("rr_cover_ri_inverted_rate", cv$ri_inverted_rate, cv$ri_inverted_mcse)
  w <- r$width
  pm("rr_width_neyman_mean", w$neyman_mean, w$neyman_mcse); pm("rr_width_ri_mean", w$ri_mean, w$ri_mcse)
  pm("rr_width_ri_cr_mean", w$ri_cr_mean, w$ri_cr_mcse)
  put("rr_width_ratio_ri_neyman", w$ratio_ri_neyman); put("rr_width_ratio_ri_neyman_mcse", w$ratio_ri_neyman_mcse)
  ru <- r$run
  for (k in c("est", "se", "lo", "hi", "p_neyman", "ri_lo", "ri_hi", "ri_cr_lo", "ri_cr_hi", "p_ri", "p_ri_cr", "M", "tries"))
    put(paste0("rr_run_", k), ru[[k]])
  put("rr_run_width_neyman", ru$hi - ru$lo); put("rr_run_width_ri", ru$ri_hi - ru$ri_lo)
  put("rr_run_ri_lo_min", min(ru$ri_lo_seeds)); put("rr_run_ri_lo_max", max(ru$ri_lo_seeds))
  put("rr_run_ri_hi_min", min(ru$ri_hi_seeds)); put("rr_run_ri_hi_max", max(ru$ri_hi_seeds))
  f <- r$fail
  for (k in c("n", "n1", "k", "R", "B", "pa", "a", "va", "large", "x1_median", "x1_skew", "R2", "n_candidates"))
    put(paste0("rr_fail_", k), f[[k]])
  put("rr_fail_large_over_median", f$large / f$x1_median)
  put("rr_fail_var_ratio_y_theory", f$theory_y)
  pm("rr_fail_acc_rate", f$acc_rate, f$acc_rate_mcse)
  put("rr_fail_var_ratio_x1", f$var_ratio_x1); put("rr_fail_var_ratio_x1_mcse", f$var_ratio_x1_mcse)
  put("rr_fail_var_ratio_x2", f$var_ratio_x2); put("rr_fail_var_ratio_x2_mcse", f$var_ratio_x2_mcse)
  put("rr_fail_var_ratio_y", f$var_ratio_y); put("rr_fail_var_ratio_y_mcse", f$var_ratio_y_mcse)
  put("rr_fail_var_ratio_x1_dist", (f$var_ratio_x1 - f$va) / f$var_ratio_x1_mcse)
  put("rr_fail_var_ratio_y_dist", (f$var_ratio_y - f$theory_y) / f$var_ratio_y_mcse)
  pm("rr_fail_cover_neyman_rate", f$cover_neyman_rate, f$cover_neyman_mcse)
  pm("rr_fail_cover_ri_rate", f$cover_ri_rate, f$cover_ri_mcse)
  pm("rr_fail_large_in_treated_rate", f$large_in_treated_rate, f$large_in_treated_mcse)

  ## ==== st_ : block 08, stratification ===============================================================================
  s <- sa$strat; a <- sa$adjust; sp <- sa$params
  put("st_seed_run", sp$seeds[["run"]]); put("st_seed_mc_cr", sp$seeds[["mc_cr"]]); put("st_seed_mc_strat", sp$seeds[["mc_strat"]])
  put("st_R", s$R); put("st_n_strata", s$n_strata); put("st_R2_strata", s$R2_strata)
  for (g in seq_len(s$n_strata)) {
    put(paste0("st_n_g", g), s$n_g[g]); put(paste0("st_n1_g", g), s$n1_g[g]); put(paste0("st_share_g", g), s$shares[g])
    put(paste0("st_pop_share_g", g), s$n_g[g] / sum(s$n_g))
  }
  put("st_var_cr", s$var_cr); put("st_var_cr_mcse", s$var_cr_mcse)
  put("st_var_strat", s$var_strat); put("st_var_strat_mcse", s$var_strat_mcse); put("st_var_diff_mcse", s$var_diff_mcse)
  put("st_var_ratio", s$var_ratio); put("st_var_ratio_mcse", s$var_ratio_mcse)
  put("st_var_cr_exact", s$var_cr_exact); put("st_var_strat_exact", s$var_strat_exact)
  put("st_exact_ratio_strat_cr", s$var_strat_exact / s$var_cr_exact)
  put("st_var_poststrat", s$var_poststrat); put("st_var_poststrat_mcse", s$var_poststrat_mcse)
  put("st_var_ratio_poststrat", s$var_ratio_poststrat); put("st_var_ratio_poststrat_mcse", s$var_ratio_poststrat_mcse)
  pm("st_cover_strat_rate", s$cover_strat_rate, s$cover_strat_mcse)
  pm("st_cover_poststrat_rate", s$cover_poststrat_rate, s$cover_poststrat_mcse)
  pm("st_se_strat_mean", s$se_strat_mean, s$se_strat_mcse); pm("st_se_poststrat_mean", s$se_poststrat_mean, s$se_poststrat_mcse)
  pm("st_strat_mean", s$strat_mean, s$strat_mcse)
  put("st_run_poststrat_est", s$run_poststrat$est); put("st_run_poststrat_se", s$run_poststrat$se)

  ## ==== adj_ : block 08, regression adjustment ======================================================================
  put("adj_R", a$R); put("adj_tau", a$tau); put("adj_tol_lc", a$tol_lc); put("adj_R2_xpre", a$R2_xpre); put("adj_R2_all", a$R2_all)
  for (e in c("unadj", "lin", "cuped", "lin_all")) {
    put(paste0("adj_var_", e), a[[paste0("var_", e)]]); put(paste0("adj_var_", e, "_mcse"), a[[paste0("var_", e, "_mcse")]])
  }
  put("adj_var_diff_mcse", a$var_diff_mcse)
  put("adj_lin_cuped_gap", a$lin_cuped_gap); put("adj_lin_cuped_gap_mcse", a$lin_cuped_gap_mcse)
  vk <- c(lin = "lin", cuped = "cuped", lin_all = "linall")
  for (e in names(vk)) {
    put(paste0("adj_var_ratio_", vk[[e]]), a$var_ratio[[e]]$ratio); put(paste0("adj_var_ratio_", vk[[e]], "_mcse"), a$var_ratio[[e]]$mcse)
  }
  for (e in c("unadj", "lin", "cuped", "lin_all"))
    pm(paste0("adj_cover_", e, "_rate"), a$cover[[paste0(e, "_rate")]], a$cover[[paste0(e, "_mcse")]])
  for (e in c("unadj", "poststrat", "lin", "cuped", "lin_all")) {
    pm(paste0("adj_se_", e, "_mean"), a$se_mean[[e]], a$se_mcse[[e]])
    pm(paste0("adj_est_", e, "_mean"), a$est_mean[[e]], a$est_mcse[[e]])
  }
  put("adj_lin_minus_cuped_sd", a$lin_minus_cuped_sd)
  for (e in c("unadj", "lin", "cuped", "lin_all")) {
    put(paste0("adj_run_", e, "_est"), a$run[[e]]$est); put(paste0("adj_run_", e, "_se"), a$run[[e]]$se)
  }
  put("adj_run_theta", a$run$theta); put("adj_run_lin_minus_cuped", a$run$lin$est - a$run$cuped$est)

  ## ==== nc_ : block 09 ============================================================================================
  np <- nc$params; tr <- nc$truths
  put("nc_seed_run", np$seeds[["run"]]); put("nc_seed_mc_first", np$seeds[["mc_first"]]); put("nc_seed_mc_last", np$seeds[["mc_last"]])
  put("nc_n", np$n); put("nc_g0", np$g0); put("nc_g1", np$g1); put("nc_tau0", np$tau0); put("nc_tau1", np$tau1)
  for (k in c("cace", "itt", "fs", "ate", "pp", "at", "pp_bias", "at_bias", "ev_c", "ev_n")) put(paste0("nc_truth_", k), tr[[k]])
  put("nc_itt_est", nc$itt$est); put("nc_itt_se", nc$itt$se); put("nc_fs_est", nc$fs$est); put("nc_fs_se", nc$fs$se)
  put("nc_cace_est", nc$cace$est); put("nc_cace_se", nc$cace$se); put("nc_cace_lo", nc$cace$lo); put("nc_cace_hi", nc$cace$hi)
  put("nc_cace_covers", nc$cace$lo <= nc$truth && nc$truth <= nc$cace$hi)
  put("nc_tsls_est", nc$tsls$est); put("nc_tsls_minus_wald", nc$tsls$est - nc$itt$est / nc$fs$est)
  put("nc_pp_est", nc$pp$est); put("nc_pp_se", nc$pp$se); put("nc_at_est", nc$at$est); put("nc_at_se", nc$at$se)
  put("nc_sample_cace", nc$sample_cace); put("nc_sample_complier_share", nc$sample_complier_share)
  put("nc_n_takers", nc$n_takers); put("nc_n_treated_arm", nc$n_treated_arm)
  m <- nc$mc
  put("nc_mc_R", m$R)
  pm("nc_mc_wald_mean", m$wald_mean, m$wald_mcse); put("nc_mc_wald_sd", m$wald_sd)
  pm("nc_mc_wald_se_mean", m$wald_se_mean, m$wald_se_mcse)
  pm("nc_mc_wald_cover_rate", m$wald_cover_rate, m$wald_cover_mcse)
  pm("nc_mc_itt_mean", m$itt_mean, m$itt_mcse); pm("nc_mc_fs_mean", m$fs_mean, m$fs_mcse)
  pm("nc_mc_pp_mean", m$pp_mean, m$pp_mcse); pm("nc_mc_at_mean", m$at_mean, m$at_mcse)
  put("nc_mc_wald_bias", m$wald_mean - nc$truth); put("nc_mc_wald_bias_mcse", m$wald_mcse)
  put("nc_mc_pp_bias", m$pp_mean - nc$truth); put("nc_mc_pp_bias_mcse", m$pp_mcse)
  put("nc_mc_at_bias", m$at_mean - nc$truth); put("nc_mc_at_bias_mcse", m$at_mcse)
  put("nc_mc_tsls_gap_max", m$tsls_gap_max)

  ## ==== ri_ : block 10 ============================================================================================
  ip <- ri$params; iu <- ri$run; iz <- ri$size
  for (k in c("run", "within", "across", "sens1", "sens2", "sens3", "size_first", "size_last")) put(paste0("ri_seed_", k), ip$seeds[[k]])
  put("ri_n", ip$n); put("ri_n1", ip$n1); put("ri_tau", ip$tau); put("ri_B_main", ip$B_main); put("ri_B_size", ip$B_size)
  put("ri_R", iz$R)
  for (g in seq_along(ip$shares)) {
    put(paste0("ri_share_g", g), ip$shares[g]); put(paste0("ri_n_g", g), ip$n_g[g]); put(paste0("ri_n1_g", g), ip$n1_g[g])
  }
  put("ri_run_dim_est", iu$dim); put("ri_run_dim_se", iu$dim_se); put("ri_run_strat_est", iu$strat); put("ri_run_strat_se", iu$strat_se)
  for (k in c("p_within", "p_across", "p_within_dim", "p_across_dim")) {
    put(paste0("ri_run_", k), iu[[k]]); put(paste0("ri_run_", k, "_mcse"), iu[[paste0(k, "_mcse")]])
  }
  put("ri_run_p_within_min", min(iu$p_within_seeds)); put("ri_run_p_within_max", max(iu$p_within_seeds))
  put("ri_run_dim_null_centre_y0", iu$dim_null_centre_y0)
  pm("ri_size_within_rate", iz$within_rate, iz$within_mcse); pm("ri_size_across_rate", iz$across_rate, iz$across_mcse)
  pm("ri_size_within_dim_rate", iz$within_dim_rate, iz$within_dim_mcse)
  pm("ri_size_across_dim_rate", iz$across_dim_rate, iz$across_dim_mcse)
  pm("ri_size_placebo_dim_mean", iz$placebo_dim_mean, iz$placebo_dim_mcse)
  put("ri_size_placebo_dim_null_centre", iz$placebo_dim_null_centre)
  put("ri_size_placebo_dim_sd_across", iz$placebo_dim_sd_across)
  put("ri_size_placebo_centre_in_sd", iz$placebo_dim_null_centre / iz$placebo_dim_sd_across)

  ## ==== legacy_ : numbers of scripts 01 to 06 (stored results) ==================================================================
  put("legacy_n_run", pw$n_run)
  put("legacy_plain_est", cu$plain["est"]); put("legacy_plain_se", cu$plain["se"]); put("legacy_plain_t", cu$plain["t"])
  put("legacy_plain_p", cu$plain["p"])
  put("legacy_cuped_est", cu$cuped["est"]); put("legacy_cuped_se", cu$cuped["se"]); put("legacy_cuped_t", cu$cuped["t"])
  put("legacy_cuped_theta", cu$cuped["theta"]); put("legacy_cuped_p", cu$cuped["p"])
  put("legacy_vr_emp", cu$vr_emp); put("legacy_one_minus_rho2", cu$one_minus_rho2); put("legacy_rho", cu$rho)
  put("legacy_rho2", cu$rho^2)
  put("legacy_cuped_bias", cu$bias_cv)
  put("legacy_mde_run", pw$mde_run); put("legacy_mde_run_rel", pw$mde_run_rel)
  put("legacy_power_run", pw$power_run); put("legacy_power_run_sim", pw$emp_power_run)
  for (i in seq_len(nrow(pw$curve))) put(sprintf("legacy_power_n%d", as.integer(pw$curve$n[i])), pw$curve$power[i])
  put("legacy_power_sim_plain", cu$power["plain"]); put("legacy_power_sim_cuped", cu$power["cuped"])
  src <- grep("zb <- qnorm(", readLines(file.path(dir, "02_power_mde.R"), warn = FALSE), fixed = TRUE, value = TRUE)
  if (length(src) != 1L) stop("collect_numbers_added: the target power of 02_power_mde.R is not unique", call. = FALSE)
  target <- as.numeric(sub(".*zb <- qnorm\\(([0-9.]+)\\).*", "\\1", src))      # the power that 02_power_mde.R designs for
  put("legacy_alpha", pk$alpha); put("legacy_power_target", target)
  put("legacy_z_alpha", qnorm(1 - pk$alpha / 2)); put("legacy_z_beta", qnorm(target))
  put("legacy_fwer_20", 1 - (1 - pk$alpha)^20)
  put("legacy_n_plain", cu$n_plain); put("legacy_n_cuped", cu$n_cuped)
  put("legacy_delta", lp$delta); put("legacy_rel_lift", lp$rel_lift); put("legacy_sd_y0", lp$sd_Y0)
  put("legacy_sd_idio", lp$sd_idio)
  pm("legacy_userab_mean", it$userAB["mean"], sd(it$est$userAB) / sqrt(length(it$est$userAB)))
  put("legacy_true_ate", it$true_ate); put("legacy_userab_ratio", it$userAB["mean"] / it$true_ate)
  put("legacy_userab_bias", it$userAB["bias"]); put("legacy_order_p0", it$params["p0"]); put("legacy_order_p1", it$params["p1"])
  for (i in seq_len(nrow(pk$naive_curve))) put(paste0("legacy_peek_fpr", pk$naive_curve$looks[i]), pk$naive_curve$fpr[i])
  put("legacy_msprt_power", pk$msprt_power)
  for (i in seq_len(nrow(pk$msprt_curve))) put(paste0("legacy_msprt_fpr", pk$msprt_curve$looks[i]), pk$msprt_curve$fpr[i])
  cap <- unique(as.numeric(sub(".*pmin\\(.*, ([0-9.]+)\\).*", "\\1",
                               grep("pmin\\(.*, 0\\.95\\)", readLines(file.path(dir, "05_interference.R")), value = TRUE))))
  if (length(cap) != 1L) stop("collect_numbers_added: the order-probability cap of 05_interference.R is not unique", call. = FALSE)
  put("legacy_order_cap", cap)
  n
}
