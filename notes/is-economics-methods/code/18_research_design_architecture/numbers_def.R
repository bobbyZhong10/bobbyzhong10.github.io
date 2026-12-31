# ------------------------------------------------------------------
# numbers_def.R -- the number registry of chapter 18.
#
# collect_numbers(dir = ".") -> named list of finite numeric scalars, read from
#   aurora_results.rds, aurora_design.rds (the randomized experiment, keys legacy_*), three
#   constants of 01_dgp.R read from the lines that use them (aurora_design.rds stores only
#   the total and direct effects), truth.rds, res_obs_design.rds, res_obs_analysis.rds,
#   res_lord.rds, res_magnitude.rds, the block seeds read from the set.seed() lines of
#   04_obs_dgp.R and 07_lord_magnitude.R, and the block parameters stored in truth.rds
#   ($obs$par from 04, $lord$par and $magnitude$par from 07); res_interaction.rds (10),
#   res_missing.rds (11) and res_missing_mc.rds (12), with the seeds of 10 and 11.
# Nothing is estimated here and no random numbers are drawn: the list is a pure function of
# those files. 09_summary.R writes it to numbers.json; tests/test_numbers_fresh.R recomputes it.
#
# Key scheme: <block>_<object>_<field>, block in legacy (randomized Aurora experiment, seed
# 1010), obs (block O, observational arm), lord (block L), mag (block M, magnitude check),
# int (block X, interaction terms), mis (block R, missing data).
#   *_est, *_se, *_lo, *_hi   estimate, standard error, 95% interval bounds
#   *_truth_*                 simulation truth;  dgp_* / *_seed / *_n*   design facts
#   *_in_se                   a distance divided by the relevant standard error
#   *_lim*                    exact probability limit (int, mis);  *_cov coverage of the 95% interval
# USD amounts are in dollars (not thousands), except block R (mis), in thousands. Integers (sample sizes, seeds) are registered too.
# ------------------------------------------------------------------

collect_numbers <- function(dir = ".") {
  rd <- function(f) {
    p <- file.path(dir, f)
    if (!file.exists(p)) stop("collect_numbers: ", f, " is missing (run 01 to 07 first)", call. = FALSE)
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

  ## ---- randomized Aurora experiment (01 to 03, seed 1010) --------------------------------
  R <- rd("aurora_results.rds"); D <- rd("aurora_design.rds"); tab <- R$table
  stopifnot(identical(tab$specification, paste0(c("difference_in_means", "baseline_adjusted", "post_treatment_control"), ".early_access")))
  put("legacy_seed", code("01_dgp.R", "^set\\.seed\\(([0-9]+)\\)$"))
  put("legacy_n", nrow(D$data)); put("legacy_n_regions", length(unique(D$data$region)))
  put("legacy_treated_share", mean(D$data$early_access))
  put("legacy_truth_total", R$truth[["total"]]); put("legacy_truth_direct", R$truth[["direct"]])
  put("legacy_dgp_direct_effect", code("01_dgp.R", "^direct_effect <- ([0-9.]+)$"))
  put("legacy_dgp_engagement_effect", code("01_dgp.R", "^engagement_effect <- ([0-9.]+)$"))
  put("legacy_dgp_engagement_shift", code("01_dgp.R", "^engagement <- ([0-9.]+) \\* early_access"))
  stopifnot(abs(out$legacy_dgp_direct_effect + out$legacy_dgp_engagement_shift * out$legacy_dgp_engagement_effect -
                  out$legacy_truth_total) < 1e-12)
  for (i in 1:3) {
    s <- c("diff", "adj", "bad")[i]
    put(paste0("legacy_", s, "_est"), tab$estimate[i]); put(paste0("legacy_", s, "_se"), tab$se[i])
  }
  put("legacy_gap_bad_minus_total", tab$estimate[3] - R$truth[["total"]])

  ## ---- block O: observational arm -------------------------------------------------------
  tr <- rd("truth.rds"); dz <- rd("res_obs_design.rds"); an <- rd("res_obs_analysis.rds")
  plan <- an$spec
  put("obs_seed", code("04_obs_dgp.R", "^set\\.seed\\(([0-9]+)\\) +# block O$"))
  put("obs_n", dz$n); put("obs_n_treated", dz$n_treated); put("obs_share_treated", dz$n_treated / dz$n)
  put("obs_n_trimmed", dz$n_trimmed); put("obs_n_used", an$n_used)
  put("obs_trim_lo", plan$trimming[["lo"]]); put("obs_trim_hi", plan$trimming[["hi"]])
  put("obs_ps_min", dz$ps_range[1]); put("obs_ps_max", dz$ps_range[2])
  put("obs_ess_control", dz$ess_control); put("obs_n_control", dz$n - dz$n_treated)
  for (v in plan$covariates) {
    put(paste0("obs_smd_raw_", v), dz$smd_raw[[v]]); put(paste0("obs_smd_adj_", v), dz$smd_adj[[v]])
    put(paste0("obs_mean_treated_", v), dz$mean_raw["treated", v]); put(paste0("obs_mean_control_", v), dz$mean_raw["control", v])
  }
  put("obs_smd_raw_max_abs", max(abs(dz$smd_raw))); put("obs_smd_adj_max_abs", max(abs(dz$smd_adj)))
  put("obs_truth_att", tr$obs$att); put("obs_truth_ate", tr$obs$ate)
  for (e in c("naive", "planned")) for (f in c("est", "se", "lo", "hi")) put(paste0("obs_", e, "_", f), an[[e]][[f]])
  put("obs_naive_bias", an$naive$est - tr$obs$att)
  put("obs_naive_bias_in_se", (an$naive$est - tr$obs$att) / an$naive$se)
  put("obs_planned_error", an$planned$est - tr$obs$att)
  put("obs_planned_error_in_se", (an$planned$est - tr$obs$att) / an$planned$se)
  put("obs_ratio_naive_to_att", an$naive$est / tr$obs$att)
  put("obs_ess_treated", dz$ess_treated); put("obs_plan_level", plan$estimator$level)
  # contrast outside the plan: the planned weights without the regression (06, after the plan)
  for (f in c("est", "se", "lo", "hi")) put(paste0("obs_wonly_", f), an$contrast_weighting_only[[f]])
  put("obs_wonly_error_in_se", (an$contrast_weighting_only$est - tr$obs$att) / an$contrast_weighting_only$se)
  put("obs_ratio_se_wonly_to_planned", an$contrast_weighting_only$se / an$planned$se)
  # the block's DGP parameters (04_obs_dgp.R) that the text may quote
  P <- tr$obs$par
  put("obs_dgp_tau_const", P$tau[["const"]]); put("obs_dgp_tau_sales", P$tau[["sales"]]); put("obs_dgp_tau_growth", P$tau[["growth"]])
  put("obs_dgp_y0_sales", P$y0[["sales"]]); put("obs_dgp_sales_median", P$sales_median)

  ## ---- block L: Lord's paradox ----------------------------------------------------------
  lo <- rd("res_lord.rds"); LP <- tr$lord$par
  put("lord_seed", code("07_lord_magnitude.R", "^set\\.seed\\(([0-9]+)\\) +# block L$"))
  put("lord_n_per_tier", lo$n_per_tier)
  put("lord_dgp_mu_std", LP$mu_std); put("lord_dgp_mu_gold", LP$mu_gold); put("lord_dgp_sd_a", LP$sd_a); put("lord_dgp_sd_e", LP$sd_e)
  put("lord_truth_change", tr$lord$change); put("lord_truth_ancova", tr$lord$ancova); put("lord_truth_reliability", tr$lord$reliability)
  put("lord_gain_est", lo$gain$est); put("lord_gain_se", lo$gain$se); put("lord_gain_t", lo$gain$est / lo$gain$se)
  put("lord_ancova_est", lo$ancova$est); put("lord_ancova_se", lo$ancova$se); put("lord_ancova_t", lo$ancova$est / lo$ancova$se)
  put("lord_ancova_slope", lo$slope$est)
  for (g in c("standard", "gold")) for (m in c("m1", "m2")) put(paste0("lord_mean_", g, "_", m), lo$means[m, g])
  put("lord_gap_m1", lo$means["m1", "gold"] - lo$means["m1", "standard"])
  put("lord_gap_m2", lo$means["m2", "gold"] - lo$means["m2", "standard"])
  put("lord_min_sales", min(lo$data$sales_m1_usd, lo$data$sales_m2_usd))

  ## ---- block M: magnitude check ---------------------------------------------------------
  mg <- rd("res_magnitude.rds")
  put("mag_seed", code("07_lord_magnitude.R", "^set\\.seed\\(([0-9]+)\\) +# block M$"))
  put("mag_n", mg$n); put("mag_n_offered", mg$n_offered)
  put("mag_itt_est", mg$itt); put("mag_itt_se", mg$itt_se); put("mag_itt_unadj_est", mg$itt_unadj); put("mag_itt_unadj_se", mg$itt_unadj_se)
  put("mag_share", mg$share); put("mag_share_se", mg$share_se)
  put("mag_implied", mg$implied); put("mag_implied_se", mg$implied_se)
  put("mag_implied_lo", mg$implied_lo); put("mag_implied_hi", mg$implied_hi); put("mag_mean_sales_pre_users", mg$mean_sales_pre_users); put("mag_implied_rel", mg$implied_rel)
  put("mag_truth_effect_users", tr$magnitude$effect_users); put("mag_truth_effect_users_sample", mg$tau_users_sample)

  ## ---- block X: interaction terms ---------------------------------------------------------
  ix <- rd("res_interaction.rds"); IP <- ix$par; LX <- ix$limits
  put("int_seed", code("10_interaction.R", "^set\\.seed\\(([0-9]+)\\) +# block X$"))
  for (k in c("N", "max_tenure", "base", "slope", "sd", "top", "curve", "peak", "limit_tenure")) put(paste0("int_dgp_", k), IP[[k]])
  cf <- function(tab, term, key) { put(paste0(key, "_est"), tab[term, "est"]); put(paste0(key, "_se"), tab[term, "se"]) }
  cf(ix$main$coef, "tool", "int_main_tool"); cf(ix$main$coef, "tenure", "int_main_tenure"); cf(ix$main$coef, "tool:tenure", "int_main_product")
  put("int_main_product_t", ix$main$coef["tool:tenure", "est"] / ix$main$coef["tool:tenure", "se"])
  cf(ix$centred, "tool", "int_centred_tool"); cf(ix$centred, "tool:I(tenure - 30)", "int_centred_product")
  cf(ix$no_tenure, "tool:tenure", "int_no_tenure_product")
  cf(ix$variant$coef, "tool", "int_variant_tool"); cf(ix$variant$coef, "tool:tenure", "int_variant_product")
  for (v in c("main", "variant")) {
    e <- ix[[v]]$effects; b <- ix[[v]]$bins; l <- LX[[if (v == "main") "linear" else "variant"]]
    for (i in seq_len(nrow(e))) {
      for (f in c("est", "se", "lo", "hi")) put(sprintf("int_%s_at%d_%s", v, e$x[i], f), e[[f]][i])
      put(sprintf("int_%s_at%d_lim", v, e$x[i]), l[["at0"]] + l[["slope"]] * e$x[i])
    }
    for (i in seq_len(nrow(b))) {
      put(sprintf("int_%s_bin%d_treated", v, i), b[i, "treated"]); put(sprintf("int_%s_bin%d_control", v, i), b[i, "control"])
      if (!is.na(b[i, "est"])) for (f in c("est", "se", "lo", "hi")) put(sprintf("int_%s_bin%d_%s", v, i, f), b[i, f])
    }
  }
  for (i in seq_len(nrow(ix$main$effects))) put(sprintf("int_truth_at%d", ix$main$effects$x[i]), ix$main$effects$truth[i])
  for (i in 1:3) put(sprintf("int_lim_bin%d", i), LX$bins[i])
  put("int_lim_slope", LX$linear[["slope"]]); put("int_lim_no_tenure_product", LX$no_tenure_slope); put("int_truth_ate", LX$ate)
  put("int_test_wald", ix$main$test[["wald"]]); put("int_test_df", ix$main$test[["df"]]); put("int_test_log10p", log10(ix$main$test[["p"]]))
  # standard error of the effect at 30 months if the covariance of the two coefficients were left out
  put("int_se30_nocov", sqrt(ix$main$coef["tool", "se"]^2 + 30^2 * ix$main$coef["tool:tenure", "se"]^2))

  ## ---- block R: missing data (thousand USD) -------------------------------------------------
  ms <- rd("res_missing.rds"); mc <- rd("res_missing_mc.rds"); MP <- ms$par
  put("mis_seed", code("11_missing.R", "^set\\.seed\\(([0-9]+)\\) +# block R, sample$"))
  for (k in names(mc$seeds)) put(paste0("mis_seed_mc_", k), mc$seeds[[k]])
  put("mis_n", ms$n); put("mis_n_recorded", ms$n_recorded); put("mis_R", mc$R); put("mis_M", MP$M)
  put("mis_dgp_gap", MP$gap); put("mis_truth", MP$bd); put("mis_dgp_bx", MP$bx); put("mis_dgp_sd", MP$sd)
  for (e in rownames(ms$sample)) for (f in c("est", "se", "lo", "hi")) put(sprintf("mis_sample_%s_%s", e, f), ms$sample[e, f])
  put("mis_sample_ipw_se_known", ms$ipw[["se_known"]]); put("mis_sample_mi_within", ms$mi[["within"]]); put("mis_sample_mi_between", ms$mi[["between"]])
  for (k in rownames(ms$limits)) for (e in colnames(ms$limits)) put(sprintf("mis_%s_lim_%s", k, e), ms$limits[k, e])
  for (k in names(ms$theorem7)) put(paste0("mis_theorem7_", k), ms$theorem7[[k]])
  for (k in names(mc$table)) { a <- mc$table[[k]]
    for (e in rownames(a)) for (f in c("mean", "sd", "mean_se", "coverage"))
      put(sprintf("mis_%s_mc_%s_%s", k, e, c(coverage = "cov", mean = "mean", sd = "sd", mean_se = "mean_se")[[f]]), a[e, f]) }
  out
}
