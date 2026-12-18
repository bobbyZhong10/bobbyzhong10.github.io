# ------------------------------------------------------------------
# numbers_def.R -- the number registry of chapter 18.
#
# collect_numbers16(dir = ".") -> named list of finite numeric scalars, read from
#   aurora_results.rds, aurora_design.rds (the inherited block, keys legacy_*), three constants
#   of the inherited 01_dgp.R read from the lines that use them (aurora_design.rds stores only
#   the total and direct effects), truth16.rds, res_obs_design.rds, res_obs_analysis.rds,
#   res_lord.rds, res_magnitude.rds, the block seeds read from the set.seed() lines of
#   04_obs_dgp.R and 07_lord_magnitude.R, and the block parameters stored in truth16.rds
#   ($obs$par from 04, $lord$par and $magnitude$par from 07).
# Nothing is estimated here and no random numbers are drawn: the list is a pure function of
# those files. 09_summary.R writes it to numbers.json; tests/test_numbers_fresh.R recomputes it.
#
# Key scheme: <block>_<object>_<field>, block in legacy (inherited Aurora experiment, seed
# 1010), obs (block O, observational arm), lord (block L), mag (block M, magnitude check).
#   *_est, *_se, *_lo, *_hi   estimate, standard error, 95% interval bounds
#   *_truth_*                 simulation truth;  dgp_* / *_seed / *_n*   design facts
#   *_in_se                   a distance divided by the relevant standard error
# USD amounts are in dollars (not thousands). Integers (sample sizes, seeds) are registered too.
# ------------------------------------------------------------------

collect_numbers16 <- function(dir = ".") {
  rd <- function(f) {
    p <- file.path(dir, f)
    if (!file.exists(p)) stop("collect_numbers16: ", f, " is missing (run 01 to 07 first)", call. = FALSE)
    readRDS(p)
  }
  code <- function(file, pattern) {
    src <- readLines(file.path(dir, file), warn = FALSE)
    hit <- Filter(length, regmatches(src, regexec(pattern, src)))
    if (length(hit) != 1L) stop("collect_numbers16: ", file, " has ", length(hit), " lines matching ", pattern, call. = FALSE)
    as.numeric(hit[[1]][-1])
  }
  out <- list()
  put <- function(k, v) {
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v)) stop("collect_numbers16: ", k, " is not one finite number", call. = FALSE)
    if (!is.null(out[[k]])) stop("collect_numbers16: duplicate key ", k, call. = FALSE)
    out[[k]] <<- unname(as.numeric(v))
  }

  ## ---- inherited Aurora experiment (01 to 03, seed 1010; files untouched) ----------------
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
  tr <- rd("truth16.rds"); dz <- rd("res_obs_design.rds"); an <- rd("res_obs_analysis.rds")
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
  # the block's DGP parameters (design_fns.R) that the text may quote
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
  out
}
