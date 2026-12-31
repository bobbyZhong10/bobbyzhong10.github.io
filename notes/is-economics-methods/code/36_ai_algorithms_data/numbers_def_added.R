# ------------------------------------------------------------------
# numbers_def_added.R -- collect_numbers_added(dir = "."): the registered numbers of chapter 36 as a flat
# named list of finite numeric scalars. 07_summary_added.R writes it to numbers_added.json
# with chapter_kit.R's write_numbers_json(..., file = "numbers_added.json"); tests/test_numbers_added_fresh.R
# checks the file against it. The chapter has no numbers.json.
#
# Reads, in `dir`: res_hand.rds (05_hand_examples.R), res_sync.rds (06_algo_sync.R), res_genreg.rds
# (01_generated_regressor.R), res_collusion.rds (02_algo_collusion.R) and res_complements.rds
# (04_adoption_complements.R); and one design constant in the text of 04_adoption_complements.R.
#
# Name scheme
#   h34_ro_*      section 2.3 card, real option of adoption; money in USD million. Parameters I, V0, r (interest
#                 rate), g (drift of V), sigma_base, sigma_high; npv = V0 - I; per volatility k in {base, high}:
#                 h34_ro_<k>_b (root), _mult (b/(b-1)), _threshold (V*), _threshold_num (V* by numerical
#                 maximisation), _option_value (F(V0)), _wait_value (F(V0) - max(NPV, 0));
#                 h34_ro_threshold_sigma_<100 sigma, three digits> on the grid 0.10 to 0.40; h34_ro_threshold_rise
#                 = V*(high) - V*(base)
#   h34_pj_*      section 2.7 card, prediction and judgment; money in USD thousand. Parameters prior, gain, loss,
#                 q_human, q_ai, perceived_loss; cutoff = loss/(gain+loss), cutoff_perceived; posteriors
#                 post_<human|ai>_<hi|lo>; avg_act (average payoff of acting); values v_<human|ai>_<without|with>
#                 (judgment); cross (cross difference); judgment_value_<human|ai>, prediction_value_<without|with>;
#                 alt_* the contrast case (misjudged loss): alt_v_*, alt_cross
#   q34_*         section 6.2 synchronous-update control. Environment: n_sessions, tmax, m, lr, delta (discount),
#                 beta (exploration decay), tail_share, eps_tail_start, eps_end (exploration probability at the
#                 start of the last 5% and at the last step). Per session k = 1..6 (seed k):
#                 q34_sync_pbar_k, q34_sync_delta_k, q34_diff_delta_k (sync minus async Delta, same seed),
#                 q34_sync_tail_sd_k, q34_sync_mode_share_k, q34_async_tail_sd_k, q34_async_mode_share_k (tail
#                 diagnostics: sd of the average price and share of the most frequent price pair in the last 5%).
#                 Summaries: q34_sync_delta_<mean|min|max|q025|q975|sd>, q34_sync_delta_mean_mcse,
#                 q34_sync_delta_mean_pct, q34_sync_pbar_<mean|min|max>, q34_async_delta_mean_mcse,
#                 q34_diff_delta_<mean|min|max>, q34_diff_delta_mean_mcse, q34_n_sync_below_async,
#                 q34_sync_n_supra (Delta > 0.1), q34_sync_n_below_nash (Delta < 0),
#                 q34_bound (half the asynchronous mean Delta, the bound that tests/test_sync.R checks).
#                 MCSE = sd / sqrt(6).
#                 Collusion index on profits (average profit of the two firms, last 5% of steps): q34_pi_nash,
#                 q34_pi_mon (profit per firm at the two benchmark prices), q34_async_profit_delta_k (session k),
#                 q34_async_profit_delta_<mean|min|max>.
#                 One-shot benchmark on the 11-price grid: q34_grid_n_ne (number of symmetric pairs at which the
#                 price is a static best response to itself), q34_grid_ne_price_hi and q34_grid_ne_delta_hi (the
#                 higher of them and its Delta).
#   legacy_*      results of scripts 01, 02 and 04, read from their result files.
#                 legacy_<name>: the asynchronous sessions of 02_algo_collusion.R (section 6.2), from
#                 res_collusion.rds: mu (differentiation parameter of the logit demand), pnash, pmon, pbar_1..6,
#                 delta_1..6, delta_mean, delta_min, delta_max, delta_mean_pct (100 x mean), n_sessions, n_supra
#                 (Delta > 0.1), m, tmax.
#                 legacy_genreg_*: the estimates of 01_generated_regressor.R (section 6.1), from res_genreg.rds:
#                 b_naive, se_naive (OLS on the LLM measure), b_gold, se_gold (OLS on the gold sample), reliab_hat
#                 (estimated reliability), b_eiv (reliability-corrected coefficient), se_eiv (its bootstrap standard
#                 error), boot_draws (number of bootstrap draws), se_ratio (se_eiv over se_naive).
#                 legacy_compl_*: the 2 x 2 factorial of 04_adoption_complements.R (section 6.3), from
#                 res_complements.rds: ai_without, ai_with (effect of AI access without and with workflow training),
#                 interaction (their difference), interaction_se (its OLS standard error, computed here from the
#                 stored fit), error_sd (standard deviation of the error in the DGP, read from the script)
#   cited_*       numbers read in a paper (source, year, page in the key)
# A non-finite value is an error (put() stops), as in chapter_kit.R's write_numbers_json.
# ------------------------------------------------------------------
collect_numbers_added <- function(dir = ".") {
  rd <- function(f) {
    p <- file.path(dir, f)
    if (!file.exists(p)) stop(f, " is missing: run the script that writes it first")
    readRDS(p)
  }
  h <- rd("res_hand.rds"); s <- rd("res_sync.rds"); old <- rd("res_collusion.rds")
  gr <- rd("res_genreg.rds"); cm <- rd("res_complements.rds")

  nums <- list()
  put <- function(name, value) {
    if (name %in% names(nums)) stop("collect_numbers_added: duplicate key ", name)
    value <- as.numeric(value)
    if (length(value) != 1L) stop("collect_numbers_added: ", name, " is not a scalar")
    if (!is.finite(value)) stop("collect_numbers_added: ", name, " is not finite (", value, ")")
    nums[[name]] <<- value
    invisible(NULL)
  }

  ## ---- h34_ro: real option of adoption (section 2.3) ----
  R <- h$params$ro
  for (k in c("I", "V0", "r", "g", "sigma_base", "sigma_high")) put(paste0("h34_ro_", k), R[[k]])
  put("h34_ro_npv", h$ro$base$npv)
  for (k in c("base", "high")) for (f in c("b", "mult", "threshold", "threshold_num", "option_value", "wait_value"))
    put(paste0("h34_ro_", k, "_", f), h$ro[[k]][[f]])
  for (i in seq_along(R$sigma_grid))
    put(sprintf("h34_ro_threshold_sigma_%03d", round(100 * R$sigma_grid[i])), h$ro$threshold_grid[i])
  put("h34_ro_threshold_rise", h$ro$high$threshold - h$ro$base$threshold)

  ## ---- h34_pj: prediction and judgment (section 2.7) ----
  J <- h$params$pj
  for (k in c("prior", "gain", "loss", "q_human", "q_ai", "perceived_loss")) put(paste0("h34_pj_", k), J[[k]])
  put("h34_pj_cutoff", h$pj$cutoff); put("h34_pj_cutoff_perceived", h$pj$cutoff_perceived)
  for (w in c("human", "ai")) for (sg in c("hi", "lo"))
    put(paste0("h34_pj_post_", w, "_", sg), h$pj[[paste0("post_", w)]][[sg]])
  put("h34_pj_avg_act", h$pj$avg_act)
  for (w in c("human", "ai")) for (jd in c("without", "with")) {
    put(paste0("h34_pj_v_", w, "_", jd), h$pj$value[w, jd])
    put(paste0("h34_pj_alt_v_", w, "_", jd), h$pj$alt$value[w, jd])
  }
  put("h34_pj_cross", h$pj$cross); put("h34_pj_alt_cross", h$pj$alt$cross)
  for (k in c("judgment_value_human", "judgment_value_ai", "prediction_value_without", "prediction_value_with"))
    put(paste0("h34_pj_", k), h$pj[[k]])

  ## ---- q34: synchronous-update control (section 6.2) ----
  put("q34_n_sessions", length(s$seeds)); put("q34_tmax", s$Tmax); put("q34_m", s$m)
  for (k in c("lr", "delta", "beta")) put(paste0("q34_", k), s$params[[k]])
  put("q34_tail_share", s$tail_share); put("q34_eps_tail_start", s$eps_tail_start); put("q34_eps_end", s$eps_end)
  for (k in seq_along(s$seeds)) {
    put(paste0("q34_sync_pbar_", k), s$sync$pbar[k])
    put(paste0("q34_sync_delta_", k), s$sync$delta[k])
    put(paste0("q34_diff_delta_", k), s$diff[k])
    put(paste0("q34_sync_tail_sd_", k), s$sync$tail_sd[k])
    put(paste0("q34_sync_mode_share_", k), s$sync$mode_share[k])
    put(paste0("q34_async_tail_sd_", k), s$async_rerun$tail_sd[k])
    put(paste0("q34_async_mode_share_", k), s$async_rerun$mode_share[k])
  }
  put("q34_sync_delta_mean", s$delta_mean_sync); put("q34_sync_delta_min", s$delta_min_sync)
  put("q34_sync_delta_max", s$delta_max_sync); put("q34_sync_delta_q025", s$delta_q025_sync)
  put("q34_sync_delta_q975", s$delta_q975_sync); put("q34_sync_delta_sd", s$delta_sd_sync)
  put("q34_sync_delta_mean_mcse", s$delta_mcse_sync); put("q34_sync_delta_mean_pct", 100 * s$delta_mean_sync)
  put("q34_sync_pbar_mean", mean(s$sync$pbar)); put("q34_sync_pbar_min", min(s$sync$pbar))
  put("q34_sync_pbar_max", max(s$sync$pbar))
  put("q34_async_delta_mean_mcse", s$delta_mcse_async)
  put("q34_diff_delta_mean", s$diff_mean); put("q34_diff_delta_min", s$diff_min); put("q34_diff_delta_max", s$diff_max)
  put("q34_diff_delta_mean_mcse", s$diff_mcse)
  put("q34_n_sync_below_async", s$n_sync_below_async); put("q34_sync_n_supra", s$n_supra_sync)
  put("q34_sync_n_below_nash", s$n_below_nash_sync); put("q34_bound", s$bound)
  put("q34_pi_nash", s$pi_nash); put("q34_pi_mon", s$pi_mon)
  dp <- s$async_rerun$delta_profit
  for (k in seq_along(s$seeds)) put(paste0("q34_async_profit_delta_", k), dp[k])
  put("q34_async_profit_delta_mean", mean(dp)); put("q34_async_profit_delta_min", min(dp))
  put("q34_async_profit_delta_max", max(dp))
  put("q34_grid_n_ne", length(s$grid_ne)); put("q34_grid_ne_price_hi", s$grid_ne_price_hi)
  put("q34_grid_ne_delta_hi", s$grid_ne_delta_hi)

  ## ---- legacy_: the asynchronous sessions of section 6.2, read from res_collusion.rds ----
  put("legacy_mu", old$params$mu)
  put("legacy_pnash", old$pNash); put("legacy_pmon", old$pMon)
  for (k in seq_along(old$pbars)) {
    put(paste0("legacy_pbar_", k), old$pbars[k])
    put(paste0("legacy_delta_", k), old$Delta_vec[k])
  }
  put("legacy_delta_mean", old$Delta_mean)
  put("legacy_delta_min", min(old$Delta_vec)); put("legacy_delta_max", max(old$Delta_vec))
  put("legacy_delta_mean_pct", 100 * old$Delta_mean)
  put("legacy_n_sessions", length(old$pbars)); put("legacy_n_supra", sum(old$Delta_vec > 0.1))
  put("legacy_m", old$m); put("legacy_tmax", old$Tmax)

  ## ---- legacy_genreg_: the three estimates of section 6.1, read from res_genreg.rds ----
  for (k in c("b_naive", "se_naive", "b_gold", "se_gold", "reliab_hat", "b_eiv"))
    put(paste0("legacy_genreg_", k), gr[[k]])
  put("legacy_genreg_se_eiv", gr$se_eiv); put("legacy_genreg_boot_draws", gr$B)
  put("legacy_genreg_se_ratio", gr$se_eiv / gr$se_naive)

  ## ---- legacy_compl_: AI access and workflow training (section 6.3), read from res_complements.rds ----
  put("legacy_compl_ai_without", cm$effects[["AI_without_training.ai_access"]])
  put("legacy_compl_ai_with", cm$effects[["AI_with_training.ai_access"]])
  put("legacy_compl_interaction", cm$effects[["complementarity.ai_access:workflow_training"]])
  ia <- "ai_access:workflow_training"
  put("legacy_compl_interaction_se", sqrt(vcov(cm$fit)[ia, ia]))
  # the error standard deviation is a constant of the DGP: read from the rnorm(N, sd=...) term of 04
  ln <- grep("baseline_skill + rnorm(N, sd=", readLines(file.path(dir, "04_adoption_complements.R"), warn = FALSE),
             fixed = TRUE, value = TRUE)
  put("legacy_compl_error_sd", sub("^.*rnorm\\(N, sd=([0-9.]+)\\).*$", "\\1", ln))

  ## ---- cited: numbers read in Bick, Blandin and Deming (2026), source and page in the key ----
  put("cited_bickblandindeming_2026_p8443_work_use_pct", 32.1)          # employed, 18 to 64, pooled Aug and Nov 2024
  put("cited_bickblandindeming_2026_p8447_exposure_adoption_corr", 0.65) # across occupations, exposure and work use

  nums
}
