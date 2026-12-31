# ------------------------------------------------------------------
# numbers_def_experiment.R -- collect_experiment29(dir = "."): the registered numbers of the choice experiment of
# chapter 29 (sections 3.6 and 6.7), a flat named list of finite numeric scalars. 06_summary_experiment.R writes it to
# numbers_experiment.json; tests/test_numbers_experiment.R recomputes it. numbers.json holds the rest of the chapter.
#
# Reads experiment_results.rds (05_choice_experiment.R). Nothing is estimated and no random number is drawn here.
#
# Name scheme (every key starts with ce_)
#   ce_design_*   numbers of respondents, tasks, profiles, pairs and market orders; seeds; true part-worths
#   ce_I_*, ce_II_*   common tastes, price levels of design I and II: one sample (b_, se_), wtp_g and wtp_r (guarantee,
#                 rating) with standard error and interval, amce_g with its exact value; mc_ = 100,000 experiments
#   ce_het_*      heterogeneous tastes: true ratio of means, mean and median of the individual ratios; limit_ = limit of the
#                 conditional logit by source of heterogeneity and design; mxl_ = mixed logit; amcew_ = effect of Western;
#                 control_ = coverage for Western when only the price coefficient varies
#   ce_normal_*   a normal price coefficient: share below zero, spread of averages of individual ratios
#   ce_stated_*   limits when stated choices differ from market choices in scale, location or price coefficient
#   ce_pool_*     market sample, survey and pooled estimate; case a scale and constant differ, b price distorted as well, c as a with an endogenous market price
# Dollars for willingness to pay; probabilities, shares and rejection rates as fractions.
# ------------------------------------------------------------------
collect_experiment29 <- function(dir = ".") {
  p <- file.path(dir, "experiment_results.rds")
  if (!file.exists(p)) stop("collect_experiment29: experiment_results.rds is missing: run 05_choice_experiment.R first")
  R <- readRDS(p); nums <- list()
  put <- function(name, value) {
    name <- paste0("ce_", name); value <- as.numeric(value)
    if (name %in% names(nums)) stop("collect_experiment29: duplicate key ", name)
    if (length(value) != 1L || !is.finite(value)) stop("collect_experiment29: ", name, " is not a finite scalar")
    nums[[name]] <<- value
  }
  putv <- function(prefix, v) for (k in names(v)) put(paste0(prefix, gsub("[ .]", "_", k)), v[[k]])
  ratio <- function(prefix, w) {                                     # estimate, standard error and 95% interval
    put(prefix, w[["est"]]); put(paste0(prefix, "_se"), w[["se"]])
    put(paste0(prefix, "_lo"), w[["est"]] - qnorm(0.975) * w[["se"]]); put(paste0(prefix, "_hi"), w[["est"]] + qnorm(0.975) * w[["se"]])
  }

  ## ---- design ----
  D <- R$design
  put("design_respondents", D$N); put("design_tasks", D$tasks); put("design_choices", D$N * D$tasks); put("design_orders", D$orders)
  put("design_profiles", D$profiles); put("design_pairs", D$pairs)
  putv("design_seed_", D$seeds); putv("design_true_", D$truth); put("design_true_alpha", -D$truth[["price"]])
  put("design_true_wtp_g", -D$truth[["guarantee"]] / D$truth[["price"]]); put("design_true_wtp_r", -D$truth[["rating"]] / D$truth[["price"]])
  put("design_true_wtp_w", -D$truth[["western"]] / D$truth[["price"]])
  put("design_sd_western", D$sd_western); put("design_sd_alpha", D$sd_alpha)

  ## ---- common tastes ----
  for (k in c("I", "II")) {
    s <- R$common[[k]]; m <- R$common_mc[[k]]; q <- function(x) paste0(k, "_", x)
    putv(q("b_"), s$b); put(q("b_alpha"), -s$b[["price"]]); putv(q("se_"), s$se)
    ratio(q("wtp_g"), s$wtp_g); ratio(q("wtp_r"), s$wtp_r); put(q("share_neither"), s$share_neither)
    putv(q("amce_g_"), s$amce); putv(q("amce_g_true_"), s$exact)
    put(q("mc_reps"), m$reps); putv(q("mc_"), m$mean); put(q("mc_wtp_g_sd"), m$sd[["wtp_g"]]); put(q("mc_amce_sd"), m$sd[["amce"]])
  }
  put("amce_ratio_II_to_I", R$common$II$exact[["amce"]] / R$common$I$exact[["amce"]])

  ## ---- heterogeneous tastes ----
  H <- R$hetero
  putv("het_true_", H$truth)
  for (k in names(H$limit)) { put(paste0("het_limit_", k, "_wtp_g"), H$limit[[k]][["wtp_g"]]); put(paste0("het_limit_", k, "_alpha"), -H$limit[[k]][["price"]]) }
  ratio("het_clogit_wtp_g", H$clogit_wtp_g); ratio("het_mxl_ratio_of_means", H$mixed_wtp["ratio_of_means", ]); ratio("het_mxl_mean_of_ratios", H$mixed_wtp["mean_of_ratios", ])
  put("het_mxl_mean_alpha", exp(H$mixed_par[6] + exp(2 * H$mixed_par[7]) / 2)); put("het_mxl_sd_western", exp(H$mixed_par[5]))
  put("het_mxl_sd_alpha", exp(H$mixed_par[6] + exp(2 * H$mixed_par[7]) / 2) * sqrt(exp(exp(2 * H$mixed_par[7])) - 1))
  put("het_posterior_sd_alpha", H$posterior_sd); put("het_posterior_cor", H$posterior_cor)
  putv("het_amcew_", H$amce_w); putv("het_amcew_true_", H$amce_w_exact)
  putv("het_amcew_mc_", R$hetero_mc$mean); put("het_amcew_mc_sd", R$hetero_mc$sd[["amce"]]); put("het_amcew_mc_reps", R$hetero_mc$reps)
  put("het_control_amcew_true", R$control$exact); putv("het_control_", R$control$mean); put("het_control_reps", R$control$reps)
  putv("het_mxl_mc_", R$mixed_mc$mean); put("het_mxl_mc_ratio_sd", R$mixed_mc$sd[["ratio"]]); put("het_mxl_mc_mean_sd", R$mixed_mc$sd[["mean"]]); put("het_mxl_mc_reps", R$mixed_mc$reps)

  ## ---- normal price coefficient ----
  N <- R$normal
  put("normal_share_negative", N$share_negative); put("normal_density_at_zero", N$density_at_zero); put("normal_iqr_limit", N$iqr_limit)
  for (k in c("n1000", "n100000")) { put(paste0("normal_iqr_", k), N[[k]][["iqr"]]); put(paste0("normal_reps_", k), N[[k]][["reps"]]) }

  ## ---- stated against market choices ----
  putv("stated_par_", R$stated$par)
  for (k in rownames(R$stated$table)) putv(paste0("stated_", k, "_"), R$stated$table[k, ])

  ## ---- pooling ----
  P <- R$pool
  putv("pool_market_b_", P$market_b); putv("pool_market_se_", P$market_se); putv("pool_survey_b_", P$survey_b); putv("pool_survey_se_", P$survey_se)
  putv("pool_b_", P$pooled_b); putv("pool_se_", P$pooled_se); put("pool_lr", P$lr); put("pool_p", P$p)
  for (k in rownames(P$wtp_r)) ratio(paste0("pool_wtp_r_", k), P$wtp_r[k, ])
  for (k in rownames(P$wtp_g)) ratio(paste0("pool_wtp_g_", k), P$wtp_g[k, ])
  putv("pool_gain_", P$gain)
  Q <- R$pool_price
  ratio("pool_price_wtp_g_survey", Q$survey); ratio("pool_price_wtp_g_pooled", Q$pooled); ratio("pool_price_wtp_g_rating_only", Q$rating_only)
  put("pool_price_lr", Q$lr); put("pool_price_p", Q$p)
  for (k in names(R$pool_mc)) { putv(paste0("pool_mc_", k, "_"), R$pool_mc[[k]]$mean); put(paste0("pool_mc_", k, "_reps"), R$pool_mc[[k]]$reps) }

  nums
}
