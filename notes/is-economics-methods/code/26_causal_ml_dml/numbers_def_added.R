# ==================================================================================================
# 26_causal_ml_dml / numbers_def_added.R  --  the number registry of the chapter
#   collect_numbers_added(): a named list of finite scalars read from res_splits.rds, res_stacking.rds,
#   res_dml_did.rds and the stored .rds files of 01 to 06 and 03b (legacy_ keys). Written to numbers_added.json by
#   11_summary_added.R; checked by tests/test_numbers_added_fresh.R. No run time enters the registry.
#
# Key families
#   rs_      repeated splits (07). rs_<L>_ with L = rf (ranger, the chapter's learner) or xgb (xgboost):
#              _est_min/_q25/_q75/_max/_iqr/_sd/_range  the S = 20 single-split estimates
#              _se_med/_se_min/_se_max                   their SEs;  _*_over_se = divided by _se_med
#              _agg_est/_agg_se/_agg_lo/_agg_hi          median aggregation (Section 4.1) and its 95% interval
#              _agg_se_over_se                           adjusted SE / median single-split SE
#              _agg_se_dml                               DoubleML 1.0.2's convention (dispersion term / n)
#              _agg_covers, _agg_covers_pop              1 if the aggregated interval covers the sample target
#                                                        rs_truth_sample (0.144) / the population target
#              _n_cover                                  how many of the 20 single-split intervals cover 0.144
#              _s1_*                                     split 1 alone (seed 243001): what one run reports
#              _rmse_l0_med, _rmse_m0_med                median over splits of the out-of-fold RMSE against the
#                                                        true l(X) and m(X)
#            Learners: rf = ranger at the chapter's 6.3 spec; xgb = xgboost (eta 0.1, max_depth 5, 200 rounds). The
#            Monte Carlo (rs_mc_) uses xgboost only, for run time: ranger at the chapter's spec takes about 28 s per
#            single-thread fit, about 6 hours for 200 x 20 x 10 fits; xgboost takes about 15 minutes.
#            Aggregation: the formula of 4.1, se = sqrt(median(se_s^2 + (est_s - est)^2)) (rs_*_agg_se); beside it
#            DoubleML 1.0.2's variant (rs_*_agg_se_dml, rs_mc_cover_agg_dml), which scales the squared deviation by
#            1/n: sqrt(median(se_s^2 + (est_s - est)^2 / n)). The variant with 1/n is equation (3.14) of
#            Chernozhukov et al. (2018), p. C30; the formula of the first is the chapter's own.
#            rs_mc_  Monte Carlo (R = 200, n = 10000, S = 20, xgb): s1 = the split-1 interval, all = every single-
#                    split interval, agg = median aggregation; *_mcse Monte Carlo standard errors; cover_diff =
#                    agg minus s1 (paired); spread_* = mean over samples of (sd, range, IQR across splits) / median
#                    SE; se_ratio_agg = mean of adjusted SE / median SE. Target: rs_truth_pop.
#   stk_     stacking (08): ONE sample (halcyon.rds) and one outer split (seed 243101); there is no Monte Carlo
#            for stacking, so every comparison below is a statement about this sample.
#            stk_<j>_ with j = glmnet, ranger, xgboost, stack: _est/_se/_lo/_hi/_covers (PLR),
#            _rmse_l0/_rmse_m0 (out-of-fold RMSE against the true nuisances), _mse_y/_mse_d (against observed Y,
#            D). stk_w_<l|m>_<learner>_mean/_min/_max: NNLS weights over the 5 outer folds.
#            stk_diff_<mse_y|mse_d|sq_l0|sq_m0>_<learner>(_se): stack minus learner, mean unit-level squared
#            error (negative = stack better), paired SE. stk_<l0|m0>_best_single/_worst_single: smallest and
#            largest single-learner RMSE; stk_<l0|m0>_stack_beats_best: 1 if the stack's RMSE is below the
#            best single learner's.
#   dd_      DML-DiD (09). dd_<s>_ with s = lin (parametric nuisances correct) or nl (both misspecified; the
#            chapter's case): _att_pop(_mcse), _att_sample, _unc_bias_pop, _share_treated; per estimator e = unc,
#            or, ipw, drpar, drml: dd_<s>_<e>_est/_se/_lo/_hi (registered panel, seed 243201);
#            dd_<s>_<e>_interval_covers_att (1/0: does that one interval contain the population ATT?) and
#            dd_<s>_<e>_est_minus_att_over_se (distance from the ATT in its own SEs). On the registered panel the
#            chapter's estimator MISSES: dd_nl_drml_interval_covers_att = 0, dd_nl_drml_est_minus_att_over_se =
#            2.11; Section 6.6 reports the miss and the Monte Carlo beside it.
#            ML nuisances are xgboost (binary:logistic for p, squared error for m), chosen for run time and used for
#            both the panel and the Monte Carlo. dd_<s>_identity_diff: own DR without cross-fitting minus DRDID.
#            dd_mc_<s>_<e>_bias/_bias_mcse/_sd/_mean_se/_rmse/_cover/_cover_mcse/_bias_over_sd (R = 300).
#   legacy_  the numbers of 01 to 06 and 03b (R 4.5.3), read from the stored .rds, never re-computed:
#            single split (res_dml.rds), naive estimators and truths (res_naive.rds, truth.rds; legacy_dim_ratio =
#            exp(legacy_dim_est), the ratio of geometric mean growth factors of Section 1), the Monte
#            Carlo of 03b (res_mc.rds; 300 draws, n = 4000, coverage against the SATE);
#            the causal forest (res_cf.rds): legacy_forest_ AIPW ATE, correlation of the estimated with the true
#            CATE, calibration test; legacy_blp_ best linear projection on size X1 and tenure X2 (_true_: the
#            same projection of the true CATE); legacy_gates_q1..q5_ group effect, SE, true group mean;
#            legacy_rate_ AUTOC; legacy_clan_ mean size and tenure of the lowest and highest CATE quintile;
#            *_minus_<a>_over_se: distance from <a> in the estimate's own SEs;
#            legacy_policy_ (res_policy.rds): net value gain over treating no one at the true tau, share treated,
#            the tree's gain as a share of the oracle's, agreement with the oracle rule, split values of the tree.
# Seeds: none (reads results).
# ==================================================================================================
collect_numbers_added <- function() {
  rs <- readRDS("res_splits.rds"); st <- readRDS("res_stacking.rds"); dd <- readRDS("res_dml_did.rds")
  old <- readRDS("res_dml.rds"); nv <- readRDS("res_naive.rds"); mco <- readRDS("res_mc.rds"); tr <- readRDS("truth.rds")
  z <- stats::qnorm(0.975)
  n <- list()
  b01 <- function(x) as.numeric(isTRUE(x))

  ## ---- rs_ ------------------------------------------------------------------------------------------------
  m <- rs$meta
  n$rs_S <- m$S; n$rs_K <- m$K; n$rs_n <- m$n
  n$rs_truth_sample <- m$truth_sample; n$rs_truth_pop <- m$truth_pop; n$rs_truth_pop_mcse <- m$truth_pop_mcse
  for (L in c("rf", "xgb")) {
    b <- rs[[L]]; e <- b$est; s <- b$se; q <- stats::quantile(e, c(0.25, 0.75), names = FALSE); sm <- stats::median(s)
    p <- function(k, v) n[[paste0("rs_", L, "_", k)]] <<- v
    p("est_min", min(e)); p("est_q25", q[1]); p("est_q75", q[2]); p("est_max", max(e))
    p("est_iqr", stats::IQR(e)); p("est_sd", stats::sd(e)); p("est_range", max(e) - min(e))
    p("se_med", sm); p("se_min", min(s)); p("se_max", max(s))
    p("range_over_se", (max(e) - min(e)) / sm); p("iqr_over_se", stats::IQR(e) / sm); p("sd_over_se", stats::sd(e) / sm)
    a <- b$agg
    p("agg_est", a$est); p("agg_se", a$se); p("agg_lo", a$est - z * a$se); p("agg_hi", a$est + z * a$se)
    p("agg_se_over_se", a$se / sm); p("agg_se_dml", b$agg_dml$se)
    p("agg_covers", b01(abs(a$est - m$truth_sample) <= z * a$se))
    p("agg_covers_pop", b01(abs(a$est - m$truth_pop) <= z * a$se))
    p("n_cover", sum(abs(e - m$truth_sample) <= z * s))
    p("s1_est", e[1]); p("s1_se", s[1]); p("s1_lo", e[1] - z * s[1]); p("s1_hi", e[1] + z * s[1])
    p("rmse_l0_med", stats::median(b$rmse_l0)); p("rmse_m0_med", stats::median(b$rmse_m0))
  }
  mc <- rs$mc; ms <- mc$summary
  n$rs_mc_R <- mc$R; n$rs_mc_n <- mc$n; n$rs_mc_S <- mc$S; n$rs_mc_target <- mc$target
  for (k in names(ms)) n[[paste0("rs_mc_", k)]] <- ms[[k]]
  n$rs_mc_se_over_sd_s1 <- ms$mean_se_s1 / ms$sd_s1
  n$rs_mc_sd_ratio_agg_s1 <- ms$sd_agg / ms$sd_s1

  ## ---- stk_ -----------------------------------------------------------------------------------------------
  n$stk_K <- st$meta$K; n$stk_V <- st$meta$V; n$stk_n <- st$meta$n; n$stk_truth_sample <- st$meta$truth_sample
  for (i in seq_len(nrow(st$est))) {
    j <- st$est$learner[i]; qq <- st$quality[st$quality$learner == j, ]
    n[[paste0("stk_", j, "_est")]] <- st$est$est[i]; n[[paste0("stk_", j, "_se")]] <- st$est$se[i]
    n[[paste0("stk_", j, "_lo")]] <- st$est$lo[i]; n[[paste0("stk_", j, "_hi")]] <- st$est$hi[i]
    n[[paste0("stk_", j, "_covers")]] <- b01(st$est$lo[i] <= st$meta$truth_sample && st$meta$truth_sample <= st$est$hi[i])
    for (k in c("rmse_l0", "rmse_m0", "mse_y", "mse_d")) n[[paste0("stk_", j, "_", k)]] <- qq[[k]]
  }
  for (nu in c("l", "m")) for (j in colnames(st$coef[[nu]])) {
    w <- st$coef[[nu]][, j]
    n[[paste0("stk_w_", nu, "_", j, "_mean")]] <- mean(w)
    n[[paste0("stk_w_", nu, "_", j, "_min")]] <- min(w); n[[paste0("stk_w_", nu, "_", j, "_max")]] <- max(w)
  }
  for (i in seq_len(nrow(st$diffs))) {
    j <- st$diffs$learner[i]
    for (k in c("mse_y", "mse_d", "sq_l0", "sq_m0")) {
      n[[paste0("stk_diff_", k, "_", j)]] <- st$diffs[[k]][i]
      n[[paste0("stk_diff_", k, "_", j, "_se")]] <- st$diffs[[paste0(k, "_se")]][i]
    }
  }
  qs <- st$quality[st$quality$learner != "stack", ]; qk <- st$quality[st$quality$learner == "stack", ]
  for (k in c("l0", "m0")) {
    col <- paste0("rmse_", k)
    n[[paste0("stk_", k, "_best_single")]] <- min(qs[[col]]); n[[paste0("stk_", k, "_worst_single")]] <- max(qs[[col]])
    n[[paste0("stk_", k, "_stack_beats_best")]] <- b01(qk[[col]] < min(qs[[col]]))
  }

  ## ---- dd_ ------------------------------------------------------------------------------------------------
  n$dd_n <- dd$meta$n; n$dd_p <- dd$meta$p; n$dd_mc_R <- dd$mc$R; n$dd_truth_N <- dd$truth$N
  for (s in c("lin", "nl")) {
    n[[paste0("dd_", s, "_att_pop")]] <- dd$truth$att_pop[[s]]
    n[[paste0("dd_", s, "_att_pop_mcse")]] <- dd$truth$att_pop_mcse[[s]]
    n[[paste0("dd_", s, "_unc_bias_pop")]] <- dd$truth$unc_bias_pop[[s]]
    pm <- dd$panel_meta[[s]]
    for (k in names(pm)) n[[paste0("dd_", s, "_", k)]] <- pm[[k]]
    pn <- dd$panel[[s]]
    for (i in seq_len(nrow(pn))) {
      e <- pn$estimator[i]; pre <- paste0("dd_", s, "_", e, "_")
      n[[paste0(pre, "est")]] <- pn$est[i]; n[[paste0(pre, "se")]] <- pn$se[i]
      n[[paste0(pre, "lo")]] <- pn$lo[i]; n[[paste0(pre, "hi")]] <- pn$hi[i]
      # the registered panel's interval against the population ATT (reported, never asserted)
      n[[paste0(pre, "interval_covers_att")]] <- b01(pn$lo[i] <= dd$truth$att_pop[[s]] && dd$truth$att_pop[[s]] <= pn$hi[i])
      n[[paste0(pre, "est_minus_att_over_se")]] <- (pn$est[i] - dd$truth$att_pop[[s]]) / pn$se[i]
    }
    n[[paste0("dd_", s, "_identity_diff")]] <- dd$identity[[s]][["diff"]]
    sm <- dd$mc$summary[dd$mc$summary$scen == s, ]
    for (i in seq_len(nrow(sm))) {
      pre <- paste0("dd_mc_", s, "_", sm$estimator[i], "_")
      for (k in c("bias", "bias_mcse", "sd", "mean_se", "rmse", "cover", "cover_mcse")) n[[paste0(pre, k)]] <- sm[[k]][i]
      n[[paste0(pre, "bias_over_sd")]] <- sm$bias[i] / sm$sd[i]
    }
  }

  ## ---- legacy_: results of 01 to 06 and 03b (stored, R 4.5.3) -----------------------------------------------------------------------------
  n$legacy_cf_est <- old$cf[["est"]]; n$legacy_cf_se <- old$cf[["se"]]
  n$legacy_dml_plr_est <- old$dml_plr[["est"]]; n$legacy_dml_plr_se <- old$dml_plr[["se"]]
  n$legacy_dml_irm_est <- old$dml_irm[["est"]]; n$legacy_dml_irm_se <- old$dml_irm[["se"]]
  n$legacy_nocf <- old$nocf; n$legacy_theta_plr_true <- old$theta_plr_true; n$legacy_ate_true <- old$ATE_true
  n$legacy_att_true <- tr$ATT
  n$legacy_irm_minus_ate_over_se <- (old$dml_irm[["est"]] - old$ATE_true) / old$dml_irm[["se"]]
  n$legacy_dim_est <- nv$dim[["est"]]; n$legacy_dim_se <- nv$dim[["se"]]
  n$legacy_dim_ratio <- exp(n$legacy_dim_est)
  n$legacy_ols_est <- nv$ols[["est"]]; n$legacy_ols_se <- nv$ols[["se"]]
  n$legacy_plugin_est <- nv$plugin[["est"]]; n$legacy_naive_fwl_est <- nv$naive_fwl[["est"]]
  ms <- mco$summ
  n$legacy_mc_R <- mco$R; n$legacy_mc_n <- mco$n; n$legacy_mc_coverage <- mco$coverage
  n$legacy_mc_bias_naive <- ms$bias[ms$method == "naive plug-in"]; n$legacy_mc_bias_dml <- ms$bias[ms$method == "DML cross-fit"]
  n$legacy_mc_sd_naive <- ms$sd[ms$method == "naive plug-in"]; n$legacy_mc_sd_dml <- ms$sd[ms$method == "DML cross-fit"]
  n$legacy_mc_mean_sate <- mco$mean_sate
  # causal forest (Section 6.4)
  cf <- readRDS("res_cf.rds")
  n$legacy_forest_ate <- cf$ate[["estimate"]]; n$legacy_forest_ate_se <- cf$ate[["std.err"]]
  n$legacy_forest_cate_cor <- cf$cate_cor
  cm <- cf$cal["mean.forest.prediction", ]; cd <- cf$cal["differential.forest.prediction", ]
  n$legacy_forest_cal_mean <- cm[["Estimate"]]; n$legacy_forest_cal_diff <- cd[["Estimate"]]
  n$legacy_forest_cal_diff_t <- cd[["t value"]]
  n$legacy_forest_cal_diff_minus_one_over_se <- (cd[["Estimate"]] - 1) / cd[["Std. Error"]]
  for (v in list(c("size", "X1"), c("tenure", "X2"))) {
    b <- cf$blp[v[2], "Estimate"]; s <- cf$blp[v[2], "Std. Error"]; b0 <- cf$blp_oracle[[v[2]]]
    n[[paste0("legacy_blp_", v[1])]] <- b; n[[paste0("legacy_blp_", v[1], "_se")]] <- s
    n[[paste0("legacy_blp_true_", v[1])]] <- b0
    n[[paste0("legacy_blp_", v[1], "_minus_true_over_se")]] <- (b - b0) / s
  }
  for (g in 1:5) {
    r <- cf$gates[g, ]; pre <- paste0("legacy_gates_q", g, "_")
    n[[paste0(pre, "est")]] <- r[["est"]]; n[[paste0(pre, "se")]] <- r[["se"]]; n[[paste0(pre, "true")]] <- r[["tau_true"]]
    n[[paste0(pre, "est_minus_true_over_se")]] <- (r[["est"]] - r[["tau_true"]]) / r[["se"]]
  }
  n$legacy_rate_est <- cf$rate[["estimate"]]; n$legacy_rate_se <- cf$rate[["se"]]
  for (q in list(c("lowest", "bottom"), c("highest", "top"))) {
    n[[paste0("legacy_clan_", q[1], "_size")]] <- cf$clan[q[2], "X1_size"]
    n[[paste0("legacy_clan_", q[1], "_tenure")]] <- cf$clan[q[2], "X2_tenure"]
  }
  # policy tree (Section 6.5): node 1 splits on tenure, nodes 2 (short tenure) and 3 (long tenure) on size
  po <- readRDS("res_policy.rds"); nd <- po$tree$nodes
  stopifnot(identical(po$tree$columns, c("size_X1", "tenure_X2")),
            identical(vapply(nd[1:3], function(x) x$split_variable, 1), c(2, 1, 1)))
  for (k in c("all", "tree", "oracle")) n[[paste0("legacy_policy_gain_", k)]] <- po$true_gain[[k]]
  for (k in c("tree", "oracle")) n[[paste0("legacy_policy_share_", k)]] <- po$share[[k]]
  n$legacy_policy_tree_gain_over_oracle_gain <- po$true_gain[["tree"]] / po$true_gain[["oracle"]]
  n$legacy_policy_agree_oracle <- po$agree_oracle
  n$legacy_policy_split_tenure <- nd[[1]]$split_value
  n$legacy_policy_split_size_short_tenure <- nd[[2]]$split_value
  n$legacy_policy_split_size_long_tenure <- nd[[3]]$split_value
  n
}
