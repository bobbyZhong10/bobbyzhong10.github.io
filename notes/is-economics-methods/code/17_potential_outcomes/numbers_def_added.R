# ============================================================================
# numbers_def_added.R  —  the number registry of the chapter 17 additions (Task 14)
#   collect_numbers15_added(): a named list of finite scalars, read from the .rds files of
#   07_balance.R, 08_subclass_cem.R, 09_placebo.R and 12_genmatch.R; old numbers that the new text refers
#   back to are read from the frozen .rds files of 01 to 04 under keys starting legacy_.
#   Written to numbers_added.json by 11_summary_added.R; checked by tests/test_numbers_fresh.R.
#   Keys: smd_<method>_<cov>, vr_<method>_<cov> (method raw, matched, ipw, ebal; cov size,
#   dig, eff, indA to indD), max_abs_smd_<method>, ebal_*, sub5_*, sub10_*, cem_*,
#   placebo_<arm>_*, legacy_*, gm_* (Task 14b). A *_bias key is estimate minus the true ATT of the CIA arm,
#   cem_estimand_shift is the true ATT of the retained adopters minus that of all adopters.
# Seeds: none.
# ============================================================================
collect_numbers15_added <- function() {
  d  <- readRDS("northwind.rds"); rn <- readRDS("res_naive_reg.rds")
  rm4 <- readRDS("res_matching_ipw_aipw.rds")
  b  <- readRDS("res_balance.rds"); s <- readRDS("res_subclass_cem.rds"); p <- readRDS("res_placebo.rds")
  att <- d$truths$true_ATT_cia
  n <- list()
  for (m in c("raw", "matched", "ipw", "ebal")) {
    for (i in seq_len(nrow(b$smd))) {
      n[[paste0("smd_", m, "_", b$smd$covariate[i])]] <- b$smd[[m]][i]
      n[[paste0("vr_", m, "_", b$vr$covariate[i])]]   <- b$vr[[m]][i]
    }
    n[[paste0("max_abs_smd_", m)]] <- max(abs(b$smd[[m]]))
  }
  n$ebal_att_est <- b$att_ebal$est; n$ebal_att_se <- b$att_ebal$se; n$ebal_bias <- b$att_ebal$est - att
  n$ebal_max_abs_mean_gap <- b$ebal_check$max_abs_gap; n$ebal_min_weight <- b$ebal_check$min_w
  n$sub5_est <- s$sub5$est;   n$sub5_se <- s$sub5$se;   n$sub5_bias <- s$sub5$est - att
  n$sub10_est <- s$sub10$est; n$sub10_se <- s$sub10$se; n$sub10_bias <- s$sub10$est - att
  cm <- s$cem
  n$cem_n_treated <- cm$n_treated; n$cem_n_treated_dropped <- cm$n_treated_dropped
  n$cem_n_treated_retained <- cm$n_treated - cm$n_treated_dropped
  n$cem_share_dropped <- cm$n_treated_dropped / cm$n_treated
  n$cem_n_control_retained <- cm$n_control_retained
  n$cem_att_est <- cm$att_est; n$cem_att_se <- cm$att_se
  n$cem_true_att_retained <- cm$true_att_retained
  n$cem_estimand_shift <- cm$true_att_retained - att
  n$cem_error_vs_retained <- cm$att_est - cm$true_att_retained
  for (arm in c("cia", "fail")) for (f in c("est", "se", "lo", "hi", "raw_gap"))
    n[[paste0("placebo_", arm, "_", f)]] <- p[[arm]][[f]]
  n$legacy_true_att_cia  <- d$truths$true_ATT_cia
  n$legacy_true_att_fail <- d$truths$true_ATT_fail
  n$legacy_true_ate_pop  <- d$truths$true_ATE_pop
  n$legacy_naive         <- unname(rn$naive)
  n$legacy_ols_att       <- unname(rn$ols_att)
  n$legacy_match_ai_pt   <- unname(rm4$match_ai_pt)
  n$legacy_match_ai_se   <- unname(rm4$match_ai_se)
  n$legacy_ipw_ht        <- unname(rm4$ipw_ht)
  n$legacy_ipw_hajek     <- unname(rm4$ipw_hajek)
  n$legacy_aipw          <- unname(rm4$aipw)
  # legacy_aipw_fail_bias: AIPW in the CIA-fails arm minus that arm's true ATT (the 0.302 of
  # section 6.7). Source: 06_summary.R lines 46-55, copied without change of logic; the inherited
  # script prints this number but does not store it in any .rds.
  obs <- d$obs
  D <- obs$D_fail; Y <- obs$Y_fail
  ATT_f <- d$truths$true_ATT_fail
  ps <- glm(D ~ size+dig+eff+ind, data = cbind(obs, D=D), family = binomial)
  e  <- predict(ps, type = "response"); w <- e/(1-e)
  dff <- cbind(obs, D=D, Y=Y)
  m0 <- predict(lm(Y ~ size+dig+eff+ind, data = dff[D==0,]), dff)
  pp <- mean(D)
  aipw_f <- mean((D*(Y-m0) - (1-D)*w*(Y-m0))/pp)
  n$legacy_aipw_fail_bias <- aipw_f - ATT_f
  if (round(n$legacy_aipw_fail_bias, 3) != 0.302)
    stop("numbers_def_added.R: legacy_aipw_fail_bias does not round to 0.302 (chapter 17, 6.7)", call. = FALSE)
  # Task 14b: genetic matching (12_genmatch.R -> res_genmatch.rds). gm_smd_<cov> (all seven
  # covariates), gm_max_abs_smd, gm_vr_<cov> (continuous covariates), gm_att_est, gm_att_se
  # (Abadie-Imbens), gm_bias (estimate minus true ATT), gm_bias_in_se (that over the SE),
  # gm_loss_ps_only and gm_loss_genmatch (smallest balance p-value), gm_n_treated,
  # gm_n_matched_controls (distinct controls), gm_w_<variable> (weight-matrix diagonal).
  g <- readRDS("res_genmatch.rds")
  for (v in names(g$smd)) n[[paste0("gm_smd_", v)]] <- g$smd[[v]]
  n$gm_max_abs_smd <- max(abs(g$smd))
  for (v in c("size", "dig", "eff")) n[[paste0("gm_vr_", v)]] <- g$vr[[v]]
  n$gm_att_est <- g$att$est; n$gm_att_se <- g$att$se
  n$gm_bias <- g$att$est - att; n$gm_bias_in_se <- (g$att$est - att) / g$att$se
  n$gm_loss_ps_only <- g$loss$ps_only; n$gm_loss_genmatch <- g$loss$genmatch
  n$gm_n_treated <- g$n_treated; n$gm_n_matched_controls <- g$n_matched_controls
  for (v in names(g$W)) n[[paste0("gm_w_", v)]] <- g$W[[v]]
  # fix round 1: loss of the search's score-only start row; the score-only match as one pair of
  # balance and estimate (gm_ps_*); seed sensitivity over the four searches (gm_seeds_*).
  # gm_w_size and gm_w_eff equal the package's ridge 1.49e-8, a numerical floor, not estimates.
  n$gm_loss_start_row <- g$loss$start_row
  n$gm_ps_max_abs_smd <- g$ps_only$max_abs_smd; n$gm_ps_att_est <- g$ps_only$est
  n$gm_ps_att_se <- g$ps_only$se; n$gm_ps_bias_in_se <- g$ps_only$bias_in_se
  n$gm_ps_n_matched_controls <- g$ps_only$n_matched_controls
  sr <- g$seed_runs
  n$gm_seeds_n <- nrow(sr); n$gm_seeds_n_limit_reached <- sum(sr$limit_reached)
  for (f in c("max_abs_smd", "loss", "est", "bias_in_se")) {
    k <- if (f == "est") "att_est" else f
    n[[paste0("gm_seeds_", k, "_min")]] <- min(sr[[f]]); n[[paste0("gm_seeds_", k, "_max")]] <- max(sr[[f]])
  }
  lapply(n, function(v) as.numeric(unname(v)))
}
