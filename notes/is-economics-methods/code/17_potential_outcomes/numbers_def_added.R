# ============================================================================
# numbers_def_added.R  —  the number registry of chapter 17
#   collect_numbers_added(): a named list of finite scalars, read from the .rds files of
#   07_balance.R, 08_subclass_cem.R, 09_placebo.R and 12_genmatch.R; the numbers of scripts 01 to 04
#   and 06 are read from the stored .rds files of 01 to 04 under keys starting legacy_.
#   Written to numbers_added.json by 11_summary_added.R; checked by tests/test_numbers_fresh.R.
#   Keys: smd_<method>_<cov>, vr_<method>_<cov> (method raw, matched, ipw, ebal; cov size,
#   dig, eff, indA to indD), max_abs_smd_<method>, ebal_*, sub5_*, sub10_*, cem_*,
#   placebo_<arm>_*, legacy_*, gm_*. A *_bias key is estimate minus the true ATT of the CIA arm,
#   a legacy_*_fail_bias key is estimate minus the true ATT of the CIA-fails arm,
#   cem_estimand_shift is the true ATT of the retained adopters minus that of all adopters.
#   legacy_rct_* is the randomized pilot of 02, legacy_ps_min and _max the range of the estimated
#   propensity score, legacy_phi, _delta and _tau_base the parameters of 01_dgp.R, legacy_ss_* the
#   sample-size example of section 4.1.
# Seeds: none.
# ============================================================================
collect_numbers_added <- function() {
  d  <- readRDS("northwind.rds"); rn <- readRDS("res_naive_reg.rds")
  rm4 <- readRDS("res_matching_ipw_aipw.rds"); re <- readRDS("res_experiment.rds")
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
  # the randomized pilot (02_experiment.R). No permuted statistic reached the observed one
  # (p_perm = 0), so the Monte Carlo p-value is at most 1 / (B + 1); B is read from the script,
  # and legacy_rct_perm_p_level is the round level that section 6.2 compares the bound with.
  n$legacy_rct_est <- re$dim_est; n$legacy_rct_se <- re$se
  n$legacy_rct_ci_lo <- re$ci[1]; n$legacy_rct_ci_hi <- re$ci[2]
  n$legacy_rct_n_treated <- re$n1; n$legacy_rct_n_control <- re$n0
  ln <- grep("^B <- [0-9]+L$", readLines("02_experiment.R", warn = FALSE), value = TRUE)
  B <- as.numeric(sub("^B <- ([0-9]+)L$", "\\1", ln))
  if (length(B) != 1L || !identical(as.numeric(re$p_perm), 0))
    stop("numbers_def_added.R: the bound on the permutation p-value needs one B and p_perm = 0", call. = FALSE)
  n$legacy_rct_perm_draws <- B; n$legacy_rct_perm_p_bound <- 1 / (B + 1); n$legacy_rct_perm_p_level <- 0.001
  # truths, adoption rates and parameters of 01_dgp.R
  n$legacy_true_ate_rct <- d$truths$true_ATE_rct
  n$legacy_adopt_rate_cia <- d$truths$adopt_rate_cia; n$legacy_adopt_rate_fail <- d$truths$adopt_rate_fail
  n$legacy_phi <- d$params$phi; n$legacy_delta <- d$params$delta; n$legacy_tau_base <- d$params$tau_base
  # Study B, CIA arm (03 and 04): the naive bias, additive OLS, and the standard errors
  n$legacy_naive_se <- rn$se_naive; n$legacy_naive_bias <- rn$naive - att
  n$legacy_ols_add <- rn$ols_add; n$legacy_ols_add_se <- rn$se_ols_add; n$legacy_ols_att_se <- rn$se_ols_att
  n$legacy_match_ai_se_homo <- rm4$match_ai_se_homo
  n$legacy_ipw_ht_se <- rm4$se_ht; n$legacy_ipw_hajek_se <- rm4$se_hajek; n$legacy_aipw_se <- rm4$se_aipw
  n$legacy_ps_min <- rm4$e_range[1]; n$legacy_ps_max <- rm4$e_range[2]
  # sample size per arm for a two-sided test of two proportions (the formula of section 4.1):
  # baseline rate 2%, relative lifts of 10% and 50%, level 0.05, power 0.80, rounded up
  n$legacy_ss_alpha <- 0.05; n$legacy_ss_power <- 0.80
  ss <- function(p0, p1) (qnorm(1 - n$legacy_ss_alpha / 2) + qnorm(n$legacy_ss_power))^2 *
    (p1 * (1 - p1) + p0 * (1 - p0)) / (p1 - p0)^2
  n$legacy_ss_n_lift10 <- ceiling(ss(0.02, 0.022)); n$legacy_ss_n_lift50 <- ceiling(ss(0.02, 0.03))
  # CIA-fails arm: naive difference, interacted OLS and AIPW, each with its gap to that arm's true
  # ATT (section 6.7). 06_summary.R prints these numbers and stores none of them; the computation
  # below is the one of that script.
  obs <- d$obs
  D <- obs$D_fail; Y <- obs$Y_fail
  ATT_f <- d$truths$true_ATT_fail
  ps <- glm(D ~ size+dig+eff+ind, data = cbind(obs, D=D), family = binomial)
  e  <- predict(ps, type = "response"); w <- e/(1-e)
  dff <- cbind(obs, D=D, Y=Y)
  m0 <- predict(lm(Y ~ size+dig+eff+ind, data = dff[D==0,]), dff)
  pp <- mean(D)
  aipw_f <- mean((D*(Y-m0) - (1-D)*w*(Y-m0))/pp)
  n$legacy_aipw_fail <- aipw_f
  n$legacy_aipw_fail_bias <- aipw_f - ATT_f
  naive_f <- mean(Y[D==1]) - mean(Y[D==0])
  n$legacy_naive_fail <- naive_f; n$legacy_naive_fail_bias <- naive_f - ATT_f
  Xv <- c("size","dig","eff"); tm <- colMeans(dff[D==1, Xv]); oc <- dff
  for (v in Xv) oc[[paste0(v,"_c")]] <- oc[[v]] - tm[v]
  idm <- model.matrix(~ind, dff)[,-1,drop=FALSE]; itm <- colMeans(idm[D==1,,drop=FALSE])
  idc <- sweep(idm,2,itm,"-"); colnames(idc) <- paste0(colnames(idc),"_c"); oc <- cbind(oc, idc)
  fo <- as.formula(paste0("Y~D*(size_c+dig_c+eff_c+",paste(colnames(idc),collapse="+"),")"))
  ols_f <- coef(lm(fo, oc))[["D"]]
  n$legacy_ols_att_fail <- ols_f; n$legacy_ols_att_fail_bias <- ols_f - ATT_f
  if (round(n$legacy_aipw_fail_bias, 3) != 0.302)
    stop("numbers_def_added.R: legacy_aipw_fail_bias does not round to 0.302 (chapter 17, 6.7)", call. = FALSE)
  # genetic matching (12_genmatch.R -> res_genmatch.rds). gm_smd_<cov> (all seven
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
  # loss of the search's score-only start row; the score-only match as one pair of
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
