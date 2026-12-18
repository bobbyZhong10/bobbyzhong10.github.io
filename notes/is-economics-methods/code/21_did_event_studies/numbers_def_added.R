# ==================================================================================================
# numbers_def_added.R  --  the number registry of the chapter 21 additions (Task 29)
#   collect_numbers19_added(): a named list of finite scalars read from truth19_added.rds,
#   res_placebo_cg.rds, res_pretrend_equiv.rds and res_panelmatch.rds. Written to numbers_added.json by
#   14_summary_added.R; checked by tests/test_numbers_added_fresh.R. Chapter 21's old numbers stay in
#   numbers.json (G23: no legacy_ keys).
#
# Key families (every key starts with pl_, cg2_, ls_, eq_, pm_ or wt_):
#   <stem>_est, _se, _lo, _hi   estimate, SE and 95% interval of the main run. For CS fits the SE is the
#                               multiplier-bootstrap SE at the block's main seed and the interval est +/-
#                               1.96 SE; for PanelMatch the SE and the (percentile) interval are the
#                               package's block bootstrap at seed 193011
#   <stem>_se_an                analytic (influence-function) SE of the same CS estimate (no randomness)
#   <stem>_se_rng_lo, _rng_hi   smallest and largest bootstrap SE over the sensitivity seeds 193101,
#                               193201, 193301 (G22; the main seed is not among the three)
#   *_mcse                      Monte Carlo SE of a simulated rate
#   0/1 keys                    decisions (*_reject*, *_excl0)
#   em<k>                       event time e = -k
#
# Reading notes for the prose (fix round 1; key names unchanged):
#   * did's bootstrap "SE" (every CS *_se of pl_, cg2_, wt_) is did's robust scale, the interquartile range
#     of the bootstrap draws divided by 1.349, not their sd. When a few cities dominate the influence
#     function it exceeds the sd: wt_top5_share_pop is the share of the weighted fit's influence-function
#     sum of squares carried by its five largest cities. For width comparisons quote *_se_an.
#   * Which SE to quote. Placebo and control-group sentences: pl_se / cg2_*_se (seed 193021) with the
#     movement cg2_nyt_se_rng5_lo..hi over all five registered seeds, or the analytic *_se_an. Weighting
#     sentences: wt_unit_se_an and wt_pop_se_an (the bootstrap wt_*_se are registered results only). The
#     not-yet-treated estimate 0.0818 is ONE estimate with two bootstrap SEs (cg2_nyt_se, wt_unit_se: same
#     call, seeds 193021 and 193031); never present them as two estimates.
#   * cg2_diff_est = never-treated estimate MINUS not-yet-treated estimate.
#   * ls_g13_* and the figure: cohort 13, NEVER-treated controls (the identity is exact only there).
#     eq_beta_* / eq_se_*: all cohorts pooled (dynamic aggregation), NOT-YET-treated controls, long
#     differences (base e = -1). Two different objects: do not read one off the other.
#   * WARNING: the OLD registry's numbers.json keys modern_cs_es_em*_est are short-difference
#     (varying-base) coefficients; eq_beta_em* are long-difference ones. Never set them side by side
#     (flag key eq_flag_old_es_keys_short_base = 1).
#   * pl_viol_target is the estimator's bias under the added trend (its population value), not a causal
#     effect: the true effect on the placebo outcome is 0.
#   * In this design the TOST-based IU p-value (eq_p) and the folded-normal one of Dette and Schumann
#     (2024, eq. 4.4; eq_p_folded) coincide to four digits.
#   * Keys containing "posthoc" are computed after seeing the data, on sub-windows chosen after the
#     decision of record (eq_p, at the pre-fixed margin and window); they may be quoted only as post hoc.
#   * pm_se/pm_lo/pm_hi and pm_f*_se/lo/hi are PanelMatch's own block bootstrap (percentile interval);
#     pm_cond_*, pm_uncond_* its analytic methods; pm_cl_* the city-cluster bootstrap written here (the
#     interval asserted); pm_if_* the influence-function SE of the identical CS mean. pm_mc_* gives their
#     calibration over 200 fresh draws of the DGP.
# Seeds: none (reads results).
# ==================================================================================================
suppressPackageStartupMessages(library(data.table))
source("added_fns.R")
collect_numbers19_added <- function() {
  t2 <- readRDS("truth19_added.rds"); pc <- readRDS("res_placebo_cg.rds")
  pe <- readRDS("res_pretrend_equiv.rds"); pm <- readRDS("res_panelmatch.rds")
  n <- list()
  put_fit <- function(stem, f, analytic = TRUE) {
    for (k in c("est", "se", "lo", "hi")) n[[paste0(stem, "_", k)]] <<- f[[k]]
    if (analytic) n[[paste0(stem, "_se_an")]] <<- f$se_an
    n[[paste0(stem, "_se_rng_lo")]] <<- min(f$se_sens)
    n[[paste0(stem, "_se_rng_hi")]] <<- max(f$se_sens)
  }
  excl0 <- function(f) as.numeric(f$lo > 0 | f$hi < 0)

  ## ---- pl_: placebo outcome ------------------------------------------------------------------------
  put_fit("pl", pc$pl)
  n$pl_true <- t2$pl_true
  n$pl_excl0 <- excl0(pc$pl)
  put_fit("pl_viol", pc$pl_viol)
  n$pl_viol_target <- pc$pl_viol$target
  n$pl_viol_excl0 <- excl0(pc$pl_viol)
  n$pl_viol_err <- pc$pl_viol$est - pc$pl_viol$target
  n$pl_viol_slope_g13 <- t2$pl_viol_slopes[1]; n$pl_viol_slope_g19 <- t2$pl_viol_slopes[2]
  n$pl_viol_slope_g25 <- t2$pl_viol_slopes[3]

  ## ---- cg2_: second control group ------------------------------------------------------------------
  put_fit("cg2_nyt", pc$cg_nyt); put_fit("cg2_nev", pc$cg_nev)
  n$cg2_truth <- pc$truth
  n$cg2_nyt_err <- pc$cg_nyt$est - pc$truth; n$cg2_nev_err <- pc$cg_nev$est - pc$truth
  n$cg2_diff_est <- pc$cg_diff$est; n$cg2_diff_se_an <- pc$cg_diff$se_an
  for (cg in c("nyt", "nev")) {
    gr <- pc$group[[cg]]
    for (k in seq_len(nrow(gr))) {
      n[[sprintf("cg2_%s_g%d_est", cg, gr$g[k])]]   <- gr$est[k]
      n[[sprintf("cg2_%s_g%d_se_an", cg, gr$g[k])]] <- gr$se_an[k]
    }
  }

  ## ---- ls_: long vs short differences ----------------------------------------------------------------
  n$ls_identity_maxdiff <- pe$ls$identity_maxdiff
  n$ls_n_cells <- nrow(pe$ls$cmp)
  s13 <- pe$ls$short[g == 13]; l13 <- pe$ls$long[g == 13]
  for (k in seq_len(nrow(s13))) {
    n[[sprintf("ls_g13_short_em%d_est", -s13$e[k])]] <- s13$att[k]
    n[[sprintf("ls_g13_short_em%d_se", -s13$e[k])]]  <- s13$se[k]
  }
  l13p <- l13[e < -1]
  for (k in seq_len(nrow(l13p))) {
    n[[sprintf("ls_g13_long_em%d_est", -l13p$e[k])]] <- l13p$att[k]
    n[[sprintf("ls_g13_long_em%d_se", -l13p$e[k])]]  <- l13p$se[k]
  }
  ex <- function(est, se) sum(abs(est) > qnorm(0.975) * se)
  n$ls_g13_short_n <- nrow(s13); n$ls_g13_long_n <- nrow(l13p)
  n$ls_g13_short_n_excl0 <- ex(s13$att, s13$se); n$ls_g13_long_n_excl0 <- ex(l13p$att, l13p$se)
  n$ls_g13_short_se_mean <- mean(s13$se); n$ls_g13_long_se_mean <- mean(l13p$se)
  n$ls_g13_short_maxabs <- max(abs(s13$att)); n$ls_g13_long_maxabs <- max(abs(l13p$att))

  ## ---- eq_: equivalence test ---------------------------------------------------------------------------
  eq <- pe$eq; tst <- eq$test
  n$eq_margin <- eq$margin; n$eq_margin_alt <- eq$margin_alt
  ea <- pe$margin$expected_cohort_att
  n$eq_exp_att_g13 <- ea[["g13"]]; n$eq_exp_att_g19 <- ea[["g19"]]; n$eq_exp_att_g25 <- ea[["g25"]]
  n$eq_window_lo <- min(eq$e); n$eq_window_hi <- max(eq$e); n$eq_n_coef <- length(eq$e)
  n$eq_alpha <- tst$alpha
  for (k in seq_along(eq$e)) {
    n[[sprintf("eq_beta_em%d", -eq$e[k])]] <- eq$beta[k]
    n[[sprintf("eq_se_em%d", -eq$e[k])]]   <- eq$se[k]
  }
  n$eq_p <- tst$p; n$eq_reject <- as.numeric(tst$reject_nonequiv)
  n$eq_max_abs_beta <- tst$max_abs; n$eq_e_max_abs <- eq$e[tst$which_max_abs]
  n$eq_e_binding <- eq$e[tst$which_p]
  n$eq_p_folded <- eq$folded$p; n$eq_reject_folded <- as.numeric(eq$folded$reject_nonequiv)
  n$eq_p_alt <- eq$alt$p; n$eq_reject_alt <- as.numeric(eq$alt$reject_nonequiv)
  n$eq_p_alt_folded <- eq$alt_folded$p
  n$eq_slope_star <- pe$margin$s_star
  n$eq_slope_g13 <- 3 * pe$margin$s_star; n$eq_slope_g19 <- 2 * pe$margin$s_star; n$eq_slope_g25 <- pe$margin$s_star
  n$eq_nf_max_at_star <- pe$margin$nf_max_at_star
  mc <- pe$mc
  n$eq_mc_R <- mc$R
  n$eq_mc_rate_pt <- mc$rate_pt; n$eq_mc_rate_pt_mcse <- mc$rate_pt_mcse
  n$eq_mc_rate_bound <- mc$rate_bound; n$eq_mc_rate_bound_mcse <- mc$rate_bound_mcse
  n$eq_mc_rate_pt_folded <- mc$rate_pt_folded; n$eq_mc_rate_pt_folded_mcse <- mc$rate_pt_folded_mcse
  n$eq_mc_rate_bound_folded <- mc$rate_bound_folded; n$eq_mc_rate_bound_folded_mcse <- mc$rate_bound_folded_mcse
  n$eq_mc_maxabs_pt_mean <- mc$maxabs_pt_mean; n$eq_mc_maxabs_bound_mean <- mc$maxabs_bound_mean

  ## ---- pm_: PanelMatch ---------------------------------------------------------------------------------
  b <- pm$pm
  n$pm_lag <- 4; n$pm_lead_max <- max(b$leads$f)
  n$pm_n_treated <- b$n_treated; n$pm_n_nonempty <- b$n_nonempty; n$pm_share_dropped <- b$share_dropped
  n$pm_set_size_min <- b$set_size_min; n$pm_set_size_max <- b$set_size_max; n$pm_set_size_mean <- b$set_size_mean
  put_fit("pm", b$pooled, analytic = FALSE)
  n$pm_truth <- b$truth_pooled; n$pm_err <- b$pooled$est - b$truth_pooled
  for (k in seq_len(nrow(b$leads))) {
    f <- b$leads$f[k]
    for (nm in c("est", "se", "lo", "hi", "truth", "se_rng_lo", "se_rng_hi"))
      n[[sprintf("pm_f%d_%s", f, nm)]] <- b$leads[[nm]][k]
  }
  m <- pm$pm_maha
  put_fit("pm_maha", m$pooled, analytic = FALSE)
  n$pm_maha_truth <- m$truth_pooled; n$pm_maha_set_size_max <- m$set_size_max
  n$pm_maha_n_nonempty <- m$n_nonempty
  n$pm_cs_mean_e0to5 <- mean(pm$cs_e0to5$est)
  n$pm_minus_cs <- b$pooled$est - mean(pm$cs_e0to5$est)

  ## ---- wt_: unit- vs population-weighted ATT -------------------------------------------------------
  w <- pm$wt
  put_fit("wt_unit", w$unit); put_fit("wt_pop", w$pop)
  n$wt_truth_unit <- w$truth_unit; n$wt_truth_pop <- w$truth_pop; n$wt_truth_gap <- w$truth_gap
  n$wt_w_min <- w$w_min
  n$wt_diff_est <- w$diff$est; n$wt_diff_se_an <- w$diff$se_an
  n$wt_cor_pop_effect <- w$cor_pop_effect; n$wt_cor_logpop_effect <- w$cor_logpop_effect
  n$wt_ess <- w$ess; n$wt_pop_median <- w$pop_median; n$wt_pop_min <- w$pop_min; n$wt_pop_max <- w$pop_max
  n$wt_unit_err <- w$unit$est - w$truth_unit; n$wt_pop_err <- w$pop$est - w$truth_pop

  ## ---- fix round 1 -----------------------------------------------------------------------------------
  # one not-yet-treated estimate, bootstrap SE over all five registered seeds (193021, 193031, 193101/201/301)
  stopifnot(abs(pc$cg_nyt$est - w$unit$est) < 1e-15)
  se5 <- c(pc$cg_nyt$se, w$unit$se, pc$cg_nyt$se_sens, w$unit$se_sens)
  n$cg2_nyt_se_rng5_lo <- min(se5); n$cg2_nyt_se_rng5_hi <- max(se5)
  n$wt_top5_share_pop <- w$top5_share_pop; n$wt_top5_share_unit <- w$top5_share_unit
  # PanelMatch: package analytic methods per lead; cluster bootstrap; influence function
  for (meth in c("cond", "uncond")) {
    tb <- b[[meth]]
    for (k in seq_len(nrow(tb))) for (nm in c("se", "lo", "hi"))
      n[[sprintf("pm_%s_f%d_%s", meth, tb$f[k], nm)]] <- tb[[nm]][k]
  }
  cl <- b$cluster
  for (k in c("est", "se", "lo", "hi")) n[[paste0("pm_cl_", k)]] <- cl[[k]]
  n$pm_cl_se_rng_lo <- min(cl$se_sens); n$pm_cl_se_rng_hi <- max(cl$se_sens)
  for (k in seq_len(nrow(cl$leads))) for (nm in c("se", "lo", "hi"))
    n[[sprintf("pm_cl_f%d_%s", cl$leads$f[k], nm)]] <- cl$leads[[nm]][k]
  for (k in c("est", "se", "lo", "hi")) n[[paste0("pm_if_", k)]] <- b$if_mean[[k]]
  n$pm_if_f0_se <- b$if_mean$lead0$se
  n$pm_cl_excl0 <- as.numeric(cl$lo > 0 | cl$hi < 0); n$pm_pkg_excl0 <- as.numeric(b$pooled$lo > 0 | b$pooled$hi < 0)
  n$pm_se_ratio_pkg_over_cl <- b$pooled$se / cl$se
  mm <- pm$mc
  n$pm_mc_R <- mm$R
  n$pm_mc_sd_err <- mm$sd_err_pooled; n$pm_mc_sd_err_f0 <- mm$sd_err_lead0; n$pm_mc_mean_err <- mm$mean_err_pooled
  for (nm in c("boot", "cl", "if")) {
    n[[paste0("pm_mc_mean_se_", nm)]] <- mm[[paste0("mean_se_", nm)]]
    n[[paste0("pm_mc_cover_", nm)]] <- mm[[paste0("cover_", nm)]]
    n[[paste0("pm_mc_cover_", nm, "_mcse")]] <- mm[[paste0("cover_", nm, "_mcse")]]
  }
  for (nm in c("boot", "cond", "uncond", "cl", "if")) {
    n[[paste0("pm_mc_f0_mean_se_", nm)]] <- mm[[paste0("mean_se0_", nm)]]
    n[[paste0("pm_mc_f0_cover_", nm)]] <- mm[[paste0("cover0_", nm)]]
    n[[paste0("pm_mc_f0_cover_", nm, "_mcse")]] <- mm[[paste0("cover0_", nm, "_mcse")]]
  }
  # placebo rejection rates (same 200 replications)
  n$pl_mc_R <- mm$R
  n$pl_mc_cover_valid <- mm$pl_cover_valid; n$pl_mc_cover_valid_mcse <- mm$pl_cover_valid_mcse
  n$pl_mc_cover_valid_an <- mm$pl_cover_valid_an; n$pl_mc_cover_valid_an_mcse <- mm$pl_cover_valid_an_mcse
  n$pl_mc_excl_viol <- mm$pl_excl_viol; n$pl_mc_excl_viol_mcse <- mm$pl_excl_viol_mcse
  n$pl_mc_viol_mean_est <- mm$plv_mean_est
  # population gap over redraws of the full DGP (report only)
  n$wt_mc_gap_below_wmin <- mm$gap_below_wmin; n$wt_mc_gap_below_wmin_mcse <- mm$gap_below_wmin_mcse
  n$wt_mc_gap_mean <- mm$gap_mean; n$wt_mc_gap_min <- mm$gap_min; n$wt_mc_gap_max <- mm$gap_max
  # equivalence: what an honest paragraph needs
  bt <- eq$beta; Vv <- eq$V; se <- sqrt(diag(Vv)); k_b <- tst$which_p
  wstat <- drop(t(bt) %*% solve(Vv, bt))
  n$eq_wald_stat <- wstat; n$eq_wald_df <- length(bt); n$eq_wald_p <- pchisq(wstat, length(bt), lower.tail = FALSE)
  n$eq_t_binding <- bt[k_b] / se[k_b]
  n$eq_se_rank_binding <- rank(-se, ties.method = "min")[k_b]     # 1 = largest SE among the 11 leads
  n$eq_e_largest_se <- eq$e[which.max(se)]
  for (k in seq_along(eq$e)) n[[sprintf("eq_pk_em%d", -eq$e[k])]] <- tst$p_k[k]
  keep <- setdiff(seq_along(bt), k_b)
  ph1 <- equiv_tost(bt[keep], Vv[keep, keep, drop = FALSE], eq$margin)
  n$eq_posthoc_p_excl_binding <- ph1$p; n$eq_posthoc_reject_excl_binding <- as.numeric(ph1$reject_nonequiv)
  k2 <- which(eq$e %in% -6:-2)
  ph2 <- equiv_tost(bt[k2], Vv[k2, k2, drop = FALSE], eq$margin)
  n$eq_posthoc_p_em6to2 <- ph2$p; n$eq_posthoc_reject_em6to2 <- as.numeric(ph2$reject_nonequiv)
  n$eq_min_margin <- eq_min_margin(bt, Vv)
  th <- readRDS("truth.rds")$true_theta_e
  for (e0 in 0:5) n[[sprintf("eq_theta_true_e%d", e0)]] <- th[event_time == e0, theta]
  n$eq_margin_minus_max_theta_e0to5 <- eq$margin - max(th[event_time %in% 0:5, theta])
  n$eq_flag_old_es_keys_short_base <- 1
  n
}
