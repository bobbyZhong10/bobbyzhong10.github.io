# ==================================================================================================
# numbers_def_added.R  --  the number registry of the chapter 23 additions (Task 32)
#   collect_numbers21_added(): a named list of finite scalars read from res_placebo_cutoffs.rds,
#   res_pred_outcome.rds, and (plot block, deterministic) plot_numbers() on aster_R1.rds plus the old key
#   r1_sharp_est of numbers.json. Written to numbers_added.json by 12_summary_added.R; checked by
#   tests/test_numbers_added_fresh.R. The old numbers stay in numbers.json (no legacy_ keys).
#
# Key families (every key starts with pc_, pred_ or plot_):
#   pc_<s><j>_*        placebo cutoff on side s (l: x < 80, r: x >= 80) at that side's j/6 quantile of the
#                      score (pc_r1 does not exist: 81.617 lies within h of 80 and is dropped). Fields:
#                      _cutoff, _est (conventional), _est_bc, _se_rob, _ci_lo/_ci_hi (robust 95%), _p_rob,
#                      _h, _n_left/_n_right (effective n), _excl0 (1 = robust interval excludes 0)
#   pc_*               summaries of the R1 run: _m, _n_excl0, _share_excl0, _expected_excl0 (0.05 m),
#                      _p_any_indep (1 - 0.95^m: chance of >= 1 rejection if the m tests were independent),
#                      _any_raw / _any_holm (0/1), _min_p, _holm_min_p
#   pc_v1_*, pc_v2_*   the same for the constructed violations on the same sample and cutoffs: V1 = 0.20 step
#                      at every band edge 50, 55, ..., 95 (incl. 80); V2 = 0.10 step at 80 only. _at80_*: the
#                      RD at 80 (conventional est, robust CI), _target: what it estimates (0.20 + delta)
#   pc_mc_<sc>_*       Monte Carlo, 1000 draws of the R1 world, procedure as a whole (own h, own cutoffs);
#                      sc in valid, v1, v2: _any_raw, _any_holm (familywise rejection rates), _per_test (share
#                      of single placebo tests rejecting), _p_ge3 (share of draws with >= 3 rejections: the
#                      false-alarm rate of the brief's rule), _mean_m, _main_mean/_main_bias/_main_reject
#                      (RD at 80); *_mcse Monte Carlo SE. pc_mc_v1_near_rate / _far_rate: single-cutoff
#                      rejection rate under V1 for cutoffs < 0.5 / >= 0.5 score points from a band edge
#   pred_*             predicted outcome on aster_R1c.rds: OLS of y on gmv_prev and tenure (all 12,000
#                      sellers), _coef_*, _r2; RD of the prediction: _est, _est_bc, _se_rob, _ci_lo/_ci_hi,
#                      _p_rob, _h, _excl0; pred_cf_* the 2-fold cross-fitted prediction; pred_diff_cf_minus_full
#   pred_v3_*, pred_v3twin_*   the same on the sorting violation (seed 213001) and its unsorted twin, plus
#                      _y_est/_y_ci_lo/_y_ci_hi (RD on y), _density_p (rddensity), pred_v3_share_moved
#   pred_mc_<sc>_*     Monte Carlo (1000 draws): _reject (rate the prediction's robust CI excludes 0), _mcse,
#                      _pred_mean, _y_bias (RD on y minus 0.20)
#   plot_*             the two pictures of fig_23_rdplot_styles.svg (R1 data): _nbins_*, _width_*, _poly_p,
#                      _poly_jump (= old r1_poly4_est), _gap_poly_minus_local and _ratio_poly_to_local
#                      (against old r1_sharp_est), _small_gap_adjacent / _large_gap_adjacent (mean of the
#                      first bin right of 80 minus the last bin left of 80); plot_mc_*: poly-4 jump and local
#                      estimate over the 1000 valid draws (_mean, _sd, _rmse around 0.20, _share_poly_farther)
# Integers (counts, seeds) are registered too; the number checker ignores them.
# Seeds: none (reads results).
# ==================================================================================================
source("added_fns.R")
collect_numbers21_added <- function() {
  pc <- readRDS("res_placebo_cutoffs.rds"); pr <- readRDS("res_pred_outcome.rds")
  R1 <- readRDS("aster_R1.rds"); nj <- jsonlite::read_json("numbers.json")
  n <- list()
  put <- function(k, v) {
    if (k %in% names(n)) stop("collect_numbers21_added: duplicate key ", k, call. = FALSE)
    if (is.logical(v)) v <- as.numeric(v)
    if (!(is.numeric(v) && length(v) == 1L && is.finite(v))) stop("collect_numbers21_added: ", k, " is not a finite scalar", call. = FALSE)
    n[[k]] <<- as.numeric(v)
  }
  put_tab <- function(prefix, tab) {
    for (i in seq_len(nrow(tab))) {
      st <- paste0(prefix, if (tab$side[i] == "left") "l" else "r", tab$q_index[i])
      for (f in c("cutoff", "est", "est_bc", "se_rob", "ci_lo", "ci_hi", "p_rob", "h", "n_left", "n_right", "excl0"))
        put(paste0(st, "_", f), tab[[f]][i])
    }
  }
  put_summ <- function(prefix, s) for (f in names(s)) put(paste0(prefix, f), s[[f]])

  ## ---- pc_: placebo cutoffs ------------------------------------------------------------------------
  put("pc_cutoff", pc$cutoff); put("pc_h_select", pc$h_select); put("pc_k", pc$k); put("pc_alpha", pc$alpha)
  put_tab("pc_", pc$main$table); put_summ("pc_", pc$main$summary)
  for (v in c("v1", "v2")) {
    V <- pc[[v]]; pfx <- paste0("pc_", v, "_")
    put(paste0(pfx, "delta"), V$delta); put(paste0(pfx, "target"), V$target)
    put_tab(pfx, V$table); put_summ(pfx, V$summary)
    for (f in c("est", "ci_lo", "ci_hi", "p_rob", "h")) put(paste0(pfx, "at80_", f), V$at80[[f]])
    # estimate minus the true badge effect (target - delta = 0.20): what the violation does to the RD of record
    put(paste0(pfx, "at80_err_vs_badge"), V$at80$est - (V$target - V$delta))
  }
  for (i in seq_len(nrow(pc$v1$table))) {
    st <- paste0("pc_v1_", if (pc$v1$table$side[i] == "left") "l" else "r", pc$v1$table$q_index[i])
    put(paste0(st, "_dist_edge"), pc$v1$table$dist_edge[i])
  }
  mc <- pc$mc
  put("pc_mc_R", mc$R); put("pc_mc_n_failed", mc$n_failed)
  put("pc_mc_seed_first", min(mc$seeds)); put("pc_mc_seed_last", max(mc$seeds))
  for (sc in c("valid", "v1", "v2")) {
    s <- mc[[sc]]
    for (f in c("any_raw", "any_raw_mcse", "any_holm", "any_holm_mcse", "per_test", "mean_n_excl0", "p_ge3", "p_ge3_mcse",
                "mean_m", "min_m", "max_m", "main_mean", "main_sd", "main_bias", "main_reject"))
      put(paste0("pc_mc_", sc, "_", f), s[[f]])
  }
  for (f in c("near_rate", "near_n", "far_rate", "far_n")) put(paste0("pc_mc_v1_", f), mc$v1[[f]])

  ## ---- pred_: predicted outcome --------------------------------------------------------------------
  put_pred <- function(pfx, o) {
    put(paste0(pfx, "n"), o$n); put(paste0(pfx, "r2"), o$r2)
    put(paste0(pfx, "coef_intercept"), o$coef[["(Intercept)"]])
    put(paste0(pfx, "coef_gmv_prev"), o$coef[["gmv_prev"]]); put(paste0(pfx, "coef_tenure"), o$coef[["tenure"]])
    for (f in c("est", "est_bc", "se_rob", "ci_lo", "ci_hi", "p_rob", "h", "n_left", "n_right", "excl0")) {
      put(paste0(pfx, f), o$rd[[f]]); put(paste0(pfx, "cf_", f), o$rd_cf[[f]])
    }
    put(paste0(pfx, "diff_cf_minus_full"), o$diff_cf_minus_full)
    if (!is.null(o$y_rd)) {
      put(paste0(pfx, "y_est"), o$y_rd$est); put(paste0(pfx, "y_ci_lo"), o$y_rd$ci_lo); put(paste0(pfx, "y_ci_hi"), o$y_rd$ci_hi)
      put(paste0(pfx, "y_p_rob"), o$y_rd$p_rob); put(paste0(pfx, "density_p"), o$density_p)
    }
  }
  put("pred_fold_seed", pr$fold_seed); put("pred_truth", pr$truth)
  put_pred("pred_", pr$main); put_pred("pred_v3_", pr$v3); put_pred("pred_v3twin_", pr$v3twin)
  put("pred_v3_share_moved", pr$v3$share_moved); put("pred_v3_n_moved", pr$v3$n_moved); put("pred_v3_seed", pr$v3$seed)
  put("pred_v3_lo", pr$v3$lo); put("pred_v3_a_min", pr$v3$a_min)
  put("pred_mc_R", pr$mc$R); put("pred_mc_n_failed", pr$mc$n_failed)
  for (sc in c("valid", "v3")) for (f in c("reject", "reject_mcse", "pred_mean", "pred_sd", "y_mean", "y_bias"))
    put(paste0("pred_mc_", sc, "_", f), pr$mc[[sc]][[f]])

  ## ---- plot_: two ways of drawing the RD plot --------------------------------------------------------
  pn <- plot_numbers(R1$dat$score, R1$dat$y_sharp, R1$meta$c_cut)
  put("plot_nbins_small", PLOT_NBINS_SMALL); put("plot_nbins_large", PLOT_NBINS_LARGE); put("plot_poly_p", PLOT_POLY_P)
  for (f in c("small_width_left", "small_width_right", "large_width_left", "large_width_right", "small_gap_adjacent",
              "large_gap_adjacent")) put(paste0("plot_", f), pn[[f]])
  put("plot_poly_jump", pn$poly$jump)
  put("plot_gap_poly_minus_local", pn$poly$jump - nj$r1_sharp_est)
  put("plot_ratio_poly_to_local", pn$poly$jump / nj$r1_sharp_est)
  for (f in names(mc$plot)) put(paste0("plot_mc_", f), mc$plot[[f]])
  n
}
