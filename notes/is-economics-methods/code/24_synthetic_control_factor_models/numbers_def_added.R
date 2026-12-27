# ------------------------------------------------------------------
# numbers_def_added.R -- the number registry of block S5 (scripts 09 and 10) of chapter 24.
#
# collect_numbers_added(dir = ".") -> named list of finite numeric scalars, read from res_event.rds
# (09_event_study.R) and res_event_mc.rds (10_event_mc.R). Nothing is estimated here and no random
# numbers are drawn. 12_summary_added.R writes it to numbers_added.json; the numbers of S1 to S4 are in
# numbers.json (numbers_def.R). tests/test_numbers_added_fresh.R recomputes it and compares.
#
# Key scheme (returns in percent): s5_<design>_*, design in spread (event windows do not overlap),
# shared (one event day), leak (spread, 40% of the effect before the window).
#   *_est_<model>, *_se_<model>, *_sdx_<model>   mean CAR over event days -1 to 1, its cross-sectional standard
#                        error, the exact sd given the market path; model in market, adjusted, mean
#   *_se_ts              time-series standard error of the portfolio (market model)
#   *_t_<test>, *_p_<test>   statistic and p-value; test in cs (cross-sectional t), patell, bmp, rank (variance of
#                        a uniform rank), ts (portfolio t), kp (bmp adjusted by rbar), rank_ts (rank test with the
#                        time-series sd of the daily mean rank)
#   *_rbar               average pairwise correlation of the estimation-window abnormal returns
#   *_raw, *_mkt         mean unadjusted window return; mean market return over the same days
#   *_shift_mean, *_shift_adjusted   error that the two restricted models make at the true alpha_i, mu_i
#   *_pre_est, _pre_se, _pre_sdx     mean CAR over event days -10 to -2
#   *_c_mean             mean of the variance factor c_i (Proposition 4); *_se_ratio_c = sqrt(c_mean / 3)
#   *_se_understate_pct  by how many percent the standard error is too small when c_i is replaced by 3
#   s5_shared_conformal_p, _p_block  conformal p-values of the portfolio (all placements; cyclic shifts);
#                        _p_signed: all placements, |sum of the 3 gaps|; _gap1.._gap3 the portfolio's event-day gaps
#   s5_th_*              closed forms (ev_theory): lam_* factors, n_eff, rej_* approximate rejection rates
#   s5_arith_*           c = h + h^2/120 for windows of 3 and 250 days, se_ratio = sqrt(c / h), share of c
#                        that comes from estimated parameters; drift_* = 0.01 percent per day times the days
#   s5_mc_<world>_rej_<test>   rejection rate at 5% under no effect, 2,000,000 replications; _mcse_ its
#                        Monte Carlo standard error; world in spread, variance, shared; _sd_mean_car, _rbar;
#                        s5_mc_control_*: the control variate of s5_mc_shared_rej_bmp (header of 10_event_mc.R)
# ------------------------------------------------------------------
collect_numbers_added <- function(dir = ".") {
  r <- readRDS(file.path(dir, "res_event.rds")); mc <- readRDS(file.path(dir, "res_event_mc.rds")); d <- r$design
  n <- list()
  put <- function(k, v) {
    if (k %in% names(n)) stop("collect_numbers_added: duplicate key ", k, call. = FALSE)
    if (!(is.numeric(v) && length(v) == 1L && is.finite(v))) stop("collect_numbers_added: ", k, " is not a finite scalar", call. = FALSE)
    n[[k]] <<- as.numeric(unname(v))
  }
  ## design
  put("s5_seed", r$seed); put("s5_n_firms", d$n_firms); put("s5_n_days", d$n_days); put("s5_t_est", diff(d$est_w) + 1)
  put("s5_mkt_mean", d$mkt_mean); put("s5_mkt_sd", d$mkt_sd); put("s5_alpha_sd", d$alpha_sd); put("s5_mu_lo", d$mu_lo)
  put("s5_mu_hi", d$mu_hi); put("s5_sigma_lo", d$sigma_lo); put("s5_sigma_hi", d$sigma_hi); put("s5_rho", d$rho)
  put("s5_tau", d$tau); put("s5_leak_share", d$leak); put("s5_leak_before", r$truth$leak_before); put("s5_leak_in", r$truth$leak_in)
  put("s5_shared_event", d$shared_event); put("s5_mu_mean", r$mu_mean); put("s5_sigma_mean", r$sigma_mean)
  ## estimates
  for (w in c("spread", "shared", "leak")) {
    x <- r[[w]]; key <- function(s) paste0("s5_", w, "_", s)
    for (m in names(x$models)) { put(key(paste0("est_", m)), x$models[[m]]$est); put(key(paste0("se_", m)), x$models[[m]]$se)
                                 put(key(paste0("sdx_", m)), x$models[[m]]$sd_exact) }
    put(key("se_ts"), x$tests$se_ts); put(key("rbar"), x$tests$rbar)
    for (t in names(x$tests$stat)) { put(key(paste0("t_", t)), x$tests$stat[[t]]); put(key(paste0("p_", t)), x$tests$p[[t]]) }
    put(key("raw"), x$raw); put(key("mkt"), x$mkt); put(key("shift_mean"), x$shift_mean); put(key("shift_adjusted"), x$shift_adjusted)
    put(key("pre_est"), x$pre$est); put(key("pre_se"), x$pre$se); put(key("pre_sdx"), x$pre$sd_exact)
    put(key("c_mean"), x$c_mean); put(key("se_ratio_c"), sqrt(x$c_mean / 3))
    put(key("se_understate_pct"), 100 * (1 - sqrt(3 / x$c_mean)))
  }
  put("s5_sdx_ratio", r$shared$sd_exact / r$spread$sd_exact)               # shared over spread
  put("s5_shared_se_cs_over_sdx", r$shared$tests$se_cs / r$shared$sd_exact)
  put("s5_leak_pre_shift_over_sdx", r$truth$leak_before / r$leak$pre$sd_exact)
  put("s5_leak_pre_est_over_sdx", r$leak$pre$est / r$leak$pre$sd_exact)
  put("s5_shared_conformal_p", r$conformal$p); put("s5_shared_conformal_n", r$conformal$n_subsets)
  put("s5_shared_conformal_p_block", r$conformal$p_block); put("s5_shared_conformal_p_signed", r$conformal$p_signed)
  for (k in 1:3) put(paste0("s5_shared_conformal_gap", k), r$conformal$gaps[[k]])
  put("s5_crit_normal", qnorm(0.975)); put("s5_crit_t49", qt(0.975, d$n_firms - 1))
  ## closed forms and arithmetic
  for (k in names(r$theory)) put(paste0("s5_th_", k), r$theory[[k]])
  for (k in names(r$arith)) for (j in names(r$arith[[k]])) put(paste0("s5_arith_", k, "_", j), r$arith[[k]][[j]])
  put("s5_arith_drift_day", 0.01); put("s5_arith_drift_short", 0.01 * r$arith$short$h); put("s5_arith_drift_long", 0.01 * r$arith$long$h)
  ## Monte Carlo
  for (k in names(mc$control)) put(paste0("s5_mc_control_", k), mc$control[[k]])
  put("s5_mc_reps", mc$R); put("s5_mc_seed0", mc$seed0); put("s5_mc_level", mc$level)
  for (w in names(mc$worlds)) {
    x <- mc$worlds[[w]]
    for (t in names(x$reject)) { put(paste0("s5_mc_", w, "_rej_", t), x$reject[[t]]); put(paste0("s5_mc_", w, "_mcse_", t), x$mcse[[t]]) }
    put(paste0("s5_mc_", w, "_sd_mean_car"), x$sd_mean_car); put(paste0("s5_mc_", w, "_rbar"), x$rbar)
  }
  n
}
