# ------------------------------------------------------------------
# numbers_def_adaptive.R -- the number registry of the adaptive-experiment and off-policy block of chapter 27
# (Sections 3.10, 4.5 and 6.7).
#
# collect_numbers_adaptive(dir = ".") -> named list of finite numeric scalars, read from res_adaptive.rds (13) and
# res_off_policy.rds (14). No random numbers are drawn. 16_summary_adaptive.R writes it to numbers_adaptive.json;
# tests/test_numbers_adaptive_fresh.R recomputes it.
#
# Key scheme (every Monte Carlo mean or rate X_mean / X_rate has X_mcse):
#   ab_*    13, the four-banner experiment. Designs: eq equal split, etc explore then commit (both exact), ts Thompson,
#           tsf Thompson with floor 0.05, aa / aa4 four identical banners with 10,000 / 40,000 users. Arms A to D.
#           ab_<design>_regret_mean expected regret in orders; _pick_rate probability that the best banner has the highest
#           mean at the end; _share_<arm>_mean share of users; _naive_<arm>_mean sample mean, _bias_<arm> that mean minus the truth,
#           _short_<arm> the truth minus that mean, _bias_identity_<arm> = -Cov(n_d, ybar_d) / E[n_d]; _cover_<arm>_rate coverage of the usual 95%
#           interval, _cover_same_n_<arm> coverage of the same interval had the user counts been fixed in advance;
#           _tlo_ / _thi_<arm>_rate share of t statistics below -1.96 / above 1.96; _ipw_ and _aw_<arm>_mean, _sd, _cover
#           the inverse-probability estimator and the scores weighted by sqrt(e); _elast_<arm>_q50 median over experiments of the
#           assignment probability in the last batch; _contrast_ best minus worst banner.
#           ab_run_* the registered experiment. ab_two_* the two-period example of Section 3.10
#           (r, bias in units of sigma / sqrt(n), tail probabilities, the constant -E[max(Z1, Z2)] / 2).
#   op_*    14, policy value from logs, good / poor overlap. op_value the true value of the target policy;
#           op_<overlap>_<estimator>_limit and _asd exact limit and asymptotic standard deviation at N = 5,000; _mean, _sd,
#           _cover_rate Monte Carlo; _est, _se one log; _wrongp_limit limits with recorded probabilities 0.5,
#           op_<overlap>_wrongp_w_mean_limit the mean weight then; _gain_asd asymptotic standard deviation of the doubly robust
#           estimate of the gain over no coupons (op_gain), _gain_over_asd their ratio.
#           Estimators: ipw, sn (self-normalized), dm (direct), dr (doubly robust), dr_right (dr with the right outcome model).
# ------------------------------------------------------------------

collect_numbers_adaptive <- function(dir = ".") {
  rd <- function(f) {
    p <- file.path(dir, f)
    if (!file.exists(p)) stop("collect_numbers_adaptive: ", f, " is missing (run 13 and 14 first)", call. = FALSE)
    readRDS(p)
  }
  a <- rd("res_adaptive.rds"); o <- rd("res_off_policy.rds")
  n <- list()
  put <- function(key, v) {
    v <- unname(v)
    if (!is.numeric(v) && !is.logical(v)) stop("collect_numbers_adaptive: ", key, " is not numeric", call. = FALSE)
    v <- as.numeric(v)
    if (length(v) != 1L || !is.finite(v)) stop("collect_numbers_adaptive: ", key, " is not a finite number", call. = FALSE)
    if (!is.null(n[[key]])) stop("collect_numbers_adaptive: duplicate key ", key, call. = FALSE)
    n[[key]] <<- v
  }
  pm <- function(key, est, mcse) { put(key, est); put(sub("_(mean|rate)$", "_mcse", key), mcse) }

  ## ==== ab_ : the adaptive experiment =====================================================================
  p <- a$params; arm <- c("A", "B", "C", "D")
  for (k in names(p$seeds)) put(paste0("ab_seed_", k), p$seeds[[k]])
  put("ab_N", p$N); put("ab_batches", p$Tb); put("ab_batch_size", p$m); put("ab_floor", p$floor_e); put("ab_R", p$R)
  put("ab_floor_top", p$floor_e + (1 - p$K * p$floor_e)); put("ab_level", 0.95)
  for (d in 1:4) { put(paste0("ab_mu_", arm[d]), p$mu[d]); put(paste0("ab_gap_", arm[d]), max(p$mu) - p$mu[d]) }
  put("ab_eq_regret", a$equal$regret); put("ab_eq_pick", a$equal$pick[4]); put("ab_eq_cover_A", a$equal$cover)
  put("ab_eq_contrast_sd", a$equal$contrast_sd)
  put("ab_etc_regret", a$etc$regret); put("ab_etc_pick", a$etc$pick[4]); put("ab_etc_n0", a$etc$n0)
  put("ab_etc_share_D", (a$etc$n0 + (p$N - p$K * a$etc$n0) * a$etc$pick[4]) / p$N)
  for (s in c("ts", "tsf", "aa", "aa4")) {
    z <- a[[s]]; k <- function(...) paste0("ab_", s, "_", ...); m <- z$params$mu
    pm(k("regret_mean"), z$regret[["mean"]], z$regret[["mcse"]]); put(k("regret_sd"), z$regret[["sd"]])
    pm(k("pick_rate"), z$pick_best[["rate"]], z$pick_best[["mcse"]])
    pm(k("contrast_mean"), z$contrast[["mean"]], z$contrast[["mcse"]]); put(k("contrast_sd"), z$contrast[["sd"]])
    pm(k("contrast_cover_rate"), z$contrast[["cover"]], z$contrast[["cover_mcse"]])
    put(k("ipw_below"), z$ipw_below_rate)
    for (d in 1:4) {
      j <- arm[d]
      pm(k("share_", j, "_mean"), z$share$mean[d], z$share$mcse[d]); pm(k("n_", j, "_mean"), z$n$mean[d], z$n$mcse[d])
      put(k("n_", j, "_q10"), z$n_q[1, d]); put(k("n_", j, "_q50"), z$n_q[2, d]); put(k("n_", j, "_q90"), z$n_q[3, d])
      put(k("elast_", j, "_q50"), z$e_last_q[2, d])
      pm(k("naive_", j, "_mean"), z$naive$mean[d], z$naive$mcse[d]); put(k("naive_", j, "_sd"), z$naive$sd[d])
      put(k("bias_", j), z$naive$mean[d] - m[d]); put(k("short_", j), m[d] - z$naive$mean[d]); put(k("bias_identity_", j), z$bias_identity[d])
      put(k("bias_over_sd_", j), (z$naive$mean[d] - m[d]) / z$naive$sd[d])
      pm(k("cover_", j, "_rate"), z$cover$rate[d], z$cover$mcse[d]); put(k("cover_same_n_", j), z$cover_same_n[d])
      pm(k("tlo_", j, "_rate"), z$tail_lo$rate[d], z$tail_lo$mcse[d]); pm(k("thi_", j, "_rate"), z$tail_hi$rate[d], z$tail_hi$mcse[d])
      for (e in c("ipw", "aw")) {
        pm(k(e, "_", j, "_mean"), z[[e]]$mean[d], z[[e]]$mcse[d]); put(k(e, "_", j, "_sd"), z[[e]]$sd[d])
        cv <- z[[paste0(e, "_cover")]]; pm(k(e, "_", j, "_cover_rate"), cv$rate[d], cv$mcse[d])
      }
    }
  }
  # one order of banner A in the last batch, at the median probability, relative to the standard deviation of the weighted sum
  put("ab_ts_one_order_A", (1 - p$mu[1]) / sqrt(a$ts$e_last_q[2, 1]) / sqrt(p$N * p$mu[1] * (1 - p$mu[1])))
  r <- a$run; put("ab_run_regret", r$regret)
  for (d in 1:4) for (v in c("n", "mean", "se", "ipw", "ipw_se", "e_last")) put(paste0("ab_run_", v, "_", arm[d]), r[[v]][d])
  tp <- a$two_period; put("ab_two_r", tp[[1]]); put("ab_two_bias", tp[["bias"]]); put("ab_two_tlo", tp[["t_lo"]])
  put("ab_two_thi", tp[["t_hi"]]); put("ab_two_const", -1 / (2 * sqrt(pi)))
  put("ab_z_lo", qnorm(0.025)); put("ab_tail_nominal", 0.025)

  ## ==== op_ : policy value from logs =======================================================================
  q <- o$params; for (k in names(q$seeds)) put(paste0("op_seed_", k), q$seeds[[k]])
  put("op_N", q$N); put("op_R", q$R); put("op_value", o$good$exact$value); put("op_sigma", o$good$design$sigma)
  put("op_gain", o$good$exact$value - 5)
  for (i in 1:10) put(paste0("op_x_", i), o$good$design$x[i])
  for (v in c("good", "poor")) {
    z <- o[[v]]; k <- function(...) paste0("op_", v, "_", ...); x <- z$exact; e1 <- z$design$e[, 2]
    put(k("slope"), z$design$slope); put(k("e1_min"), min(e1)); put(k("e1_max"), max(e1)); put(k("w_max"), x$w_max)
    put(k("ess_share"), x$ess_share); put(k("ess"), x$ess_share * q$N); put(k("value_logging"), x$value_logging)
    put(k("coupon_coef"), x$beta[2]); put(k("wrongp_w_mean_limit"), z$wrong_prob$w_mean)
    put(k("gain_asd"), sqrt(x$gain_nvar / q$N)); put(k("gain_over_asd"), x$gain / sqrt(x$gain_nvar / q$N))
    for (e in names(x$limit)) {
      put(k(e, "_limit"), x$limit[[e]]); put(k(e, "_asd"), sqrt(x$nvar[[e]] / q$N))
      put(k(e, "_wrongp_limit"), z$wrong_prob$limit[[e]])
    }
    for (e in names(z$mc$mean)) {
      pm(k(e, "_mean"), z$mc$mean[[e]], z$mc$mcse[[e]]); put(k(e, "_sd"), z$mc$sd[[e]])
      pm(k(e, "_cover_rate"), z$mc$cover[[e]], z$mc$cover_mcse[[e]])
      put(k(e, "_est"), z$run$est[[e]]); put(k(e, "_se"), z$run$se[[e]])
    }
    put(k("run_w_mean"), z$run$w_mean); put(k("run_w_max"), z$run$w_max); put(k("run_ess"), z$run$ess)
  }
  n
}
