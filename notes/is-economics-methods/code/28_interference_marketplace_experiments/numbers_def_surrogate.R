# ------------------------------------------------------------------
# numbers_def_surrogate.R -- the number registry of the surrogate block of chapter 28 (Sections 3.10, 4.9 and 6.8).
#
# collect_numbers_surrogate(dir = ".") -> named list of finite numeric scalars read from res_surrogate.rds (09). No random
# numbers are drawn. 12_summary_surrogate.R writes it to numbers_surrogate.json; tests/test_numbers_surrogate_fresh.R
# recomputes it. numbers.json (the other blocks of the chapter) is not touched.
#
# Key scheme (USD unless stated; case k = 1 to 4; index v = w1: covariate and spend, w12: spend and satisfaction)
#   sur_case<k>_truth                                    true effect on spend in weeks 3 to 12
#   sur_case<k>_<estimator>_est, _se                     registered samples: direct (twelve-week experiment), followed (the
#                                                        tenth followed to week 12), effect_w1, effect_w2, index_<v>
#                                                        (also _se_fixed, _r2), corrected_<v>
#   sur_case<k>_<v>_limit, _bias, _sd, _sd_fixed, _sd_history, _sd_corrected, _sd_gap, _bias_over_sd, _bias_over_gap
#                                                        exact, over repeated samples; sd_fixed and sd_history are the parts of the sd
#                                                        of the index that come from the experiment and from the history
#   sur_case<k>_sd_direct, _sd_followed                  exact
#   sur_case<k>_<v>_check_est, _se                       coefficient on the pass given the surrogates, twelve-week data
#   sur_mc_case<k>_<estimator>_bias, _sd, _cover, _cover_limit, each with _mcse   1,000,000 repeated samples; _cover: the
#                                                        long-run effect; _cover_limit: the estimator's own limit; index_naive_<v>
#                                                        uses se_fixed, known_<v> is the index with the population slopes
#   sur_history_<n>_sd, _sd_history                      case 1, index on spend, by size of the history (inf: index known)
#   sur_boot_se, _mcse; sur_two_*; sur_dgp_*, sur_seed_*  bootstrap; two-type example of Section 3.10; design facts
# ------------------------------------------------------------------
collect_numbers_surrogate <- function(dir = ".") {
  p <- file.path(dir, "res_surrogate.rds")
  if (!file.exists(p)) stop("collect_numbers_surrogate: res_surrogate.rds is missing (run 09 first)", call. = FALSE)
  r <- readRDS(p); n <- list()
  put <- function(key, v) {
    v <- as.numeric(unname(v))
    if (length(v) != 1L || !is.finite(v)) stop("collect_numbers_surrogate: ", key, " is not one finite number", call. = FALSE)
    if (!is.null(n[[key]])) stop("collect_numbers_surrogate: duplicate key ", key, call. = FALSE)
    n[[key]] <<- v
  }
  for (k in 1:4) {
    pre <- paste0("sur_case", k, "_"); g <- r$reg[[k]]; x1 <- r$exact[[paste0("case", k, "_w1")]]
    put(paste0(pre, "truth"), x1$tau); put(paste0(pre, "sd_direct"), x1$sd_direct); put(paste0(pre, "sd_followed"), x1$sd_followed)
    for (e in names(g)) { put(paste0(pre, e, "_est"), g[[e]]$est); put(paste0(pre, e, "_se"), g[[e]]$se) }
    for (v in c("w1", "w12")) {
      x <- r$exact[[paste0("case", k, "_", v)]]; ix <- g[[paste0("index_", v)]]; ck <- r$check[[paste0("case", k, "_", v)]]
      put(paste0(pre, "index_", v, "_se_fixed"), ix$se_fixed); put(paste0(pre, "index_", v, "_r2"), ix$r2)
      for (f in c("limit", "bias", "sd", "sd_fixed", "sd_history", "sd_corrected", "sd_gap", "r2")) put(paste0(pre, v, "_", f), x[[f]])
      put(paste0(pre, v, "_bias_over_sd"), x$bias / x$sd); put(paste0(pre, v, "_bias_over_gap"), x$bias / x$sd_gap)
      put(paste0(pre, v, "_sd_ratio_to_direct"), x$sd / x$sd_direct); put(paste0(pre, v, "_sd_corrected_to_followed"), x$sd_corrected / x$sd_followed)
      put(paste0(pre, v, "_check_est"), ck$est); put(paste0(pre, v, "_check_se"), ck$se)
    }
    m <- r$mc[[k]]
    for (e in rownames(m)) for (f in c("bias", "sd", "cover", "cover_limit")) {
      put(paste0("sur_mc_case", k, "_", e, "_", f), m[e, f]); put(paste0("sur_mc_case", k, "_", e, "_", f, "_mcse"), m[e, paste0(f, "_mcse")])
    }
  }
  for (h in names(r$history)) { put(paste0("sur_history_", h, "_sd"), r$history[[h]]$sd); put(paste0("sur_history_", h, "_sd_history"), r$history[[h]]$sd_history) }
  put("sur_break_even_n", r$exact$case1_w1$n_break_even); put("sur_quad_w1", r$exact$case1_w1$quad)
  put("sur_boot_se", r$boot[["se"]]); put("sur_boot_mcse", r$boot[["mcse"]])
  t2 <- r$two_type
  put("sur_two_mean_w_control", t2$mean_w[1]); put("sur_two_mean_w_treated", t2$mean_w[2]); put("sur_two_mean_y_control", t2$mean_y[1])
  put("sur_two_mean_y_treated", t2$mean_y[2]); put("sur_two_effect_w", t2$effect_w); put("sur_two_effect_y", t2$effect_y)
  put("sur_two_index", t2$index); put("sur_two_bias", t2$bias)
  P <- r$par
  for (f in c("N1", "N0", "n_lab", "n_his", "x_mean", "x_sd", "w1_0", "w1_x", "w2_0", "w2_sd", "y_0", "y_x", "psi1", "psi2", "y_sd", "R", "B"))
    put(paste0("sur_dgp_", f), P[[f]])
  put("sur_seed_base", P$seed_base); put("sur_seed_mc", P$seed_mc); put("sur_seed_boot", P$seed_boot)
  put("sur_holdout_var_ratio", (1 / (0.05 * 0.95)) / (1 / 0.25))       # variance of a 5% holdout comparison against an equal split
  n
}
