# ------------------------------------------------------------------
# numbers_def_added.R -- the number registry of chapter 19.
#
# collect_numbers_added(dir = ".") -> named list of finite numeric scalars, read from
# res_two_measures.rds and lyra_two_measures.rds (04_two_measures.R), lyra_results.rds
# (02_naive_validation_correction.R) and lyra_labels.rds (01_dgp.R). Nothing is estimated here
# beyond group means of the label error and the logged share, and no random numbers are drawn:
# the list is a pure function of those files and of three coefficients in the text of 01_dgp.R.
# 06_summary_added.R writes it to numbers_added.json (the chapter has no numbers.json);
# tests/test_numbers_added_fresh.R recomputes it and compares.
#
# Key scheme (USD for spend, satisfaction points for the construct):
#   tm_*       the two-measures block. Estimators: ols (OLS of y on the LLM-coded measure m1), iv (m2 as
#              instrument for m1, independent errors), ivc (same, errors correlated, rho = tm_rho).
#              *_est, *_se, *_ci_lo, *_ci_hi  estimate, HC1 standard error, 95% interval
#              *_bias       estimate minus the true slope (tm_beta)
#              tm_lambda2   population first-stage slope of m1 on m2 from the DGP variances,
#                           var_x / (var_x + sd_u2^2) (the attenuation factor of m2)
#              tm_lambda    attenuation factor from the DGP variances; tm_lamhat_* the same factor
#                           estimated as the ratio of the OLS slope to the instrumented slope
#                           (se: delta method on the stacked influence functions of the two
#                           slopes); tm_lamhat_corr_* the ratio under correlated errors, which
#                           converges to tm_lambda_corr_dgp, not to tm_lambda
#              tm_plim_*    probability limits (derivation in the header of 04_two_measures.R)
#              tm_fs_*      first stage of m1 on m2 (slope, HC1 se, F = (slope/se)^2, correlation)
#              tm_err_*     realised correlation of the two measurement errors
#              tm_mc_<k>_*  Monte Carlo, k in ols, iv, ivc, lamhat, lamhatc: _mean, _mcse (mean's
#                           Monte Carlo standard error), _sd, _bias, _cover (share of replications
#                           whose 95% interval covers the true value), _cover_mcse, _avg_se
#                           (average estimated se); tm_mc_reps, tm_mc_seed0
#   legacy_*   numbers of scripts 01 and 02: lyra_results.rds (the four estimators of 6.2); the
#              mean label errors by arm, over all conversations (legacy_llm_err_*, the expression
#              that 01_dgp.R prints) and over the audited ones (legacy_gold_err_*); the logged
#              share; the true effect, the differential label error and the slope of the label
#              error on x (legacy_llm_err_dgp_x_slope, negative) of the DGP, read from 01_dgp.R.
#              Each is asserted to round to the printed value of the chapter.
#   legacy_misclass_*  the binary example of 4.6: true shares and error rates by arm (constants of
#              the example) and the observed shares that follow from them.
# Integers (sample sizes, seeds, reps) are registered too; the number checker ignores them.
# ------------------------------------------------------------------

collect_numbers_added <- function(dir = ".") {
  rd <- function(f) {
    p <- file.path(dir, f)
    if (!file.exists(p)) stop("collect_numbers_added: ", f, " is missing (run 04 first)", call. = FALSE)
    readRDS(p)
  }
  r <- rd("res_two_measures.rds"); d <- rd("lyra_two_measures.rds")
  old <- rd("lyra_results.rds"); lab <- rd("lyra_labels.rds")
  n <- list()
  put <- function(key, v) {
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v)) stop("collect_numbers_added: ", key, " is not a finite number", call. = FALSE)
    if (!is.null(n[[key]])) stop("collect_numbers_added: duplicate key ", key, call. = FALSE)
    n[[key]] <<- v
  }
  est_block <- function(k, e) {                  # estimate, se, interval
    put(paste0("tm_", k, "_est"), e$est); put(paste0("tm_", k, "_se"), e$se)
    put(paste0("tm_", k, "_ci_lo"), e$lo); put(paste0("tm_", k, "_ci_hi"), e$hi)
  }

  ## design
  put("tm_n", r$n); put("tm_seed", 173001); put("tm_mc_seed0", r$mc$seed0); put("tm_mc_reps", r$mc$R)
  put("tm_beta", r$truth); put("tm_sd_eps", r$params$sd_eps); put("tm_sd_u1", r$params$sd_u1)
  put("tm_sd_u2", r$params$sd_u2); put("tm_rho", r$params$rho); put("tm_intercept", r$params$intercept)
  put("tm_var_x", r$var_x)
  put("tm_lambda", r$lambda); put("tm_lambda_corr_dgp", r$lambda_corr_dgp)
  put("tm_lambda2", r$var_x / (r$var_x + r$params$sd_u2^2))        # first-stage slope of m1 on m2 in the population
  put("tm_plim_ols", r$plim$ols); put("tm_plim_ivc", r$plim$iv_corr)
  put("tm_plim_ivc_bias", r$plim$iv_corr - r$truth); put("tm_plim_ols_bias", r$plim$ols - r$truth)
  put("tm_plim_bias_ratio", (r$plim$iv_corr - r$truth) / (r$plim$ols - r$truth))

  ## the registered sample (seed 173001): the three estimators from one draw
  est_block("ols", r$ols); est_block("iv", r$iv); est_block("ivc", r$iv_corr)
  put("tm_ols_bias", r$ols$est - r$truth); put("tm_iv_bias", r$iv$est - r$truth); put("tm_ivc_bias", r$iv_corr$est - r$truth)
  put("tm_gap_iv_ols", r$iv$est - r$ols$est)                       # what instrumenting moves the estimate by
  put("tm_gap_ivc_ols", r$iv_corr$est - r$ols$est)
  put("tm_ivc_bias_share_of_ols", (r$iv_corr$est - r$truth) / (r$ols$est - r$truth))
  put("tm_ols_dist_plim_se", (r$ols$est - r$plim$ols) / r$ols$se)  # distance to lambda * beta in standard errors
  put("tm_ivc_dist_plim_se", (r$iv_corr$est - r$plim$iv_corr) / r$iv_corr$se)
  put("tm_ols_dist_truth_se", (r$ols$est - r$truth) / r$ols$se)
  put("tm_ivc_dist_truth_se", (r$iv_corr$est - r$truth) / r$iv_corr$se)
  put("tm_iv_dist_truth_se", (r$iv$est - r$truth) / r$iv$se)
  est_block("lamhat", r$lambda_hat); est_block("lamhat_corr", r$lambda_hat_corr)
  put("tm_lamhat_gap", r$lambda_hat$est - r$lambda)                 # data-based minus DGP attenuation factor
  put("tm_lamhat_gap_se", (r$lambda_hat$est - r$lambda) / r$lambda_hat$se)

  ## first stage of the second measure as an instrument, and the errors
  put("tm_fs_slope", r$fs$slope); put("tm_fs_se", r$fs$se); put("tm_fs_F", r$fs$F)
  put("tm_fs_cor", r$fs$cor); put("tm_fs_cor_dgp", r$fs$cor_dgp)
  put("tm_fs_cor_corr", r$fs$cor_corr); put("tm_fs_F_corr", r$fs$F_corr)
  put("tm_err_cor_indep", r$err$cor_indep); put("tm_err_cor_corr", r$err$cor_corr)
  put("tm_sd_m1", sd(d$m1)); put("tm_sd_m2", sd(d$m2)); put("tm_mean_y", mean(d$y)); put("tm_sd_y", sd(d$y))

  ## Monte Carlo
  mc_block <- function(k, m, truth_known = TRUE) {
    put(paste0("tm_mc_", k, "_mean"), m$mean); put(paste0("tm_mc_", k, "_mcse"), m$mcse)
    put(paste0("tm_mc_", k, "_sd"), m$sd)
    if (truth_known) {
      put(paste0("tm_mc_", k, "_bias"), m$bias); put(paste0("tm_mc_", k, "_cover"), m$cover)
      put(paste0("tm_mc_", k, "_cover_mcse"), m$cover_mcse); put(paste0("tm_mc_", k, "_avg_se"), m$se_mean)
    }
  }
  mc_block("ols", r$mc$ols); mc_block("iv", r$mc$iv); mc_block("ivc", r$mc$iv_corr)
  mc_block("lamhat", r$mc$lambda_hat); mc_block("lamhatc", r$mc$lambda_hat_corr, truth_known = FALSE)

  ## numbers of scripts 01 and 02; each rounds to the value the chapter prints
  chk <- function(key, v, printed) {
    if (abs(round(v, 3) - printed) > 1e-9) stop("collect_numbers_added: ", key, " = ", v, " does not round to ", printed, call. = FALSE)
    put(key, v)
  }
  chk("legacy_oracle_est", old$treatment[1], 0.419); chk("legacy_oracle_se", old$se[1], 0.012)
  chk("legacy_naive_est", old$treatment[2], 0.724);  chk("legacy_naive_se", old$se[2], 0.014)
  chk("legacy_gold_est", old$treatment[3], 0.422);   chk("legacy_gold_se", old$se[3], 0.047)
  chk("legacy_ppi_est", old$treatment[4], 0.418);    chk("legacy_ppi_se", old$se[4], 0.033)
  chk("legacy_naive_minus_oracle", old$treatment[2] - old$treatment[1], 0.305)
  # the 01_dgp.R expression: mean(llm_satisfaction[treatment == a] - true_satisfaction[treatment == a])
  err <- function(a) mean(lab$llm_satisfaction[lab$treatment == a] - lab$true_satisfaction[lab$treatment == a])
  chk("legacy_llm_err_control", err(0), 0.038); chk("legacy_llm_err_treatment", err(1), 0.251)
  put("legacy_llm_err_gap", err(1) - err(0))
  # the same means over the audited conversations (gold == 1), and the share of conversations logged
  gerr <- function(a) with(lab[lab$gold == 1 & lab$treatment == a, ], mean(llm_satisfaction - true_satisfaction))
  chk("legacy_gold_err_control", gerr(0), 0.056); chk("legacy_gold_err_treatment", gerr(1), 0.274)
  chk("legacy_logged_share", mean(lab$logged), 0.242)
  # the true treatment effect is a DGP constant of 01_dgp.R (0.40 * treatment): read from that line
  src <- readLines(file.path(dir, "01_dgp.R"), warn = FALSE)
  ln <- grep("^true_satisfaction <- 3 \\+", src, value = TRUE)
  tau <- as.numeric(sub("^.*\\+ ([0-9.]+) \\* treatment.*$", "\\1", ln))
  chk("legacy_true_effect", tau, 0.4)
  # so is the label error that treatment adds given x (0.30 * treatment)
  ln <- grep("^llm_satisfaction <- true_satisfaction \\+", src, value = TRUE)
  chk("legacy_llm_err_dgp_gap", as.numeric(sub("^.*\\+ ([0-9.]+) \\* treatment.*$", "\\1", ln)), 0.3)
  # and the slope of the label error on x (- 0.20 * x), on the same line
  chk("legacy_llm_err_dgp_x_slope", -as.numeric(sub("^.* - ([0-9.]+) \\* x .*$", "\\1", ln)), -0.2)

  ## the binary example: P(observed = 1) = P(Y = 1) (1 - FNR) + P(Y = 0) FPR in each arm
  p1 <- c(control = 0.55, treatment = 0.50); fnr <- c(control = 0.10, treatment = 0.10); fpr <- c(control = 0.10, treatment = 0.30)
  obs1 <- p1 * (1 - fnr) + (1 - p1) * fpr
  for (a in names(p1)) {
    put(paste0("legacy_misclass_true_", a), p1[[a]]); put(paste0("legacy_misclass_false_", a), 1 - p1[[a]])
    put(paste0("legacy_misclass_fnr_", a), fnr[[a]]); put(paste0("legacy_misclass_fpr_", a), fpr[[a]])
  }
  chk("legacy_misclass_observed_control", obs1[["control"]], 0.54); chk("legacy_misclass_observed_treatment", obs1[["treatment"]], 0.60)
  n
}
