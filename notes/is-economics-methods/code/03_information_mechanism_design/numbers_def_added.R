# ------------------------------------------------------------------
# numbers_def_added.R -- collect_numbers03_added(dir = "."): every quotable number of block V5 (chapter 3, new
# section 3.9) as a flat named list of finite numeric scalars. 09_summary_added.R writes it to numbers_added.json
# with chapter_kit.R's write_numbers_json(..., file = "numbers_added.json"); tests/test_numbers_added_fresh.R
# checks the file against it. The chapter's numbers.json (collect_numbers03, numbers_def.R) is not touched.
#
# Reads res_v5.rds in `dir` (08_discrimination.R).
#
# Name scheme: v5_<item>_<field>. Items: sd_ability (common prior sd), base (same prior and precision), mean (the
# mean channel), prec (the precision channel), cal (calibration example, groups A and B), cx (counterexample).
# Conventions:
#   USD a month         abilities, scores, wages and gaps
#   _A, _B              the two applicant groups; gap = A minus B
#   _at_<v>             at score v (wage_*) or at true ability v (ability_wage_*, underpay_*)
#   underpay_*          average wage minus true ability (negative: paid less than the ability)
#   band_above, below   the abilities above / below the common prior mean 4000 (precision channel)
#   cal_*               base_rate, selected (share hired), fpr, fnr, ppv, mean_score_good = E[r | passes],
#                       mean_score_bad = E[r | fails]; *_per_1000: counts among 1,000 applicants of the group
#   p                   decimal point written p (score 0.2 -> 0p2)
# A non-finite value is an error (put() stops), as in chapter_kit.R's write_numbers_json.
# ------------------------------------------------------------------
collect_numbers03_added <- function(dir = ".") {
  p <- file.path(dir, "res_v5.rds")
  if (!file.exists(p)) stop("res_v5.rds is missing: run 08_discrimination.R first")
  v5 <- readRDS(p)
  P <- v5$params

  nums <- list()
  put <- function(name, value) {
    name <- paste0("v5_", name)
    if (name %in% names(nums)) stop("collect_numbers03_added: duplicate key ", name)
    value <- as.numeric(value)
    if (length(value) != 1L) stop("collect_numbers03_added: ", name, " is not a scalar")
    if (!is.finite(value)) stop("collect_numbers03_added: ", name, " is not finite (", value, ")")
    nums[[name]] <<- value
    invisible(NULL)
  }
  pid <- function(x) gsub("\\.", "p", format(x, scientific = FALSE, drop0trailing = TRUE, trim = TRUE))
  sc <- P$wage$scores; ab <- P$wage$abilities

  ## ---- (a) parameters --------------------------------------------------------------------------------------
  put("sd_ability", P$wage$base$A$sd_ability)
  for (k in c("base", "mean", "prec")) for (g in c("A", "B")) {
    put(paste0(k, "_prior_mean_", g), P$wage[[k]][[g]]$mean)
    put(paste0(k, "_sd_noise_", g), P$wage[[k]][[g]]$sd_noise)
  }

  ## ---- (a) base ---------------------------------------------------------------------------------------------
  put("base_weight_A", v5$base$weight_A); put("base_weight_B", v5$base$weight_B)
  put("base_max_abs_gap", v5$base$max_abs_gap)

  ## ---- (a) mean channel -------------------------------------------------------------------------------------
  put("mean_weight", v5$mean$weight); put("mean_mean_gap", v5$mean$mean_gap)
  put("mean_score_premium", v5$mean$score_premium)
  for (i in seq_along(sc)) {
    put(paste0("mean_wage_A_at_", pid(sc[i])), v5$mean$wage_A[i]); put(paste0("mean_wage_B_at_", pid(sc[i])), v5$mean$wage_B[i])
  }
  put("mean_gap", v5$mean$gap[1])                         # the same at every score (test_v5.R)

  ## ---- (a) precision channel --------------------------------------------------------------------------------
  pr <- v5$prec
  put("prec_weight_A", pr$weight_A); put("prec_weight_B", pr$weight_B)
  put("prec_weight_diff", pr$weight_A - pr$weight_B); put("prec_crossing_score", pr$crossing_score)
  for (i in seq_along(sc)) {
    put(paste0("prec_wage_A_at_", pid(sc[i])), pr$wage_A[i]); put(paste0("prec_wage_B_at_", pid(sc[i])), pr$wage_B[i])
    put(paste0("prec_wage_gap_at_", pid(sc[i])), pr$wage_gap[i])
  }
  for (i in seq_along(ab)) {
    put(paste0("prec_ability_wage_A_at_", pid(ab[i])), pr$ability_wage_A[i])
    put(paste0("prec_ability_wage_B_at_", pid(ab[i])), pr$ability_wage_B[i])
    put(paste0("prec_ability_gap_at_", pid(ab[i])), pr$ability_wage_A[i] - pr$ability_wage_B[i])
    put(paste0("prec_underpay_A_at_", pid(ab[i])), pr$underpay_A[i])
    put(paste0("prec_underpay_B_at_", pid(ab[i])), pr$underpay_B[i])
  }
  put("prec_band_ability_above", pr$band_ability_above); put("prec_band_ability_below", pr$band_ability_below)
  for (k in c("band_above_A", "band_above_B", "band_below_A", "band_below_B", "group_mean_wage_A", "group_mean_wage_B"))
    put(paste0("prec_", k), pr[[k]])
  put("prec_band_above_gap", pr$band_above_A - pr$band_above_B)
  put("prec_band_below_gap", pr$band_below_A - pr$band_below_B)

  ## ---- (b) calibration example ------------------------------------------------------------------------------
  C <- P$calib
  put("cal_threshold", C$threshold); put("cal_applicants", C$applicants)
  for (i in seq_along(C$score)) {
    put(paste0("cal_score_", pid(C$score[i])), C$score[i])
    put(paste0("cal_mass_A_", pid(C$score[i])), C$mass_A[i]); put(paste0("cal_mass_B_", pid(C$score[i])), C$mass_B[i])
  }
  for (g in c("A", "B")) {
    e <- v5$calib[[g]]
    for (k in c("base_rate", "selected", "fpr", "fnr", "ppv", "mean_score_good", "mean_score_bad"))
      put(paste0("cal_", k, "_", g), e[[k]])
    n <- C$applicants; t <- e$table
    put(paste0("cal_hired_per_1000_", g), n * e$selected)
    put(paste0("cal_pass_per_1000_", g), n * e$base_rate)
    put(paste0("cal_fail_per_1000_", g), n * (1 - e$base_rate))
    put(paste0("cal_false_pos_per_1000_", g), n * sum(t$bad[t$selected]))
    put(paste0("cal_false_neg_per_1000_", g), n * sum(t$good[!t$selected]))
  }
  put("cal_fpr_gap", v5$calib$A$fpr - v5$calib$B$fpr); put("cal_fnr_gap", v5$calib$A$fnr - v5$calib$B$fnr)

  ## ---- (b) counterexample -----------------------------------------------------------------------------------
  cx <- v5$calib$counter
  put("cx_score_lo", cx$score[1]); put("cx_score_hi", cx$score[2])
  put("cx_mass_lo", cx$mass[1]); put("cx_mass_hi", cx$mass[2])
  for (k in c("base_rate", "selected", "fpr", "fnr", "ppv", "mean_score_good", "mean_score_bad"))
    put(paste0("cx_", k), cx$rates[[k]])

  nums
}
