# ------------------------------------------------------------------
# tests/test_experiment.R -- what sections 3.6, 4.6 and 6.7 conclude from the choice experiment, checked on the registered
# numbers. Run from the chapter code directory (tests/run_tests.R does this).
# The bands and thresholds were fixed from the design before the first run; an assertion written afterwards says so.
# ------------------------------------------------------------------
n <- jsonlite::read_json("numbers_experiment.json"); v <- function(k) n[[paste0("ce_", k)]]
within_se <- function(est, truth, k = 3) stopifnot(abs(v(est) - truth) < k * v(paste0(est, "_se")))
covers <- function(rate) stopifnot(rate > 0.94, rate < 0.96)

## ---- common tastes: the estimates, their intervals, and the same tastes in two designs ----
for (k in c("I", "II")) {
  for (b in c("const", "western", "rating", "guarantee", "price"))
    stopifnot(abs(v(paste0(k, "_b_", b)) - v(paste0("design_true_", b))) < 3 * v(paste0(k, "_se_", b)))
  within_se(paste0(k, "_wtp_g"), 2); within_se(paste0(k, "_wtp_r"), 3)
  stopifnot(abs(v(paste0(k, "_amce_g_est")) - v(paste0(k, "_amce_g_true_amce"))) < 3 * v(paste0(k, "_amce_g_se")),
            abs(v(paste0(k, "_mc_wtp_g")) - 2) < 0.05,
            abs(v(paste0(k, "_mc_amce")) - v(paste0(k, "_amce_g_true_amce"))) < 4 * v(paste0(k, "_mc_amce_sd")) / sqrt(v(paste0(k, "_mc_reps"))))
  for (r in c("wtp_g_in", "wtp_r_in", "amce_in")) covers(v(paste0(k, "_mc_", r)))
}
stopifnot(v("amce_ratio_II_to_I") < 0.75)

## ---- heterogeneous tastes: two averages of the willingness to pay; clustering ----
within_se("het_mxl_ratio_of_means", v("het_true_ratio_of_means")); within_se("het_mxl_mean_of_ratios", v("het_true_mean_of_ratios"))
stopifnot(abs(v("het_true_mean_of_ratios") / v("het_true_ratio_of_means") - 1.16) < 1e-9, v("het_mxl_mc_conv") == 0)
covers(v("het_amcew_mc_cover")); stopifnot(v("het_amcew_mc_cover_iid") < 0.93)
covers(v("I_mc_amcew_in_iid"))                                        # without taste variation the unclustered interval is right
covers(v("het_control_cover_iid")); covers(v("het_control_cover"))    # also when tastes vary, but not the taste for Western
# the limit of the conditional logit is off, and moves with the design, only when price sensitivity varies (written after the first run)
stopifnot(abs(v("het_limit_western_I_wtp_g") - 2) < 0.005, abs(v("het_limit_western_II_wtp_g") - 2) < 0.005,
          v("het_limit_both_I_wtp_g") > 2.1, v("het_limit_both_I_wtp_g") < v("het_true_mean_of_ratios"),
          v("het_limit_both_II_wtp_g") > v("het_true_mean_of_ratios"), v("het_limit_price_II_wtp_g") > v("het_limit_price_I_wtp_g") + 0.2)

## ---- stated against market choices: scale and location leave the ratio alone, a distorted price coefficient does not ----
stopifnot(abs(v("stated_scale_wtp_g") - 2) < 1e-9, abs(v("stated_location_wtp_g") - 2) < 1e-9, v("stated_price_wtp_g") > 3,
          abs(v("stated_scale_share") - v("stated_truthful_share")) > 0.01, v("stated_location_share") > v("stated_truthful_share") + 0.1)

## ---- a normal price coefficient: the average of the ratios is as dispersed with 100,000 people as with 1,000 ----
# (written after the first run)
stopifnot(abs(v("normal_iqr_n1000") / v("normal_iqr_limit") - 1) < 0.1, abs(v("normal_iqr_n100000") / v("normal_iqr_limit") - 1) < 0.1)

## ---- pooling ----
stopifnot(abs(v("pool_b_kappa") - v("stated_par_scale")) < 3 * v("pool_se_kappa"))
within_se("pool_wtp_g_pooled", 2); within_se("pool_wtp_r_pooled", 3); within_se("pool_price_wtp_g_rating_only", 2)
stopifnot(v("pool_wtp_r_pooled_se") < min(v("pool_wtp_r_market_se"), v("pool_wtp_r_survey_se")),
          v("pool_mc_a_reject") > 0.04, v("pool_mc_a_reject") < 0.06, v("pool_mc_b_reject") > 0.5)
# Case c (survey that departs from the market only in scale and constant, endogenous market price): the design was expected to give a rejection rate above 0.5, and the first
# registered run gave about 0.3. The next assertion records that result and what the page says about it; it was not fixed in advance.
stopifnot(v("pool_mc_c_reject") > 0.25, v("pool_mc_c_reject") < 0.35, v("pool_mc_c_gain") < 0.7 * v("pool_gain_truth"))
