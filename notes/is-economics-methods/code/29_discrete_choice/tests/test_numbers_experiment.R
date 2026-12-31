# ------------------------------------------------------------------
# tests/test_numbers_experiment.R -- numbers_experiment.json equals collect_experiment29() to 1e-12, shares no key with
# numbers.json, and its values round to what section 6.7 prints. Run from the chapter code directory (tests/run_tests.R does this).
# ------------------------------------------------------------------
source("numbers_def_experiment.R"); j <- jsonlite::read_json("numbers_experiment.json"); n <- collect_experiment29()
stopifnot(setequal(names(j), names(n)), all(abs(unlist(j[names(n)]) - unlist(n)) < 1e-12), all(startsWith(names(n), "ce_")),
          !any(names(n) %in% names(jsonlite::read_json("numbers.json"))))

## ---- design that the section states ----
stopifnot(n$ce_design_respondents == 500, n$ce_design_tasks == 8, n$ce_design_profiles == 48, n$ce_design_pairs == 1128, n$ce_design_orders == 9600,
          n$ce_design_seed_one_I == 296701, n$ce_design_seed_one_pool_price == 296705, n$ce_design_seed_mc_I == 296711, n$ce_design_seed_mc_control == 296717,
          n$ce_I_mc_reps == 1e5, n$ce_II_mc_reps == 1e5, n$ce_het_amcew_mc_reps == 1e5, n$ce_het_control_reps == 1e5, n$ce_het_mxl_mc_reps == 1000, n$ce_pool_mc_a_reps == 5e4)
old <- jsonlite::read_json("numbers.json")                            # the values that the section takes from section 6.1
stopifnot(n$ce_design_true_rating == old$truth_beta_r, n$ce_design_true_alpha == old$truth_alpha, n$ce_design_sd_alpha == old$truth_sigma_alpha,
          n$ce_design_sd_western == old$truth_sigma_b, abs(n$ce_design_true_const - (old$truth_delta_C + old$truth_delta_D) / 2) < 1e-12,
          abs(n$ce_design_true_western - (old$truth_delta_A + old$truth_delta_B - old$truth_delta_C - old$truth_delta_D) / 2) < 1e-12)

## ---- rounded, the values are the ones that the section prints ----
printed <- read.table(text = "
key                              digits text
design_true_const                2      0.45
design_true_western              2      0.20
design_true_guarantee            2      0.60
design_true_wtp_g                2      2.00
design_true_wtp_r                2      3.00
I_b_alpha                        3      0.310
I_se_price                       3      0.009
I_b_guarantee                    3      0.636
I_se_guarantee                   3      0.055
I_wtp_g                          2      2.05
I_wtp_g_se                       2      0.18
I_wtp_r                          2      3.05
I_wtp_r_se                       2      0.27
I_amce_g_est                     3      0.109
I_amce_g_se                      3      0.010
I_amce_g_true_amce               3      0.107
I_amce_g_true_chosen             3      0.373
II_b_alpha                       3      0.303
II_se_price                      3      0.011
II_b_guarantee                   3      0.545
II_se_guarantee                  3      0.063
II_wtp_g                         2      1.80
II_wtp_g_se                      2      0.22
II_wtp_r                         2      3.12
II_wtp_r_se                      2      0.33
II_amce_g_est                    3      0.077
II_amce_g_se                     3      0.008
II_amce_g_true_amce              3      0.078
II_amce_g_true_chosen            3      0.190
amce_ratio_II_to_I               2      0.73
I_mc_wtp_g_in                    2      0.95
I_mc_wtp_r_in                    2      0.95
I_mc_amce_in                     2      0.95
II_mc_wtp_g_in                   2      0.95
II_mc_wtp_r_in                   2      0.95
II_mc_amce_in                    2      0.95
I_mc_amcew_in_iid                2      0.95
het_true_ratio_of_means          2      2.00
het_true_mean_of_ratios          2      2.32
het_limit_both_I_wtp_g           2      2.24
het_limit_both_II_wtp_g          2      2.52
het_limit_western_I_wtp_g        2      2.00
het_limit_western_II_wtp_g       2      2.00
het_limit_price_I_wtp_g          2      2.25
het_limit_price_II_wtp_g         2      2.55
het_clogit_wtp_g                 2      1.98
het_clogit_wtp_g_se              2      0.23
het_mxl_ratio_of_means           2      1.74
het_mxl_ratio_of_means_se        2      0.20
het_mxl_mean_of_ratios           2      1.98
het_mxl_mean_of_ratios_se        2      0.23
het_mxl_mc_ratio                 1      2.0
het_mxl_mc_mean                  1      2.3
het_mxl_mc_post_sd               2      0.10
het_amcew_true_amce              3      0.035
het_amcew_mc_cover               2      0.95
het_amcew_mc_cover_iid           2      0.91
het_control_cover_iid            2      0.95
normal_iqr_limit                 2      0.55
stated_truthful_share            3      0.557
stated_scale_share               3      0.540
stated_location_share            3      0.774
stated_price_share               3      0.896
stated_price_wtp_g               2      3.33
stated_par_alpha                 2      0.18
pool_wtp_r_market                2      2.78
pool_wtp_r_market_se             2      0.30
pool_wtp_r_survey                2      3.06
pool_wtp_r_survey_se             2      0.37
pool_wtp_r_pooled                2      2.89
pool_wtp_r_pooled_se             2      0.23
pool_wtp_g_survey                2      2.08
pool_wtp_g_survey_se             2      0.24
pool_wtp_g_pooled                2      2.08
pool_wtp_g_pooled_se             2      0.24
pool_b_kappa                     3      0.706
pool_se_kappa                    3      0.031
pool_gain_truth                  3      0.104
pool_gain_pooled                 3      0.110
pool_gain_pooled_se              3      0.015
pool_gain_unscaled_limit         3      0.069
pool_lr                          2      0.34
pool_p                           2      0.56
pool_mc_a_reject                 2      0.05
pool_mc_c_reject                 1      0.3
pool_mc_c_gain                   3      0.063
pool_price_wtp_g_survey          2      3.10
pool_price_wtp_g_survey_se       2      0.42
pool_price_wtp_g_pooled          2      3.00
pool_price_wtp_g_pooled_se       2      0.40
pool_price_p                     3      0.003
pool_price_wtp_g_rating_only     2      1.80
pool_price_wtp_g_rating_only_se  2      0.37
", header = TRUE, colClasses = c("character", "integer", "character"))
for (i in seq_len(nrow(printed)))
  if (sprintf(paste0("%.", printed$digits[i], "f"), n[[paste0("ce_", printed$key[i])]]) != printed$text[i]) stop("not as printed: ", printed$key[i])
stopifnot(n$ce_pool_mc_b_reject > 0.8, abs(n$ce_pool_gain_unscaled_limit / n$ce_pool_gain_truth - 2 / 3) < 0.01)   # "more than eight in ten"; "two thirds"
