# ------------------------------------------------------------------
# tests/test_numbers_fresh.R -- numbers.json is not older than the .rds files: its keys and values equal
# collect_numbers16() to 1e-12 (relative). The table below then ties each
# number the chapter prints to the key it comes from: the key, rounded, must be the printed text.
# ------------------------------------------------------------------
source("numbers_def.R"); j <- jsonlite::read_json("numbers.json"); n <- collect_numbers16()
stopifnot(setequal(names(j), names(n)),
          all(abs(unlist(j[names(n)]) - unlist(n)) <= 1e-12 * abs(unlist(n))))

printed <- read.table(text = "
key                         digits text      sections
dgp_seed                    0      848       6
dgp_products                0      600       6.1,6.3,6.4
dgp_noise_sd                2      0.35      6.1
dgp_decline_per_price_unit  2      0.18      6.1
dgp_beta                    1      0.8       4.3,6.1,6.5
truth_slope_p2              3      -0.186    6.1,6.3,6.7
truth_slope_p55             3      -0.652    6.1,6.3,6.7
truth_slope_p8              3      -0.186    6.1,6.3,6.7
truth_elas_p2               3      -0.372    1,6.1,6.2
truth_elas_p55              3      -3.585    1,6.1,6.2
truth_elas_p8               3      -1.487    1,6.1
truth_elas_p2               2      -0.37     1,6.7
truth_elas_p55              2      -3.59     1,6.7
truth_elas_p8               2      -1.49     6.7
linear_const_elas           3      -1.584    1,6.2,6.7
linear_slope                3      -0.404    6.2
linear_r2                   3      0.859     1,6.2
ll_bandwidth                1      0.6       6.3
ll_slope_p2                 3      -0.249    6.3,6.7
ll_slope_p55                3      -0.620    6.3,6.7
ll_slope_p8                 3      -0.198    6.3,6.7
bias_nw_left                3      -0.066    6.3,6.7
bias_nw_interior            3      0.000     6.3
bias_nw_right               3      0.066     6.3
bias_ll_left                3      0.001     6.3,6.7
bias_ll_interior            3      0.000     6.3
bias_ll_right               3      -0.001    6.3
bv_bandwidth_h015           2      0.15      6.4
bv_bandwidth_h025           2      0.25      6.4
bv_bandwidth_h040           2      0.40      6.4
bv_bandwidth_h060           2      0.60      6.4
bv_bandwidth_h090           2      0.90      6.4
bv_bandwidth_h130           2      1.30      6.4
bv_bandwidth_h200           2      2.00      6.4
bv_bias2_h015               5      0.00001   6.4
bv_bias2_h025               5      0.00006   6.4
bv_bias2_h040               5      0.00032   6.4
bv_bias2_h060               5      0.00133   6.4
bv_bias2_h090               5      0.00467   6.4
bv_bias2_h130               5      0.01092   6.4
bv_bias2_h200               5      0.01833   6.4
bv_variance_h015            5      0.00316   6.4
bv_variance_h025            5      0.00187   6.4
bv_variance_h040            5      0.00117   6.4
bv_variance_h060            5      0.00079   6.4
bv_variance_h090            5      0.00057   6.4
bv_variance_h130            5      0.00047   6.4
bv_variance_h200            5      0.00043   6.4
bv_mse_h015                 5      0.00317   6.4
bv_mse_h025                 5      0.00193   6.4
bv_mse_h040                 5      0.00149   6.4
bv_mse_h060                 5      0.00212   6.4
bv_mse_h090                 5      0.00524   6.4
bv_mse_h130                 5      0.01139   6.4
bv_mse_h200                 5      0.01876   6.4
cv_h_mse_optimal            2      0.40      4.1,6.4,6.7
cv_h_cross_validation       3      0.372     4.1,6.4,6.7
cv_h_cross_validation       2      0.37      6.3
spline_gcv_df               1      8.3       6.4
spline_mse_gcv              5      0.00109   6.4
spline_mse_df3              5      0.01859   6.4
spline_mse_df30             5      0.00422   6.4
plm_z_only                  3      0.159     6.5
plm_z_only                  2      0.16      6.5
plm_linear                  3      0.752     5.1,6.5,6.7
plm_linear                  2      0.75      6.5
plm_cubic                   3      0.780     6.5
plm_cubic                   2      0.78      6.5
plm_robinson                3      0.789     5.1,6.5,6.7
plm_robinson                2      0.79      6.5
plm_robinson_se             3      0.021     6.5
plm_mc_linear_mean          3      0.755     4.3,6.5
plm_mc_robinson_mean        3      0.798     4.3,5.1,6.5,6.7
plm_mc_robinson_sd          3      0.021     6.5
edge_d1                     3      0.100     3.5,6.6
edge_d2                     3      0.316     6.6
edge_d5                     3      0.631     6.6
edge_d10                    3      0.794     6.6
edge_d1                     2      0.10      6.5,6.7
edge_d2                     2      0.32      3.5
edge_d5                     2      0.63      3.5,6.7
edge_d10                    2      0.79      3.5,6.5,6.7
curse_n                     0      2000      6.6
curse_noise_sd              1      0.3       6.6
curse_grid_min              2      0.04      6.6
curse_grid_max              2      0.30      6.6
curse_grid_step             2      0.01      6.6
curse_eff_h1_d1             0      248       6.6
curse_eff_h1_d2             0      31        6.6
curse_eff_h1_d3             1      4.9       6.6
curse_eff_h1_d5             1      1.4       6.6
curse_h_d1                  2      0.07      6.6
curse_h_d2                  2      0.11      6.6
curse_h_d3                  2      0.15      6.6
curse_h_d5                  2      0.21      6.6
curse_eff_d1                0      248       6.6
curse_eff_d2                0      76        6.6
curse_eff_d3                0      38        6.6
curse_eff_d5                0      17        6.6
curse_bias2_d1              4      0.0001    6.6
curse_bias2_d2              4      0.0006    6.6
curse_bias2_d3              4      0.0020    6.6
curse_bias2_d5              4      0.0076    6.6
curse_variance_d1           4      0.0004    6.6
curse_variance_d2           4      0.0012    6.6
curse_variance_d3           4      0.0024    6.6
curse_variance_d5           4      0.0062    6.6
curse_mse_d1                4      0.0005    6.6
curse_mse_d1                5      0.00046   6.6
curse_mse_d2                4      0.0018    6.6
curse_mse_d3                4      0.0044    6.6
curse_mse_d5                4      0.0138    6.6
curse_mse_ratio_d5_d1       0      30        6.6
rule_normal_reference       2      1.06      4.1
density_n_d1                0      4         3.5
density_n_d5                0      768       3.5
mc_samples_bias             0      100000    6.3
mc_samples_bandwidth        0      20000     6.4
mc_samples_robinson         0      100000    6.5
mc_samples_curse            0      400000    6.6
mc_seed_bias                0      9         6
mc_seed_bandwidth           0      31        6
mc_seed_robinson            0      55        6
mc_seed_curse               0      72        6
", header = TRUE, colClasses = c("character", "integer", "character", "character"))
stopifnot(all(printed$key %in% names(n)))
for (i in seq_len(nrow(printed))) {
  v <- sub("^-(0\\.0*)$", "\\1", sprintf("%.*f", printed$digits[i], n[[printed$key[i]]]))   # no "-0.000"
  if (v != printed$text[i]) stop(printed$key[i], " prints as ", v, ", the chapter prints ", printed$text[i])
}
# printed in another form: p-value 3 x 10^-21, simulation standard errors below 0.0001, about 842,000 observations
stopifnot(sprintf("%.0e", n$linear_reset_p) == "3e-21", n$bias_se_max < 1e-4, signif(n$density_n_d10, 3) == 842000)
