# ------------------------------------------------------------------
# tests/test_numbers_fresh.R -- numbers.json equals collect_numbers29() to 1e-12, and its values round to what
# the chapter prints. Run from the chapter code directory (tests/run_tests.R does this).
# ------------------------------------------------------------------
source("numbers_def.R"); j <- jsonlite::read_json("numbers.json"); n <- collect_numbers29()
stopifnot(setequal(names(j), names(n)), all(abs(unlist(j[names(n)]) - unlist(n)) < 1e-12))
stopifnot(all(grepl("^(dgp|truth|fs|naive|cf|nl|mxl|eval|math)_", names(n))))

## ---- design, numbers of draws and seeds that the chapter states (sections 1, 4.2, 4.4, 6) ----
stopifnot(n$dgp_markets == 300, n$dgp_users == 1200, n$dgp_orders_per_user == 8, n$dgp_choices == 9600,
          n$mxl_draws == 5000, n$eval_draws == 2e6, n$dgp_seed == 15, n$mxl_seed == 16, n$eval_seed == 202)
s02 <- readLines("02_nested_mixed.R")
seeds <- unlist(regmatches(s02, gregexpr("set\\.seed\\(\\d+\\)", s02)))
stopifnot(identical(seeds, c("set.seed(16)", "set.seed(202)", "set.seed(202)")))

## ---- rounded, the values are the ones that the chapter prints (last column: a section that prints the value) ----
printed <- read.table(text = "
key                      digits text    section
dgp_share_outside        3      0.252   6.1
dgp_share_A              3      0.186   6.1
dgp_share_B              3      0.209   6.1
dgp_share_C              3      0.160   6.1
dgp_share_D              3      0.193   6.1
dgp_corr_price_xi        3      0.355   6.1
dgp_corr_price_rating    3      0.567   6.1
dgp_price_min            1      6.6     6.1
dgp_price_max            1      22.4    6.1
dgp_mean_price_A         2      16.20   4.5
dgp_price_increase_pct_A 2      6.17    1
truth_alpha              3      0.300   6.6
truth_wtp                2      3.00    6.6
truth_elas_A             2      -2.78   1,6.6
truth_elas_A_derivative  2      -3.05   4.5
truth_div_outside        3      0.236   6.6
truth_div_B              3      0.349   6.6
truth_div_C              3      0.186   6.6
truth_div_D              3      0.229   6.6
naive_alpha              3      0.141   4.1,6.6
naive_alpha_se           3      0.007   4.1
naive_beta_r             3      0.554   4.1
naive_beta_r_se          3      0.089   4.1
naive_wtp                2      3.93    4.1,6.6
naive_elas_A             2      -1.78   1,6.6
naive_elas_A_derivative  2      -1.87   4.5
naive_order_loss_A       3      0.110   1
naive_div_outside        3      0.315   6.6
naive_div_B              3      0.256   6.6
naive_div_C              3      0.194   6.6
naive_div_D              3      0.235   6.6
fs_coef_w                3      1.605   4.2
fs_partial_F             0      2351    4.2
cf_alpha                 3      0.245   4.2,6.6
cf_alpha_se              3      0.008   4.2
cf_rho                   3      0.299   4.2
cf_wtp                   2      2.82    6.3,6.6
cf_elas_A                2      -3.00   4.2,6.6
cf_div_outside           3      0.320   6.6
cf_div_B                 3      0.254   6.6
cf_div_C                 3      0.192   6.6
cf_div_D                 3      0.234   6.6
nl_lambda                3      0.875   4.3
nl_lambda_se             3      0.063   4.3
nl_corr                  3      0.235   4.3
nl_alpha                 3      0.227   4.3,6.6
nl_beta_r                3      0.644   4.3
nl_wtp                   2      2.84    6.6
nl_elas_A                2      -3.04   6.6
nl_div_outside           3      0.291   6.6
nl_div_B                 3      0.321   6.6
nl_div_C                 3      0.175   6.6
nl_div_D                 3      0.213   6.6
mxl_alpha                2      0.29    4.4,6.6
mxl_alpha_se             3      0.010   4.4
mxl_sigma_alpha          2      0.11    4.4
mxl_sigma_alpha_se       3      0.004   4.4
mxl_sigma_b              1      0.8     4.4
mxl_sigma_b_se           3      0.043   4.4
mxl_wtp                  1      2.6     6.6
mxl_elas_A               1      -2.8    4.4,6.6
mxl_div_outside          2      0.25    4.4,6.6
mxl_div_B                2      0.34    4.4,6.6
mxl_div_C                2      0.19    6.6
mxl_div_D                2      0.23    6.6
math_euler_mascheroni    3      0.577   3.1
math_logsum_10_20        5      20.00005 3.1
", header = TRUE, colClasses = c("character", "integer", "character", "character"))
for (i in seq_len(nrow(printed)))
  stopifnot(sprintf(paste0("%.", printed$digits[i], "f"), n[[printed$key[i]]]) == printed$text[i])
