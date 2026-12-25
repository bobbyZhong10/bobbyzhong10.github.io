# ------------------------------------------------------------------
# tests/test_numbers_fresh.R -- numbers.json is not older than the .rds files: its keys and values equal
# collect_numbers33() to 1e-12 relative to the size of the value (at least 1). The table below then ties each
# decimal the chapter prints to the key it comes from: the key, rounded, must be the printed text.
# Run from the chapter code directory (tests/run_tests.R does this).
# ------------------------------------------------------------------
source("numbers_def.R"); j <- jsonlite::read_json("numbers.json"); n <- collect_numbers33()
stopifnot(setequal(names(j), names(n)),
          all(abs(unlist(j[names(n)]) - unlist(n)) < 1e-12 * pmax(1, abs(unlist(n)))))

printed <- read.table(text = "
key                   digits text       sections
const_euler_gamma     3      0.577      3.2
dgp_beta              2      0.95       1,3.3,4.1,6.1,6.3
dgp_theta1            2      0.15       1,4.1,4.3,6
dgp_RC                1      4.0        1,4.1,4.3,6
dgp_prob_rise_0       2      0.30       6.1
dgp_prob_rise_1       2      0.50       6.1
dgp_prob_rise_2       2      0.20       6.1
dgp_x_max             0      19         6.1
dgp_merchants         0      1000       1,6.1
dgp_periods           0      30         1,6.1
dgp_obs               0      30000      6.1
policy_pup_x0         3      0.018      3.2,6.1,6.6
policy_pup_x5         3      0.231      6.1
policy_pup_x10        3      0.564      3.2,6.1
policy_pup_x15        3      0.781      6.1
policy_pup_x19        3      0.875      3.2,6.1,6.6
panel_upgrade_rate    3      0.146      6.1,6.5
panel_mean_staleness  2      3.22       6.1
panel_x_max           0      15         6.1
myopic_theta1         2      0.42       1,6.5
myopic_theta1         3      0.418      6.2,6.6
myopic_RC             3      3.436      6.2
loglik_nfxp           2      -10558.67  6.2
loglik_myopic         2      -10607.91  6.2
loglik_gap            2      49.24      6.2
nfxp_theta1           3      0.154      1,4.1,4.3,6.3,6.4,6.6
nfxp_theta1           2      0.15       6.5
nfxp_theta1_se        3      0.004      4.1,6.3
nfxp_RC               2      4.08       1
nfxp_RC               3      4.082      4.1,4.3,6.3,6.4,6.6
nfxp_RC_se            3      0.058      4.1,6.3
ccp_theta1            3      0.149      4.3,6.4,6.6
ccp_RC                3      4.015      4.3,6.4,6.6
cf_base_true          3      0.162      1,4.5,6.5
cf_sub_true           3      0.215      1,4.5,6.5
cf_delta_true         3      0.053      1,4.5,6.5,6.6
cf_delta_nfxp         3      0.051      1,4.5,6.5,6.6
cf_delta_myopic       3      0.093      1,4.5,6.5,6.6
cf_ratio_nfxp         2      0.96       6.5
cf_ratio_myopic       2      1.76       6.5
norm_fixed_km1        3      0.053      7
norm_fixed_kp1        3      0.053      7
norm_prop_k0          3      0.053      7
norm_prop_kp1         3      0.072      7
norm_prop_km1         3      0.037      7
", header = TRUE, colClasses = c("character", "integer", "character", "character"))
for (i in seq_len(nrow(printed)))
  if (sprintf(paste0("%.", printed$digits[i], "f"), n[[printed$key[i]]]) != printed$text[i])
    stop(printed$key[i], " = ", n[[printed$key[i]]], " does not print as ", printed$text[i])
