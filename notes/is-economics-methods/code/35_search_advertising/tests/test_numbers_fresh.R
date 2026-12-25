# ------------------------------------------------------------------
# tests/test_numbers_fresh.R -- numbers.json equals collect_numbers35(), and
# the numbers that Chapter 35 prints for its main results are its values.
# ------------------------------------------------------------------
source("numbers_def.R"); j <- jsonlite::read_json("numbers.json"); n <- collect_numbers35(".")
stopifnot(setequal(names(j), names(n)), all(abs(unlist(j[names(n)]) - unlist(n)) <= 1e-12 * pmax(1, abs(unlist(n)))))

printed <- read.table(text = "
key                digits text
z_star             3      0.768
log_mean_depth     3      1.709
naive_alpha        4      0.0267
naive_se           4      0.0008
insp_alpha         4      0.0362
insp_se            4      0.0013
naive_gap_pct      0      -11
insp_gap_pct       0      21
naive_pop_gap_pct  0      -12
insp_pop_gap_pct   0      24
smm_alpha          4      0.0297
smm_alpha_se       4      0.0013
smm_c              3      0.412
smm_c_se           3      0.009
smm_gamma          3      2.893
smm_gamma_se       2      0.13
smm_c_alpha        2      13.85
smm_c_alpha_se     2      0.65
smm_gap_pct        0      -1
mom_data_depth     3      1.709
mom_data_price     2      90.92
mom_data_p1        3      0.728
mom_sim_depth      3      1.704
mom_sim_buy        3      0.518
mom_sim_price      2      90.93
mom_sim_p1         3      0.725
pos_buy_1          3      0.248
pos_buy_8          3      0.008
pos_rate_5         3      0.357
pos_rate_8         3      0.574
pos_n_8            0      115
", header = TRUE, colClasses = c("character", "integer", "character"))
for (i in seq_len(nrow(printed)))
  if (sprintf(paste0("%.", printed$digits[i], "f"), n[[printed$key[i]]]) != printed$text[i])
    stop(printed$key[i], " is ", n[[printed$key[i]]], ", the page prints ", printed$text[i])
