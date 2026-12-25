# tests/test_numbers_fresh.R
# numbers.json must not be older than the .rds files: recompute the registry with collect_numbers32()
# (numbers_def.R), compare it with the file that 04_summary.R wrote, and check that the values round to
# the digits the chapter prints.
# Run from the code directory:  Rscript tests/test_numbers_fresh.R
source("numbers_def.R")
j <- unlist(jsonlite::read_json("numbers.json")); n <- unlist(collect_numbers32())
stopifnot(identical(names(j), names(n)), all(abs(j - n) < 1e-10))

printed <- read.table(text = "
key                                             digits text   section
entry_data.markets_0_entrants                   0      222    6.1
entry_data.markets_1_entrant                    0      249    6.1
entry_data.markets_2_entrants                   0      112    6.1
entry_data.markets_3_entrants                   0      17     6.1
entry_data.share_at_least_one_entrant           3      0.630  6.1
entry_data.entry_rate_A                         3      0.283  6.1
entry_data.entry_rate_B                         3      0.318  6.1
entry_data.entry_rate_C                         3      0.272  6.1
entry_data.cor_size_entrants                    2      0.75   6.1
independent_probit.share_two_or_more_model      3      0.244  1,6.2,6.5
independent_probit.share_two_or_more_data       3      0.215  1,6.2,6.5
independent_probit.cor_entry_A_B                3      0.047  6.2
ordered_probit.size_coefficient                 3      1.419  4.1,6.3
ordered_probit.cut_1                            3      -0.633 4.1,6.3
ordered_probit.cut_2                            3      1.341  4.1,6.3
ordered_probit.cut_3                            3      3.319  4.1,6.3
ordered_probit.threshold_ratio_s3_s2            2      1.65   6.3
multiplicity.markets_1_equilibrium              0      538    6.4
multiplicity.markets_2_equilibria               0      46     6.4
multiplicity.markets_3_equilibria               0      16     6.4
multiplicity.share_multiple                     3      0.103  1,6.4,6.5
estimated_set.draws_per_market                  0      1000   4.4,6.4
estimated_set.grid_step                         1      0.1    4.4
estimated_set.tolerance                         2      0.15   4.4,6.4
estimated_set.lower                             1      1.1    1,4.4,6.4,6.5
estimated_set.upper                             1      1.4    1,4.4,6.4,6.5
estimated_set.tight_tolerance                   2      0.05   4.4
estimated_set.tight_lower                       1      1.2    4.4
estimated_set.tight_upper                       1      1.3    4.4
selection_rule.draws_per_market                 0      1000000 6.4
selection_rule.grid_step                        2      0.02   6.4
selection_rule.delta_hat_most_profitable_first  2      1.22   1,4.4,6.4,6.5,7
selection_rule.delta_hat_brand_priority         2      1.14   1,4.4,6.4,6.5,7
selection_rule.min_nll_most_profitable_first    0      608    6.4
selection_rule.min_nll_brand_priority           0      616    6.4
set_monte_carlo.data_sets                       0      2000   6.4
", header = TRUE, colClasses = c("character", "integer", "character", "character"))
stopifnot(all(printed$key %in% names(n)))
for (i in seq_len(nrow(printed))) {
  v <- sprintf("%.*f", printed$digits[i], n[[printed$key[i]]])
  if (v != printed$text[i]) stop(printed$key[i], " is ", v, ", the chapter prints ", printed$text[i])
}
cat("test_numbers_fresh: OK\n")
