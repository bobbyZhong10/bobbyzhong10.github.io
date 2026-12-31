# =====================================================================
# 27_digital_experimentation / 16_summary_adaptive.R
# Write the number registry of scripts 13 and 14 and print a summary:
#   numbers_adaptive.json  write_numbers_json(collect_numbers_adaptive(), ".", file = "numbers_adaptive.json")
# numbers_added.json and sessionInfo.txt belong to 12_summary_added.R and are not touched (13 to 16 use base R and jsonlite).
# Run LAST (after 13 to 15), from this directory:  Rscript 16_summary_adaptive.R
# =====================================================================
# Rscript writes spaces in --file= as "~+~"; decode them so paths with spaces work.
here <- dirname(gsub("~+~", " ", sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE))
if (length(here) == 0 || here == "") here <- "."
source(file.path(here, "..", "..", "tools", "R", "chapter_kit.R"))
source(file.path(here, "numbers_def_adaptive.R"))
n <- collect_numbers_adaptive(here)
write_numbers_json(n, here, file = "numbers_adaptive.json")
f3 <- function(...) paste(sprintf("%.3f", c(...)), collapse = " ")
cat(sprintf("numbers_adaptive.json: %d keys\n", length(n)))
cat("regret: equal", f3(n$ab_eq_regret), "commit", f3(n$ab_etc_regret), "Thompson", f3(n$ab_ts_regret_mean), "floor", f3(n$ab_tsf_regret_mean), "\n")
cat("banner A (truth 0.10), Thompson: mean", f3(n$ab_ts_naive_A_mean), "coverage", f3(n$ab_ts_cover_A_rate), "| floor: mean",
    f3(n$ab_tsf_naive_A_mean), "coverage", f3(n$ab_tsf_cover_A_rate), "\n")
cat("policy value", f3(n$op_value), "| good overlap ipw sn dm dr:", f3(n$op_good_ipw_mean, n$op_good_sn_mean, n$op_good_dm_mean, n$op_good_dr_mean),
    "| poor:", f3(n$op_poor_ipw_mean, n$op_poor_sn_mean, n$op_poor_dm_mean, n$op_poor_dr_mean), "\n")
