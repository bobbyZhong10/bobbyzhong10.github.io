# =====================================================================
# 18_research_design_architecture / 09_summary.R
# Write the number registry and the session record of chapter 18, and print a summary:
#   numbers.json      write_numbers_json(collect_numbers(), ".") (numbers_def.R): every number
#                     the chapter may print, the randomized experiment (legacy_*) and blocks O, L, M, X, R,
#                     at full precision
#   sessionInfo.txt   write_session_info() after attaching every package the scripts use
# Seeds: none.  Run LAST (after 01 to 08 and 10 to 13), from this directory:  Rscript 09_summary.R
# =====================================================================
source("../../tools/R/chapter_kit.R")
source("numbers_def.R")

nums <- collect_numbers(".")
write_numbers_json(nums, ".")
# WeightIt, cobalt: 05/06; randomizr: block M assignment; sandwich: HC2 se in 06/07/10; digest:
# sha256 of the plan in 06 and the tests; jsonlite:
# chapter_kit.R; stats, grDevices: lm(), svg(). MatchIt and DeclareDesign are not used.
write_session_info(".", c("WeightIt", "cobalt", "randomizr", "sandwich", "digest", "jsonlite", "stats", "grDevices"))

n <- nums; f1 <- function(v) sprintf("%.1f", v); f3 <- function(v) sprintf("%.3f", v)
cat("\n########################  CHAPTER 18 SUMMARY  ########################\n")
cat(sprintf("numbers.json: %d keys; sessionInfo.txt written\n", length(n)))
cat("--- randomized Aurora experiment: diff", f3(n$legacy_diff_est), "adj", f3(n$legacy_adj_est), "bad", f3(n$legacy_bad_est),
    "| truth total", f3(n$legacy_truth_total), "direct", f3(n$legacy_truth_direct), "\n")
cat("--- block O: max|smd| raw", f3(n$obs_smd_raw_max_abs), "adjusted", f3(n$obs_smd_adj_max_abs), "| ps [",
    sprintf("%.4f", n$obs_ps_min), ",", sprintf("%.4f", n$obs_ps_max), "]\n")
cat("    true ATT", f1(n$obs_truth_att), "| naive", f1(n$obs_naive_est), "[", f1(n$obs_naive_lo), ",", f1(n$obs_naive_hi), "] bias",
    sprintf("%.1f se", n$obs_naive_bias_in_se), "| planned", f1(n$obs_planned_est), "[", f1(n$obs_planned_lo), ",", f1(n$obs_planned_hi),
    "] error", sprintf("%.2f se", n$obs_planned_error_in_se), "\n")
cat("--- block L: gain", f1(n$lord_gain_est), "(se", f1(n$lord_gain_se), ") truth", f1(n$lord_truth_change), "| ancova",
    f1(n$lord_ancova_est), "(se", f1(n$lord_ancova_se), ") truth", f1(n$lord_truth_ancova), "\n")
cat("--- block M: ITT", f1(n$mag_itt_est), "(se", f1(n$mag_itt_se), ") share", sprintf("%.4f", n$mag_share), "implied", f1(n$mag_implied),
    sprintf("(se %.1f, [%.1f, %.1f]; %.2f%% of users' sales)", n$mag_implied_se, n$mag_implied_lo, n$mag_implied_hi, 100 * n$mag_implied_rel), "truth", f1(n$mag_truth_effect_users), "\n")
cat("--- block X: product", sprintf("%.2f", n$int_main_product_est), "(se", sprintf("%.2f", n$int_main_product_se), ") | effect at 60 months", f1(n$int_main_at60_est),
    "truth", f1(n$int_truth_at60), "| variant", f1(n$int_variant_at60_est), "\n")
cat("--- block R, limits under mar: complete cases", f3(n$mis_mar_lim_cc), "weighting", f3(n$mis_mar_lim_ipw), "imputation", f3(n$mis_mar_lim_mi),
    "| coverage of multiple imputation", f3(n$mis_mar_mc_mi_cov), "truth", f1(n$mis_truth), "\n")
cat("####################################################################\n")
