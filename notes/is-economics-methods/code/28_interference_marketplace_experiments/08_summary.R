# =====================================================================
# 28_interference_marketplace_experiments / 08_summary.R
# Write the number registry and the session record of chapter 28, and print a summary:
#   numbers.json      write_numbers_json(collect_numbers26(), ".") (numbers_def.R): every number the
#                     chapter may print, inherited block (legacy_*) and the three new blocks (lvl_*,
#                     exp_*, sw_*), at full precision
#   sessionInfo.txt   write_session_info() after attaching every package the scripts and tests use
# Seeds: none.  Run LAST (after 01 to 07), from this directory:  Rscript 08_summary.R
# =====================================================================
source("../../tools/R/chapter_kit.R")
source("int_fns.R")
source("numbers_def.R")

nums <- collect_numbers26(".")
write_numbers_json(nums, ".")
# jsonlite: chapter_kit.R; sandwich: tests/test_int_fns.R (vcovCL check of cr1_vcov); stats: lm(), rbinom();
# utils: combn() in exposure_pairs; grDevices: svg() in 03 and 07. No other package is used.
write_session_info(".", c("jsonlite", "sandwich", "stats", "utils", "grDevices"))

n <- nums; f0 <- function(v) sprintf("%.1f", v); f3 <- function(v) sprintf("%.3f", v)
cat("\n########################  CHAPTER 28 SUMMARY  ########################\n")
cat(sprintf("numbers.json: %d keys; sessionInfo.txt written\n", length(n)))
cat("--- inherited Vela: individual", f3(n$legacy_individual_est), "cluster", f3(n$legacy_cluster_est), "switchback", f3(n$legacy_switchback_est),
    "| direct", f3(n$legacy_truth_direct), "overall", f3(n$legacy_truth_overall), "| ICC", f3(n$legacy_icc), "DE", f0(n$legacy_design_effect), "\n")
cat("--- level: truth firm", f0(n$lvl_truth_firm), "mkt", f0(n$lvl_truth_mkt), "gap", f0(n$lvl_truth_gap),
    "| est firm", f0(n$lvl_firm_est), "(se", f0(n$lvl_firm_se), ") mkt", f0(n$lvl_mkt_est), "(se", f0(n$lvl_mkt_se), ")",
    "| MC cover firm", f3(n$lvl_mc_firm_cover), "mkt", f3(n$lvl_mc_mkt_cover), "\n")
cat("--- exposure: truth spill", f0(n$exp_truth_spill), "| MC mean HT", f0(n$exp_mc_spill_ht_mean), "(mcse", f0(n$exp_mc_spill_ht_mean_mcse),
    ") naive", f0(n$exp_mc_spill_naive_mean), "(mcse", f0(n$exp_mc_spill_naive_mean_mcse), ") | share alone in cell", f3(n$exp_share_zero), "\n")
cat("--- switchback: truth", f3(n$sw_truth_tau), "| naive", f3(n$sw_naive_est), "(se", f3(n$sw_naive_se), ") washout", f3(n$sw_washout_est),
    "(se", f3(n$sw_washout_se), ") | MC cover naive", f3(n$sw_mc_naive_cover), "washout", f3(n$sw_mc_washout_cover),
    "| SD ratio washout/naive", f3(n$sw_mc_ratio_sd_washout_to_naive), "\n")
cat("####################################################################\n")
