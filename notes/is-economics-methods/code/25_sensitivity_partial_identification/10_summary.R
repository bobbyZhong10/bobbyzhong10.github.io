# =====================================================================
# 25_sensitivity_partial_identification / 10_summary.R
# Write the number registry and the session record of chapter 25, and print a summary:
#   numbers.json      write_numbers_json(collect_numbers23(), ".") (numbers_def.R): every number the
#                     chapter may print, inherited block (legacy_*) and new blocks, full precision
#   sessionInfo.txt   write_session_info() after attaching every package the scripts and tests use
# Seeds: none.  Run LAST (after 01 to 09), from this directory:  Rscript 10_summary.R
# =====================================================================
source("../../tools/R/chapter_kit.R")
source("numbers_def.R")

nums <- collect_numbers23(".")
write_numbers_json(nums, ".")
# sensemakr: 04, 05 and the tests; AER: tests (ivreg, the check of tsls()); jsonlite: chapter_kit.R and
# the tests; stats, graphics, grDevices: lm(), glm(), integrate(), contour(), svg(). Everything else
# is hand-coded in sens_fns.R (rbounds and sensitivitymw are not used).
write_session_info(".", c("sensemakr", "AER", "jsonlite", "stats", "graphics", "grDevices"))

n <- nums; f3 <- function(v) sprintf("%.3f", v); f4 <- function(v) sprintf("%.4f", v)
cat("\n########################  CHAPTER 25 SUMMARY  ########################\n")
cat(sprintf("numbers.json: %d keys; sessionInfo.txt written\n", length(n)))
cat("--- inherited Nova: naive", f3(n$legacy_naive_est), "(", f3(n$legacy_naive_se), ") oracle", f3(n$legacy_oracle_est), "negative control",
    f3(n$legacy_nc_est), "RV", f3(n$legacy_rv), "| truth", f3(n$legacy_truth), "\n")
cat("--- sensemakr: RV", f4(n$sm_rv), "(hand", f4(n$sm_rv_hand), ") RV_0.05", f4(n$sm_rv_alpha), "partial R2", f4(n$sm_r2yd_x),
    "| U: R2_D", f4(n$sm_true_r2dz), "R2_Y", f4(n$sm_true_r2yz), "\n")
cat("--- benchmarks: 1x", f3(n$bm_k1_adj_est), "2x", f3(n$bm_k2_adj_est), "3x", f3(n$bm_k3_adj_est), "| U net of x is", sprintf("%.2f x, %.2f x", n$bm_truek_kd, n$bm_truek_ky),
    "-> bound", f3(n$bm_truek_adj_est), "(oracle", f3(n$sm_oracle_est), ")\n")
cat("--- falsification B: ctrl I", f3(n$fal_b_ctrl1_est), "ctrl II", f3(n$fal_b_ctrl2_est), "placebo", f3(n$fal_b_plac1_est),
    "| A placebo", f3(n$fal_a_plac1_est), "MC coverage", f4(n$fal_mc_a_plac1_cover), "(mcse", f4(n$fal_mc_a_plac1_cover_mcse), ")\n")
cat("--- attrition: complete case", f3(n$lee_cc_est), "Lee [", f3(n$lee_lo), ",", f3(n$lee_hi), "] Manski [", f3(n$lee_manski_lo), ",", f3(n$lee_manski_hi), "]\n")
cat("--- Rosenbaum: pairs", n$ros_n_pairs, "Gamma_bd", f3(n$ros_gamma_bd_0), "(truth", f3(n$ros_gamma_bd_truth), ") | Oster delta_bd at 1.3 R2:",
    f3(n$ost_r13_delta_bd), "(exact", f3(n$ost_r13_delta_bd_exact), "), oracle R2:", f3(n$ost_oracle_delta_bd), "\n")
cat("--- IV: 2SLS", f3(n$con_tsls_est), "[", f3(n$con_tsls_lo), ",", f3(n$con_tsls_hi), "] union [0, 0.10] [", f3(n$con_uci_010_lo), ",", f3(n$con_uci_010_hi),
    "] gamma_bd", f4(n$con_gamma_bd), "\n")
cat("####################################################################\n")
