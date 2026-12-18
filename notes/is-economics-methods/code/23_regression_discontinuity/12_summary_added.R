# ==================================================================================================
# 23_regression_discontinuity / 12_summary_added.R  --  write numbers_added.json (collect_numbers21_added()
#   from numbers_def_added.R) and sessionInfo_added.txt for the chapter 23 additions (Task 32). The old
#   numbers.json, numbers_cited.json and sessionInfo.txt are frozen and not touched.
# Run LAST (after 09 to 11), from this directory:  Rscript 12_summary_added.R.  Seeds: none.
# ==================================================================================================
source("../../tools/R/chapter_kit.R")
source("numbers_def_added.R")
nums <- collect_numbers21_added()
write_numbers_json(nums, ".", file = "numbers_added.json")
# write_session_info() writes a file named sessionInfo.txt: write it in a temporary folder and copy it here
# as sessionInfo_added.txt. Every package the added scripts (09 to 12) and their tests attach or call.
tmp <- tempfile("si_"); dir.create(tmp)
write_session_info(tmp, c("rdrobust", "rddensity", "parallel", "ggplot2", "svglite", "patchwork", "jsonlite"))
stopifnot(file.copy(file.path(tmp, "sessionInfo.txt"), "sessionInfo_added.txt", overwrite = TRUE))
unlink(tmp, recursive = TRUE)
n <- nums
cat(sprintf("numbers_added.json: %d numbers; sessionInfo_added.txt written\n", length(n)))
cat(sprintf("placebo: %d of %d robust CIs exclude 0 (expected %.2f); MC any rejection raw %.3f, Holm %.3f\n",
            n$pc_n_excl0, n$pc_m, n$pc_expected_excl0, n$pc_mc_valid_any_raw, n$pc_mc_valid_any_holm))
cat(sprintf("predicted outcome: %.4f [%.4f, %.4f]; V3 %.4f [%.4f, %.4f]\n", n$pred_est, n$pred_ci_lo, n$pred_ci_hi,
            n$pred_v3_est, n$pred_v3_ci_lo, n$pred_v3_ci_hi))
cat(sprintf("plot: poly-4 jump %.3f vs local %.3f\n", n$plot_poly_jump, n$plot_poly_jump - n$plot_gap_poly_minus_local))
