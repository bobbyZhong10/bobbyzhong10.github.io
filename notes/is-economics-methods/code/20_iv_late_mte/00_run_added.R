# =====================================================================
# 20_iv_late_mte / 00_run_added.R
# Run the added blocks end to end, each script in its own R process, then their tests.
# Run from this directory:  Rscript 00_run_added.R   (about six minutes)
#   08_cov_iv.R          meridian_cov.rds, truth18_added.rds, res_cov_iv.rds   (seeds 183001; Monte Carlo 18340000 + r)
#   09_ineq_test.R       res_ineq.rds    (seeds 183011, 183501, 183101/183201/183301, 183100 + r)
#   10_diagnostics.R     res_diag.rds    (reads meridian_data.rds and res_iv.rds; no random numbers)
#   11_shiftshare.R      res_shiftshare.rds (seeds 183600 + r; 18320000 + r; 18330000 + r)
#   12_figures_added.R   ../../assets/fig/fig_20_fs_rf.svg, fig_20_visual_iv.svg
#   13_summary_added.R   numbers_added.json, sessionInfo.txt
#   tests/run_tests_added.R  test_added_fns, test_reproduce, test_added, test_numbers_added_fresh
# The old scripts 01 to 07 are not run here (their .rds files are stored and read only).
# Stops at the first script that fails; exits with status 1 when a test fails.
# =====================================================================
if (!file.exists("added_fns.R") || !file.exists("08_cov_iv.R"))
  stop("00_run_added.R: run it from the chapter 20 code directory (Rscript 00_run_added.R)", call. = FALSE)

rscript <- file.path(R.home("bin"), "Rscript")
t_all <- proc.time()[["elapsed"]]
for (s in c("08_cov_iv.R", "09_ineq_test.R", "10_diagnostics.R", "11_shiftshare.R", "12_figures_added.R", "13_summary_added.R")) {
  cat("\n>>>>>>>>>>>>>>>>>>>>  ", s, "  <<<<<<<<<<<<<<<<<<<<\n")
  t0 <- proc.time()[["elapsed"]]
  st <- system2(rscript, s)
  cat(sprintf("[%s: exit %d, %.1f s]\n", s, st, proc.time()[["elapsed"]] - t0))
  if (st != 0) stop("00_run_added.R: ", s, " failed (exit ", st, ")", call. = FALSE)
}
cat("\n>>>>>>>>>>>>>>>>>>>>   tests/run_tests_added.R   <<<<<<<<<<<<<<<<<<<<\n")
st <- system2(rscript, file.path("tests", "run_tests_added.R"))
cat(sprintf("[00_run_added.R: total %.1f s]\n", proc.time()[["elapsed"]] - t_all))
if (st != 0) quit(save = "no", status = 1)
