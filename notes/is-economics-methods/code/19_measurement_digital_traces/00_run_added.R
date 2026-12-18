# =====================================================================
# 19_measurement_digital_traces / 00_run_added.R
# Run the two-measures block end to end, each script in its own R process, then its tests.
# Run from this directory:  Rscript 00_run_added.R   (a few seconds)
#   04_two_measures.R        lyra_two_measures.rds, res_two_measures.rds (reads lyra_labels.rds)
#   05_figures_added.R       ../../assets/fig/fig_19_two_measures.svg
#   06_summary_added.R       numbers_added.json, sessionInfo.txt
#   tests/run_tests_added.R  test_added_fns, test_reproduce, test_added, test_numbers_added_fresh
# The old scripts 01 to 03 are not run here (lyra_labels.rds and lyra_results.rds are stored).
# Stops at the first script that fails; exits with status 1 when a test fails.
# =====================================================================
if (!file.exists("added_fns.R") || !file.exists("04_two_measures.R"))
  stop("00_run_added.R: run it from the chapter 19 code directory (Rscript 00_run_added.R)", call. = FALSE)

rscript <- file.path(R.home("bin"), "Rscript")
for (s in c("04_two_measures.R", "05_figures_added.R", "06_summary_added.R")) {
  cat("\n>>>>>>>>>>>>>>>>>>>>  ", s, "  <<<<<<<<<<<<<<<<<<<<\n")
  t0 <- proc.time()[["elapsed"]]
  st <- system2(rscript, s)
  cat(sprintf("[%s: exit %d, %.1f s]\n", s, st, proc.time()[["elapsed"]] - t0))
  if (st != 0) stop("00_run_added.R: ", s, " failed (exit ", st, ")", call. = FALSE)
}
cat("\n>>>>>>>>>>>>>>>>>>>>   tests/run_tests_added.R   <<<<<<<<<<<<<<<<<<<<\n")
st <- system2(rscript, file.path("tests", "run_tests_added.R"))
if (st != 0) quit(save = "no", status = 1)
