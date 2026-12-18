# =====================================================================
# 17_potential_outcomes / 00_run_added.R
# Run the Task 14 additions to chapter 17, each script in its own R process, then every
# test. Does NOT re-run 01 to 06: their .rds files and figures are frozen inputs.
# Run from this directory:  Rscript 00_run_added.R   (about 20 seconds, plus about 12 minutes for
#   12_genmatch.R: four genetic searches, the main run and three seed-sensitivity runs)
#   07_balance.R         balance (SMD, variance ratio) raw, matched, IPW, entropy balancing;
#                        entropy-balancing ATT                     -> res_balance.rds
#   08_subclass_cem.R    subclassification K = 5, 10; coarsened exact matching
#                                                                  -> res_subclass_cem.rds
#   09_placebo.R         pre-treatment outcome and placebo test    -> northwind_pre.rds,
#                                                                     res_placebo.rds
#   12_genmatch.R        genetic matching (Task 14b) and its seed sensitivity -> res_genmatch.rds
#   10_figures_added.R   Love plot                                 -> ../../assets/fig/fig_17_love.svg
#   11_summary_added.R   numbers_added.json, sessionInfo.txt
#   tests/run_tests.R    test_balance_fns, test_reproduce, test_added, test_genmatch,
#                        test_numbers_fresh
# Stops at the first script that fails; exits with status 1 when a test fails.
# Seeds (each in its script's header): 150701 (07), 150901 and 150902 (09), 150601 (test),
#   151201-151203, 151211-151213, 151221-151223, 151231-151233 (12).
# =====================================================================
if (!file.exists("balance_fns.R") || !file.exists("northwind.rds"))
  stop("00_run_added.R: run it from the chapter 17 code directory (Rscript 00_run_added.R)", call. = FALSE)

rscript <- file.path(R.home("bin"), "Rscript")
steps <- c("07_balance.R", "08_subclass_cem.R", "09_placebo.R", "12_genmatch.R", "10_figures_added.R", "11_summary_added.R")
for (s in steps) {
  cat("\n>>>>>>>>>>>>>>>>>>>>  ", s, "  <<<<<<<<<<<<<<<<<<<<\n")
  t0 <- proc.time()[["elapsed"]]
  st <- system2(rscript, s)
  cat(sprintf("[%s: exit %d, %.1f s]\n", s, st, proc.time()[["elapsed"]] - t0))
  if (st != 0) stop("00_run_added.R: ", s, " failed (exit ", st, ")", call. = FALSE)
}
cat("\n>>>>>>>>>>>>>>>>>>>>   tests/run_tests.R   <<<<<<<<<<<<<<<<<<<<\n")
st <- system2(rscript, file.path("tests", "run_tests.R"))
if (st != 0) quit(save = "no", status = 1)
