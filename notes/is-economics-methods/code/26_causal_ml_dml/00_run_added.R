# ==================================================================================================
# 26_causal_ml_dml / 00_run_added.R  --  run the Task 35 additions to chapter 26 (R 4.6.1), each script in its
# own R process, then their tests. Does NOT source or run 01 to 06 or 03b (G27): their .rds, logs and figures
# are frozen inputs, read only.
# Run from this directory:  Rscript 00_run_added.R      (about 35 minutes on 18 cores)
#   07_repeated_splits.R   20 fold assignments x {ranger, xgboost} on halcyon.rds; Monte Carlo of 200 samples
#                          x 20 splits                                                   -> res_splits.rds
#   08_stacking.R          NNLS stack of glmnet, ranger, xgboost for the PLR nuisances   -> res_stacking.rds
#   09_dml_did.R           two-period panel, conditional parallel trends; five DiD estimators; Monte Carlo of
#                          300 samples                               -> did_panel_added.rds, res_dml_did.rds
#   10_figures_added.R     ../../assets/fig/fig_26_split_spread.svg
#   11_summary_added.R     numbers_added.json, sessionInfo.txt
#   tests/run_tests_added.R  test_added_fns, test_reproduce (stored .rds only), test_added, test_numbers_added_fresh
# Stops at the first script that fails; exits with status 1 when a test fails.
# Seeds (each in its script's header): 243001-243020 (07, splits), 243301 (07, population target),
#   243401-243600 (07, Monte Carlo), 243101 (08), 243201, 243202, 243302 (09), 243601-243900 (09, Monte Carlo);
#   derived learner and fold seeds as listed in the headers. Test toys: 243901-243912.
# ==================================================================================================
if (!file.exists("added_fns.R") || !file.exists("halcyon.rds"))
  stop("00_run_added.R: run it from the chapter 26 code directory (Rscript 00_run_added.R)", call. = FALSE)

rscript <- file.path(R.home("bin"), "Rscript")
steps <- c("07_repeated_splits.R", "08_stacking.R", "09_dml_did.R", "10_figures_added.R", "11_summary_added.R")
t_all <- proc.time()[["elapsed"]]
for (s in steps) {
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
