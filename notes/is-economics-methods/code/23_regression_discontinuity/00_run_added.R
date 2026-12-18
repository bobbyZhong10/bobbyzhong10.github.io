# ==================================================================================================
# 23_regression_discontinuity / 00_run_added.R
# Run the Task 32 additions to chapter 23, each script in its own R process, then their tests. Does NOT
# re-run 01 to 08: their .rds files, numbers.json and figures are frozen inputs.
# Run from this directory:  Rscript 00_run_added.R   (about 4 minutes on 16 cores)
#   09_placebo_cutoffs.R    placebo cutoffs on R1 (chosen from the score's quantiles (the drop rule uses the main bandwidth)), violations V1 and V2,
#                           Monte Carlo of the whole procedure (1000 draws)  -> res_placebo_cutoffs.rds
#   10_pred_outcome.R       RD of the covariate prediction on R1c; sorting violation V3; its Monte Carlo
#                                                                            -> res_pred_outcome.rds
#   11_figures_added.R      ../../assets/fig/fig_23_rdplot_styles.svg (scratch copy only until cited)
#   12_summary_added.R      numbers_added.json, sessionInfo_added.txt
#   tests/run_tests_added.R test_added_fns, test_reproduce (frozen), test_added, test_numbers_added_fresh
# Stops at the first script that fails; exits with status 1 when a test fails. Prints the wall-clock time.
# Seeds (each in its script's header): 213001 (10, V3 sample and its twin), 213011 (10, cross-fit folds),
#   213201-214200 (09 and 10, Monte Carlo replication r = seed - 213200). Cores: the Monte Carlo uses
#   parallel::mclapply with min(16, detectCores() - 2) cores (forks; on Windows set CORES <- 1L in 09 and 10).
#   Each replication sets its own seed, so the results do not depend on the number of cores.
# ==================================================================================================
if (!file.exists("added_fns.R") || !file.exists("aster_R1.rds"))
  stop("00_run_added.R: run it from the chapter 23 code directory (Rscript 00_run_added.R)", call. = FALSE)

rscript <- file.path(R.home("bin"), "Rscript")
steps <- c("09_placebo_cutoffs.R", "10_pred_outcome.R", "11_figures_added.R", "12_summary_added.R")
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
