# ==================================================================================================
# 21_did_event_studies / 00_run_added.R
# Run scripts 10 to 14 of chapter 21, each in its own R process, then their tests. Does NOT re-run 01 to
# 09: their .rds files, numbers.json and figures are inputs and are not rewritten.
# Run from this directory:  Rscript 00_run_added.R
#   10_placebo_controls.R   kestrel_added.rds, truth_added.rds; placebo outcome (and its violation
#                           variant), not-yet- vs never-treated controls        -> res_placebo_cg.rds
#   11_pretrend_equiv.R     long vs short pre-period differences; equivalence test; its Monte Carlo
#                           (300 replications, parallel)                        -> res_pretrend_equiv.rds
#   12_panelmatch_weights.R PanelMatch on treatment history; unit- vs population-weighted ATT
#                                                                               -> res_panelmatch.rds
#   13_figures_added.R      ../../assets/fig/fig_21_pretrend_long_short.svg
#   14_summary_added.R      numbers_added.json, sessionInfo_added.txt
#   tests/run_tests_added.R test_added_fns, test_reproduce, test_added, test_numbers_added_fresh
#   (tests/test_new.R, the checks of 07 to 09, is run on its own; about a minute)
# Stops at the first script that fails; exits with status 1 when a test fails.
# Seeds (each in its script's header): 193001 (10, data), 193021 (10, bootstrap), 193011 and 193031 (12),
#   193101, 193201, 193301 (10, 12: SE sensitivity), 193501-193800 (11, Monte Carlo).
# ==================================================================================================
if (!file.exists("added_fns.R") || !file.exists("kestrel_panel.rds"))
  stop("00_run_added.R: run it from the chapter 21 code directory (Rscript 00_run_added.R)", call. = FALSE)

rscript <- file.path(R.home("bin"), "Rscript")
steps <- c("10_placebo_controls.R", "11_pretrend_equiv.R", "12_panelmatch_weights.R", "13_figures_added.R",
           "14_summary_added.R")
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
