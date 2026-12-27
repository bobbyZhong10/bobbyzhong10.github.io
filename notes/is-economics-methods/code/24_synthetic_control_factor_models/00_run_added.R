# =====================================================================
# 24_synthetic_control_factor_models / 00_run_added.R
# Run scripts 09 to 12 of chapter 24 (block S5, the event study with stock returns), each in its own R
# process, then their tests. Does NOT re-run 01 to 08 and does not read their results.
# Run from this directory:  Rscript 00_run_added.R   (about 13 minutes, nearly all of it in 10_event_mc.R)
#   09_event_study.R        data block S5 (aster_S5.rds), estimates and tests (res_event.rds)
#   10_event_mc.R           rejection rates under no effect, 2,000,000 replications (res_event_mc.rds)
#   11_figures_added.R      ../../assets/fig/fig_24_event.svg
#   12_summary_added.R      numbers_added.json, sessionInfo_added.txt
#   (helpers: event_fns.R, numbers_def_added.R; conformal_p from sc_fns.R)
#   tests/run_tests_added.R test_event_fns, test_event_study, test_numbers_added_fresh
# Stops at the first script that fails; exits with status 1 when a test fails.
# Seeds: 24005 (09, the data), 24100001 to 24100400 (10, one per batch).
# =====================================================================
if (!file.exists("event_fns.R") || !file.exists("sc_fns.R"))
  stop("00_run_added.R: run it from the chapter 24 code directory (Rscript 00_run_added.R)", call. = FALSE)

rscript <- file.path(R.home("bin"), "Rscript")
steps <- c("09_event_study.R", "10_event_mc.R", "11_figures_added.R", "12_summary_added.R")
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
