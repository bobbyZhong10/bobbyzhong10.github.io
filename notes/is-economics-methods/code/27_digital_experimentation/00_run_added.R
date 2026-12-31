# =====================================================================
# 27_digital_experimentation / 00_run_added.R
# Run scripts 07 to 16 end to end, each script in its own R process, then their tests.
# Run from this directory:  Rscript 00_run_added.R   (about three minutes without 13_adaptive.R, whose Monte Carlo takes
# about a quarter of an hour)
#   07_rerand.R          lumen_design.rds, lumen_outcomes_added.rds, res_rerand.rds
#                        (seeds 253001 sample, 253002 run, 253003-253005 streams, 253101-253103 reference sets,
#                         253006-253008 failure case)
#   08_strat_adjust.R    res_strat_adjust.rds  (seeds 253011 run, 253012 and 253013 Monte Carlo)
#   09_noncompliance.R   res_noncompliance.rds (seeds 253021 run, 25320000 + r Monte Carlo, r = 1..1,000)
#   10_ri_strat.R        res_ri_strat.rds      (seeds 253031 run, 253032-253033 permutations, 253104-253106
#                                               sensitivity, 253300 + r placebo replications, r = 1..200)
#   11_figures_added.R   ../../assets/fig/fig_27_rerand.svg
#   12_summary_added.R   numbers_added.json, sessionInfo.txt
#   13_adaptive.R        res_adaptive.rds      (seeds 273001-273004 Monte Carlo, 273005 run)
#   14_off_policy.R      lumen_logs.rds, res_off_policy.rds (seeds 273011-273012 logs, 273013-273014 Monte Carlo)
#   15_figure_adaptive.R ../../assets/fig/fig_27_adaptive.svg
#   16_summary_adaptive.R numbers_adaptive.json
#   tests/run_tests_added.R  test_added_fns, test_reproduce, test_added, test_numbers_added_fresh, test_adaptive_fns,
#                            test_adaptive, test_numbers_adaptive_fresh
# Scripts 01 to 06 are not run here (their .rds files are stored and read only).
# Stops at the first script that fails; exits with status 1 when a test fails.
# =====================================================================
if (!file.exists("added_fns.R") || !file.exists("07_rerand.R"))
  stop("00_run_added.R: run it from the chapter 27 code directory (Rscript 00_run_added.R)", call. = FALSE)

rscript <- file.path(R.home("bin"), "Rscript")
t_all <- proc.time()[["elapsed"]]
for (s in c("07_rerand.R", "08_strat_adjust.R", "09_noncompliance.R", "10_ri_strat.R", "11_figures_added.R",
            "12_summary_added.R", "13_adaptive.R", "14_off_policy.R", "15_figure_adaptive.R", "16_summary_adaptive.R")) {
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
