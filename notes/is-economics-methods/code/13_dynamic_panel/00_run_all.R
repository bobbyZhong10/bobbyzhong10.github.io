# ------------------------------------------------------------------
# 00_run_all.R -- rebuild everything for chapter 13 (dynamic panels), then run the tests.
#   01_dgp.R                 Nimbus data: blocks D1, D1p (gen_dyn, seeds 808 and 7372)
#                            first, then D2 to D4, the D5 design and truth.rds
#   02_d1_more.R             blocks D1, D1p: FE corrections, Anderson-Hsiao, one- and two-step GMM, and the
#                            Anderson-Hsiao (differenced instrument) Monte Carlo at rho = 0.90      -> res_d1.rds
#   03_dynamic_nickell.R     blocks D1, D1p, D1T: pooled, FE, AB, BB, Nickell Monte Carlo D1T
#                            (set.seed(303)), rho -> 1                                          -> res_dynamic.rds
#   04_proliferation.R       block D2 (with a 500-sample Monte Carlo)                           -> res_d2.rds
#   05_predetermined.R       block D3                                                           -> res_d3.rds
#   06_initial_conditions.R  block D4                                                           -> res_d4.rds
#   07_bias_correction_mc.R  block D5: 1,000-sample Monte Carlo per T_obs = 8, 16, 32          -> res_d5.rds
#   08_collect.R             res_extra.rds (the results of 02 and 04 to 07 in one list)
#   09_figures.R             ../../assets/fig/fig_13_*.svg
#   11_panel_var.R           block D6 (panel VAR, functions in pvar_fns.R): one sample, exact values, bootstrap bands
#                                                                                               -> nimbus_D6.rds, res_d6.rds
#   12_panel_var_mc.R        block D6: Monte Carlo of the Granger test and of the bands          -> res_d6_mc.rds
#   13_panel_var_figure.R    ../../assets/fig/fig_13_irf.svg
#   10_summary.R             numbers.json, sessionInfo.txt (run last: it reads every result file)
#   tests/run_tests.R        test_fns, test_dgp, test_reproduce, test_conclusions, test_panel_var, test_numbers_fresh
# Usage: Rscript 00_run_all.R (from any directory). About 7 minutes on the author's machine without 12, whose
# Monte Carlo takes about an hour.
# Stops at the first script that fails; exits with status 1 when a test fails.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
rscript <- file.path(R.home("bin"), "Rscript")
steps <- c("01_dgp.R", "02_d1_more.R", "03_dynamic_nickell.R", "04_proliferation.R", "05_predetermined.R",
           "06_initial_conditions.R", "07_bias_correction_mc.R", "08_collect.R", "09_figures.R", "11_panel_var.R",
           "12_panel_var_mc.R", "13_panel_var_figure.R", "10_summary.R", "tests/run_tests.R")
t_all <- proc.time()[["elapsed"]]
for (s in steps) {
  cat(sprintf("\n== %s\n", s))
  t0 <- proc.time()[["elapsed"]]
  status <- system2(rscript, shQuote(s))
  cat(sprintf("== %s finished with status %d (%.1f s)\n", s, status, proc.time()[["elapsed"]] - t0))
  if (status != 0) {
    cat(sprintf("STOPPED: %s failed\n", s))
    quit(status = 1)
  }
}
cat(sprintf("\nAll steps done in %.1f s\n", proc.time()[["elapsed"]] - t_all))
