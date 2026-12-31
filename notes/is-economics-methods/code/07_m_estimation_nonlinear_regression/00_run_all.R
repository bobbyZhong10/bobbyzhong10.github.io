# ------------------------------------------------------------------
# 00_run_all.R -- rebuild everything for chapter 7 (M-estimation and nonlinear regression),
# then run the tests.
#   01_dgp.R          Larkspur data (M1 to M4) and truth.rds
#   02_logs.R         block M1: log(1 + y) against PPML            -> res_logs.rds
#   03_nls.R          blocks M2, M2m: NLS, pseudo-true value         -> res_nls.rds
#   04_twostep.R      block M3: two-step variance, Monte Carlo       -> res_twostep.rds
#   05_mc_poisson.R   block M4: Poisson QMLE Monte Carlo             -> res_mc.rds
#   06_figures.R      ../../assets/fig/fig_07_*.svg
#   08_counts.R       block M5: count models, one sample and the exact limits  -> larkspur_M5.rds, res_counts.rds
#   09_counts_mc.R    block M5: Monte Carlo of the count estimators               -> res_counts_mc.rds
#   10_counts_page.R  block M5: the code printed in Section 6.7; prints, writes nothing
#   07_summary.R      numbers.json, sessionInfo.txt (run last: it reads every result file)
#   tests/run_tests.R test_fns, test_dgp, test_conclusions, test_counts, test_numbers_fresh
# Usage: Rscript 00_run_all.R (from any directory). About a minute on the author's machine without 09, whose
# Monte Carlo takes about an hour.
# Stops at the first script that fails; exits with status 1 when a test fails.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
rscript <- file.path(R.home("bin"), "Rscript")
steps <- c("01_dgp.R", "02_logs.R", "03_nls.R", "04_twostep.R", "05_mc_poisson.R", "06_figures.R", "08_counts.R",
           "09_counts_mc.R", "10_counts_page.R", "07_summary.R", "tests/run_tests.R")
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
