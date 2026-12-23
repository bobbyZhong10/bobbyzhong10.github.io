# ------------------------------------------------------------------
# 00_run_all.R -- rebuild everything for chapter 5 (production, technology and the firm),
# then run the tests.
#   01_theory.R              blocks F0 (by hand), F4 (task model), F5 (knowledge hierarchy)
#                                                     -> res_f0.rds, res_task.rds, res_hierarchy.rds
#   02_dgp.R                 Heron data F1, F1c, F2, F3 -> heron_panel.rds, heron_panel_cf.rds, heron_prices.rds,
#                                                       heron_value.rds, truth36.rds
#   03_production.R          block F1: levels OLS, long differences, control function, Monte Carlo -> res_prod.rds
#   04_hedonic_accounting.R  block F2: hedonic and matched-model indexes, growth accounting        -> res_hedonic.rds
#   05_market_value.R        block F3: market-value regression without and with organisation capital -> res_value.rds
#   06_figures.R             figures/fig_05_*.svg
#   07_summary.R             numbers.json, sessionInfo.txt
#   tests/run_tests.R        test_fns, test_theory, test_dgp, test_conclusions, test_numbers_fresh
# Usage: Rscript 00_run_all.R (from any directory). About two minutes on the author's machine (the five Monte
# Carlo blocks in scripts 03 to 05, 1,000 replications each, take most of it).
# Stops at the first script that fails; exits with status 1 when a test fails.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
rscript <- file.path(R.home("bin"), "Rscript")
steps <- c("01_theory.R", "02_dgp.R", "03_production.R", "04_hedonic_accounting.R", "05_market_value.R",
           "06_figures.R", "07_summary.R", "tests/run_tests.R")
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
