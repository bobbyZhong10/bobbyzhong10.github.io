# ------------------------------------------------------------------
# 00_run_added.R -- rebuild block V5 of chapter 3 (new section 3.9, statistical discrimination; calibration and
# error rates), then run every test.
#   08_discrimination.R  block V5: signal extraction (mean and precision channels), calibration and error rates
#                        -> res_v5.rds
#   09_summary_added.R   numbers_added.json, added/sessionInfo.txt
#   tests/run_tests.R    the chapter's test runner: the five old test files and the new test_disc_fns,
#                        test_v5, test_numbers_added_fresh (the runner picks up every tests/test_*.R)
# Does not rerun 01 to 07 (00_run_all.R does) and writes none of their outputs.
# Usage: Rscript 00_run_added.R (from any directory). About ten seconds.
# Stops at the first script that fails; exits with status 1 when a test fails. The test runner goes last and
# nothing is printed after it, so the log's last line is the runner's count of passing test files.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
rscript <- file.path(R.home("bin"), "Rscript")
steps <- c("08_discrimination.R", "09_summary_added.R")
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
cat(sprintf("\nScripts done in %.1f s\n\n== tests/run_tests.R\n", proc.time()[["elapsed"]] - t_all))
status <- system2(rscript, shQuote("tests/run_tests.R"))
if (status != 0) quit(status = 1)
