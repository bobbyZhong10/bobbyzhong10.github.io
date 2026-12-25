# ------------------------------------------------------------------
# 00_run_added.R -- rebuild the duopoly block of chapter 34 (section 2.3), then run the chapter's tests.
#   05_twosided_duopoly.R  (a) both sides single-home, (b) competitive bottleneck, (c) merger -> res_duopoly.rds
#   06_summary_added.R     numbers_added.json (this block and the numbers of 01, 02 and 03), added/sessionInfo.txt
#   tests/run_tests.R      test_duopoly_fns, test_duopoly, test_state_dependence, test_numbers_added_fresh
# Does not rerun 01 to 04 (00_run_all.R does) and writes none of their outputs; run it after 00_run_all.R, whose
# results the summary and the tests read.
# Usage: Rscript 00_run_added.R (from any directory). Under a minute.
# Stops at the first script that fails; exits with status 1 when a test fails. The log's last line is the test
# runner's summary.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
rscript <- file.path(R.home("bin"), "Rscript")
steps <- c("05_twosided_duopoly.R", "06_summary_added.R", "tests/run_tests.R")
t_all <- proc.time()[["elapsed"]]
for (s in steps) {
  cat(sprintf("\n== %s\n", s))
  t0 <- proc.time()[["elapsed"]]
  status <- system2(rscript, shQuote(s))
  if (status != 0) {
    cat(sprintf("STOPPED: %s failed with status %d\n", s, status))
    quit(status = 1)
  }
  # the test runner's summary line ("4 of 4 test files passed") stays the last line of the log
  if (s != steps[length(steps)])
    cat(sprintf("== %s finished with status 0 (%.1f s; %.1f s so far)\n", s, proc.time()[["elapsed"]] - t0,
                proc.time()[["elapsed"]] - t_all))
}
