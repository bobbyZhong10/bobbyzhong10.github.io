# ------------------------------------------------------------------
# 00_run_added.R -- rebuild block W4 of chapter 1 (section 4.5, behavioural foundations), then run every test.
#   07_behavioral.R     block W4: present bias, limited attention, rational inattention, loss aversion -> res_w4.rds
#   08_summary_added.R  numbers_added.json, added/sessionInfo.txt
#   tests/run_tests.R   the chapter's test runner: the five old test files and the new test_behavioral_fns,
#                       test_w4, test_numbers_added_fresh (the runner picks up every tests/test_*.R)
# Does not rerun 01 to 06 (00_run_all.R does) and writes none of their outputs.
# Usage: Rscript 00_run_added.R (from any directory). A few seconds.
# Stops at the first script that fails; exits with status 1 when a test fails.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
rscript <- file.path(R.home("bin"), "Rscript")
steps <- c("07_behavioral.R", "08_summary_added.R", "tests/run_tests.R")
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
