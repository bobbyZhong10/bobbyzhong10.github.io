# ------------------------------------------------------------------
# 00_run_added.R -- run scripts 05 to 07 of chapter 36 in order, then the tests.
#   05_hand_examples.R   the two hand examples (real option of adoption; prediction and judgment) -> res_hand.rds
#   06_algo_sync.R       the synchronous-update control of the Q-learning block, seeds 1 to 6 -> res_sync.rds
#                        (about one and a half minutes)
#   07_summary_added.R   numbers_added.json (from the results of 01, 02, 04, 05 and 06), added/sessionInfo.txt
#   tests/run_tests.R    the four test files
# Does not rerun 01 to 04 (00_run_all.R does) and writes none of their outputs; 06 and 07 read the result files
# of 01, 02 and 04.
# Usage: Rscript 00_run_added.R (from any directory). Stops at the first script that fails and exits with
# status 1; the last line of a full run is the test runner's "<k> of <k> test files passed".
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
rscript <- file.path(R.home("bin"), "Rscript")
steps <- c("05_hand_examples.R", "06_algo_sync.R", "07_summary_added.R", "tests/run_tests.R")
for (s in steps) {
  cat(sprintf("\n== %s\n", s))
  t0 <- proc.time()[["elapsed"]]
  status <- system2(rscript, shQuote(s))
  if (status != 0) {
    cat(sprintf("STOPPED: %s failed with status %d\n", s, status))
    quit(status = 1)
  }
  if (s != "tests/run_tests.R")
    cat(sprintf("== %s finished (%.1f s)\n", s, proc.time()[["elapsed"]] - t0))
}
