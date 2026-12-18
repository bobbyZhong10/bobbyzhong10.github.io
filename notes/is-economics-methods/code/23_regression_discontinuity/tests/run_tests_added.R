# tests/run_tests_added.R
# Run every Task 32 test of chapter 23, each in its own R process, from the code directory:
#   Rscript tests/run_tests_added.R
# Order: helpers, inherited R1 numbers (the frozen test_reproduce.R, which reads only res_core.rds),
# conclusions of the added blocks, registry freshness. The other old tests are run by 00_run_all.R.
# Exits with status 1 when any test fails (all of them are run).
if (!file.exists("added_fns.R") || !dir.exists("tests"))
  stop("run_tests_added.R: run it from the chapter 23 code directory (Rscript tests/run_tests_added.R)", call. = FALSE)

tests <- c("test_added_fns.R", "test_reproduce.R", "test_added.R", "test_numbers_added_fresh.R")
rscript <- file.path(R.home("bin"), "Rscript")
status <- integer(0)
for (t in tests) {
  t0 <- proc.time()[["elapsed"]]
  out <- suppressWarnings(system2(rscript, file.path("tests", t), stdout = TRUE, stderr = TRUE))
  st <- attr(out, "status"); if (is.null(st)) st <- 0L
  status[t] <- st
  cat(sprintf("### %-28s exit %d  (%.1f s)\n", t, st, proc.time()[["elapsed"]] - t0))
  cat(paste0("    ", out), sep = "\n")
}
failed <- names(status)[status != 0L]
if (length(failed)) {
  cat(sprintf("run_tests_added: %d of %d FAILED: %s\n", length(failed), length(tests), paste(failed, collapse = ", ")))
  quit(save = "no", status = 1)
}
cat(sprintf("run_tests_added: all %d tests passed\n", length(tests)))
