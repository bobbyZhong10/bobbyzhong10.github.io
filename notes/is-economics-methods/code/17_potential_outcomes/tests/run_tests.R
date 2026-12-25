# tests/run_tests.R
# Run every test of chapter 17, each in its own R process, from the code directory:
#   Rscript tests/run_tests.R
# Order: helpers, printed numbers of scripts 01 to 06, conclusions of 07 to 09, genetic matching,
# registry freshness.
# Exits with status 1 when any test fails (all of them are run).
if (!file.exists("balance_fns.R") || !dir.exists("tests"))
  stop("run_tests.R: run it from the chapter 17 code directory (Rscript tests/run_tests.R)", call. = FALSE)

tests <- c("test_balance_fns.R", "test_reproduce.R", "test_added.R", "test_genmatch.R", "test_numbers_fresh.R")
rscript <- file.path(R.home("bin"), "Rscript")
status <- integer(0)
for (t in tests) {
  t0 <- proc.time()[["elapsed"]]
  out <- suppressWarnings(system2(rscript, file.path("tests", t), stdout = TRUE, stderr = TRUE))
  st <- attr(out, "status"); if (is.null(st)) st <- 0L
  status[t] <- st
  cat(sprintf("### %-22s exit %d  (%.1f s)\n", t, st, proc.time()[["elapsed"]] - t0))
  cat(paste0("    ", out), sep = "\n")
}
failed <- names(status)[status != 0L]
if (length(failed)) {
  cat(sprintf("run_tests: %d of %d FAILED: %s\n", length(failed), length(tests), paste(failed, collapse = ", ")))
  quit(save = "no", status = 1)
}
cat(sprintf("run_tests: all %d tests passed\n", length(tests)))
