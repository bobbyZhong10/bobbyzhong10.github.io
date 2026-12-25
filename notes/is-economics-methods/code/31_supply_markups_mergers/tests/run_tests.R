# tests/run_tests.R -- run every test of chapter 31, each in its own R process, from the code directory:
#   Rscript tests/run_tests.R
# Exits with status 1 when any test fails (all of them are run). test_reproduce.R takes most of the time.
if (!file.exists("02_conduct_welfare_fig.R") || !dir.exists("tests"))
  stop("run_tests.R: run it from the chapter 31 code directory (Rscript tests/run_tests.R)", call. = FALSE)

tests <- c("test_rivers_vuong.R", "test_conclusions.R", "test_numbers_fresh.R", "test_reproduce.R")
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
