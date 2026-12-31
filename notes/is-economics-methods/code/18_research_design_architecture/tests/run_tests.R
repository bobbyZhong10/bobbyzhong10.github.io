# tests/run_tests.R
# Run every chapter 18 test, each in its own R process, from the code directory:
#   Rscript tests/run_tests.R
# Order: helpers, numbers of the randomized experiment, conclusions of blocks O, L and M, blocks X and R,
# registry freshness. Exits with status 1 when any test fails (all of them are run).
if (!file.exists("01_dgp.R") || !dir.exists("tests"))
  stop("run_tests.R: run it from the chapter 18 code directory (Rscript tests/run_tests.R)", call. = FALSE)

tests <- c("test_design_fns.R", "test_reproduce.R", "test_conclusions.R", "test_moderator_missing.R",
           "test_numbers_fresh.R")
rscript <- file.path(R.home("bin"), "Rscript")
status <- integer(0)
for (t in tests) {
  t0 <- proc.time()[["elapsed"]]
  out <- suppressWarnings(system2(rscript, file.path("tests", t), stdout = TRUE, stderr = TRUE))
  st <- attr(out, "status"); if (is.null(st)) st <- 0L
  status[t] <- st
  cat(sprintf("### %-26s exit %d  (%.1f s)\n", t, st, proc.time()[["elapsed"]] - t0))
  cat(paste0("    ", out), sep = "\n")
}
failed <- names(status)[status != 0L]
if (length(failed)) {
  cat(sprintf("run_tests: %d of %d FAILED: %s\n", length(failed), length(tests), paste(failed, collapse = ", ")))
  quit(save = "no", status = 1)
}
cat(sprintf("run_tests: all %d tests passed\n", length(tests)))
