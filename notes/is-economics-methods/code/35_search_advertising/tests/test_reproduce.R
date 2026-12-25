# ------------------------------------------------------------------
# tests/test_reproduce.R -- 01_dgp.R and 02_estimate.R, run again in a
# temporary folder, give the stored log and the stored estimates.
# ------------------------------------------------------------------
tmp <- tempfile("ch35_"); dir.create(tmp)
file.copy(c("01_dgp.R", "02_estimate.R"), tmp)
rscript <- file.path(R.home("bin"), "Rscript")
for (f in c("01_dgp.R", "02_estimate.R")) {
  out <- suppressWarnings(system2(rscript, shQuote(file.path(tmp, f)), stdout = TRUE, stderr = TRUE))
  if (!is.null(attr(out, "status"))) stop(f, " failed: ", paste(tail(out, 3), collapse = " | "))
}
same <- function(f) {
  a <- readRDS(file.path(tmp, f)); b <- readRDS(f)
  isTRUE(all.equal(a, b, tolerance = 1e-8, check.attributes = FALSE))
}
stopifnot(same("lumen_log.rds"), same("truth.rds"), same("res_estimate.rds"))
unlink(tmp, recursive = TRUE)
