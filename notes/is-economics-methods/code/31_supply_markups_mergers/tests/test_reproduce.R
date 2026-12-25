# tests/test_reproduce.R -- run 01_merger.R and 02_conduct_welfare_fig.R in a temporary copy of the folder layout and
# compare every stored result with the new one (relative difference below 1e-8). The stored files are not touched.
# Run from the code directory:  Rscript tests/test_reproduce.R   (a few minutes)
root <- tempfile("ch31_"); code <- file.path(root, "code", "31"); demand <- file.path(root, "code", "30_demand_blp")
for (d in c(code, demand, file.path(root, "assets", "fig"))) dir.create(d, recursive = TRUE)
scripts <- c("01_merger.R", "02_conduct_welfare_fig.R")
ok <- c(file.copy(scripts, code), file.copy(file.path("../30_demand_blp", paste0("demand_", c("dgp", "blp", "logit"), ".rds")), demand))
stopifnot(ok)
old <- setwd(code)
for (s in scripts) {
  out <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), s, stdout = TRUE, stderr = TRUE))
  if (!is.null(attr(out, "status"))) stop(s, " failed:\n", paste(out, collapse = "\n"))
}
setwd(old)
for (f in c("merger.rds", "conduct.rds")) {
  a <- readRDS(f); b <- readRDS(file.path(code, f))
  stopifnot(identical(names(a), names(b)))
  for (k in names(a)) if (!isTRUE(all.equal(a[[k]], b[[k]], tolerance = 1e-8))) stop(f, ": ", k, " is not reproduced")
}
unlink(root, recursive = TRUE)
cat("test_reproduce: OK\n")
