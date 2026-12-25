# ------------------------------------------------------------------
# tests/test_reproduce.R -- the scripts produce the stored results. Scripts 01 to 06 are copied to a temporary
# folder and run there in order. Scripts 01 to 04 run unchanged and must give the stored values. Scripts 05 and
# 06 draw many samples (minutes of run time), so here they draw fewer: what they compute without simulation must
# give the stored values, and their Monte Carlo means must agree with the stored ones within simulation error.
# Nothing in the chapter's folder is written.
# ------------------------------------------------------------------
tmp <- tempfile("ch16_"); dir.create(tmp)
scripts <- c("01_dgp.R", "02_linear_fail.R", "03_kernel_local.R", "04_series_cv.R", "05_robinson.R", "06_curse.R")
fewer <- function(file, old, new) {      # the same script with another number of samples
  src <- readLines(file); hit <- grepl(old, src, fixed = TRUE)
  stopifnot(sum(hit) == 1L)
  sub(old, new, src, fixed = TRUE)
}
stopifnot(all(file.copy(scripts, tmp)))
writeLines(fewer("05_robinson.R", "R <- 100000", "R <- 4000"), file.path(tmp, "05_robinson.R"))
writeLines(fewer("06_curse.R", "R <- 400000", "R <- 4000"), file.path(tmp, "06_curse.R"))
old_wd <- setwd(tmp)
status <- tryCatch(
  vapply(scripts, function(s) system2(file.path(R.home("bin"), "Rscript"), shQuote(s), stdout = FALSE, stderr = FALSE),
         numeric(1)),
  finally = setwd(old_wd))
stopifnot(all(status == 0))
new <- function(f) readRDS(file.path(tmp, f))
same <- function(a, b, tol = 1e-8) isTRUE(all.equal(a, b, tolerance = tol))

## ---- scripts 01 to 04: every stored object ----
for (f in c("solstice.rds", "res_linear.rds", "res_kernel.rds", "res_cv.rds")) {
  a <- new(f); b <- readRDS(f)
  stopifnot(identical(names(a), names(b)))
  for (k in setdiff(names(b), c("g", "gp"))) if (!same(a[[k]], b[[k]])) stop(f, ": ", k, " differs from the output of the script")
}
S <- readRDS("solstice.rds"); x <- seq(1, 9, by = 0.1)
stopifnot(same(new("solstice.rds")$g(x), S$g(x)), same(new("solstice.rds")$gp(x), S$gp(x)))

## ---- script 05: the Solstice sample exactly, the repeated samples within simulation error ----
a <- new("res_robinson.rds"); b <- readRDS("res_robinson.rds")
for (k in c("b_naive1", "b_naive2", "b_naive3", "b_rob", "se_rob"))
  if (!same(a[[k]], b[[k]])) stop("res_robinson.rds: ", k, " differs from the output of script 05")
stopifnot(abs(a$mc_rob - b$mc_rob) < 5 * b$mc_sd / sqrt(4000), abs(a$mc_lin - b$mc_lin) < 5 * b$mc_sd / sqrt(4000),
          abs(a$mc_sd / b$mc_sd - 1) < 5 / sqrt(2 * 4000))

## ---- script 06: the edge lengths exactly; best bandwidths, MSE and effective observations of the simulation ----
a <- new("res_curse.rds"); b <- readRDS("res_curse.rds")
stopifnot(same(a$edge, b$edge), same(a$ds, b$ds), same(a$dims, b$dims), same(a$hs, b$hs), a$draws == 4000,
          same(a$curse["h_best", ], b$curse["h_best", ]),
          all(abs(a$curse["mse", ] - b$curse["mse", ]) < 5 * a$curse["mse_se", ]),
          all(abs(a$curse["eff_best", ] / b$curse["eff_best", ] - 1) < 0.03))
unlink(tmp, recursive = TRUE)
