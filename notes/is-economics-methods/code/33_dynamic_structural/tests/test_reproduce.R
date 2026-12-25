# ------------------------------------------------------------------
# tests/test_reproduce.R -- the two scripts regenerate the stored results. Copies 01_dgp_nfxp.R and
# 02_ccp_counterfactual_fig.R to a temporary folder with the layout they expect, runs them there, and compares
# the two .rds files with the stored ones: the simulated panel exactly, the computed quantities to 1e-8
# (relative). Nothing in the chapter's folder is written. About two seconds.
# Run from the chapter code directory (tests/run_tests.R does this).
# ------------------------------------------------------------------
root <- tempfile("ch33_"); code <- file.path(root, "code", "33")
dir.create(code, recursive = TRUE); dir.create(file.path(root, "assets", "fig"), recursive = TRUE)
steps <- c("01_dgp_nfxp.R", "02_ccp_counterfactual_fig.R")
stopifnot(all(file.copy(steps, code)))
old_wd <- setwd(code)
status <- tryCatch(
  vapply(steps, function(s) system2(file.path(R.home("bin"), "Rscript"), shQuote(s), stdout = FALSE, stderr = FALSE),
         numeric(1)),
  finally = setwd(old_wd))
stopifnot(all(status == 0))

new_d <- readRDS(file.path(code, "dgp.rds")); old_d <- readRDS("dgp.rds")
new_c <- readRDS(file.path(code, "ccp.rds")); old_c <- readRDS("ccp.rds")
stopifnot(identical(names(new_d), names(old_d)), identical(names(new_c), names(old_c)),
          identical(as.data.frame(new_d$dat), as.data.frame(old_d$dat)))
same <- function(a, b) isTRUE(all.equal(a, b, tolerance = 1e-8))
for (k in setdiff(names(old_d), "dat")) if (!same(new_d[[k]], old_d[[k]])) stop("dgp.rds differs in ", k)
# ccp_gap is rounding error (about 1e-15) and is bounded in tests/test_conclusions.R, not compared here
new_c$norm_check <- new_c$norm_check[, colnames(new_c$norm_check) != "ccp_gap"]
old_c$norm_check <- old_c$norm_check[, colnames(old_c$norm_check) != "ccp_gap"]
for (k in names(old_c)) if (!same(new_c[[k]], old_c[[k]])) stop("ccp.rds differs in ", k)
stopifnot(all(file.exists(file.path(root, "assets", "fig", c("fig_33_policy.svg", "fig_33_myopic.svg")))))
unlink(root, recursive = TRUE)
