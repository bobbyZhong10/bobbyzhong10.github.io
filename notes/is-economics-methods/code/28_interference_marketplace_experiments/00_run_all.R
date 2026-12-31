# =====================================================================
# 28_interference_marketplace_experiments / 00_run_all.R
# Run the whole chapter 28 pipeline end to end, each script in its own R process, then every test.
# Run from this directory:  Rscript 00_run_all.R   (about four minutes; 06 takes most of it)
#   01_dgp.R, 02_design_estimators.R, 03_figures_summary.R   the order-subsidy experiment (seed
#                               1818), run in a temporary copy of the folder layout and compared with
#                               the stored meridian_marketplace.rds, meridian_results.rds (identical
#                               objects) and fig_28_market_interference.svg, fig_28_switchback.svg
#                               (identical bytes); the stored files are never overwritten (see below)
#   04_analysis_level.R         block level (seeds 263001, 263002): vela_level.rds, res_level.rds,
#                               truth.rds ($firm, $mkt, $level)
#   05_exposure_ht.R            block exposure (seed 263011, redraws 263100 + r): vela_exposure.rds,
#                               res_exposure.rds; adds $exposure to truth.rds
#   06_switchback_carryover.R   block switchback (seeds 263021, 263022): vela_switchback.rds,
#                               res_switchback.rds; adds $switchback to truth.rds
#   07_figures.R                ../../assets/fig/fig_28_level.svg, fig_28_exposure.svg, fig_28_carryover.svg
#   08_summary.R                numbers.json, sessionInfo.txt
#   09_surrogate.R              block surrogate (seeds 263031, 263035, 263040 + case): vela_surrogate.rds, res_surrogate.rds
#   10_surrogate_page.R         the code printed in Section 6.8
#   11_figure_surrogate.R       ../../assets/fig/fig_28_surrogate.svg
#   12_summary_surrogate.R      numbers_surrogate.json (numbers.json is not touched)
#   tests/run_tests.R           test_int_fns, test_reproduce, test_conclusions, test_numbers_fresh,
#                               test_surrogate_fns, test_surrogate, test_numbers_surrogate_fresh
# Stops at the first script that fails; exits with status 1 when a test fails.
# Paths: the scripts source int_fns.R from this directory, and 08_summary.R and the tests source
# ../../tools/R/chapter_kit.R, so this directory must stay at code/<chapter>/ inside the book
# workspace. Why scripts 01 to 03 run in a temporary copy: re-run under R 4.6.1, 01_dgp.R writes
# an object identical to the stored meridian_marketplace.rds, but the file header records the R
# version that wrote it (the stored file says 4.5.3), so the bytes of the two files differ. The run
# therefore compares the objects and leaves the stored files, which tests/test_reproduce.R reads, as
# they are. The meridian_* files hold the Vela experiment of sections 6.1 to 6.3.
# =====================================================================
if (!file.exists("int_fns.R") || !file.exists("01_dgp.R"))
  stop("00_run_all.R: run it from the chapter 28 code directory (Rscript 00_run_all.R)", call. = FALSE)

rscript <- file.path(R.home("bin"), "Rscript")
t_all <- proc.time()[["elapsed"]]

## ---- scripts 01 to 03 in a temporary copy ----------------------------------------------------------
cat("\n>>>>>>>>>>>>>>>>>>>>   01-03 (temporary copy)   <<<<<<<<<<<<<<<<<<<<\n")
tmp <- tempfile("vela_"); tcode <- file.path(tmp, "code", "28"); dir.create(tcode, recursive = TRUE)
dir.create(file.path(tmp, "assets", "fig"), recursive = TRUE)
invisible(file.copy(c("01_dgp.R", "02_design_estimators.R", "03_figures_summary.R"), tcode))
old_wd <- setwd(tcode)
for (s in c("01_dgp.R", "02_design_estimators.R", "03_figures_summary.R")) {
  st <- system2(rscript, s)
  if (st != 0) { setwd(old_wd); stop("00_run_all.R: ", s, " failed (exit ", st, ")", call. = FALSE) }
}
setwd(old_wd)
same_obj <- vapply(c("meridian_marketplace.rds", "meridian_results.rds"),
                   function(f) identical(readRDS(file.path(tcode, f)), readRDS(f)), logical(1))
same_svg <- vapply(c("fig_28_market_interference.svg", "fig_28_switchback.svg"), function(f) {
  a <- file.path(tmp, "assets", "fig", f); b <- file.path("../../assets/fig", f)
  file.exists(b) && identical(readBin(a, "raw", file.size(a)), readBin(b, "raw", file.size(b)))
}, logical(1))
print(c(same_obj, same_svg))
unlink(tmp, recursive = TRUE)
if (!all(same_obj)) stop("00_run_all.R: scripts 01 to 03 do not reproduce the stored .rds objects", call. = FALSE)
if (!all(same_svg)) cat("00_run_all.R: NOTE the figures of 03 differ in bytes from ../../assets/fig (stored ones kept)\n")

steps <- c("04_analysis_level.R", "05_exposure_ht.R", "06_switchback_carryover.R", "07_figures.R", "08_summary.R",
           "09_surrogate.R", "10_surrogate_page.R", "11_figure_surrogate.R", "12_summary_surrogate.R")
for (s in steps) {
  cat("\n>>>>>>>>>>>>>>>>>>>>  ", s, "  <<<<<<<<<<<<<<<<<<<<\n")
  t0 <- proc.time()[["elapsed"]]
  st <- system2(rscript, s)
  cat(sprintf("[%s: exit %d, %.1f s]\n", s, st, proc.time()[["elapsed"]] - t0))
  if (st != 0) stop("00_run_all.R: ", s, " failed (exit ", st, ")", call. = FALSE)
}
cat("\n>>>>>>>>>>>>>>>>>>>>   tests/run_tests.R   <<<<<<<<<<<<<<<<<<<<\n")
st <- system2(rscript, file.path("tests", "run_tests.R"))
cat(sprintf("\n00_run_all.R: pipeline and tests finished in %.0f s\n", proc.time()[["elapsed"]] - t_all))
if (st != 0) quit(save = "no", status = 1)
