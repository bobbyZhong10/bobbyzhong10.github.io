# =====================================================================
# 25_sensitivity_partial_identification / 00_run_all.R
# Run the whole chapter 25 pipeline end to end, each script in its own R process, then every
# test. Run from this directory:  Rscript 00_run_all.R   (about 40 seconds)
#   01_dgp.R                 inherited Nova data (seed 1515): nova_sensitivity.rds
#   02_sensitivity_bounds.R  inherited: nova_results.rds (naive, oracle, negative control, RV 0.287)
#   03_figures_summary.R     inherited: fig_25_robustness_contour.svg/.png, fig_25_identification_region.svg
#   04_sensemakr.R           sensemakr against the hand formulas on Nova: res_sensemakr.rds, truth23.rds ($nova)
#   05_benchmarks.R          bounds at 1x, 2x, 3x baseline performance, the simulation's U, extreme
#                            scenario, contour grid: res_benchmarks.rds
#   06_falsification.R       block F (seed 233001, variants A and B; Monte Carlo 233201):
#                            nova_falsification.rds, res_falsification.rds
#   07_lee_rosenbaum.R       block L (seed 233011; bootstrap 233101-233104; Monte Carlo 233211) and
#                            Rosenbaum bounds on Nova's matched pairs: nova_attrition.rds, res_lee_rosenbaum.rds
#   08_oster_conley.R        Oster's delta on Nova; IV block (seed 233021; Monte Carlo 233221) and
#                            Conley et al.'s union of intervals: res_oster_conley.rds
#   09_figures.R             six new figures fig_25_*.svg in ../../assets/fig/ (names differ from the inherited ones)
#   10_summary.R             numbers.json, sessionInfo.txt
#   tests/run_tests.R        test_sens_fns, test_reproduce, test_conclusions, test_numbers_fresh
# Stops at the first script that fails; exits with status 1 when a test fails.
# Paths: the scripts source sens_fns.R from this directory, and 10_summary.R and the tests source
# ../../tools/R/chapter_kit.R, so this directory must stay at code/<chapter>/ inside the book
# workspace. The inherited scripts rewrite their .rds files and figures; on R 4.6.1 they reproduce
# byte for byte (causal_phase23_prep.md §1).
# =====================================================================
if (!file.exists("sens_fns.R") || !file.exists("01_dgp.R"))
  stop("00_run_all.R: run it from the chapter 25 code directory (Rscript 00_run_all.R)", call. = FALSE)

rscript <- file.path(R.home("bin"), "Rscript")
steps <- c("01_dgp.R", "02_sensitivity_bounds.R", "03_figures_summary.R", "04_sensemakr.R", "05_benchmarks.R",
           "06_falsification.R", "07_lee_rosenbaum.R", "08_oster_conley.R", "09_figures.R", "10_summary.R")
t_all <- proc.time()[["elapsed"]]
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
