# =====================================================================
# 18_research_design_architecture / 00_run_all.R
# Run the whole chapter 18 pipeline end to end, each script in its own R process, then every
# test. Run from this directory:  Rscript 00_run_all.R   (about 5 seconds without 12, whose
# Monte Carlo takes about 20 minutes)
#   01_dgp.R                     randomized Aurora experiment (seed 1010): aurora_design.rds
#   02_estimands_bad_controls.R  its three regressions: aurora_results.rds
#   03_figures_summary.R         ../../assets/fig/fig_18_estimand_contrast.svg, fig_18_assignment_dag.svg
#   04_obs_dgp.R                 block O (seed 161101): aurora_obs_design.rds,
#                                aurora_obs_outcomes.rds, truth.rds ($obs)
#   05_obs_design.R              design stage (never reads the outcomes): design_plan.rds,
#                                res_obs_design.rds
#   06_obs_analysis.R            analysis stage, plan first: res_obs_analysis.rds
#   07_lord_magnitude.R          blocks L (seed 161201) and M (seed 161301): res_lord.rds,
#                                res_magnitude.rds; adds $lord and $magnitude to truth.rds
#   08_figures.R                 ../../assets/fig/fig_18_love_obs.svg, fig_18_ps_overlap.svg,
#                                fig_18_lord_paradox.svg
#   10_interaction.R             block X (seed 161401): res_interaction.rds
#   11_missing.R                 block R (seed 161501), one sample and the exact limits: res_missing.rds
#   12_missing_mc.R              block R, Monte Carlo (seeds 161511 to 161541): res_missing_mc.rds
#   13_interaction_figure.R      ../../assets/fig/fig_18_marginal_effect.svg
#   09_summary.R                 numbers.json, sessionInfo.txt (run last: it reads every result file)
#   tests/run_tests.R            test_design_fns, test_reproduce, test_conclusions,
#                                test_moderator_missing, test_numbers_fresh
# Stops at the first script that fails; exits with status 1 when a test fails.
# Paths: the scripts source design_fns.R and moderator_missing_fns.R from this directory, and 09_summary.R and the tests
# source ../../tools/R/chapter_kit.R, so this directory must stay at code/<chapter>/ inside
# the book workspace. On R 4.6.1 the .rds files, numbers.json and the figures reproduce byte
# for byte. The registry keys of the experiment of 01 to 03 start with legacy_.
# =====================================================================
if (!file.exists("design_fns.R") || !file.exists("01_dgp.R"))
  stop("00_run_all.R: run it from the chapter 18 code directory (Rscript 00_run_all.R)", call. = FALSE)

rscript <- file.path(R.home("bin"), "Rscript")
steps <- c("01_dgp.R", "02_estimands_bad_controls.R", "03_figures_summary.R", "04_obs_dgp.R", "05_obs_design.R",
           "06_obs_analysis.R", "07_lord_magnitude.R", "08_figures.R", "10_interaction.R", "11_missing.R",
           "12_missing_mc.R", "13_interaction_figure.R", "09_summary.R")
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
