# ------------------------------------------------------------------
# 00_run_all.R -- rebuild everything for chapter 6 (networks, social learning and collective action),
# then run the tests.
#   01_theory.R                hand block N0                                         -> res_n0.rds
#   02_dgp.R                   the Linnet graph and panels (seed 3701)               -> linnet_graph.rds, linnet_panel_h.rds,
#                                                                                       linnet_panel.rds, truth37.rds
#   03_network_games.R         block N1: small world, game, key player, missing ties -> res_n1.rds
#   04_diffusion.R             block N2: Bass, contagion, seeding, homophily          -> res_n2.rds
#   05_cascades_reviews.R      block N3: cascades and reviews                         -> res_n3.rds
#   06_contribution_contests.R block N4: contribution and contests                    -> res_n4.rds
#   07_figures.R               figures/fig_06_*.svg
#   08_summary.R               numbers.json, sessionInfo.txt
#   tests/run_tests.R          test_fns, test_theory, test_dgp, test_conclusions, test_numbers_fresh
# Usage: Rscript 00_run_all.R (from any directory). About two minutes on the author's machine.
# Stops at the first script that fails; exits with status 1 when a test fails.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
rscript <- file.path(R.home("bin"), "Rscript")
steps <- c("01_theory.R", "02_dgp.R", "03_network_games.R", "04_diffusion.R", "05_cascades_reviews.R",
           "06_contribution_contests.R", "07_figures.R", "08_summary.R", "tests/run_tests.R")
t_all <- proc.time()[["elapsed"]]
for (s in steps) {
  cat(sprintf("\n== %s\n", s))
  t0 <- proc.time()[["elapsed"]]
  status <- system2(rscript, shQuote(s))
  cat(sprintf("== %s finished with status %d (%.1f s)\n", s, status, proc.time()[["elapsed"]] - t0))
  if (status != 0) {
    cat(sprintf("STOPPED: %s failed\n", s))
    quit(status = 1)
  }
}
cat(sprintf("\nAll steps done in %.1f s\n", proc.time()[["elapsed"]] - t_all))
