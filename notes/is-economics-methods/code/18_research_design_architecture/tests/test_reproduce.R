# tests/test_reproduce.R
# The randomized Aurora experiment (01_dgp.R, 02_estimands_bad_controls.R, seed 1010)
# reproduces the numbers the chapter prints. Run from the code directory:
#   Rscript tests/test_reproduce.R

# estimates and standard errors of the three specifications to four decimals, and the two truths
r <- readRDS("aurora_results.rds"); t <- r$table
stopifnot(all(abs(t$estimate - c(0.1491, 0.1568, -0.0986)) < 5e-5), all(abs(t$se - c(0.0173, 0.0154, 0.0135)) < 5e-5))
stopifnot(abs(r$truth[["total"]] - 0.14) < 1e-12, abs(r$truth[["direct"]] - 0.08) < 1e-12)

cat("test_reproduce: OK\n")
