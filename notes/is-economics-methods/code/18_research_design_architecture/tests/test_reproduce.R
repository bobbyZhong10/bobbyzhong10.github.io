# tests/test_reproduce.R
# The inherited Aurora block (01_dgp.R, 02_estimands_bad_controls.R, seed 1010) reproduces
# the 2026-10-21 numbers under R 4.6.1. Run from the code directory:
#   Rscript tests/test_reproduce.R
# Part 1 is the Task 11 brief's test, verbatim.

## ---- Part 1: the brief ------------------------------------------------------------
# 继承块：2026-10-21 的数字在 R 4.6.1 下复现
r <- readRDS("aurora_results.rds"); t <- r$table
stopifnot(all(abs(t$estimate - c(0.1491, 0.1568, -0.0986)) < 5e-5), all(abs(t$se - c(0.0173, 0.0154, 0.0135)) < 5e-5))
stopifnot(abs(r$truth[["total"]] - 0.14) < 1e-12, abs(r$truth[["direct"]] - 0.08) < 1e-12)

cat("test_reproduce: OK\n")
