# tests/test_reproduce.R
# The stored results of 01_dgp.R and 02_sensitivity_bounds.R (Nova, seed 1515) reproduce the numbers the
# chapter prints. Run from the code directory:  Rscript tests/test_reproduce.R
# Part 1 checks the three estimates and the robustness value. Part 2 adds the standard errors, the
# truth and the derived numbers of Section 6.4 (0.496, 0.246), each checked against its printed value.

## ---- Part 1: estimates and robustness value ---------------------------------------
# 0.696, 0.177, 0.413 and 0.287, read from nova_results.rds, each within 5e-4
r <- readRDS("nova_results.rds")
stopifnot(abs(r$naive[["est"]] - 0.696) < 5e-4, abs(r$oracle[["Estimate"]] - 0.177) < 5e-4,
          abs(r$negative_control[["Estimate"]] - 0.413) < 5e-4, abs(r$rv - 0.287) < 5e-4)

## ---- Part 2: the rest of the table and the derived numbers ----------------------------
d <- readRDS("nova_sensitivity.rds")
stopifnot(abs(r$naive[["se"]] - 0.023) < 5e-4, abs(r$oracle[["Std. Error"]] - 0.019) < 5e-4,
          abs(r$negative_control[["Std. Error"]] - 0.022) < 5e-4,
          r$truth == 0.2, d$truth == 0.2, nrow(d$data) == 8000L,
          abs(abs(r$naive[["est"]]) - 0.696) < 5e-4,                 # breakdown bias for including zero
          abs((r$naive[["est"]] - r$truth) - 0.496) < 5e-4,          # actual bias, printed in the 6.4 caption
          abs(min(r$region$lower) - 0.246) < 5e-4, max(r$region$bias_cap) == 0.45)
# the stored robustness value is the closed form of the stored naive t statistic and df
fit <- lm(log_sales ~ adopt + x, d$data); tval <- abs(r$naive[["est"]] / r$naive[["se"]]); fq <- tval / sqrt(fit$df.residual)
stopifnot(abs(r$rv - 0.5 * (sqrt(fq^4 + 4 * fq^2) - fq^2)) < 1e-12)

cat("test_reproduce: OK\n")
