# tests/test_reproduce.R
# The chapter's numbers from 01 to 03 and 03b (Sections 1, 2, 3 and 6, R 4.5.3) read from the STORED .rds
# files and compared with the values printed in the text. Nothing is re-run. Tolerance: half a unit of
# the printed last digit (5e-4 for three decimals; 5e-3 for the two-decimal "0.16"; 0.05 for "2.5 standard errors").
# Run from the code directory:  Rscript tests/test_reproduce.R
# Seeds: none.
d <- readRDS("res_dml.rds"); nv <- readRDS("res_naive.rds"); mc <- readRDS("res_mc.rds"); tr <- readRDS("truth.rds")
near <- function(x, printed, tol = 5e-4) isTRUE(abs(x - printed) < tol)

## ---- 6.3: DML on the full Halcyon sample (res_dml.rds) ----------------------------------------------------
stopifnot(near(d$cf[["est"]], 0.147), near(d$cf[["se"]], 0.007),          # hand cross-fit PLR
          near(d$dml_plr[["est"]], 0.149), near(d$dml_plr[["se"]], 0.007), # DoubleML PLR
          near(d$dml_irm[["est"]], 0.159), near(d$dml_irm[["se"]], 0.009), # DoubleML IRM
          near(d$nocf, 0.140),                                               # orthogonal, no cross-fitting
          near(d$theta_plr_true, 0.144), near(d$ATE_true, 0.137))           # PLR target, SATE
# "the IRM estimate is about 2.5 standard errors above 0.137"
stopifnot(near((d$dml_irm[["est"]] - d$ATE_true) / d$dml_irm[["se"]], 2.5, 0.05))

## ---- 6.1 and 6.2: truths and naive estimators (truth.rds, res_naive.rds) -----------------------------------
stopifnot(near(tr$ATE, 0.137), near(tr$ATT, 0.118), near(nv$ATT_true, 0.118), near(nv$ATE_true, 0.137),
          near(nv$dim[["est"]], 0.517), near(nv$dim[["se"]], 0.015), near(nv$ols[["est"]], 0.450),
          near(nv$ols[["se"]], 0.014), near(nv$plugin[["est"]], 0.170), near(nv$naive_fwl[["est"]], 0.064))

## ---- 6.3: Monte Carlo of the 03b script (res_mc.rds, 300 draws, n = 4000) ------------------------------
s <- mc$summ
stopifnot(mc$R == 300L, mc$n == 4000L,
          near(s$bias[s$method == "naive plug-in"], 0.055), near(s$bias[s$method == "DML cross-fit"], 0.034),
          near(s$sd[s$method == "DML cross-fit"], 0.011), near(s$sd[s$method == "naive plug-in"], 0.013),
          near(mc$coverage, 0.16, 5e-3))

cat("test_reproduce: OK\n")
