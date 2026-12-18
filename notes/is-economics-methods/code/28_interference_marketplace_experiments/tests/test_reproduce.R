# tests/test_reproduce.R
# The inherited Vela block (01_dgp.R, 02_design_estimators.R, seed 1818; files untouched) still
# gives the numbers the 2026-10 chapter prints (causal_phase23_prep.md section 5, chapter 28):
# the stored estimates, standard errors and two-stage estimands within 5e-4 of the printed
# values, and the three DGP constants the text quotes (-0.060, 0.12, 0.45), read from the lines
# of 01_dgp.R that use them, equal to the printed values (G23 (c)).
# Run from the code directory:  Rscript tests/test_reproduce.R

## ---- Part 1: the brief ------------------------------------------------------------
r <- readRDS("meridian_results.rds"); t <- r$table
stopifnot(identical(t$design, c("individual", "market-period cluster", "switchback")))
stopifnot(all(abs(t$estimate - c(0.101, 0.044, 0.043)) < 5e-4), all(abs(t$se - c(0.002, 0.005, 0.005)) < 5e-4))
stopifnot(all(abs(unname(r$two_stage) - c(0.100, -0.030, 0.040)) < 5e-4))
stopifnot(all(abs(unname(r$truth[c("direct", "overall", "spillover")]) - c(0.100, 0.040, -0.030)) < 5e-4))

## ---- Part 2: constants of 01_dgp.R and the legacy numbers derived from them -----------------
src <- readLines("01_dgp.R", warn = FALSE)
grab <- function(pattern) {
  hit <- Filter(length, regmatches(src, regexec(pattern, src)))
  stopifnot(length(hit) == 1L)
  as.numeric(hit[[1]][-1])
}
dc <- grab("^direct <- ([0-9.]+); congestion <- (-[0-9.]+)$")
mtn <- grab("^M <- ([0-9]+); Tm <- ([0-9]+); n <- ([0-9]+)$")
sd_shock <- grab("^market_time_shock <- matrix\\(rnorm\\(M\\*Tm, sd=([0-9.]+)\\), M, Tm\\)$")
sd_noise <- grab("^ +rnorm\\(nrow\\(dat\\), sd=([0-9.]+)\\)$")
stopifnot(abs(dc[1] - 0.100) < 1e-12, abs(dc[2] - (-0.060)) < 1e-12, identical(mtn, c(120, 20, 80)),
          abs(sd_shock - 0.12) < 1e-12, abs(sd_noise - 0.45) < 1e-12, grab("^set\\.seed\\(([0-9]+)\\)$") == 1818)
# the chapter's design-effect arithmetic (old 6.4): ICC 0.066, DE 6.2, sqrt(DE) 2.5
icc <- sd_shock^2 / (sd_shock^2 + sd_noise^2); de <- 1 + (mtn[3] - 1) * icc
stopifnot(round(icc, 3) == 0.066, round(de, 1) == 6.2, round(sqrt(de), 1) == 2.5)
# overall effect = direct + congestion; spillover on control at half saturation = congestion / 2
stopifnot(abs(r$truth[["overall"]] - (dc[1] + dc[2])) < 1e-12, abs(r$truth[["spillover"]] - dc[2] / 2) < 1e-12)
D <- readRDS("meridian_marketplace.rds")
stopifnot(nrow(D$individual) == prod(mtn), nrow(D$cluster) == 192000, nrow(D$switchback) == 192000)

cat("test_reproduce: OK\n")
