# ------------------------------------------------------------------
# tests/test_cic_qte.R -- the changes-in-changes QTT on the chapter's own data (block Q5, 19 levels) against
# cic() of the package qte. Skipped with a message when qte is not installed.
# Run from the chapter code directory after 01 to 06 (tests/run_tests.R does this).
#
# The levels must be rounded: seq(0.05, 0.95, by = 0.05) holds values such as 0.15000000000000002, and a level
# just above k/n selects the next order statistic, so unrounded levels make the two functions pick neighboring
# observations at some levels although the estimator is the same.
# ------------------------------------------------------------------
source("qr_fns.R")
taus_fine <- round(seq(0.05, 0.95, by = 0.05), 2)
tr <- readRDS("truth.rds"); g <- readRDS("res_extra.rds")$Q5$grid
Q5 <- readRDS("marigold_Q5.rds")
cell <- function(s, t) Q5$y[Q5$S == s & Q5$T == t]
own <- cic_qtt(cell(0, 0), cell(0, 1), cell(1, 0), taus_fine, cell(1, 1))
# the grid of the chapter and the registered estimates (06_cic.R)
stopifnot(length(taus_fine) == 19L, identical(tr$params$taus_fine, taus_fine), max(abs(g$cic_est - own$qtt)) < 1e-10)

if (!requireNamespace("qte", quietly = TRUE)) {
  cat("test_cic_qte.R: package qte is not installed; the comparison with cic() is SKIPPED\n")
} else {
  suppressPackageStartupMessages(library(qte))
  dq5 <- data.frame(y = Q5$y, t = Q5$T + 1, g = ifelse(Q5$S == 1, 2, 0))        # treated group: first treated in period 2
  pkg <- suppressMessages(cic(yname = "y", gname = "g", tname = "t", data = dq5, panel = FALSE, probs = taus_fine,
                              gt_type = "qtt", biters = 2, cband = FALSE))
  stopifnot(length(pkg$overall$qtt) == 19L, max(abs(pkg$overall$qtt - own$qtt)) < 1e-10)
}
