# =====================================================================
# 19_measurement_digital_traces / 05_figures_added.R
# One figure for the two-measures block: the three estimators of the 90-day spend slope
# (USD per satisfaction point), the registered sample with 95% intervals and the Monte Carlo
# mean as a diamond, against the true slope. Reads res_two_measures.rds. The figure is written
# to ../../assets/fig/fig_19_two_measures.svg. The chapter does not use the figure: it reports
# these numbers in the table of Section 6.4. Run from this directory:  Rscript 05_figures_added.R
# =====================================================================
# Rscript writes spaces in --file= as "~+~"; decode them so paths with spaces work.
here <- dirname(gsub("~+~", " ", sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE))
if (length(here) == 0 || here == "") here <- "."
r <- readRDS(file.path(here, "res_two_measures.rds"))
dir.create(file.path(here, "..", "..", "assets", "fig"), recursive = TRUE, showWarnings = FALSE)

est <- c(r$ols$est, r$iv$est, r$iv_corr$est)
lo <- c(r$ols$lo, r$iv$lo, r$iv_corr$lo); hi <- c(r$ols$hi, r$iv$hi, r$iv_corr$hi)
mcm <- c(r$mc$ols$mean, r$mc$iv$mean, r$mc$iv_corr$mean)
svg(file.path(here, "..", "..", "assets", "fig", "fig_19_two_measures.svg"), width = 8.2, height = 4.6)
par(mar = c(6, 4.5, 1, 1))
bp <- barplot(est, names.arg = c("OLS on one\nmeasure", "Second measure\nas instrument", "Instrument,\ncorrelated errors"),
              col = c("#c53030", "#2b6cb0", "#805ad5"), border = NA,
              ylab = "Slope (USD per satisfaction point)", ylim = c(0, max(hi) * 1.1))
arrows(bp, lo, bp, hi, angle = 90, code = 3, length = 0.05)
points(bp, mcm, pch = 18, cex = 1.6, col = "#1a202c")
abline(h = r$truth, lty = 2, lwd = 2, col = "#1a365d")
dev.off()
cat(sprintf("figure written: OLS %.2f | IV %.2f | IV corr %.2f | truth %.0f\n", est[1], est[2], est[3], r$truth))
