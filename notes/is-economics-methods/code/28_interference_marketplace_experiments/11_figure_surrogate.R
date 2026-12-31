# =====================================================================
# 28_interference_marketplace_experiments / 11_figure_surrogate.R
# Figure of Section 6.8 (base R svg(), as 07_figures.R), written to ../../assets/fig/:
#   fig_28_surrogate.svg   one panel per case: the middle 95% of the repeated-sampling distribution of four estimators
#                          (exact mean plus and minus 1.96 exact standard deviations, sur_exact), the mean (dot), the
#                          true long-run effect (dashed line) and zero (dotted line)
# Seeds: none.  Run from this directory after 09:  Rscript 11_figure_surrogate.R
# =====================================================================
r <- readRDS("res_surrogate.rds")
dir.create("../../assets/fig", recursive = TRUE, showWarnings = FALSE)
navy <- "#1a365d"; red <- "#c53030"; green <- "#4a7c59"; grey <- "#4a5568"; orange <- "#dd6b20"
lab <- c("Corrected, a tenth followed", "Index, spend and satisfaction", "Index, spend only", "Twelve-week experiment")
col <- c(green, navy, orange, grey); z <- qnorm(0.975)
ttl <- c("Case 1: spend carries the effect", "Case 2: satisfaction falls", "Case 3: unobserved common cause", "Case 4: paradox")
svg("../../assets/fig/fig_28_surrogate.svg", width = 8.8, height = 5.2)
layout(matrix(1:4, 2, byrow = TRUE), widths = c(1.62, 1)); par(family = "sans")
for (k in 1:4) {
  a <- r$exact[[paste0("case", k, "_w1")]]; b <- r$exact[[paste0("case", k, "_w12")]]
  m <- c(a$tau, b$limit, a$limit, a$tau); s <- c(a$sd_corrected, b$sd, a$sd, a$sd_direct); left <- k %in% c(1, 3)
  par(mar = c(4, if (left) 13 else 1, 2, 1))
  plot(NA, xlim = c(-8, 14), ylim = c(0.5, 4.5), yaxt = "n", bty = "l", xlab = "Effect on spend in weeks 3 to 12 (USD)", ylab = "")
  title(main = ttl[k], cex.main = 0.95, font.main = 1)
  abline(v = 0, col = grey, lty = 3); abline(v = a$tau, col = red, lwd = 2, lty = 2)
  segments(m - z * s, 1:4, m + z * s, 1:4, col = col, lwd = 6, lend = 1)
  points(m, 1:4, pch = 21, bg = "white", col = col, cex = 1.1, lwd = 1.5)
  if (left) axis(2, at = 1:4, labels = lab, las = 1, cex.axis = 0.9)
}
invisible(dev.off())
cat("11_figure_surrogate: wrote fig_28_surrogate.svg\n")
