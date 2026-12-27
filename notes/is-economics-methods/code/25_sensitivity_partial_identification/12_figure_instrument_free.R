# =====================================================================
# 25_sensitivity_partial_identification / 12_figure_instrument_free.R
# Figure of Section 6.11 (base R svg(), colours of 09_figures.R), written to ../../assets/fig/:
#   fig_25_copula_score.svg   three panels, worlds c1, c3, c4 of 11_instrument_free.R, over the middle 98%
#                             of usage D: the conditional mean of the error, E[eps | D] (what has to be
#                             removed); the added term of the copula correction at its large-sample
#                             coefficient, add * score(D) (what the correction removes); and bias * D, the
#                             part of E[eps | D] that the correction credits to usage. The last two sum
#                             to the best fit of E[eps | D] by a line and the score (exactly equal in c1).
# Seeds: none.  Run from this directory after 11:  Rscript 12_figure_instrument_free.R
# =====================================================================
I <- readRDS("res_instrument_free.rds"); C <- I$curves; L <- I$limits
dir.create("../../assets/fig", recursive = TRUE, showWarnings = FALSE)
navy <- "#1a365d"; red <- "#c53030"; grey <- "#4a5568"; light <- "#cbd5e0"
ttl <- c(c1 = "C1: Gaussian copula", c3 = "C3: skewed shock, normal U", c4 = "C4: skewed U")
svg("../../assets/fig/fig_25_copula_score.svg", width = 9.0, height = 3.8)
par(mfrow = c(1, 3), mar = c(4.4, 4.4, 3.4, 0.8), family = "sans", cex = 0.86)
for (w in names(ttl)) {
  k <- C[C$world == w & abs(C$score) <= qnorm(0.99), ]; a <- L[[w]]$add * k$score
  stopifnot(w != "c1" || max(abs(k$m - a)) < 1e-8)
  plot(NA, xlim = range(k$d), ylim = c(-5, 6.4), xlab = "Usage D (standard deviations)", ylab = if (w == "c1") "Contribution to log sales" else "", main = "", bty = "l")
  mtext(ttl[[w]], side = 3, line = 1.6, cex = 0.92)
  abline(h = 0, col = light)
  lines(k$d, k$m, col = navy, lwd = if (w == "c1") 5 else 2.4)
  lines(k$d, a, col = red, lwd = 2, lty = 2)
  lines(k$d, (L[[w]]$cor - I$par$tau) * k$d, col = grey, lwd = 1.8, lty = 3)
  mtext(sprintf("correction %.3f, truth %.3f", L[[w]]$cor, I$par$tau), side = 3, line = 0.4, cex = 0.78, col = grey)
  if (w == "c1") legend("topleft", c("E[error | D]", "Removed: added term", "Credited to usage"), col = c(navy, red, grey), lty = 1:3, lwd = c(3, 2, 1.8), bty = "n", cex = 0.95)
}
invisible(dev.off())
cat("12_figure_instrument_free: fig_25_copula_score.svg written\n")
