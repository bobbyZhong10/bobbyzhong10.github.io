# =====================================================================
# 18_research_design_architecture / 13_interaction_figure.R
# Figure of block X (base R svg(), as 08_figures.R), written to ../../assets/fig/:
#   fig_18_marginal_effect.svg   effect of the tool on next-month sales against months on the platform.
#     Left: every merchant can get the tool. Right: no tool from 40 months on. In both panels the true
#     effect (black), the linear interaction model with its pointwise 95% band (navy), the bin estimates at
#     the bin midpoints with 95% intervals (orange), and at the bottom the number of merchants per
#     five-month interval, with the tool (navy, upper row) and without (grey, lower row), on one scale.
# Reads res_interaction.rds. Seeds: none.
# Run from this directory after 10_interaction.R:  Rscript 13_interaction_figure.R
# =====================================================================
source("moderator_missing_fns.R")
r <- readRDS("res_interaction.rds")
dir.create("../../assets/fig", recursive = TRUE, showWarnings = FALSE)
navy <- "#1a365d"; grey <- "#4a5568"; orange <- "#dd6b20"
br <- seq(0, 60, by = 5)
count <- function(tool, v) as.vector(table(cut(r$data$tenure[tool == v], br, include.lowest = TRUE)))
top <- max(sapply(0:1, function(v) max(count(r$data$tool, v), count(r$data$tool_v, v))))

panel <- function(a, tool, main, gap) {
  plot(NA, xlim = c(0, 60), ylim = c(-2.9, 2.6), xlab = "Months on the platform", ylab = "", bty = "l", yaxt = "n")
  axis(2, at = -1:2, las = 1); mtext("Effect on monthly sales (thousand USD)", 2, line = 2.4, at = 0.5, cex = 0.8)
  if (gap) { rect(40, -2.05, 60, 2.2, col = "#edf2f7", border = NA); text(50, 1.85, "no merchant\nhas the tool", cex = 0.8, col = grey) }
  g <- a$grid
  polygon(c(g[, "x"], rev(g[, "x"])), c(g[, "lo"], rev(g[, "hi"])) / 1000, col = "#1a365d26", border = NA)
  abline(h = 0, col = grey, lty = 3)
  lines(g[, "x"], g[, "est"] / 1000, col = navy, lwd = 2, lty = 2)
  curve(tau_x(x) / 1000, 0, 60, add = TRUE, lwd = 2)
  b <- a$bins[!is.na(a$bins[, "est"]), ]
  arrows(b[, "mid"], b[, "lo"] / 1000, b[, "mid"], b[, "hi"] / 1000, angle = 90, code = 3, length = 0.04, col = orange, lwd = 1.8)
  points(b[, "mid"], b[, "est"] / 1000, pch = 19, col = orange)
  h1 <- count(tool, 1); h0 <- count(tool, 0); k <- 0.7 / top; on <- h1 > 0
  rect(br[-13][on], -1.95, br[-1][on], -1.95 + k * h1[on], col = navy, border = "white")
  rect(br[-13], -2.9, br[-1], -2.9 + k * h0, col = "#a0aec0", border = "white")
  text(0, -1.95 + k * h1[1] + 0.13, "with the tool", adj = c(0, 0.5), cex = 0.75, col = navy)
  text(0, -2.9 + k * h0[1] + 0.13, "without the tool", adj = c(0, 0.5), cex = 0.75, col = grey)
  title(main, cex.main = 0.95, font.main = 1, adj = 0)
}

svg("../../assets/fig/fig_18_marginal_effect.svg", width = 9.2, height = 4.7)
par(mfrow = c(1, 2), mar = c(4.2, 4, 2, 0.6), family = "sans")
panel(r$main, r$data$tool, "Every merchant can get the tool", FALSE)
legend("topright", c("True effect", "Linear interaction model, 95% band", "Bins, 95% interval"), lty = c(1, 2, 1), lwd = c(2, 2, 1.8),
       pch = c(NA, NA, 19), col = c("black", navy, orange), bty = "n", cex = 0.8, inset = c(0, -0.02))
panel(r$variant, r$data$tool_v, "No tool from 40 months on", TRUE)
invisible(dev.off())
cat("13_interaction_figure: wrote fig_18_marginal_effect.svg\n")
