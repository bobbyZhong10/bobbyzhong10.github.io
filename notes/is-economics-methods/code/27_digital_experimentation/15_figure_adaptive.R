# ============================================================================
# 15_figure_adaptive.R  --  the four-banner experiment (reads res_adaptive.rds)
#   fig_27_adaptive.svg   left: expected cumulative regret (orders lost) against the number of users, for the equal split
#                         and explore-then-commit (exact) and for Thompson sampling without and with the floor (Monte Carlo);
#                         right: the distribution of the usual t statistic of the mean of banner A under Thompson sampling,
#                         with the standard normal density and its 2.5% points
# Written to ../../assets/fig/.
# Run from this directory:  Rscript 15_figure_adaptive.R
# ============================================================================
# Rscript writes spaces in --file= as "~+~"; decode them so paths with spaces work.
here <- dirname(gsub("~+~", " ", sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE))
if (length(here) == 0 || here == "") here <- "."
a <- readRDS(file.path(here, "res_adaptive.rds")); p <- a$params
fig <- file.path(here, "..", "..", "assets", "fig")
dir.create(fig, recursive = TRUE, showWarnings = FALSE)
navy <- "#1a365d"; blue <- "#2b6cb0"; red <- "#c53030"; grey <- "#718096"
gap <- max(p$mu) - p$mu; u <- p$m * (0:p$Tb); eq <- u * mean(gap)
k <- p$K * a$etc$n0; etc <- ifelse(u <= k, u * mean(gap), k * mean(gap) + (u - k) * sum(a$etc$pick * gap))

svg(file.path(fig, "fig_27_adaptive.svg"), width = 9, height = 4)
par(mfrow = c(1, 2), mar = c(4.6, 4.6, 1.2, 1))
plot(NA, xlim = c(0, p$N), ylim = c(0, max(eq) * 1.02), xlab = "Users so far", ylab = "Expected cumulative regret (orders)")
lines(u, eq, col = red, lwd = 2, lty = 2); lines(u, etc, col = grey, lwd = 2, lty = 4)
lines(u, c(0, a$tsf$reg_path), col = navy, lwd = 2, lty = 3); lines(u, c(0, a$ts$reg_path), col = blue, lwd = 2)
legend("topleft", bty = "n", cex = 0.8, lwd = 2, lty = c(2, 4, 3, 1), col = c(red, grey, navy, blue),
       legend = c("equal split", "explore, then commit", "Thompson, floor 0.05", "Thompson"))
br <- a$ts$t_breaks; h <- a$ts$t_hist; q <- qnorm(0.975)
plot(NA, xlim = c(-5, 4), ylim = c(0, max(h, dnorm(0)) * 1.25), xlab = "t statistic of the mean of banner A", ylab = "Density over experiments",
     xaxs = "i")
rect(head(br, -1), 0, tail(br, -1), h, col = adjustcolor(blue, 0.45), border = NA)
z <- seq(-5, 4, by = 0.02); lines(z, dnorm(z), col = navy, lwd = 2)
segments(c(-q, q), 0, c(-q, q), dnorm(0), col = red, lty = 2, lwd = 1.5)
legend("topleft", bty = "n", cex = 0.8, legend = c("Thompson", "standard normal", "-1.96 and 1.96"),
       fill = c(adjustcolor(blue, 0.45), NA, NA), border = NA, col = c(NA, navy, red), lty = c(NA, 1, 2), lwd = c(NA, 2, 1.5))
invisible(dev.off())
cat("15: wrote fig_27_adaptive.svg\n")
