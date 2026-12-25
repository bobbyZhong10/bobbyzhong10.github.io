# ============================================================================
# 11_figures_added.R  --  randomization distributions of the Lumen estimate (reads res_rerand.rds)
#   fig_27_rerand.svg   the difference in means over 2,000 complete randomizations and over 2,000 accepted
#                       rerandomizations (M <= a), with the true effect, the half-width of the usual Neyman interval
#                       (1.96 x its mean standard error) and the half-width of the randomization interval that uses
#                       the acceptance rule (95th percentile of |tau_hat - tau| over the reference set)
# Written to ../../assets/fig/.
# Run from this directory:  Rscript 11_figures_added.R
# ============================================================================
# Rscript writes spaces in --file= as "~+~"; decode them so paths with spaces work.
here <- dirname(gsub("~+~", " ", sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE))
if (length(here) == 0 || here == "") here <- "."
r <- readRDS(file.path(here, "res_rerand.rds"))
fig <- file.path(here, "..", "..", "assets", "fig")
dir.create(fig, recursive = TRUE, showWarnings = FALSE)
navy <- "#1a365d"; blue <- "#2b6cb0"; red <- "#c53030"; grey <- "#718096"
tau <- r$params$tau; cr <- r$draws$tau_hat_cr; rr <- r$draws$tau_hat_rr
br <- seq(floor(min(cr, rr) * 20) / 20, ceiling(max(cr, rr) * 20) / 20, by = 0.025)
hc <- hist(cr, breaks = br, plot = FALSE); hr <- hist(rr, breaks = br, plot = FALSE)
hw_n <- qnorm(0.975) * r$sd$neyman_se_rr; hw_r <- r$draws$ref_q

svg(file.path(fig, "fig_27_rerand.svg"), width = 7.5, height = 4.4)
par(mar = c(4.6, 4.6, 1.2, 1))
top <- max(hc$density, hr$density) * 1.05
plot(NA, xlim = range(br), ylim = c(0, top * 1.55),
     xlab = "Difference in mean revenue, treatment minus control", ylab = "Density over assignments")
rect(head(br, -1), 0, tail(br, -1), hc$density, col = adjustcolor(grey, 0.35), border = "white")
rect(head(br, -1), 0, tail(br, -1), hr$density, col = adjustcolor(blue, 0.45), border = "white")
segments(tau, 0, tau, top, col = navy, lwd = 2)
segments(tau + c(-1, 1) * hw_n, 0, tau + c(-1, 1) * hw_n, top, col = red, lty = 2, lwd = 1.5)
segments(tau + c(-1, 1) * hw_r, 0, tau + c(-1, 1) * hw_r, top, col = navy, lty = 3, lwd = 1.5)
legend("topleft", bty = "n", cex = 0.8, ncol = 2,
       legend = c("complete randomization", sprintf("rerandomization (M <= %.2f, p_a = %.2f)", r$params$a, r$params$pa),
                  sprintf("true effect %.2f", tau), "usual Neyman 95% half-width",
                  "randomization 95% half-width, same rule"),
       fill = c(adjustcolor(grey, 0.35), adjustcolor(blue, 0.45), NA, NA, NA), border = c("white", "white", NA, NA, NA),
       col = c(NA, NA, navy, red, navy), lty = c(NA, NA, 1, 2, 3), lwd = c(NA, NA, 2, 1.5, 1.5))
invisible(dev.off())
cat("11: wrote fig_27_rerand.svg\n")
