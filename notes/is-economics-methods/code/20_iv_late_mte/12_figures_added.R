# ============================================================================
# 12_figures_added.R  --  two diagnostic figures for the Meridian encouragement (reads res_diag.rds)
#   fig_20_fs_rf.svg       first stage (left) and reduced form (right) by firm-size quintile, 95% intervals
#   fig_20_visual_iv.svg   visual IV: reduced form against first stage across the five quintiles, with the
#                          line through the origin whose slope is the saturated 2SLS
# Written to ../../assets/fig/; shown in Section 6.8.
# Run from this directory:  Rscript 12_figures_added.R
# ============================================================================
# Rscript writes spaces in --file= as "~+~"; decode them so paths with spaces work.
here <- dirname(gsub("~+~", " ", sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE))
if (length(here) == 0 || here == "") here <- "."
g <- readRDS(file.path(here, "res_diag.rds")); iv <- readRDS(file.path(here, "res_iv.rds"))
fig <- file.path(here, "..", "..", "assets", "fig")
dir.create(fig, recursive = TRUE, showWarnings = FALSE)
navy <- "#1a365d"; blue <- "#2b6cb0"; red <- "#c53030"; grey <- "#718096"
f <- g$fs_rf; k <- f$cell; z975 <- qnorm(0.975)
lab <- c("Q1\nsmallest", "Q2", "Q3", "Q4", "Q5\nlargest")

## ---- first stage and reduced form by quintile ------------------------------------------------
svg(file.path(fig, "fig_20_fs_rf.svg"), width = 9, height = 4.2)
par(mfrow = c(1, 2), mar = c(5, 4.6, 2.2, 1))
panel <- function(est, se, overall, ylab, main, col) {
  lo <- est - z975 * se; hi <- est + z975 * se
  plot(k, est, ylim = range(c(lo, hi, overall, 0)), xlim = c(0.6, 5.4), xaxt = "n", pch = 19, col = col,
       xlab = "Firm-size quintile", ylab = ylab, main = main, cex.main = 1, font.main = 1)
  axis(1, at = k, labels = lab, padj = 0.5, cex.axis = 0.85)
  arrows(k, lo, k, hi, angle = 90, code = 3, length = 0.04, col = col)
  abline(h = overall, lty = 2, col = grey); abline(h = 0, col = "#cbd5e0")
}
panel(f$fs, f$fs_se, unname(iv$fs_coef), "E[D | Z=1] - E[D | Z=0]", "First stage (adoption)", navy)
panel(f$rf, f$rf_se, unname(iv$itt), "E[Y | Z=1] - E[Y | Z=0] (points)", "Reduced form (engagement)", red)
dev.off()

## ---- visual IV -------------------------------------------------------------------------------------
svg(file.path(fig, "fig_20_visual_iv.svg"), width = 6.2, height = 4.8)
par(mar = c(4.6, 4.8, 1.5, 1))
w <- g$visual_iv$weights
plot(f$fs, f$rf, pch = 21, bg = blue, col = navy, cex = 1 + 6 * w,
     xlim = c(0, max(f$fs) * 1.1), ylim = range(c(0, f$rf - z975 * f$rf_se, f$rf + z975 * f$rf_se)),
     xlab = "First stage by quintile", ylab = "Reduced form by quintile (points)")
arrows(f$fs, f$rf - z975 * f$rf_se, f$fs, f$rf + z975 * f$rf_se, angle = 90, code = 3, length = 0.03, col = grey)
abline(0, g$visual_iv$slope, col = red, lwd = 2); abline(h = 0, col = "#cbd5e0")
text(f$fs, f$rf, labels = paste0("Q", k), pos = 4, cex = 0.8, col = navy)
dev.off()
cat(sprintf("figures written: fig_20_fs_rf.svg, fig_20_visual_iv.svg (visual-IV slope %.3f)\n", g$visual_iv$slope))
