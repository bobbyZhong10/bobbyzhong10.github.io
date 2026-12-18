# =====================================================================
# 18_research_design_architecture / 08_figures.R
# Figures of the new blocks (base R svg(), as 03_figures_summary.R), written to
# ../../assets/fig/ (Task 12 places the ones the text uses into the workspace):
#   fig_18_love_obs.svg      Love plot of block O: |standardized difference| of each covariate
#                            before and after the planned ATT weights, with the 0.1 line
#   fig_18_ps_overlap.svg    estimated propensity scores of block O by group (mirrored histogram)
#   fig_18_lord_paradox.svg  block L: month-2 against month-1 sales by tier, the 45-degree line
#                            (what the gain score compares against) and the two parallel lines
#                            of the covariance-adjusted analysis. Points: a fixed systematic
#                            subsample, every fifth merchant of each tier (the 1st, 6th, 11th, ...
#                            by merchant_id: 120 per tier), to keep the file small; the fitted
#                            lines, the tier means and the axis ranges use all 1,200 merchants.
# Seeds: none.  Run from this directory after 04 to 07:  Rscript 08_figures.R
# =====================================================================
dz <- readRDS("res_obs_design.rds"); lo <- readRDS("res_lord.rds")
dir.create("../../assets/fig", recursive = TRUE, showWarnings = FALSE)
navy <- "#1a365d"; red <- "#c53030"; green <- "#4a7c59"; grey <- "#4a5568"

labs <- c(sales_pre_usd = "Monthly sales before (USD)", growth_pre = "Sales growth before (%)",
          tenure_months = "Months on platform", rating = "Store rating", has_ads = "Bought ads before")
svg("../../assets/fig/fig_18_love_obs.svg", width = 7.6, height = 3.8)
par(mar = c(4.2, 12.5, 1, 1), family = "sans")
k <- rev(names(dz$smd_raw)); yy <- seq_along(k)
xmax <- max(0.55, abs(dz$smd_raw) * 1.1)
plot(abs(dz$smd_raw[k]), yy, xlim = c(0, xmax), ylim = c(0.5, length(k) + 0.5), pch = 19, col = red, yaxt = "n",
     xlab = "Absolute standardized difference (pooled SD)", ylab = "", bty = "l")
segments(abs(dz$smd_adj[k]), yy, abs(dz$smd_raw[k]), yy, col = "#cbd5e0")
points(abs(dz$smd_raw[k]), yy, pch = 19, col = red)
points(abs(dz$smd_adj[k]), yy, pch = 17, col = navy)
axis(2, at = yy, labels = labs[k], las = 1, cex.axis = 0.85)
abline(v = 0.1, lty = 2, col = grey)
legend("bottomright", c("Before weighting", "After ATT weights"), pch = c(19, 17), col = c(red, navy), bty = "n", cex = 0.85)
invisible(dev.off())

svg("../../assets/fig/fig_18_ps_overlap.svg", width = 7.6, height = 4.2)
par(mar = c(4.2, 4.2, 1, 1), family = "sans")
br <- seq(0, 1, by = 0.025)
h1 <- hist(dz$ps[dz$treated == 1], breaks = br, plot = FALSE); h0 <- hist(dz$ps[dz$treated == 0], breaks = br, plot = FALSE)
ym <- max(h1$counts, h0$counts)
plot(NA, xlim = c(0, 1), ylim = c(-ym, ym), xlab = "Estimated propensity score", ylab = "Merchants", yaxt = "n", bty = "l")
at <- pretty(c(0, ym)); axis(2, at = c(-rev(at), at[-1]), labels = c(rev(at), at[-1]), las = 1, cex.axis = 0.85)
rect(br[-length(br)], 0, br[-1], h1$counts, col = navy, border = "white")
rect(br[-length(br)], 0, br[-1], -h0$counts, col = "#a0aec0", border = "white")
abline(v = c(0.02, 0.98), lty = 2, col = red); abline(h = 0, col = grey)
text(0.95, 0.9 * ym, "Chosen by account managers", adj = 1, cex = 0.85, col = navy)
text(0.95, -0.9 * ym, "Not chosen", adj = 1, cex = 0.85, col = grey)
invisible(dev.off())

L <- lo$data
# caption note for the prose task: "points show every fifth merchant of each tier (120 of 600);
# lines and means use all merchants"
shown <- ave(seq_len(nrow(L)), L$gold, FUN = seq_along) %% 5 == 1
col_gold <- "#1a365d99"; col_std <- "#dd6b2099"       # the same colours in the points and the legend
svg("../../assets/fig/fig_18_lord_paradox.svg", width = 7.6, height = 5.0)
par(mar = c(4.2, 4.6, 1, 1), family = "sans")
k1 <- 1000
plot(L$sales_m1_usd[shown] / k1, L$sales_m2_usd[shown] / k1, pch = 16, cex = 0.55,
     col = ifelse(L$gold[shown] == 1, col_gold, col_std),
     xlab = "Month-1 sales (thousand USD)", ylab = "Month-2 sales (thousand USD)", bty = "l",
     xlim = range(c(L$sales_m1_usd, L$sales_m2_usd)) / k1, ylim = range(c(L$sales_m1_usd, L$sales_m2_usd)) / k1)
abline(0, 1, lty = 2, col = grey, lwd = 1.5)
b <- lo$slope$est; m <- lo$means
# covariance-adjusted fit: common slope, intercepts through each tier's means
for (g in c("standard", "gold")) {
  xr <- range(L$sales_m1_usd[L$gold == (g == "gold")]) / k1
  a <- (m["m2", g] - b * m["m1", g]) / k1
  segments(xr[1], a + b * xr[1], xr[2], a + b * xr[2], col = if (g == "gold") navy else "#dd6b20", lwd = 2.5)
}
points(m["m1", ] / k1, m["m2", ] / k1, pch = 23, bg = "white", col = "black", cex = 1.4)
legend("topleft", c("Gold merchants", "Standard merchants", "45-degree line (no change)", "Covariance-adjusted fit", "Tier means"),
       pch = c(16, 16, NA, NA, 23), lty = c(NA, NA, 2, 1), lwd = c(NA, NA, 1.5, 2.5), col = c(col_gold, col_std, grey, "black", "black"),
       pt.bg = c(NA, NA, NA, NA, "white"), bty = "n", cex = 0.85)
invisible(dev.off())
cat("08_figures: wrote fig_18_love_obs.svg, fig_18_ps_overlap.svg, fig_18_lord_paradox.svg\n")
