# =====================================================================
# 28_interference_marketplace_experiments / 07_figures.R
# Figures of the blocks level, exposure and switchback (base R svg(), as 03_figures_summary.R),
# written to ../../assets/fig/:
#   fig_28_level.svg       block level: registered estimate and 95% interval (dot and bar), the
#                          middle 95% of the 1,000 Monte Carlo estimates (grey band) and the truth
#                          (diamond) for the firm-level effect, the market-level effect per featured
#                          restaurant, the spillover on non-featured restaurants and the gap
#                          firm - market (business stealing counted by the firm-level comparison)
#   fig_28_exposure.svg    block exposure: left, by cell size, the joint design probabilities that a
#                          restaurant is not featured and at least one competitor is (pi(d0g1)), and
#                          that neither it nor any competitor is featured (pi(d0g0)); the two add up to
#                          1 - p = 0.75, the probability of not being featured; right, the 1,000
#                          Monte Carlo estimates of the spillover by the naive comparison, HT on the
#                          level and HT on the change from the pre-period week, with the truth
#   fig_28_carryover.svg   block switchback: the 1,000 Monte Carlo estimates of the four estimators
#                          (naive, washout, lag regression, HT) with the truth and the registered
#                          estimate of each
# Seeds: none.  Run from this directory after 04 to 06:  Rscript 07_figures.R
# =====================================================================
source("int_fns.R")
tr <- readRDS("truth.rds"); lv <- readRDS("res_level.rds"); ex <- readRDS("res_exposure.rds"); sw <- readRDS("res_switchback.rds")
ve <- readRDS("vela_exposure.rds")
dir.create("../../assets/fig", recursive = TRUE, showWarnings = FALSE)
navy <- "#1a365d"; red <- "#c53030"; green <- "#4a7c59"; grey <- "#4a5568"; light <- "#cbd5e0"; orange <- "#dd6b20"

## ---- level ------------------------------------------------------------------------------------
rows <- c(gap = "Gap: firm minus market", spill = "Spillover on non-featured", mkt = "Market level, per featured", firm = "Firm level")
truth <- c(firm = tr$firm, mkt = tr$mkt, spill = tr$level$spill, gap = tr$level$gap)
L <- lv$mc$draws
svg("../../assets/fig/fig_28_level.svg", width = 8.2, height = 4.2)
par(mar = c(4.2, 13, 1, 1), family = "sans")
k <- names(rows); yy <- seq_along(k)
q <- sapply(k, function(v) quantile(L[, v], c(0.025, 0.975)))
xr <- range(c(q, sapply(k, function(v) c(lv$est[[v]]$lo, lv$est[[v]]$hi)), truth, 0))
plot(NA, xlim = xr + c(-0.05, 0.05) * diff(xr), ylim = c(0.5, length(k) + 0.5), yaxt = "n", bty = "l",
     xlab = "Weekly GMV per restaurant (USD)", ylab = "")
abline(v = 0, col = grey, lty = 3)
rect(q[1, ], yy - 0.18, q[2, ], yy + 0.18, col = light, border = NA)
segments(sapply(k, function(v) lv$est[[v]]$lo), yy, sapply(k, function(v) lv$est[[v]]$hi), yy, col = navy, lwd = 2)
points(sapply(k, function(v) lv$est[[v]]$est), yy, pch = 19, col = navy)
points(truth[k], yy, pch = 23, bg = red, col = red, cex = 1.3)
axis(2, at = yy, labels = rows[k], las = 1, cex.axis = 0.9)
legend("topleft", c("Registered estimate, 95% interval", "Middle 95% of 1,000 redraws", "Truth"), pch = c(19, 15, 23),
       col = c(navy, light, red), pt.bg = c(NA, NA, red), lty = c(1, NA, NA), lwd = c(2, NA, NA), bty = "n", cex = 0.8)
invisible(dev.off())

## ---- exposure ---------------------------------------------------------------------------------
V <- ve$units; p <- ve$par$p; q0 <- 1 - p
nn <- 2:max(V$cell_size)
X <- ex$mc$draws; t_sp <- ex$contrast$spill$truth
svg("../../assets/fig/fig_28_exposure.svg", width = 8.2, height = 4.2)
par(mfrow = c(1, 2), mar = c(4.2, 4.4, 1.5, 1), family = "sans")
plot(nn, q0^nn, type = "b", pch = 19, col = navy, ylim = c(0, 1), bty = "l", xlab = "Restaurants in the cell",
     ylab = expression("Joint design probability " * pi[i](0, g)), main = "Design probabilities", cex.main = 0.9, font.main = 1)
lines(nn, q0 * (1 - q0^(nn - 1)), type = "b", pch = 17, col = orange)
legend("topright", c("No featured competitor", "At least one featured competitor"), pch = c(19, 17), col = c(navy, orange), bty = "n", cex = 0.75)
lab <- c(sp_nv = "Naive", sp_ht = "HT, level", sp_htc = "HT, change")
boxplot(X[, names(lab)], names = lab, horizontal = FALSE, col = c("#fed7d7", light, "#c6f6d5"), border = grey, outline = FALSE,
        ylab = "Spillover estimate (USD)", cex.axis = 0.85, yaxt = "n")
axis(2, at = axTicks(2), labels = format(axTicks(2), big.mark = ",", trim = TRUE), cex.axis = 0.85, gap.axis = 0.25)
title(main = "1,000 redrawn assignments", cex.main = 0.9, font.main = 1)
abline(h = t_sp, col = red, lwd = 2, lty = 2)
legend("topright", "Truth", col = red, lwd = 2, lty = 2, bty = "n", cex = 0.8)
invisible(dev.off())

## ---- switchback -------------------------------------------------------------------------------
S <- sw$mc$draws; t_sw <- tr$switchback$tau
lab2 <- c(naive = "Current period only", washout = "Washout", lag = "Lag in regression", ht = "HT (Bojinov et al.)")
svg("../../assets/fig/fig_28_carryover.svg", width = 8.2, height = 4.4)
par(mar = c(4.2, 4.6, 1, 1), family = "sans")
boxplot(S[, names(lab2)], names = lab2, col = c("#fed7d7", "#c6f6d5", light, light), border = grey, outline = FALSE,
        ylab = "Effect on delivery time (minutes)", cex.axis = 0.85)
abline(h = t_sw, col = red, lwd = 2, lty = 2)
points(seq_along(lab2), sapply(names(lab2), function(v) sw$est[[v]]$est), pch = 19, col = navy)
legend("bottomleft", c("Truth: bonus kept on vs kept off", "Registered schedule"), col = c(red, navy), lty = c(2, NA), lwd = c(2, NA),
       pch = c(NA, 19), bty = "n", cex = 0.8)
invisible(dev.off())
cat("07_figures: wrote fig_28_level.svg, fig_28_exposure.svg, fig_28_carryover.svg\n")
