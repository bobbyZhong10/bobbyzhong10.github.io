# =====================================================================
# 25_sensitivity_partial_identification / 09_figures.R
# Figures of the new blocks (base R svg(), colours of 03_figures_summary.R and chapter 18), written
# to ../../assets/fig/ under names that differ from the three inherited figures. They stay in the
# R copy until the prose task (Task 40) places the ones the text uses. Every series is told apart
# by line type or marker shape and a label as well as by colour.
#   fig_25_contour_bench.svg     contours of the adjusted estimate over R2_{D~U|X} and R2_{Y~U|D,X}
#                                (05), the zero contour, the 1x, 2x, 3x x benchmarks, the robustness
#                                value on the diagonal and the simulation's U
#   fig_25_extreme.svg           extreme scenario (05): the adjusted estimate against R2_{D~U|X} when
#                                U explains 100%, 75% or 50% of the outcome's residual variance;
#                                ticks at the benchmarks' and U's R2_{D~U|X}
#   fig_25_falsification.svg     block F (06): placebo and effect estimates with 95% intervals,
#                                variants A and B, controls I and II; the bracket under B
#   fig_25_attrition_bounds.svg  block L (07): complete-case interval, Lee bounds with the
#                                Imbens-Manski interval, Manski bounds; truth and zero
#   fig_25_rosenbaum_gamma.svg   Nova's matched pairs (07): the largest share of pairs in which the
#                                adopter sells more that Gamma allows under the null, Gamma/(1+Gamma),
#                                against the observed shares for "no effect" and "effect 0.20"; the
#                                breakdown values; the simulation's median within-pair odds ratio
#   fig_25_conley_uci.svg        IV block (08): the union of 2SLS intervals over gamma in [0, g]
#                                against g, with the true direct effect and gamma_bd
# Seeds: none.  Run from this directory after 04 to 08:  Rscript 09_figures.R
# =====================================================================
source("sens_fns.R")
S <- readRDS("res_sensemakr.rds"); B <- readRDS("res_benchmarks.rds"); Fa <- readRDS("res_falsification.rds")
L <- readRDS("res_lee_rosenbaum.rds"); O <- readRDS("res_oster_conley.rds"); tr <- readRDS("truth23.rds")
dir.create("../../assets/fig", recursive = TRUE, showWarnings = FALSE)
navy <- "#1a365d"; red <- "#c53030"; green <- "#4a7c59"; grey <- "#4a5568"; light <- "#cbd5e0"
fig <- function(name) file.path("../../assets/fig", name)
xl_d <- expression(partial~R[D*" ~ "*U*" | "*X]^2)
yl_y <- expression(partial~R[Y*" ~ "*U*" | "*D*", "*X]^2)

## ---- contour with benchmarks -------------------------------------------------------------------
svg(fig("fig_25_contour_bench.svg"), width = 7.6, height = 5.6)
par(mar = c(4.6, 4.8, 1, 1), family = "sans")
C <- B$contour
lev <- setdiff(round(seq(-1.2, 0.6, by = 0.2), 10), c(0, 0.2))     # 0 and the truth are drawn on their own
contour(C$r2dz, C$r2yz, C$adj, levels = lev, col = grey, lwd = 1, labcex = 0.75, xlab = xl_d, ylab = yl_y, xaxs = "i", yaxs = "i", bty = "l")
contour(C$r2dz, C$r2yz, C$adj, levels = 0, col = red, lwd = 2.2, lty = 2, labcex = 0.8, add = TRUE)
contour(C$r2dz, C$r2yz, C$adj, levels = tr$nova$tau, col = green, lwd = 1.8, lty = 3, labcex = 0.8, add = TRUE)
bb <- B$bounds
points(bb$r2dz, bb$r2yz, pch = 17, col = navy, cex = 1.3)
text(bb$r2dz, bb$r2yz, sprintf("%dx x: %.3f", bb$kd, bb$adj_est), pos = c(4, 4, 2), cex = 0.8, col = "black")
points(S$rv, S$rv, pch = 21, bg = "white", col = "black", cex = 1.3)
text(S$rv, S$rv, sprintf("RV = %.3f", S$rv), pos = 4, cex = 0.8)
points(tr$nova$r2dz, tr$nova$r2yz, pch = 23, bg = red, col = "black", cex = 1.3)
text(tr$nova$r2dz, tr$nova$r2yz, sprintf("U (simulation): %.3f", S$est - S$true$bias_formula), pos = 2, cex = 0.8)
legend("bottomright", inset = c(0.01, 0.06), c("Adjusted estimate", "Zero", sprintf("True effect %.2f", tr$nova$tau), "Benchmarks (k times x)", "Robustness value", "Simulation's U"),
       lty = c(1, 2, 3, NA, NA, NA), lwd = c(1, 2.2, 1.8, NA, NA, NA), col = c(grey, red, green, navy, "black", "black"),
       pch = c(NA, NA, NA, 17, 21, 23), pt.bg = c(NA, NA, NA, NA, "white", red), bty = "o", bg = "white", box.col = light, cex = 0.78)
invisible(dev.off())

## ---- extreme scenario ------------------------------------------------------------------------
svg(fig("fig_25_extreme.svg"), width = 7.6, height = 4.6)
par(mar = c(4.6, 4.6, 1, 8.5), family = "sans", xpd = FALSE)
cv <- B$extreme$curve; keep <- cv$r2dz <= 0.30; cv <- cv[keep, ]
cols <- c(navy, red, green); ltys <- c(1, 2, 4)
yr <- range(cv[, -1], 0)
plot(NA, xlim = c(0, 0.30), ylim = yr, xlab = xl_d, ylab = "Adjusted estimate", bty = "l", xaxs = "i")
abline(h = 0, col = grey, lty = 3)
for (i in 1:3) lines(cv$r2dz, cv[[i + 1]], col = cols[i], lty = ltys[i], lwd = 2)
labs <- sprintf("%s: zero at %.3f", c("100%", "75%", "50%"), B$extreme$r2dz_cross)
par(xpd = TRUE)
text(0.302, cv[nrow(cv), -1], labs, adj = 0, cex = 0.75, col = "black")
text(0.302, yr[2], "U explains this share\nof the outcome's\nresidual variance:", adj = c(0, 1), cex = 0.75, col = grey)
par(xpd = FALSE)
tk <- c(bb$r2dz, tr$nova$r2dz)
rug(bb$r2dz, ticksize = 0.04, col = navy, lwd = 2); rug(tr$nova$r2dz, ticksize = 0.04, col = red, lwd = 2)
text(bb$r2dz, yr[1], sprintf("%dx", bb$kd), pos = 3, cex = 0.75, col = navy, offset = 0.9)
text(tr$nova$r2dz, yr[1], "U", pos = 3, cex = 0.75, col = red, offset = 0.9)
invisible(dev.off())

## ---- falsification ------------------------------------------------------------------------------
rows <- list(list("A", "plac_I", "Placebo (last year), control I"), list("A", "I", "Effect, control I (decliners)"),
             list("A", "II", "Effect, control II (not offered)"), list("B", "plac_I", "Placebo (last year), control I"),
             list("B", "I", "Effect, control I (decliners)"), list("B", "II", "Effect, control II (not offered)"))
yy <- c(7, 6, 5, 3, 2, 1)
svg(fig("fig_25_falsification.svg"), width = 7.6, height = 4.6)
par(mar = c(4.2, 15.5, 1, 1), family = "sans")
ests <- lapply(rows, function(r) Fa[[tolower(r[[1]])]][[r[[2]]]])
xr <- range(unlist(lapply(ests, function(e) c(e$lo, e$hi))), 0, tr$fal$tau)
plot(NA, xlim = xr + c(-0.05, 0.05), ylim = c(0.5, 8.3), yaxt = "n", ylab = "", xlab = "Estimate (log sales) with 95% interval", bty = "l")
rect(Fa$b$II$est, 0.6, Fa$b$I$est, 2.4, col = "#bee3f855", border = NA)
abline(v = 0, col = grey, lty = 2); abline(v = tr$fal$tau, col = green, lty = 3, lwd = 2)
for (i in seq_along(rows)) {
  e <- ests[[i]]; pl <- startsWith(rows[[i]][[2]], "plac")
  segments(e$lo, yy[i], e$hi, yy[i], col = navy, lwd = 2)
  points(e$est, yy[i], pch = if (pl) 21 else 19, bg = "white", col = navy, cex = 1.2)
  text(e$est, yy[i], sprintf("%.3f", e$est), pos = 3, cex = 0.72, offset = 0.5)
}
axis(2, at = yy, labels = vapply(rows, `[[`, "", 3), las = 1, cex.axis = 0.8, tick = FALSE)
mtext(c("A: selection on x only", "B: selection on u and v"), side = 2, at = c(7.9, 3.9), line = 15, adj = 0, las = 1, cex = 0.8, font = 2)
text(tr$fal$tau, 8.25, sprintf("true effect %.2f", tr$fal$tau), col = green, cex = 0.75, pos = 4, offset = 0.2)
invisible(dev.off())

## ---- attrition bounds --------------------------------------------------------------------------
a <- L$att
svg(fig("fig_25_attrition_bounds.svg"), width = 7.6, height = 3.4)
par(mar = c(4.2, 13, 1, 1), family = "sans")
xr <- range(a$manski, a$im, a$cc$lo, a$cc$hi, 0)
plot(NA, xlim = xr + c(-0.05, 0.05), ylim = c(0.5, 3.6), yaxt = "n", ylab = "", xlab = "Effect on log sales", bty = "l")
abline(v = 0, col = grey, lty = 2); abline(v = tr$att$tau, col = green, lty = 3, lwd = 2)
segments(a$cc$lo, 3, a$cc$hi, 3, col = navy, lwd = 2); points(a$cc$est, 3, pch = 19, col = navy, cex = 1.2)
segments(a$im[["lo"]], 2, a$im[["hi"]], 2, col = navy, lwd = 1); rect(a$lee[["lo"]], 1.85, a$lee[["hi"]], 2.15, col = navy, border = NA)
rect(a$manski[["lo"]], 0.85, a$manski[["hi"]], 1.15, col = "#a0aec0", border = NA)
text(c(a$cc$est, a$lee, a$manski), c(3, 2, 2, 1, 1), sprintf("%.3f", c(a$cc$est, a$lee, a$manski)), pos = 3, cex = 0.72, offset = 0.6)
axis(2, at = 3:1, labels = c("Complete-case comparison", "Lee bounds (line: 95% interval)", "Manski bounds"), las = 1, cex.axis = 0.8, tick = FALSE)
text(tr$att$tau, 3.5, sprintf("true effect %.2f", tr$att$tau), col = green, cex = 0.75, pos = 4, offset = 0.2)
invisible(dev.off())

## ---- Rosenbaum ---------------------------------------------------------------------------------
ro <- L$ros
svg(fig("fig_25_rosenbaum_gamma.svg"), width = 7.6, height = 4.6)
par(mar = c(4.6, 4.8, 1, 1), family = "sans")
g <- seq(1, 3, by = 0.01)
plot(g, g / (1 + g), type = "l", lwd = 2, col = navy, xlab = expression(Gamma ~ "(bound on the within-pair odds ratio of adoption)"),
     ylab = "Share of pairs: adopter sells more", ylim = c(0.5, 0.78), bty = "l", xaxs = "i")
abline(h = ro$share_pos, col = red, lty = 2, lwd = 1.5); abline(h = ro$share_pos_truth, col = green, lty = 4, lwd = 1.5)
segments(ro$gamma_bd_0, 0.5, ro$gamma_bd_0, ro$share_pos, col = red, lty = 3); segments(ro$gamma_bd_truth, 0.5, ro$gamma_bd_truth, ro$share_pos_truth, col = green, lty = 3)
text(ro$gamma_bd_0, 0.51, bquote(Gamma[bd] ~ .(sprintf("%.2f", ro$gamma_bd_0))), pos = 4, cex = 0.75, col = red)
text(ro$gamma_bd_truth, 0.51, bquote(Gamma[bd] ~ .(sprintf("%.2f", ro$gamma_bd_truth))), pos = 2, cex = 0.75, col = green)
text(2.97, ro$share_pos, sprintf("observed, test of no effect: %.3f", ro$share_pos), adj = c(1, -0.5), cex = 0.75)
text(2.97, ro$share_pos_truth, sprintf("observed, test of effect %.2f: %.3f", tr$nova$tau, ro$share_pos_truth), adj = c(1, 1.5), cex = 0.75)
text(1.3, 1.3 / 2.3, expression(Gamma / (1 + Gamma)), pos = 1, col = navy, cex = 0.85)
axis(1, at = ro$or_u_q[["q50"]], labels = FALSE, col.ticks = grey, lwd.ticks = 2, tcl = 0.6)
text(ro$or_u_q[["q50"]], 0.535, sprintf("simulation: median within-pair\nodds ratio from U, %.2f", ro$or_u_q[["q50"]]), cex = 0.7, col = grey)
invisible(dev.off())

## ---- Conley union of intervals ---------------------------------------------------------------
iv <- O$iv; V <- iv$data
ft <- function(gm) tsls(V$log_sales - gm * V$called, V$adopt, V$called, cbind(1, V$x))
f0 <- ft(0); gg <- seq(0, 0.12, by = 0.0025)
cu <- t(vapply(gg, function(gm) { f <- ft(gm); c(est = f$est, lo = min(f0$lo, f$lo), hi = max(f0$hi, f$hi)) }, numeric(3)))
svg(fig("fig_25_conley_uci.svg"), width = 7.6, height = 4.6)
par(mar = c(4.6, 4.6, 1, 1), family = "sans")
plot(NA, xlim = range(gg), ylim = range(cu[, c("lo", "hi")], 0, iv$par$tau), xlab = expression("Largest direct effect allowed, " * g * " (range " * gamma %in% "[0, g])"),
     ylab = "Union of 95% intervals for the effect", bty = "l", xaxs = "i")
polygon(c(gg, rev(gg)), c(cu[, "lo"], rev(cu[, "hi"])), col = "#bee3f8aa", border = NA)
lines(gg, cu[, "lo"], col = navy, lwd = 2); lines(gg, cu[, "hi"], col = navy, lwd = 2)
lines(gg, cu[, "est"], col = navy, lty = 2)
abline(h = 0, col = grey, lty = 2); abline(h = iv$par$tau, col = green, lty = 3, lwd = 2)
abline(v = iv$par$beta_z, col = red, lty = 4); abline(v = iv$gamma_bd, col = grey, lty = 3)
text(iv$par$beta_z, 0.45, sprintf("true direct effect %.2f", iv$par$beta_z), pos = 2, cex = 0.75, col = red)
text(iv$gamma_bd, min(cu[, "lo"]), sprintf("zero enters at g = %.3f", iv$gamma_bd), pos = 4, cex = 0.75, col = grey)
text(0.012, iv$par$tau, sprintf("true effect %.2f", iv$par$tau), adj = c(0, -0.5), cex = 0.75, col = green)
text(0.11, cu[nrow(cu) - 4, "est"], "2SLS of Y - gZ", pos = 3, cex = 0.75, col = navy)
invisible(dev.off())

sz <- file.size(fig(c("fig_25_contour_bench.svg", "fig_25_extreme.svg", "fig_25_falsification.svg", "fig_25_attrition_bounds.svg",
                      "fig_25_rosenbaum_gamma.svg", "fig_25_conley_uci.svg")))
cat(sprintf("09_figures: wrote 6 figures (%s KB)\n", paste(round(sz / 1024), collapse = ", ")))
