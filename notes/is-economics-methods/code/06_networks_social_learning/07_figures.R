# ------------------------------------------------------------------
# 07_figures.R -- chapter 6 figures (SVG via svglite, English labels), written to figures/ in this directory; the
# chapter page shows copies kept in assets/fig/. Same style as chapter 5's 06_figures.R.
#   fig_06_homophily_influence.svg  block N2d: naive and oracle coefficients on last week's share of adopted followees,
#                                   homophily-only and influence panels, plus the naive coefficient with traits shuffled;
#                                   points = the registered Linnet panels, bars = 2.5% to 97.5% of 500 replications,
#                                   dashed lines = the true influence coefficient. No conventional intervals.
#   fig_06_bass_fit.svg             block N2a: new adopters a week in the registered draw, the discrete Bass curve
#                                   implied by its OLS estimates, and the expected path from the true parameters; the
#                                   subtitle gives the replication means and ranges and this launch's percentile of p
#                                   (the launch shown is atypical)
#   fig_06_seeding.svg              block N2c: share of users adopted by week under the three seeding strategies (mean
#                                   over 500 replications, band 2.5% to 97.5%)
# Reads truth.rds and res_n2.rds.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
suppressPackageStartupMessages(library(ggplot2))
fig_dir <- "figures"
dir.create(fig_dir, showWarnings = FALSE)
tr <- readRDS("truth.rds"); n2 <- readRDS("res_n2.rds")
q2 <- function(v) unname(quantile(v, c(0.025, 0.975), type = 7))

col_true <- "grey25"; col_blue <- "#0072B2"; col_orange <- "#D55E00"; col_green <- "#009E73"
base_theme <- theme_minimal(base_size = 11) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())
save_fig <- function(p, name, height = 4.8) {
  ggsave(file.path(fig_dir, name), p, width = 8, height = height, device = svglite::svglite)
  cat(file.path(fig_dir, name), "\n")
}

## ---- Figure (a): naive and oracle coefficients, homophily against influence -------------------------------------
hm <- n2$homophily; mc <- hm$mc
pan <- c(H = "Homophily only (true influence 0)", I = sprintf("Influence %.2f plus homophily", tr$influence_main))
est <- c("Naive: share + week dummies", "Oracle: + the hidden trait", "Naive, traits shuffled")
dd <- data.frame(
  panel = factor(pan[c("H", "H", "H", "I", "I")], levels = pan),
  est = factor(est[c(1, 2, 3, 1, 2)], levels = est),
  b = c(hm$reg$H$naive$b, hm$reg$H$oracle$b[["share"]], NA, hm$reg$I$naive$b, hm$reg$I$oracle$b[["share"]]),
  lo = c(q2(mc$H_naive)[1], q2(mc$H_oracle)[1], q2(mc$S_naive)[1], q2(mc$I_naive)[1], q2(mc$I_oracle)[1]),
  hi = c(q2(mc$H_naive)[2], q2(mc$H_oracle)[2], q2(mc$S_naive)[2], q2(mc$I_naive)[2], q2(mc$I_oracle)[2]),
  mean = c(mean(mc$H_naive), mean(mc$H_oracle), mean(mc$S_naive), mean(mc$I_naive), mean(mc$I_oracle)))
truth <- data.frame(panel = factor(pan, levels = pan), y = c(tr$influence_h, tr$influence_main))
p1 <- ggplot(dd, aes(x = est, colour = est)) +
  geom_hline(data = truth, aes(yintercept = y), linetype = "dashed", colour = col_true) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.18, linewidth = 0.8) +
  geom_point(aes(y = mean), shape = 1, size = 2.4) +
  geom_point(aes(y = b), size = 2.6, na.rm = TRUE) +
  geom_text(aes(y = b, label = sprintf("%.3f", b)), nudge_x = 0.32, vjust = -0.5, size = 3.3, na.rm = TRUE, show.legend = FALSE) +
  facet_grid(. ~ panel, scales = "free_x", space = "free_x") +
  scale_colour_manual(NULL, values = c(col_orange, col_blue, "grey50")) +
  scale_x_discrete(labels = NULL) +
  labs(x = NULL, y = "Coefficient on last week's share of adopted followees",
       title = "Homophily alone produces a 'contagion' coefficient; the hidden trait removes it",
       subtitle = sprintf(paste0("Filled points: the Linnet panels; open points and bars: mean and 2.5%% to 97.5%% of %d replications\n",
                                 "on Linnet's network and traits (dashed: true influence)"), nrow(mc))) +
  base_theme + theme(axis.ticks.x = element_blank())
save_fig(p1, "fig_06_homophily_influence.svg")

## ---- Figure (b): discrete Bass, data and fit -------------------------------------------------------------------
B <- n2$bass; wk <- seq_len(B$weeks); bv <- B$est[B$valid, , drop = FALSE]
lines_b <- rbind(
  data.frame(week = wk, y = B$reg_fit_path, series = sprintf("Bass map at the OLS estimates: m = %s, p = %.3f, q = %.3f", format(round(B$reg$m), big.mark = ","), B$reg$p_inn, B$reg$q_imi)),
  data.frame(week = wk, y = B$mean_path, series = sprintf("Expected path: m = %s, p = %.2f, q = %.2f", format(B$true$m, big.mark = ","), B$true$p_inn, B$true$q_imi)))
lines_b$series <- factor(lines_b$series, levels = unique(lines_b$series))
p2 <- ggplot() +
  geom_col(data = data.frame(week = wk, y = B$reg_new), aes(x = week, y = y), fill = "grey80", width = 0.75) +
  geom_line(data = lines_b, aes(x = week, y = y, colour = series, linetype = series), linewidth = 0.8) +
  scale_colour_manual(NULL, values = c(col_blue, col_true)) + scale_linetype_manual(NULL, values = c("solid", "dashed")) +
  scale_x_continuous(breaks = seq(2, B$weeks, 2)) + guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2)) +
  labs(x = "Week", y = "New adopters in the week",
       title = "Discrete Bass regression on one simulated launch",
       subtitle = sprintf(paste0("Bars: new adopters in the registered draw (%s of the market of %s by week %d).\n",
                                 "OLS of new adopters on 1, N and N^2 (N = adopters at the start of the week).\n",
                                 "Over %s replications: p %.3f (%.3f to %.3f), q %.3f (%.3f to %.3f), m %s (%s to %s);\n",
                                 "this launch's p estimate is at the %.1fth percentile"),
                          format(sum(B$reg_new), big.mark = ","), format(B$true$m, big.mark = ","), B$weeks, format(nrow(bv), big.mark = ","),
                          mean(bv[, "p_inn"]), q2(bv[, "p_inn"])[1], q2(bv[, "p_inn"])[2],
                          mean(bv[, "q_imi"]), q2(bv[, "q_imi"])[1], q2(bv[, "q_imi"])[2],
                          format(round(mean(bv[, "m"])), big.mark = ","), format(round(q2(bv[, "m"])[1]), big.mark = ","),
                          format(round(q2(bv[, "m"])[2]), big.mark = ","), 100 * mean(bv[, "p_inn"] <= B$reg$p_inn))) +
  base_theme
save_fig(p2, "fig_06_bass_fit.svg", height = 5.4)

## ---- Figure (c): seeding strategies --------------------------------------------------------------------------------
sdg <- n2$seeding
lab_s <- c(random = "Random", degree = "Most ties", dispersed = "Dispersed (one per stretch of the ring)")
cur <- do.call(rbind, lapply(names(lab_s), function(s) cbind(sdg$curves[[s]], strategy = lab_s[[s]])))
cur$strategy <- factor(cur$strategy, levels = lab_s)
p3 <- ggplot(cur, aes(x = week, colour = strategy, fill = strategy)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.12, colour = NA) +
  geom_line(aes(y = mean), linewidth = 0.8) + geom_point(aes(y = mean), size = 1.4) +
  scale_colour_manual(NULL, values = c("grey45", col_orange, col_green)) +
  scale_fill_manual(NULL, values = c("grey45", col_orange, col_green)) +
  scale_x_continuous(breaks = 0:sdg$weeks) +
  labs(x = "Week", y = "Share of Linnet users adopted",
       title = sprintf("Seeding %d users: word of mouth over %d weeks", sdg$B, sdg$weeks),
       subtitle = sprintf("Each adopted followee persuades with probability %.1f a week; mean and 2.5%% to 97.5%% of %d replications\nwith the same weekly draws for the three strategies",
                          sdg$beta, sdg$reps)) +
  base_theme
save_fig(p3, "fig_06_seeding.svg")
