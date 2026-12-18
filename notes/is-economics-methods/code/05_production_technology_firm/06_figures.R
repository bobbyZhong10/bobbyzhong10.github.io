# ------------------------------------------------------------------
# 06_figures.R -- chapter 5 figures (SVG, English labels), written to figures/ in this directory only (the text
# tasks copy them into assets/fig/), same style as chapter 1's 05_figures.R.
#   fig_05_long_differences.svg  block F1: the IT coefficient by length of difference (registered estimate and
#                                simulation range), the levels OLS, the factor share, the direct and the long-run
#                                total elasticity
#   fig_05_market_value.svg      block F3: the IT coefficient in the market-value regression without and with
#                                organisation capital (estimate and simulation ranges; fix round 1: no conventional
#                                intervals, which understate the spread)
#   fig_05_price_index.svg       block F2: hedonic (entrants), hedonic (all models), matched-model, unit-value and true
#                                quality-adjusted price index of computers (fix round 2)
# Reads truth36.rds, res_prod.rds, res_hedonic.rds, res_value.rds.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
suppressPackageStartupMessages(library(ggplot2))
fig_dir <- "figures"
dir.create(fig_dir, showWarnings = FALSE)

tr <- readRDS("truth36.rds"); pr <- readRDS("res_prod.rds"); hd <- readRDS("res_hedonic.rds"); mv <- readRDS("res_value.rds")

col_true <- "grey25"; col_blue <- "#0072B2"; col_orange <- "#D55E00"; col_green <- "#009E73"
base_theme <- theme_minimal(base_size = 11) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())
save_fig <- function(p, name) {
  ggsave(file.path(fig_dir, name), p, width = 8, height = 4.8, device = svglite::svglite)
  cat(file.path(fig_dir, name), "\n")
}

## ---- Figure (a): block F1, coefficient by length of difference --------------------------------
lens <- c("1", "3", "5", "7")
pts <- data.frame(len = as.numeric(lens), b = unname(pr$diff$b_it[lens]),
                  lo = vapply(lens, function(l) pr$diff$range[[l]][1], numeric(1)),
                  hi = vapply(lens, function(l) pr$diff$range[[l]][2], numeric(1)))
refs <- data.frame(
  y = c(pr$levels$b_it, tr$elas_it_longrun, tr$elas_it, tr$share_it),
  lab = c(sprintf("Levels OLS: %.3f", pr$levels$b_it),
          sprintf("Long-run total elasticity: %.2f", tr$elas_it_longrun),
          sprintf("Direct elasticity: %.2f", tr$elas_it),
          sprintf("IT factor share: %.3f", tr$share_it)))
refs$lab <- factor(refs$lab, levels = refs$lab)
p1 <- ggplot() +
  geom_hline(data = refs, aes(yintercept = y, linetype = lab, colour = lab), linewidth = 0.6) +
  geom_errorbar(data = pts, aes(x = len, ymin = lo, ymax = hi), width = 0.25, colour = col_blue) +
  geom_line(data = pts, aes(x = len, y = b), colour = col_blue, linewidth = 0.7) +
  geom_point(data = pts, aes(x = len, y = b), colour = col_blue, size = 2.2) +
  scale_colour_manual(NULL, values = c(col_orange, col_green, col_true, "grey55")) +
  scale_linetype_manual(NULL, values = c("solid", "dashed", "dotted", "dotdash")) +
  scale_x_continuous(breaks = c(1, 3, 5, 7)) +
  labs(x = "Length of the difference (years)", y = "Coefficient on log IT capital",
       title = "IT coefficient rises with the length of the difference",
       subtitle = sprintf("Points: one Heron panel; bars: 2.5%% to 97.5%% of %d simulated panels", pr$diff$reps)) +
  base_theme + guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))
save_fig(p1, "fig_05_long_differences.svg")

## ---- Figure (b): block F3, market-value coefficient on IT capital ------------------------------
# Uncertainty band = simulation range (fix round 1): dark band, 2.5% to 97.5% over valuations of the registered
# stocks; light band, the same over fresh panels too. No conventional error bars (they understate the spread).
lv_m <- c("Recorded assets only", "Organisation capital added")
mvd <- data.frame(
  model = factor(lv_m, levels = lv_m),
  b = c(mv$b_it, mv$oracle_b_it),
  rlo = c(mv$mc$range[1], mv$mc$oracle_range[1]), rhi = c(mv$mc$range[2], mv$mc$oracle_range[2]),
  ulo = c(mv$uncond$range[1], mv$uncond$oracle_range[1]), uhi = c(mv$uncond$range[2], mv$uncond$oracle_range[2]))
imp <- data.frame(model = factor(lv_m[1], levels = lv_m), y = mv$implied_b_it)
p2 <- ggplot(mvd, aes(x = model)) +
  geom_hline(yintercept = 1, colour = col_true, linetype = "dashed") +
  geom_linerange(aes(ymin = ulo, ymax = uhi), colour = "grey82", linewidth = 9) +
  geom_linerange(aes(ymin = rlo, ymax = rhi), colour = "grey55", linewidth = 4) +
  geom_point(aes(y = b), colour = col_blue, size = 2.8) +
  geom_text(aes(y = b, label = sprintf("%.2f", b)), nudge_x = 0.2, size = 3.6) +
  geom_point(data = imp, aes(x = model, y = y), shape = 4, size = 3, colour = col_orange, stroke = 1.1) +
  geom_text(data = imp, aes(x = model, y = y, label = sprintf("implied by the DGP: %.2f", y)),
            nudge_x = -0.12, hjust = 1, size = 3.2, colour = col_orange) +
  annotate("text", x = 1.5, y = 1, label = "1 USD of value per USD of IT capital", vjust = -0.6, hjust = 0.5, size = 3.2) +
  labs(x = NULL, y = "USD of market value per USD of IT capital",
       title = "Market value per USD of IT capital, without and with organisation capital",
       subtitle = sprintf(paste0("Points: this Heron sample (n = %d firms). Dark band: 2.5%% to 97.5%% of %d valuations of\n",
                                 "the same capital stocks; light band: the same over %d fresh panels"), mv$n, mv$mc$reps, mv$uncond$reps)) +
  base_theme
save_fig(p2, "fig_05_market_value.svg")

## ---- Figure (c): block F2, price indexes (fix round 2: four indexes and the truth) ---------------------
yrs <- seq_along(hd$hedonic$index)
idx <- rbind(data.frame(year = yrs, index = unname(hd$hedonic$index), series = "Hedonic, new models in their entry year"),
             data.frame(year = yrs, index = unname(hd$all$index), series = "Hedonic, all models (no vintage control)"),
             data.frame(year = yrs, index = hd$matched$index, series = "Matched model"),
             data.frame(year = yrs, index = hd$matched$unit_index, series = "Unit value (no quality adjustment)"),
             data.frame(year = yrs, index = exp(log(1 + tr$price_decline) * (yrs - 1)), series = "True quality-adjusted price"))
idx$series <- factor(idx$series, levels = unique(idx$series))
p3 <- ggplot(idx, aes(x = year, y = index, colour = series, linetype = series)) +
  geom_line(linewidth = 0.7) + geom_point(size = 1.4) +
  scale_y_log10(breaks = c(0.15, 0.2, 0.3, 0.5, 0.7, 1)) + scale_x_continuous(breaks = yrs) +
  scale_colour_manual(NULL, values = c(col_blue, col_green, col_orange, "grey55", col_true)) +
  scale_linetype_manual(NULL, values = c("solid", "solid", "solid", "dotdash", "dashed")) +
  labs(x = "Year", y = "Price index (year 1 = 1, log scale)",
       title = "Computer price indexes",
       subtitle = sprintf("Change a year: hedonic (entrants) %.1f%%, hedonic (all models) %.1f%%,\nmatched model %.1f%%, unit value %.1f%%; true %.1f%%",
                          100 * hd$adj_decline, 100 * hd$all$adj_decline, 100 * hd$matched_decline,
                          100 * hd$unit_value_change, 100 * tr$price_decline)) +
  base_theme + guides(colour = guide_legend(nrow = 3), linetype = guide_legend(nrow = 3))
save_fig(p3, "fig_05_price_index.svg")
