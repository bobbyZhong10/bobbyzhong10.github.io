# ==================================================================================================
# 23_regression_discontinuity / 11_figures_added.R  --  two ways of drawing an RD plot (Task 32)
#   ../../assets/fig/fig_23_rdplot_styles.svg, block R1 (aster_R1.rds), house style of 07_figures.R:
#     left   means in PLOT_NBINS_SMALL = 40 equal-width bins per side, no fitted line;
#     right  means in PLOT_NBINS_LARGE = 5 bins per side with a global polynomial of order 4 fitted on
#            each side to the raw data (the model of the old key r1_poly4_est).
#   The numbers in the labels come from plot_numbers() (added_fns.R; the same function numbers_def_added.R
#   registers) and from numbers.json (r1_sharp_est). The figure stays in the scratch copy until the prose
#   task cites it (G6). Labels in English (the figure files are shared with the English edition).
# Run from this directory:  Rscript 11_figures_added.R  (a few seconds). Seeds: none.
# ==================================================================================================
suppressWarnings(suppressMessages({ library(ggplot2); library(svglite); library(patchwork) }))
source("added_fns.R")
fig_dir <- normalizePath(file.path("..", "..", "assets", "fig"), mustWork = FALSE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

theme_set(theme_minimal(base_size = 12) +
          theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 12),
                legend.position = "top"))
col_below <- "#2c7fb8"; col_above <- "#d95f0e"

R1 <- readRDS("aster_R1.rds"); c_cut <- R1$meta$c_cut
x <- R1$dat$score; y <- R1$dat$y_sharp
pn <- plot_numbers(x, y, c_cut)
local_est <- jsonlite::read_json("numbers.json")$r1_sharp_est
ylim <- range(c(pn$small$y_mean, pn$large$y_mean, pn$poly$left$yhat, pn$poly$right$yhat), na.rm = TRUE)

p_small <- ggplot(pn$small, aes(x_mean, y_mean, colour = side)) +
  geom_point(size = 1.5, alpha = 0.8) +
  geom_vline(xintercept = c_cut, linetype = "dashed", colour = "grey40") +
  scale_colour_manual(values = c(left = col_below, right = col_above), guide = "none") +
  coord_cartesian(ylim = ylim) +
  labs(title = sprintf("Small bins, no fitted line (%d per side)", PLOT_NBINS_SMALL),
       subtitle = sprintf("Bin width %.3g below and %.3g above the cutoff", pn$small_width_left, pn$small_width_right),
       x = "Quality score", y = "log GMV (bin mean)")

pl <- rbind(cbind(pn$poly$left, side = "left"), cbind(pn$poly$right, side = "right"))
yl <- pn$poly$left$yhat[nrow(pn$poly$left)]; yr <- pn$poly$right$yhat[1]
p_large <- ggplot() +
  geom_point(data = pn$large, aes(x_mean, y_mean, colour = side), size = 3, alpha = 0.85) +
  geom_line(data = pl, aes(x, yhat, colour = side), linewidth = 1.1) +
  geom_vline(xintercept = c_cut, linetype = "dashed", colour = "grey40") +
  annotate("segment", x = c_cut, xend = c_cut, y = yl, yend = yr, linewidth = 1,
           arrow = arrow(ends = "both", length = unit(0.12, "cm"))) +
  annotate("label", x = c_cut - 1, y = ylim[2] - 0.05 * diff(ylim), hjust = 1, vjust = 1, size = 3.2,
           label = sprintf("Jump of the order-%d fits: %.3f\nLocal-linear estimate: %.3f", PLOT_POLY_P, pn$poly$jump, local_est)) +
  scale_colour_manual(values = c(left = col_below, right = col_above), guide = "none") +
  coord_cartesian(ylim = ylim) +
  labs(title = sprintf("Large bins with a global polynomial (%d per side, order %d)", PLOT_NBINS_LARGE, PLOT_POLY_P),
       subtitle = sprintf("Bin width %.3g below and %.3g above the cutoff", pn$large_width_left, pn$large_width_right),
       x = "Quality score", y = NULL)

out <- file.path(fig_dir, "fig_23_rdplot_styles.svg")
ggsave(out, p_small + p_large, width = 10, height = 4.6, device = svglite::svglite)
cat("wrote", out, "\n")
cat(sprintf("poly-%d jump %.3f vs local %.3f; adjacent bin gap small %.3f, large %.3f\n", PLOT_POLY_P, pn$poly$jump,
            local_est, pn$small_gap_adjacent, pn$large_gap_adjacent))
