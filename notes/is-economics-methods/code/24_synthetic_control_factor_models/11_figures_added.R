# =====================================================================
# 24_synthetic_control_factor_models / 11_figures_added.R
#   ../../assets/fig/fig_24_event.svg, block S5, in the style of 07_figures.R:
#     top     mean cumulative abnormal return from event day -10 to 10, event dates spread out: estimate with
#             pointwise 95% bands (cross-sectional), the true path, and the estimate when 40% of the effect
#             leaks out on event days -5 to -2 (res_event.rds)
#     bottom  distribution of the cross-sectional t under no effect, event dates spread out against one
#             shared date (histograms of 2,000,000 replications in res_event_mc.rds)
# Run after 09 and 10, from this directory:  Rscript 11_figures_added.R  (a few seconds). Seeds: none.
# =====================================================================
suppressWarnings(suppressMessages({ library(ggplot2); library(svglite); library(patchwork) }))
fig_dir <- normalizePath(file.path("..", "..", "assets", "fig"), mustWork = FALSE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
theme_set(theme_minimal(base_size = 12) +
          theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 13),
                legend.position = "top", plot.title.position = "plot"))
col_tr <- "#d95f0e"; col_sc <- "#2c7fb8"; col_leak <- "#756bb1"
r <- readRDS("res_event.rds"); mc <- readRDS("res_event_mc.rds"); d <- r$design

crit <- qt(0.975, d$n_firms - 1)
pa <- r$spread$path; pl <- r$leak$path; e <- pa$e
labs_a <- c("Estimate", "True effect", sprintf("Estimate when %g%% leaks early", 100 * d$leak))
dA <- data.frame(e = rep(e, 3), y = c(pa$car, ifelse(e >= 0, d$tau, 0), pl$car),
                 series = factor(rep(labs_a, each = length(e)), levels = labs_a))
p1 <- ggplot(dA, aes(e, y)) +
  geom_hline(yintercept = 0, colour = "grey40") +
  geom_ribbon(data = pa, aes(x = e, ymin = car - crit * se, ymax = car + crit * se), inherit.aes = FALSE, fill = col_sc, alpha = 0.15) +
  geom_vline(xintercept = d$ev_w + c(-0.5, 0.5), linetype = "dashed", colour = "grey40") +
  geom_line(aes(colour = series, linetype = series), linewidth = 1.1) +
  scale_colour_manual(values = setNames(c(col_sc, col_tr, col_leak), labs_a)) +
  scale_linetype_manual(values = setNames(c("solid", "solid", "22"), labs_a)) +
  scale_x_continuous(breaks = seq(-10, 10, 2)) +
  labs(title = sprintf("Mean cumulative abnormal return of %d firms, event dates spread out", d$n_firms),
       x = "Event day (dashed lines: event window)", y = "percent", colour = NULL, linetype = NULL)

b <- mc$breaks; mid <- (b[-1] + b[-length(b)]) / 2; keep <- is.finite(mid) & abs(mid) < 8
wd <- diff(b)[keep][1]
labs_b <- c("Event dates spread out", "One shared event date")
dB <- do.call(rbind, Map(function(w, l) data.frame(t = mid[keep], dens = mc$worlds[[w]]$hist[keep] / mc$R / wd, series = l), c("spread", "shared"), labs_b))
dB$series <- factor(dB$series, levels = labs_b)
rej <- vapply(c("spread", "shared"), function(w) mc$worlds[[w]]$reject[["cs"]], 0)
p2 <- ggplot(dB, aes(t, dens, colour = series)) +
  geom_line(linewidth = 1.1) +
  geom_vline(xintercept = c(-1, 1) * crit, linetype = "dashed", colour = "grey40") +
  annotate("text", x = 7.9, y = c(0.30, 0.26), hjust = 1, size = 3.4, colour = c(col_sc, col_tr),
           label = sprintf("outside the critical values: %.0f%%", 100 * rej)) +
  scale_colour_manual(values = setNames(c(col_sc, col_tr), labs_b)) +
  labs(title = "Cross-sectional t statistic when there is no effect",
       x = sprintf("t statistic (dashed lines: 5%% critical values, %d degrees of freedom)", d$n_firms - 1), y = "density", colour = NULL)
ggsave(file.path(fig_dir, "fig_24_event.svg"), p1 / p2 + plot_layout(heights = c(1.1, 1)), width = 7.2, height = 6.8, device = svglite::svglite)
cat("wrote", file.path(fig_dir, "fig_24_event.svg"), "\n")
