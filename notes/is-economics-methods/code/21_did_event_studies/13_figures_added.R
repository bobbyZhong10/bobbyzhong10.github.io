# ==================================================================================================
# 21_did_event_studies / 13_figures_added.R  --  Task 29 figure
#   fig_21_pretrend_long_short.svg: cohort 13's pre-period coefficients (CS, never-treated controls,
#   same sample) as short differences (base t - 1) and as long differences (base g - 1 = month 12), with
#   pointwise 95% intervals (analytic SEs). The long set is the cumulated short set read backwards
#   (11_pretrend_equiv.R checks the identity); the intervals answer different questions.
# Seeds: none. Reads res_pretrend_equiv.rds. Writes ../../assets/fig/fig_21_pretrend_long_short.svg
#   (left in the R copy; the prose task moves it into the workspace when the text cites it, G6).
# ==================================================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
r <- readRDS("res_pretrend_equiv.rds")
fig_dir <- normalizePath(file.path("..", "..", "assets", "fig"))
s <- r$ls$short[g == 13, .(e, est = att, se, panel = "Short differences: month t against month t - 1")]
l <- r$ls$long[g == 13, .(e, est = att, se, panel = "Long differences: month t against month 12 (e = -1)")]
d <- rbind(s, l)
d[, panel := factor(panel, levels = unique(panel))]
d[, `:=`(lo = est - qnorm(0.975) * se, hi = est + qnorm(0.975) * se)]
p1 <- ggplot(d, aes(x = e, y = est)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.4, colour = "#0072B2", na.rm = TRUE) +
  geom_point(size = 1.8, colour = "#0072B2") +
  facet_wrap(~ panel, ncol = 2) +
  scale_x_continuous(breaks = -12:-1) +
  labs(x = "Event time (months relative to the commission cut), cohort g = 13",
       y = "Pre-period coefficient, log GMV") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), strip.text = element_text(size = 10))
out <- file.path(fig_dir, "fig_21_pretrend_long_short.svg")
ggsave(out, p1, width = 9, height = 4, device = svglite::svglite)
cat("Saved", out, "\n")
