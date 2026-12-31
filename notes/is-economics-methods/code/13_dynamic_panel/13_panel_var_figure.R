# ------------------------------------------------------------------
# 13_panel_var_figure.R -- the figure of block D6, same style as 09_figures.R.
#   fig_13_irf.svg   response of monthly GMV (USD) to a one-SD promotion shock, months 0 to 12 after the shock: one-step
#                    GMM with the collapsed instruments and its 95% percentile band (merchants resampled), promotion ordered
#                    first (left, the design) and GMV ordered first (right), the true structural response in both panels, and
#                    in the left panel the response computed from the within estimates
# Reads res_d6.rds.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
suppressPackageStartupMessages(library(ggplot2))
fig_dir <- normalizePath(file.path("..", "..", "assets", "fig"))
r6 <- readRDS("res_d6.rds"); h <- 0:r6$run$H; usd <- 1000                       # GMV is recorded in thousands of USD

col_true <- "grey25"; col_blue <- "#0072B2"; col_orange <- "#D55E00"
panel <- c(xy = "Promotion ordered first (the budget is set before the month)", yx = "GMV ordered first")
lab <- c(t = "True structural response", g = "GMM, collapsed instruments (r = 6), with 95% band", f = "Within estimator, same ordering")
line <- function(o, y, s) data.frame(panel = panel[[o]], h = h, y = usd * y, series = lab[[s]])
d <- rbind(line("xy", r6$exact$irf$xy[, "y", "x"], "t"), line("yx", r6$exact$irf$xy[, "y", "x"], "t"),
           line("xy", r6$irf$xy[, "y", "x"], "g"), line("yx", r6$irf$yx[, "y", "x"], "g"), line("xy", r6$irf_fe[, "y", "x"], "f"))
b <- do.call(rbind, lapply(names(panel), function(o)
  data.frame(panel = panel[[o]], h = h, lo = usd * r6$band[1, , "y", "x", o], hi = usd * r6$band[2, , "y", "x", o])))
d$panel <- factor(d$panel, levels = unname(panel)); b$panel <- factor(b$panel, levels = unname(panel))
d$series <- factor(d$series, levels = unname(lab))
p <- ggplot(d, aes(x = h, y = y)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60") +
  geom_ribbon(data = b, aes(x = h, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = col_blue, alpha = 0.15) +
  geom_line(aes(colour = series, linetype = series), linewidth = 0.6) +
  geom_point(aes(colour = series, shape = series), size = 1.8, na.rm = TRUE) +
  facet_wrap(~panel) +
  scale_colour_manual(values = setNames(c(col_true, col_blue, col_orange), unname(lab))) +
  scale_linetype_manual(values = setNames(c("dashed", "solid", "dotted"), unname(lab))) +
  scale_shape_manual(values = setNames(c(NA, 16, 17), unname(lab)), na.translate = FALSE) +
  scale_x_continuous(breaks = seq(0, 12, 2)) +
  labs(x = "Months after the promotion shock", y = "Response of monthly GMV (USD)", colour = NULL, linetype = NULL, shape = NULL) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(), strip.text = element_text(face = "plain"))
ggsave(file.path(fig_dir, "fig_13_irf.svg"), p, width = 9.5, height = 4.6, device = svglite::svglite)
cat(file.path(fig_dir, "fig_13_irf.svg"), "\n")
