# ------------------------------------------------------------------
# 10_selection_figure.R -- figure of Section 3.10 (block C5), same style as 06_figures.R.
#   fig_08_selection.svg   left: exact mean of log grocery spending by household size on the 60-dollar plan, all subscribers
#                          (truth) and the linked households at each reward; right: the inverse Mills ratio lambda(a)
#                          with the 20 covariate cells of the variant in which every subscriber is offered the same
#                          reward, and the least-squares line through them (weights: linked households)
# Reads res_selection.rds. No random numbers.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("ml_fns.R")
source("selection_fns.R")
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
fig_dir <- normalizePath(file.path("..", "..", "assets", "fig"))
rs <- readRDS("res_selection.rds")
P <- rs$design$C5
col_true <- "grey25"; col_blue <- "#0072B2"; col_orange <- "#D55E00"; col_grey <- "grey55"
base_theme <- theme_minimal(base_size = 11) + theme(legend.position = "bottom", panel.grid.minor = element_blank())

## ---- left: conditional means of the recorded outcome, fee 60 ------------------------------------------
g <- c5_cells(P); g <- g[g$fee_usd == 60, ]
g$truth <- P$beta[1] + P$beta[2] * g$hh_size + P$beta[3] * g$fee_usd
g$mean_linked <- g$truth + P$rho * g$m1
lab <- c(sprintf("Linked, reward USD %d", P$rewards), "All subscribers (truth)")
dl <- rbind(data.frame(hh = g$hh_size, y = g$mean_linked, series = lab[match(g$reward_usd, P$rewards)]),
            data.frame(hh = P$hh_sizes, y = g$truth[g$reward_usd == 0], series = lab[5]))
dl$series <- factor(dl$series, levels = lab)
cols <- setNames(c("#D55E00", "#E69F00", "#56B4E9", "#0072B2", col_true), lab)
shp <- setNames(c(17, 15, 18, 16, NA), lab); lty <- setNames(c("solid", "solid", "solid", "solid", "dashed"), lab)
pl <- ggplot(dl, aes(x = hh, y = y, colour = series, shape = series, linetype = series)) +
  geom_line(linewidth = 0.7) + geom_point(size = 2.2, na.rm = TRUE) +
  scale_colour_manual(values = cols) + scale_shape_manual(values = shp) + scale_linetype_manual(values = lty) +
  labs(title = "Mean log grocery spending, 60-dollar plan", x = "Household size", y = NULL,
       colour = NULL, shape = NULL, linetype = NULL) +
  base_theme + theme(plot.title = element_text(size = 10)) +
  guides(colour = guide_legend(ncol = 2), shape = guide_legend(ncol = 2), linetype = guide_legend(ncol = 2))

## ---- right: lambda(a) is nearly a straight line over the cells of the flat variant ---------------------
gf <- c5_cells(rs$design$flat); gf$lambda <- mills(gf$a); w <- gf$w * gf$P
ln <- lm(lambda ~ a, data = gf, weights = w)
aa <- seq(-2.5, 2.5, length.out = 301)
labr <- c("Inverse Mills ratio", "Straight line fitted to the cells", "Covariate cells, same reward for all")
dc <- rbind(data.frame(a = aa, y = mills(aa), series = labr[1]), data.frame(a = aa, y = unname(predict(ln, data.frame(a = aa))), series = labr[2]))
dc <- dc[dc$y > 0, ]; dc$series <- factor(dc$series, levels = labr)
dp <- data.frame(a = gf$a, y = gf$lambda, series = factor(labr[3], levels = labr))
pr <- ggplot(dc, aes(x = a, y = y, colour = series, linetype = series, shape = series)) +
  geom_line(linewidth = 0.7) + geom_point(data = dp, size = 2) +
  scale_colour_manual(values = setNames(c(col_blue, col_grey, col_orange), labr), limits = labr) +
  scale_linetype_manual(values = setNames(c("solid", "dashed", "blank"), labr), limits = labr) +
  scale_shape_manual(values = setNames(c(NA, NA, 16), labr), limits = labr, na.translate = FALSE) +
  labs(title = "Selection term against the selection index", x = "Selection index a = z'gamma", y = NULL, colour = NULL, linetype = NULL, shape = NULL) +
  base_theme + theme(plot.title = element_text(size = 10)) +
  guides(colour = guide_legend(ncol = 1), linetype = guide_legend(ncol = 1), shape = guide_legend(ncol = 1))
ggsave(file.path(fig_dir, "fig_08_selection.svg"), pl | pr, width = 8, height = 4.8, device = svglite::svglite)
cat(file.path(fig_dir, "fig_08_selection.svg"), "\n")
