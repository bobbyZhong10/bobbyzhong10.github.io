# ============================================================================
# 10_figures_added.R  —  Love plot for the chapter 17 additions
#   fig_17_love.svg : absolute standardized difference of each covariate, raw and after
#                     NN matching, IPW and entropy balancing (res_balance.rds), with the
#                     customary 0.1 reference line. Written to ../../assets/fig/.
#   Palette and theme follow 05_figures.R.
# Seeds: none (no random step).
# ============================================================================
suppressMessages({ library(ggplot2); library(svglite) })

b <- readRDS("res_balance.rds")
figdir <- normalizePath(file.path("..", "..", "assets", "fig"), mustWork = TRUE)

navy <- "#1a365d"; slate <- "#2d3748"; red <- "#c53030"
col_match <- "#2b6cb0"; col_ipw <- "#b7791f"

theme_nw <- theme_minimal(base_size = 13) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "#e6e3df"),
        plot.background  = element_rect(fill = "#fafaf9", colour = NA),
        panel.background = element_rect(fill = "#fafaf9", colour = NA),
        axis.title = element_text(colour = slate),
        axis.text  = element_text(colour = slate),
        plot.title = element_text(colour = navy, face = "bold"),
        legend.position = "top",
        legend.title = element_blank())

methods <- c(raw = "Raw (unadjusted)", matched = "NN matching on the PS",
             ipw = "IPW (ATT weights)", ebal = "Entropy balancing")
lab_cov <- c(size = "Firm size", dig = "Digitization", eff = "Baseline efficiency",
             indA = "Industry A", indB = "Industry B", indC = "Industry C", indD = "Industry D")
s <- b$smd
pd <- data.frame(covariate = rep(s$covariate, times = 4),
                 method = rep(names(methods), each = nrow(s)),
                 asmd = abs(unlist(s[, names(methods)], use.names = FALSE)))
pd$method <- factor(methods[pd$method], levels = methods)
pd$covariate <- factor(lab_cov[pd$covariate], levels = rev(lab_cov[s$covariate]))

p <- ggplot(pd, aes(asmd, covariate, colour = method, shape = method)) +
  geom_vline(xintercept = 0.1, linetype = "dashed", colour = slate, linewidth = 0.5) +
  geom_point(size = 3, stroke = 1.1) +
  scale_colour_manual(values = setNames(c(red, col_match, col_ipw, navy), methods)) +
  scale_shape_manual(values = setNames(c(16, 17, 15, 4), methods)) +
  scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0.01, 0.05))) +
  labs(title = "Covariate balance before and after adjustment",
       x = "Absolute standardized difference in means (dashed line: 0.1)",
       y = NULL) +
  guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)) +
  theme_nw
ggsave(file.path(figdir, "fig_17_love.svg"), p, width = 7.2, height = 4.6, device = svglite)
cat("saved:", file.path(figdir, "fig_17_love.svg"), "\n")
