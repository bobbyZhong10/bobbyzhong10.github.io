# ==================================================================================================
# 26_causal_ml_dml / 10_figures_added.R  --  Task 35 figure (R 4.6.1)
#   fig_26_split_spread.svg: the 20 single-split DML estimates of the PLR on the Halcyon data (sorted), each
#   with its 95% interval, for the chapter's ranger and for xgboost (same 20 partitions); the median over the
#   splits (solid line), its median-adjusted 95% interval (shaded band) and the PLR target 0.144 (dashed).
# Seeds: none. Reads res_splits.rds. Writes ../../assets/fig/fig_26_split_spread.svg (left in the R copy; the
#   prose task moves it into the workspace when the text cites it, G6).
# ==================================================================================================
suppressPackageStartupMessages(library(ggplot2))
r <- readRDS("res_splits.rds")
z <- qnorm(0.975)
lab <- c(rf = "Random forest (ranger, 1000 trees)", xgb = "Gradient boosting (xgboost, 200 rounds)")
d <- do.call(rbind, lapply(c("rf", "xgb"), function(L) {
  b <- r[[L]]; o <- order(b$est)
  data.frame(learner = lab[[L]], rank = seq_along(o), est = b$est[o], lo = b$est[o] - z * b$se[o], hi = b$est[o] + z * b$se[o])
}))
a <- do.call(rbind, lapply(c("rf", "xgb"), function(L) {
  g <- r[[L]]$agg
  data.frame(learner = lab[[L]], est = g$est, lo = g$est - z * g$se, hi = g$est + z * g$se)
}))
d$learner <- factor(d$learner, levels = lab); a$learner <- factor(a$learner, levels = lab)
p1 <- ggplot(d, aes(x = rank, y = est)) +
  geom_rect(data = a, aes(xmin = -Inf, xmax = Inf, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = "#0072B2", alpha = 0.12) +
  geom_hline(data = a, aes(yintercept = est), colour = "#0072B2", linewidth = 0.5) +
  geom_hline(yintercept = r$meta$truth_sample, linetype = "dashed", colour = "grey30", linewidth = 0.4) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.4, colour = "grey45") +
  geom_point(size = 1.6, colour = "#D55E00") +
  facet_wrap(~ learner, ncol = 2) +
  labs(x = sprintf("Fold assignment (%d seeds, sorted by estimate)", r$meta$S),
       y = "PLR estimate (log GMV growth)") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), strip.text = element_text(size = 10))
fig_dir <- normalizePath(file.path("..", "..", "assets", "fig"))
out <- file.path(fig_dir, "fig_26_split_spread.svg")
ggsave(out, p1, width = 9, height = 4, device = svglite::svglite)
cat("Saved", out, "\n")
