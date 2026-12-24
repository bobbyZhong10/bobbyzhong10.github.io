dat <- readRDS("lyra_labels.rds")
X <- model.matrix(~ treatment + x, dat)
coef_ols <- function(y, X) drop(solve(crossprod(X), crossprod(X, y)))

b_oracle <- coef_ols(dat$true_satisfaction, X)
b_naive <- coef_ols(dat$llm_satisfaction, X)
g <- dat$gold == 1
b_gold <- coef_ols(dat$true_satisfaction[g], X[g, , drop = FALSE])

# PPI for linear regression: the prediction coefficients on the large sample plus
# the gap between the gold and the prediction coefficients on the gold sample, three
# separate OLS fits (point estimator of Algorithm 4 in Angelopoulos et al. 2023,
# arXiv version 4).
b_pred_gold <- coef_ols(dat$llm_satisfaction[g], X[g, , drop = FALSE])
b_ppi <- b_naive + (b_gold - b_pred_gold)

# Bootstrap SE. The 1200 audited conversations are part of the 20000 (01_dgp.R), so each
# replication resamples audited and unaudited conversations separately and joins them:
# the resampled audited conversations enter both the full sample and the gold sample.
set.seed(1112)
B <- 50000
boot <- matrix(NA_real_, B, ncol(X))
for (b in seq_len(B)) {
  ig <- sample(which(g), sum(g), replace = TRUE)
  iu <- c(ig, sample(which(!g), sum(!g), replace = TRUE))
  bu <- coef_ols(dat$llm_satisfaction[iu], X[iu, , drop = FALSE])
  bg <- coef_ols(dat$true_satisfaction[ig], X[ig, , drop = FALSE])
  bpg <- coef_ols(dat$llm_satisfaction[ig], X[ig, , drop = FALSE])
  boot[b, ] <- bu + bg - bpg
}
se_ppi <- apply(boot, 2, sd)

out <- data.frame(
  estimator = c("oracle", "LLM label naive", "gold only", "PPI rectified"),
  treatment = c(b_oracle[2], b_naive[2], b_gold[2], b_ppi[2]),
  se = c(summary(lm(true_satisfaction ~ treatment + x, dat))$coef[2, 2],
         summary(lm(llm_satisfaction ~ treatment + x, dat))$coef[2, 2],
         summary(lm(true_satisfaction ~ treatment + x, dat, subset = g))$coef[2, 2],
         se_ppi[2])
)
saveRDS(out, "lyra_results.rds")
print(transform(out, treatment = round(treatment, 3), se = round(se, 3)), row.names = FALSE)
