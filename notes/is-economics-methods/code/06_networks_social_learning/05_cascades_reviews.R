# ------------------------------------------------------------------
# 05_cascades_reviews.R -- chapter 6, block N3 of the Linnet case: information cascades and
# learning from self-selected reviews.
#
# Usage (from the chapter code directory):  Rscript 05_cascades_reviews.R
# Writes res_n3.rds. Seed 3703, set once at the top: one random-number stream for the block, used in a fixed order
# (part (a) precision by precision -- signals, then coin flips --; then part (b) quality level by quality level).
# Runs in a few seconds.
#
# (a) Cascades (Theorem 4; Bikhchandani, Hirshleifer and Welch 1992, binary model, coin rule for indifferent
#     agents). For each signal precision 0.55, 0.60, ..., 0.95: 4,000 sequences of 20 agents, true state "adopt is
#     right". Agents act by Bayesian updating of the public log-likelihood ratio (cascade_play, which does not use
#     the closed form). Reported per precision: the share of sequences in a correct cascade, a wrong cascade and no
#     cascade after agent 20, with the Monte Carlo standard error sqrt(share (1 - share) / 4,000), beside the
#     closed form cascade_probs(precision, 20) and its limit for an unbounded queue.
# (b) Reviews with self-selected posting (model card in 3.5). Experience r ~ N(Q, 1) stars, a buyer posts iff
#     r > 3. For Q = 3.0, 3.5, 4.0: 4,000 replications; in each, buyers arrive until 200 ratings are posted. Reported:
#     mean posted rating against the closed form Q + mills (Monte Carlo standard error = sd of the replication means
#     / sqrt(4,000)); the selection-aware reader's estimate (the Q that makes the closed-form posted mean equal the
#     replication's average, found by uniroot) and its variance, against the delta-method variance
#     sigma^2 / (k var_ratio); ratings and buyers needed for a standard error of 0.1 stars with and without selection.
# Parameters are the executor's choices, illustrative; none is a published estimate.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("network_fns.R")
set.seed(3703)

## ---- (a) cascades -------------------------------------------------------------------------------------
precs <- seq(0.55, 0.95, by = 0.05); n_agents <- 20; R <- 4000
cascade <- do.call(rbind, lapply(precs, function(p) {
  S <- matrix(as.numeric(runif(R * n_agents) < p), R, n_agents)
  Cn <- matrix(as.numeric(runif(R * n_agents) < 0.5), R, n_agents)
  cl <- cascade_play(S, p, tie = "coin", coins = Cn)
  cf <- cascade_probs(p, n_agents)
  sh <- c(correct = mean(cl == "correct"), wrong = mean(cl == "wrong"), none = mean(cl == "none"))
  data.frame(prec = p, reps = R, closed_correct = cf[["correct"]], closed_wrong = cf[["wrong"]], closed_none = cf[["none"]],
             sim_correct = sh[["correct"]], sim_wrong = sh[["wrong"]], sim_none = sh[["none"]],
             mcse_correct = sqrt(sh[["correct"]] * (1 - sh[["correct"]]) / R),
             mcse_wrong = sqrt(sh[["wrong"]] * (1 - sh[["wrong"]]) / R),
             mcse_none = sqrt(sh[["none"]] * (1 - sh[["none"]]) / R),
             limit_wrong = cascade_probs(p, Inf)[["wrong"]])
}))

## ---- (b) reviews with self-selected posting ------------------------------------------------------------------
Qs <- c(3.0, 3.5, 4.0); sigma <- 1; cutoff <- 3; k <- 200; Rr <- 4000; h <- 0.1
inv_mean <- function(m) uniroot(function(q) review_selection(q, sigma, cutoff)$posted_mean - m,
                                c(cutoff - 20 * sigma, m), tol = 1e-12, extendInt = "upX")$root
reviews <- do.call(rbind, lapply(Qs, function(Q) {
  rv <- review_selection(Q, sigma, cutoff); nd <- review_needed(h, sigma, Q, cutoff)
  M <- ceiling(3 * k / rv$post_prob)
  X <- matrix(rnorm(Rr * M, Q, sigma), Rr, M)
  posted <- X > cutoff
  npost <- rowSums(posted)
  means <- numeric(Rr); buyers <- numeric(Rr)
  for (j in seq_len(Rr)) {
    idx <- which(posted[j, ])[seq_len(k)]
    means[j] <- mean(X[j, idx]); buyers[j] <- idx[k]
  }
  qhat <- vapply(means, inv_mean, 0)
  vr_sim <- var(qhat) * k / sigma^2
  data.frame(Q = Q, reps = Rr, buyers_drawn = M, min_posts = min(npost), post_prob = rv$post_prob,
             closed_mean = rv$posted_mean, sim_mean = mean(means), mcse_mean = sd(means) / sqrt(Rr),
             bias = rv$bias, bias_sim = mean(means) - Q,
             qhat_mean = mean(qhat), qhat_sd = sd(qhat),
             var_ratio_closed = rv$var_ratio, var_ratio_sim = 1 / vr_sim,
             k_nosel = nd$k_nosel, k_sel = nd$k_sel, k_sel_sim = vr_sim * (sigma / h)^2,
             buyers_sel = nd$buyers_sel, buyers_per_k_sim = mean(buyers) / k, buyers_per_k_closed = 1 / rv$post_prob)
}))

saveRDS(list(cascade = cascade, n_agents = n_agents, tie = "coin", seed = 3703,
             reviews = list(table = reviews, sigma = sigma, cutoff = cutoff, k = k, h = h)), "res_n3.rds")
cat("05_cascades_reviews.R: res_n3.rds written\n")
print(cascade[, c("prec", "closed_wrong", "sim_wrong", "mcse_wrong")], digits = 4, row.names = FALSE)
print(reviews[, c("Q", "closed_mean", "sim_mean", "mcse_mean", "var_ratio_closed", "var_ratio_sim", "k_sel")], digits = 4, row.names = FALSE)
