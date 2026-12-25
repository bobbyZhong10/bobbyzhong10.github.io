# ------------------------------------------------------------------
# tests/test_conclusions.R -- the statements that Chapter 35 draws from its
# results, checked on the stored results.
# ------------------------------------------------------------------
source("numbers_def.R"); source("tests/search_model.R", local = TRUE)
n <- collect_numbers35(".")
inside <- function(k, v) covers(c(n[[paste0(k, "_lo")]], n[[paste0(k, "_hi")]]), v)

## the naive logit lies below the truth, the inspected-set logit above, in the log and in the population
stopifnot(n$naive_hi < n$truth_alpha, n$insp_lo > n$truth_alpha,
          n$naive_pop_alpha < n$truth_alpha, n$insp_pop_alpha > n$truth_alpha)
## the SMM estimate of alpha is the closest of the three, and all intervals of the SMM contain the truth
stopifnot(abs(n$smm_alpha - n$truth_alpha) < min(abs(c(n$naive_alpha, n$insp_alpha) - n$truth_alpha)))
stopifnot(inside("smm_alpha", n$truth_alpha), inside("smm_c", n$truth_c), inside("smm_gamma", n$truth_gamma),
          inside("smm_c_alpha", n$truth_c_alpha))
## the estimate is the end point with the lowest objective; the simulated moments are close to the data moments
s <- res$smm_search; b <- which.min(s$obj)
stopifnot(identical(c(s$alpha[b], s$c[b], s$gamma[b]), c(n$smm_alpha, n$smm_c, n$smm_gamma)))
rel <- unname(res$m_sim / res$m_data - 1)
stopifnot(all(abs(rel) < 0.005), abs(sum(rel^2) - n$smm_objective) < 1e-12)

## shallow search: most consumers inspect one product, almost nobody all eight
stopifnot(n$log_mean_depth < 2, n$log_depth_share_1 > 0.7, n$log_depth_share_8 < 0.02)
## position 1 sells about thirty times as much as position 8
stopifnot(round(n$pos_buy_ratio) == 30)
## the purchase rate given inspection is higher at every later position than at position 1, and the mean price
## of the products opened at position 8 is below the one at position 1
rate <- unlist(n[paste0("pos_rate_", 1:8)])
stopifnot(all(rate[-1] > rate[1]), n$pos_price_8 < n$pos_price_1)
## The same in expectation at the true parameters: the products reached at a later position are cheaper on average.
## Product j is reached at position r when the outside option and r - 1 other products fall short of z.
Fj <- exp(-exp(truth$gamma - truth$alpha * prices - truth$z_star))
reach <- sapply(1:J, function(j) avg_prod(Fj[-j]))
stopifnot(all(diff(drop(reach %*% prices) / rowSums(reach)) < 0))
