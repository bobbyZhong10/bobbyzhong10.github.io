# ------------------------------------------------------------------
# tests/test_w4.R -- conclusions of block W4 (07_behavioral.R -> res_w4.rds).
# Run from the chapter code directory (tests/run_tests.R does this).
# ------------------------------------------------------------------

## ---- the four conclusions of section 4.5 ----
w4 <- readRDS("res_w4.rds")
stopifnot(w4$pb$period_naive > w4$pb$period_sophisticated, w4$pb$period_sophisticated >= w4$pb$period_exponential, w4$pb$loss_naive > 0)
stopifnot(w4$attn$theta > 0, w4$attn$theta < 1, w4$attn$response_hidden_fee < w4$attn$response_posted_price)
stopifnot(abs(sum(w4$ri$prob) - 1) < 1e-12, w4$ri$prob_best_cheap_info > w4$ri$prob_best_costly_info)
stopifnot(w4$ref$response_price_rise > w4$ref$response_price_cut)                            # loss aversion: a price rise moves demand more than a cut of the same size

## ---- consistency of the stored results ----
# the stored results are what the functions give on the stored parameters
source("behavioral_fns.R")
P <- w4$params
stopifnot(w4$pb$period_naive == act_period(P$pb$cost, P$pb$beta, P$pb$delta, "naive"),
          w4$pb$period_sophisticated == act_period(P$pb$cost, P$pb$beta, P$pb$delta, "sophisticated"),
          w4$pb$period_exponential == act_period(P$pb$cost, 1, P$pb$delta, "naive"))
# attention: the ratio of the two responses is the attention weight m (Chetty, Looney and Kroft's definition)
stopifnot(abs(w4$attn$theta - P$attn$m) < 1e-12)
# rational inattention: the unconditional probabilities are a fixed point (Matejka and McKay's condition)
for (k in c("cheap", "costly")) {
  ri <- w4$ri[[k]]
  stopifnot(abs(sum(ri$p0) - 1) < 1e-12, max(abs(ri$p0 - colSums(P$ri$prior * ri$cond))) < 1e-10)
}
# loss aversion: the ratio of the two responses is (1 + loss weight) / 2 under the uniform valuations
stopifnot(abs(w4$ref$response_price_rise / w4$ref$response_price_cut - (1 + P$ref$loss_weight) / 2) < 1e-12)
