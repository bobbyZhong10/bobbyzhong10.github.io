# ------------------------------------------------------------------
# tests/test_behavioral_fns.R -- the three W4 functions of behavioral_fns.R (Task 17, block W4).
# Run from the chapter code directory (tests/run_tests.R does this).
# The source() line below is an addition to the brief's assertions; the brief's lines follow unchanged.
# ------------------------------------------------------------------
source("behavioral_fns.R")

## ---- the brief's assertions (unchanged) ----
stopifnot(act_period(c(3, 5, 8, 13), beta = 1,   delta = 1, type = "naive") == 1)          # 没有现时偏向：立刻做
stopifnot(act_period(c(3, 5, 8, 13), beta = 0.5, delta = 1, type = "naive") == 4)          # 天真者一路拖到最后
stopifnot(act_period(c(3, 5, 8, 13), beta = 0.5, delta = 1, type = "sophisticated") == 2)  # 老练者知道自己会拖，提前做
stopifnot(max(abs(ri_logit(c(1, 2, 3), rep(1/3, 3), info_cost = 1) - exp(1:3) / sum(exp(1:3)))) < 1e-12)   # 事前对称时就是 logit
stopifnot(max(abs(ri_logit(c(1, 2, 3), c(0.5, 0.3, 0.2), info_cost = 1e6) - c(0.5, 0.3, 0.2))) < 1e-5)     # 信息极贵：只按事前倾向选
stopifnot(which.max(ri_logit(c(1, 2, 3), c(0.5, 0.3, 0.2), info_cost = 0.01)) == 3)                         # 信息极便宜：几乎总选最好的
stopifnot(abs(ref_value(10, ref = 0, loss_weight = 2.25) - 10) < 1e-12, abs(ref_value(-10, 0, 2.25) + 22.5) < 1e-12)

## ---- added tests (Task 17 implementer) ----
# beta = 1: the two types coincide (the brief's description of act_period), for several schedules and deltas
for (cc in list(c(3, 5, 8, 13), c(5, 7, 10, 15), c(13, 8, 5, 3), c(4, 4, 4)))
  for (d in c(1, 0.9))
    stopifnot(act_period(cc, beta = 1, delta = d, type = "naive") == act_period(cc, 1, d, "sophisticated"))
# exponential agent picks the first minimiser of delta^(t-1) * cost[t]
stopifnot(act_period(c(13, 8, 5, 3), beta = 1, delta = 1, type = "naive") == 4,
          act_period(c(10, 9.5), beta = 1, delta = 0.9, type = "naive") == 2)
# a one-period task is done in period 1; the return value is an integer
stopifnot(act_period(7, beta = 0.5, delta = 1, type = "naive") == 1, is.integer(act_period(c(3, 5), 0.5, 1, "naive")))
# ri_logit returns probabilities; zero prior weight stays zero; invariant to adding a constant to v
pr <- ri_logit(c(1, 2, 3), c(0.5, 0.5, 0), info_cost = 0.5)
stopifnot(abs(sum(pr) - 1) < 1e-12, pr[3] == 0, all(pr >= 0))
stopifnot(max(abs(ri_logit(c(1, 2, 3) + 100, c(0.5, 0.3, 0.2), 0.7) - ri_logit(c(1, 2, 3), c(0.5, 0.3, 0.2), 0.7))) < 1e-12)
# ref_value: vectorised; gains at weight 1, losses at loss_weight, around a nonzero reference
stopifnot(max(abs(ref_value(c(12, 8, 10), ref = 10, loss_weight = 2) - c(2, -4, 0))) < 1e-12)
