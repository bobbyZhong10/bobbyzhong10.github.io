# ------------------------------------------------------------------
# tests/test_behavioral_fns.R -- unit tests of behavioral_fns.R (block W4).
# Run from the chapter code directory (tests/run_tests.R does this).
# ------------------------------------------------------------------
source("behavioral_fns.R")

## ---- known values: Example 1 of O'Donoghue and Rabin (1999), limits of ri_logit, ref_value at +10 and -10 ----
stopifnot(act_period(c(3, 5, 8, 13), beta = 1,   delta = 1, type = "naive") == 1)          # no present bias: does the task at once
stopifnot(act_period(c(3, 5, 8, 13), beta = 0.5, delta = 1, type = "naive") == 4)          # the naif puts it off to the last period
stopifnot(act_period(c(3, 5, 8, 13), beta = 0.5, delta = 1, type = "sophisticated") == 2)  # the sophisticate foresees the delay and acts earlier
stopifnot(max(abs(ri_logit(c(1, 2, 3), rep(1/3, 3), info_cost = 1) - exp(1:3) / sum(exp(1:3)))) < 1e-12)   # options symmetric ex ante: the plain logit
stopifnot(max(abs(ri_logit(c(1, 2, 3), c(0.5, 0.3, 0.2), info_cost = 1e6) - c(0.5, 0.3, 0.2))) < 1e-5)     # information very costly: choice follows the prior inclinations only
stopifnot(which.max(ri_logit(c(1, 2, 3), c(0.5, 0.3, 0.2), info_cost = 0.01)) == 3)                         # information very cheap: almost always the best option
stopifnot(abs(ref_value(10, ref = 0, loss_weight = 2.25) - 10) < 1e-12, abs(ref_value(-10, 0, 2.25) + 22.5) < 1e-12)

## ---- further properties of act_period, ri_logit and ref_value ----
# beta = 1: the two types coincide, for several schedules and deltas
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
