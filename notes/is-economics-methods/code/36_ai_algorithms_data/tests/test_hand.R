# ------------------------------------------------------------------
# tests/test_hand.R -- conclusions of the two hand examples (05_hand_examples.R -> res_hand.rds).
# Run from the chapter code directory (tests/run_tests.R does this). The expected directions and the values
# worked by hand are stated in the comment above each assertion.
# ------------------------------------------------------------------
h <- readRDS("res_hand.rds")
source("added_fns.R")
P <- h$params

## ---- (a) the threshold V* against its numerical value, the cost and the volatility; (b) complementarity ----
for (k in c("base", "high")) {
  x <- h$ro[[k]]
  stopifnot(abs(x$threshold - x$threshold_num) < 1e-6,          # closed form = numerical maximisation, to 1e-6
            x$threshold > P$ro$I)                               # threshold above the investment cost
}
stopifnot(P$ro$sigma_high > P$ro$sigma_base, h$ro$high$threshold > h$ro$base$threshold)   # rises with volatility
stopifnot(all(diff(h$ro$threshold_grid) > 0))
stopifnot(h$pj$cross > 0)                                        # (b) the cross difference of the example is positive

## ---- the two decision rules, and the examples worked by hand ----
# the NPV rule invests now, the option rule waits; waiting is worth more when volatility is higher
stopifnot(h$ro$base$npv > 0, P$ro$V0 < h$ro$base$threshold, h$ro$base$wait_value > 0,
          h$ro$high$wait_value > h$ro$base$wait_value)
# base case worked by hand: b = 2, V* = 2 I, F(V0) = V0^2 / (4 I) = 0.5625, waiting worth 0.0625 (USD million)
stopifnot(abs(h$ro$base$b - 2) < 1e-12, abs(h$ro$base$threshold - 2) < 1e-12,
          abs(h$ro$base$option_value - 0.5625) < 1e-12, abs(h$ro$base$wait_value - 0.0625) < 1e-12)
# judgment example worked by hand (USD thousand): rows human / AI prediction, columns without / with judgment
stopifnot(max(abs(h$pj$value - matrix(c(10, 10, 14, 41), 2))) < 1e-9, abs(h$pj$cross - 27) < 1e-9)
# contrast: when "judgment" only corrects a misjudged loss, the same numbers give substitutes
stopifnot(max(abs(h$pj$alt$value - matrix(c(10, 41, 14, 41), 2))) < 1e-9, h$pj$alt$cross < 0)

## ---- the stored results are what the functions give on the stored parameters ----
R <- P$ro
stopifnot(isTRUE(all.equal(h$ro$base, ro_case(R$V0, R$I, R$r, R$g, R$sigma_base), tolerance = 0)),
          isTRUE(all.equal(h$ro$high, ro_case(R$V0, R$I, R$r, R$g, R$sigma_high), tolerance = 0)),
          isTRUE(all.equal(h$ro$threshold_grid, sapply(R$sigma_grid, function(s) ro_threshold(R$I, R$r, R$g, s)),
                           tolerance = 0)))
J <- P$pj
stopifnot(isTRUE(all.equal(h$pj$value, pj_table(J$q_human, J$q_ai, J$prior, J$gain, J$loss, "average")$value,
                           tolerance = 0)),
          isTRUE(all.equal(h$pj$alt$value, pj_table(J$q_human, J$q_ai, J$prior, J$gain, J$loss, "perceived",
                                                    J$perceived_loss)$value, tolerance = 0)))
