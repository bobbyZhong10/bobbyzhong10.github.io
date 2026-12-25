# ------------------------------------------------------------------
# tests/test_expected_moments.R -- the closed form of the expected moments in
# 02_estimate.R against one million simulated consumers, at the true
# parameters and at the estimate; the two solutions for the reservation value.
# ------------------------------------------------------------------
source("tests/search_model.R", local = TRUE)
stopifnot(abs(solve_z(truth$gamma - truth$alpha * prices, truth$c) - truth$z_star) < 1e-8)
stopifnot(all.equal(avg_prod(c(2, 3, 5)), c(1, 10 / 3, 31 / 3, 30)))

set.seed(3501); D <- draw_consumers(1e6)
for (p in list(p_true, p_hat)) {
  M <- simulate(D, p); se <- sqrt(colMeans(influence(M)^2) / nrow(M))
  stopifnot(all(abs(moments(M) - expected_moments(p)) < 4 * se))
}
