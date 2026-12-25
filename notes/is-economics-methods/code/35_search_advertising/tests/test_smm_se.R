# ------------------------------------------------------------------
# tests/test_smm_se.R -- the standard errors of the SMM estimates, computed a
# second way: the derivative of the moments by central differences on two
# million simulated consumers and the covariance of the moments from the
# simulated consumers instead of the log. The stored derivative must not depend
# on its step.
# ------------------------------------------------------------------
source("tests/search_model.R", local = TRUE)
jac <- function(f, p, h) sapply(1:3, function(k) {
  e <- replace(numeric(3), k, h[k]); (f(p + e) - f(p - e)) / (2 * h[k])
})
for (h in list(c(1e-2, 1e-4, 1e-2), c(1e-4, 1e-6, 1e-4)))
  stopifnot(max(abs(jac(expected_moments, p_hat, h) / res$D_smm - 1)) < 1e-3)

W <- diag(1 / res$m_data^2); k <- 1 / length(lumen$n_insp) + 1 / res$n_sim
se_from <- function(D, S) {
  B <- solve(t(D) %*% W %*% D, t(D) %*% W); V <- B %*% S %*% t(B) * k
  A <- rbind(c(0, 1, 0), c(0, 0, res$c_hat), c(1, 0, 0), c(0, -res$c_hat / res$a_hat^2, res$c_hat / res$a_hat))
  sqrt(diag(A %*% V %*% t(A)))
}
stopifnot(max(abs(se_from(res$D_smm, res$S_mom) / res$se_smm - 1)) < 1e-10)
set.seed(3502); cons <- draw_consumers(2e6)
D_sim <- jac(function(p) moments(simulate(cons, p)), p_hat, c(0.1, 0.001, 0.06))
S_sim <- crossprod(influence(simulate(cons, p_hat))) / 2e6
stopifnot(max(abs(se_from(D_sim, S_sim) / res$se_smm - 1)) < 0.05)
