# tests/test_instrument_free.R
# The conclusions Sections 3.10, 4.9 and 6.11 draw from 11_instrument_free.R, checked against
# res_instrument_free.rds. The Monte Carlo bands follow from the design (the OLS bias is 0.2975 in c1 and
# 0.39 elsewhere; with a known distribution function the standard deviation of the correction in c2 is
# 9.2 times that in c1); the assertions on the limits state the conclusions the chapter draws from exact
# values.
# Run from the code directory:  Rscript tests/test_instrument_free.R
source("noiv_fns.R")
r <- readRDS("res_instrument_free.rds"); m <- r$mc; L <- r$limits; P <- r$par; tau <- P$tau
stopifnot(all(vapply(m, function(k) k$R == 100000L, logical(1))), tau == 0.20)

## ---- exact limits ------------------------------------------------------------------------------
re <- P$lambda * P$lambda_d; near <- function(a, b, tol = 1e-8) stopifnot(abs(a - b) < tol)
for (w in c("c2n", "c3", "c4", "h1", "h2")) near(L[[w]]$ols, tau + re, 1e-6)                      # same OLS limit, 0.59
near(L$c1$ols, tau + re / sqrt(exp(1) - 1)); near(L$h2$cor, tau + P$lambda / P$lambda_d)             # Theorem 8 (iii), share 1
stopifnot(abs(L$c3$cor - tau) > 0.05, L$c4$cor > L$c4$ols, L$c3$cor < 0, L$c4$add < 0)              # both fail; c3 has the wrong sign
stopifnot(abs(L$c3$cor - tau) > L$c3$ols - tau, L$c4$cor - tau > L$c4$ols - tau, L$h2$cor - tau > 2 * (L$h2$ols - tau))   # worse than OLS
# (D, x, H) has the same distribution in h1 and h2: var(v | H) agrees
near(P$lambda_d^2 + P$ved0, P$lambda_d^2 * P$vu0 + P$ved_h2); near(P$lambda_d^2 + P$ved1, P$lambda_d^2 * P$vu1 + P$ved_h2)

# the data of h2 fit a world in which A8 holds with the effect at the limit of the correction: E[v eps' | H],
# eps' the error at that effect, does not vary with H
g <- function(vu, vv) P$lambda * P$lambda_d * vu - (L$h2$cor - tau) * vv; near(g(P$vu0, P$vv0), g(P$vu1, P$vv1))

## ---- Monte Carlo: worlds where the assumption holds ------------------------------------------------
stopifnot(abs(m$c1$est_mean - tau) < 0.03, m$c2$est_sd > 4 * m$c1$est_sd)
stopifnot(abs(m$c2n$est_mean - L$c2n$ols) < 4 * m$c2n$est_mean_mcse)                                  # normal usage: centred at the OLS limit
stopifnot(abs(m$h1$est_mean - tau) < 0.02, m$h1$cover >= 0.94, m$h1$cover <= 0.96)
stopifnot(abs(m$h1$se_mean / m$h1$est_sd - 1) < 0.03, m$h1$se_usual_mean / m$h1$est_sd > 1.03)      # the usual robust se is too large
stopifnot(m$c1$se_mean / m$c1$est_sd < 1, m$c1s$se_mean / m$c1s$est_sd < 1)                             # the OLS se is too small
stopifnot(abs(r$boot$c1$boot_se_mean / r$boot$c1$est_sd - 1) < 0.10)
# as printed in 6.11 for 8,000 merchants, against the sd over 100,000 samples: OLS se about 3% too small, bootstrap se within 1%
stopifnot(abs(m$c1$se_mean / m$c1$est_sd - 0.97) < 0.01, abs(r$boot$c1$boot_se_mean / m$c1$est_sd - 1) < 0.01)
stopifnot(m$c0$add_reject >= 0.04, m$c0$add_reject <= 0.06, m$c1$sq_reject >= 0.03, m$c1$sq_reject <= 0.08)

## ---- Monte Carlo: worlds where it fails ------------------------------------------------------------
for (w in c("c3", "c4", "h2")) stopifnot(m[[w]]$cover < 0.01)                                          # the interval misses the truth
stopifnot(m$c3$add_reject == 1, m$c4$add_reject == 1, m$c3$sq_reject > m$c4$sq_reject, m$c4$sq_reject < 0.5)   # the added term is always significant
stopifnot(m$c3$est_mean < 0, m$c4$est_mean > m$c4$ols_mean, abs(m$h2$est_mean - L$h2$cor) < 0.05)
stopifnot(m$h1$F_mean > 100, m$h2$F_mean > 100, abs(m$h1$F_mean / m$h2$F_mean - 1) < 0.02)            # the first stage does not tell h1 from h2

## ---- the stored samples ----------------------------------------------------------------------------
d <- readRDS("nova_noiv.rds"); stopifnot(identical(names(d), c("c1", "h1", "h2")), all(vapply(d, nrow, 1L) == 8000L))
f <- copula_fit(d$c1$log_sales, d$c1$usage, cbind(1, d$c1$x)); near(f$est, r$sample$c1$est, 1e-12)
for (w in c("h1", "h2")) near(het_iv(d[[w]]$log_sales, d[[w]]$usage, cbind(1, d[[w]]$x, d[[w]]$third_party), d[[w]]$third_party)$est, r$sample[[w]]$est, 1e-12)
cat("test_instrument_free: OK\n")
