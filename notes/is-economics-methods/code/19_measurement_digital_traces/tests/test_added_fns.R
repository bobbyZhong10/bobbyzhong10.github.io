# tests/test_added_fns.R
# Unit tests of added_fns.R (two noisy measures). Run from the code directory:
#   Rscript tests/test_added_fns.R
source("added_fns.R")

# attenuation factor lambda = var_x / (var_x + var_u)
stopifnot(attenuation(1, 1) == 0.5, abs(attenuation(3, 1) - 0.75) < 1e-12)

# a second measure identical to the first: the instrument is the regressor, so IV = OLS
set.seed(1)
m1 <- rnorm(500); y <- 2 + 3 * m1 + rnorm(500)
stopifnot(abs(iv_two_measures(y, m1, m1)$est - unname(coef(lm(y ~ m1))[2])) < 1e-10)
stopifnot(abs(iv_two_measures(y, m1, m1)$se - ols_hc(y, m1)$se) < 1e-10)

# hand-computed toy: y = 2 m2 exactly, m1 = m2 + u with u uncorrelated with m2 in the sample
m2 <- c(-2, -1, 0, 1, 2); m1 <- m2 + c(1, -1, 0, -1, 1); y <- 2 * m2
want <- sum((m2 - mean(m2)) * (y - mean(y))) / sum((m2 - mean(m2)) * (m1 - mean(m1)))
stopifnot(abs(iv_two_measures(y, m1, m2)$est - want) < 1e-12, abs(want - 2) < 1e-12)

# the instrumented slope equals two-stage least squares computed by hand
set.seed(2)
x <- rnorm(400); m1 <- x + rnorm(400, sd = 0.7); m2 <- x + rnorm(400, sd = 0.5); y <- 1 + 5 * x + rnorm(400)
fs <- lm(m1 ~ m2); b2 <- unname(coef(lm(y ~ fitted(fs)))[2])
stopifnot(abs(iv_two_measures(y, m1, m2)$est - b2) < 1e-10)

# delta-method ratio: point estimate is OLS / IV; its SE is positive and finite
r <- ratio_delta(y, m1, m2)
stopifnot(abs(r$est - ols_hc(y, m1)$est / iv_two_measures(y, m1, m2)$est) < 1e-12, is.finite(r$se), r$se > 0)

# probability limit under correlated errors: no correlation gives beta, and sx2/(sx2+s12) in general
stopifnot(abs(plim_iv_corr(5, 2, 1, 1, 0) - 5) < 1e-12,
          abs(plim_iv_corr(5, 2, 1, 4, 0.5) - 5 * 2 / (2 + 0.5 * 1 * 2)) < 1e-12)

# generator: shapes, independent and correlated second measures share u1 and eps
g <- gen_two_measures(rnorm(1000), beta = 12, sd_eps = 25, sd_u1 = 0.7, sd_u2 = 0.55, rho = 0.6, seed = 7)
stopifnot(nrow(g) == 1000, all(c("y", "x_true", "m1", "m2", "m2_corr") %in% names(g)))
stopifnot(identical(gen_two_measures(g$x_true, 12, 25, 0.7, 0.55, 0.6, 7), gen_two_measures(g$x_true, 12, 25, 0.7, 0.55, 0.6, 7)))
cat("test_added_fns: OK\n")
