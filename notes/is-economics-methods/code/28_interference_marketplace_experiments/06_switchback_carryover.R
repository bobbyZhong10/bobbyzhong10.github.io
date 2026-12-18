# =====================================================================
# 28_interference_marketplace_experiments / 06_switchback_carryover.R
# Block "switchback" (seed 263021): a switchback experiment with a carryover of exactly ONE period
# (kappa = 1), the bias of the regression on the current assignment, and the washout that drops the
# first period after each switch.
#
# Vela pays couriers a bonus market by market. 120 markets, 20 two-hour periods. Schedule: blocks of
# 2 periods; each market flips its own fair coin at the start of each block (a regular switchback,
# Bojinov, Simchi-Levi and Zhao 2023, Definition 1, all q = 1/2; draw_schedule in int_fns.R).
# Before the experiment (period 0) every market is in control.
# Average delivery time (minutes) of market c in period t:
#   Y_ct(d_{c,t-1}, d_ct) = alpha_c + lambda_t + beta_c d_ct + gamma d_{c,t-1} + u_ct,
#   alpha_c = 32 + N(0, 3^2), lambda_t ~ N(0, 1.5^2), beta_c = -2 + N(0, 0.5^2), gamma = -1.2,
#   u_ct AR(1) within market (rho 0.4, marginal SD 1).
# The bonus shortens delivery in its own period (beta_c) and, because couriers drawn online stay
# for one more period, also in the next (gamma): the outcome depends on the current and the
# previous assignment only (Assumption 2 of Bojinov et al. 2023 with m = 1), additively.
# Pre-experiment week, same periods, all control: x_ct = alpha_c + lambda_t + N(0, 0.5^2)_t + u'_ct
# (independent AR(1)); fixed before assignment, used only to centre the HT estimator.
#
# Estimand (finite population: markets, periods and potential outcomes fixed): the average effect of
# keeping the bonus on against keeping it off,
#   tau = mean over markets and t = 2..20 of Y_ct(1, 1) - Y_ct(0, 0) = mean_c beta_c + gamma
# (Bojinov et al. 2023, eq. 1, lag-p effect with p = m = 1, averaged over markets). Period 1 depends
# on period 0, which is outside the experiment, so period 1 is outside the estimand and every estimator.
# Estimators on the 120 x 19 cells t = 2..20:
#   naive    two-way fixed effects (market, period) regression of Y on d_t, all cells; CR1 by market
#   washout  the same regression after dropping each cell with d_t != d_{t-1}, i.e. the first period
#            after every switch (about 9/38 of the cells)
#   lag      FE regression on d_t and d_{t-1}, all cells; estimate = sum of the two coefficients, CR1
#            (the exposure mapping extended to the previous period)
#   ht       Bojinov et al. (2023, eq. 4, p = 1) market by market on Y - x:
#            (1/19) sum_t (Y - x)_ct [1{d_{t-1} = d_t = 1} - 1{d_{t-1} = d_t = 0}] / pi_t,
#            pi_t = 1/4 at a block start, 1/2 inside a block; averaged over markets;
#            SE = sd of the 120 market estimates / sqrt(120) (markets are randomized independently, so
#            this is conservative). Unbiased under the design for any outcome model with kappa = 1.
# Monte Carlo: 1,000 redrawn schedules of the same population (stream 263022).
#
# Writes:
#   vela_switchback.rds  $cells (market, period 1..20, x_min, y_l0d0, y_l0d1, y_l1d0, y_l1d1 =
#                        potential outcomes by (previous, current) assignment, d, d_lag, y_min for the
#                        registered schedule), $beta (market effects), $par
#   res_switchback.rds   $est (naive, washout, lag, ht: list(est, se, lo, hi)), $drop (share,
#                        n_dropped, n_cells), $n, $mc (R, draws)
#   truth26.rds          adds $switchback (tau, kappa, beta_mean, carryover, par)
# Seeds: set.seed(263021) for the population and the registered schedule; set.seed(263022) for the
# Monte Carlo stream.
# Run from this directory after 05:  Rscript 06_switchback_carryover.R   (about two minutes)
# =====================================================================
source("int_fns.R")

SW_PAR <- list(n_markets = 120L, n_periods = 20L, block = 2L, kappa = 1L, base_min = 32, market_sd = 3, period_sd = 1.5,
               week_period_sd = 0.5, direct = -2, direct_sd = 0.5, carryover = -1.2, noise_sd = 1, noise_rho = 0.4, R_mc = 1000L)

ar1 <- function(M, T, sd, rho) {
  u <- matrix(0, M, T); u[, 1] <- rnorm(M, 0, sd)
  for (t in 2:T) u[, t] <- rho * u[, t - 1] + rnorm(M, 0, sd * sqrt(1 - rho^2))
  u
}

sim_switchback_pop <- function(P) {
  M <- P$n_markets; T <- P$n_periods
  alpha <- P$base_min + rnorm(M, 0, P$market_sd); lam <- rnorm(T, 0, P$period_sd)
  beta <- P$direct + rnorm(M, 0, P$direct_sd)
  u <- ar1(M, T, P$noise_sd, P$noise_rho)
  lam_pre <- lam + rnorm(T, 0, P$week_period_sd); u_pre <- ar1(M, T, P$noise_sd, P$noise_rho)
  base <- outer(alpha, rep(1, T)) + outer(rep(1, M), lam) + u
  x <- outer(alpha, rep(1, T)) + outer(rep(1, M), lam_pre) + u_pre
  cells <- data.frame(market = rep(seq_len(M), T), period = rep(seq_len(T), each = M), x_min = as.vector(x),
                      y_l0d0 = as.vector(base), y_l0d1 = as.vector(base + beta),
                      y_l1d0 = as.vector(base + P$carryover), y_l1d1 = as.vector(base + beta + P$carryover))
  list(cells = cells, beta = beta)
}

observe <- function(C, D) {
  M <- nrow(D); T <- ncol(D)
  Dl <- cbind(0, D[, -T, drop = FALSE])                       # period 0 is control
  C$d <- as.vector(D); C$d_lag <- as.vector(Dl)              # cells are ordered market within period
  C$y_min <- as.matrix(C[, c("y_l0d0", "y_l0d1", "y_l1d0", "y_l1d1")])[cbind(seq_len(nrow(C)), 1 + C$d + 2 * C$d_lag)]
  C
}

analyse <- function(C, L) {
  A <- C[C$period >= 2, ]
  keep <- A$d == A$d_lag
  nv <- fe_switchback(A$y_min, A$d, A$market, A$period)
  wo <- fe_switchback(A$y_min[keep], A$d[keep], A$market[keep], A$period[keep])
  lg <- fe_switchback(A$y_min, A$d, A$market, A$period, lag = A$d_lag)
  ht <- ht_switchback(A$y_min - A$x_min, A$d, A$d_lag, sw_pi_same(A$period, L), A$market)
  list(naive = nv[c("est", "se", "lo", "hi")], washout = wo[c("est", "se", "lo", "hi")], lag = lg[c("est", "se", "lo", "hi")],
       ht = ht[c("est", "se", "lo", "hi")], n_dropped = sum(!keep), n_cells = nrow(A))
}

## ---- population and the registered schedule --------------------------------------------------
set.seed(263021)   # block switchback: population, then the registered schedule
P <- SW_PAR
pop <- sim_switchback_pop(P)
D <- draw_schedule(P$n_markets, P$n_periods, P$block)
C <- observe(pop$cells, D)
C2 <- C[C$period >= 2, ]
tau <- mean(C2$y_l1d1 - C2$y_l0d0)
stopifnot(abs(tau - (mean(pop$beta) + P$carryover)) < 1e-12)
reg <- analyse(C, P$block)

## ---- Monte Carlo over redrawn schedules ------------------------------------------------------
set.seed(263022)   # block switchback: Monte Carlo stream (1,000 schedules in sequence)
cols <- c("naive", "naive_se", "washout", "washout_se", "lag", "lag_se", "ht", "ht_se", "drop")
draws <- matrix(NA_real_, P$R_mc, length(cols), dimnames = list(NULL, cols))
for (r in seq_len(P$R_mc)) {
  a <- analyse(observe(pop$cells, draw_schedule(P$n_markets, P$n_periods, P$block)), P$block)
  draws[r, ] <- c(a$naive$est, a$naive$se, a$washout$est, a$washout$se, a$lag$est, a$lag$se, a$ht$est, a$ht$se, a$n_dropped / a$n_cells)
}

## ---- save ------------------------------------------------------------------------------------
saveRDS(list(cells = C, beta = pop$beta, par = P), "vela_switchback.rds")
saveRDS(list(est = reg[c("naive", "washout", "lag", "ht")],
             drop = list(share = reg$n_dropped / reg$n_cells, n_dropped = reg$n_dropped, n_cells = reg$n_cells,
                         expected_share = (sum((2:P$n_periods - 1) %% P$block == 0) / 2) / (P$n_periods - 1)),
             n = list(markets = P$n_markets, periods = P$n_periods, periods_used = P$n_periods - 1L, block = P$block,
                      cells_treated = sum(C2$d), switches = sum(C2$d != C2$d_lag)),
             mc = list(R = P$R_mc, draws = draws)), "res_switchback.rds")
tr <- readRDS("truth26.rds")
tr$switchback <- list(tau = tau, kappa = P$kappa, beta_mean = mean(pop$beta), carryover = P$carryover,
                      mean_y_l0d0 = mean(C2$y_l0d0), par = P)
saveRDS(tr, "truth26.rds")

f3 <- function(v) sprintf("%.3f", v)
cat(sprintf("block switchback: %d markets x %d periods (blocks of %d), carryover %d period | truth %s | dropped %d of %d cells\n",
            P$n_markets, P$n_periods, P$block, P$kappa, f3(tau), reg$n_dropped, reg$n_cells))
for (k in c("naive", "washout", "lag", "ht")) {
  x <- draws[, k]; s <- draws[, paste0(k, "_se")]
  cat(sprintf("  %-8s %s (se %s) [%s, %s] | MC mean %s bias %s (mcse %s) sd %s cover %.3f\n", k, f3(reg[[k]]$est), f3(reg[[k]]$se),
              f3(reg[[k]]$lo), f3(reg[[k]]$hi), f3(mean(x)), f3(mean(x) - tau), f3(sd(x) / sqrt(length(x))), f3(sd(x)),
              mean(abs(x - tau) <= qnorm(0.975) * s)))
}
