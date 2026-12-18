# =====================================================================
# 25_sensitivity_partial_identification / 08_oster_conley.R
# Part 1, Oster's delta on Nova's inherited data (nova_sensitivity.rds, seed 1515, not redrawn).
#   Short regression lm(log_sales ~ adopt): b0, r0; long regression lm(log_sales ~ adopt + x): b1 =
#   0.696, r1. Oster (2019) assumes proportional selection: the unobserved index W2 relates to the
#   treatment delta times as strongly as the observed index W1 = (coefficient) * x, each scaled by its
#   variance (delta sigma_1D / sigma_1^2 = sigma_2D / sigma_2^2), W1 and W2 orthogonal; and a chosen
#   R2max, the R2 of a hypothetical regression that also includes W2 (below 1 when the outcome has
#   noise no variable explains). Both are assumptions; delta and every bias-adjusted coefficient
#   change with R2max, so three choices are registered:
#     r13     1.3 * r1 (capped at 1)
#     oracle  the R2 of lm(log_sales ~ adopt + x + u_management): the true R2max of the simulation,
#             not available outside it
#     one     1
#   For each: delta_bd, the delta that brings the coefficient to 0, by the approximation
#   oster_delta() (from regression-table numbers only) and by Oster's Proposition 3,
#   oster_delta_exact(), which also uses Var(Y), Var(D) and the variance of the residual of D on x;
#   beta_delta1, the approximate bias-adjusted coefficient at delta = 1; delta_truth, the delta that
#   brings the coefficient to the true 0.20 (approximation and exact). Simulation truth: with W1 =
#   0.45 x and W2 = 0.65 u (the lines of 01_dgp.R), the true delta is
#   (0.9 / 0.65) / (0.7 / 0.45) = 0.890 in the DGP (Stein's lemma: Cov(x, D) and Cov(u, D) are 0.7
#   and 0.9 times the same constant), and the sample value is cov(W2, D)/var(W2) over
#   cov(W1, D)/var(W1). Also the R2max at which delta_bd = 1 (approximation).
# Part 2, IV block (new data, stored inside res_oster_conley.rds$iv$data): a randomized call and a
#   direct effect of the instrument. DGP (IV_PAR, draw_iv() below), 8,000 Nova merchants:
#   x, u ~ N(0,1), e ~ N(0, 0.75^2); exactly 4,000 merchants get a call from an account manager who
#   recommends the AI assistant (Z, complete randomization); adoption D = 1{U < plogis(-1.2 + 1.5 Z +
#   0.7 x + 0.9 u)}; Y = 2 + 0.20 D + 0.06 Z + 0.45 x + 0.65 u + e: the call also carries general sales
#   advice worth 0.06 in log sales for every merchant called, adopters or not (beta_Z = 0.06, the
#   exclusion restriction fails). 2SLS of Y on D with instrument Z and x then estimates
#   0.20 + 0.06 / (first stage).
#   Conley, Hansen and Rossi (2012)'s union of confidence intervals: if the direct effect gamma lies
#   in a range G, take for each gamma in G the 2SLS interval for Y - gamma Z and their union
#   (conley_uci()). Ranges: [0, 0.10] (a call can only help; contains the true 0.06),
#   [0, 0.03] (too optimistic: excludes it), [-0.10, 0.10] (symmetric). gamma_bd: the smallest upper
#   end g for which the union over [0, g] reaches 0.
# Monte Carlo of the IV block: R = 1,000 new samples from set.seed(233221): coverage of 0.20 by the
#   2SLS interval and by each union; mean first stage and mean 2SLS (Monte Carlo approximations of
#   the population values). The union in the Monte Carlo is computed from the two end points of
#   each range (equal to the grid union, sens_fns.R; checked on the registered sample).
# Writes:
#   res_oster_conley.rds   $ost: b0, r0, b1, r1, var_y, var_x, tau_x, r_oracle, table (choice, rmax,
#                          delta_bd, delta_bd_exact, beta_delta1, delta_truth, delta_truth_exact),
#                          delta_dgp, delta_sample, rmax_delta1_zero; $iv: data, par, tsls (est, se,
#                          lo, hi, fs_est, fs_se, fs_F), ols, itt, uci (per range: range, lo, hi,
#                          lo_ends, hi_ends, grid), gamma_bd, mc
#   truth23.rds            adds $ost (delta_dgp) and $iv (tau, beta_z, par)
# Seeds: set.seed(233021) for the IV block and set.seed(233221) for its Monte Carlo (new; the
#   chapter's inherited seed is 1515). Part 1 draws no random numbers.
# Run from this directory:  Rscript 08_oster_conley.R   (about 20 seconds)
# =====================================================================
source("sens_fns.R")

## ---- Part 1: Oster on Nova ---------------------------------------------------------------------
N <- readRDS("nova_sensitivity.rds")$data; tr <- readRDS("truth23.rds"); dg <- tr$nova$dgp
fs <- summary(lm(log_sales ~ adopt, N)); fl <- summary(lm(log_sales ~ adopt + x, N)); fo <- summary(lm(log_sales ~ adopt + x + u_management, N))
b0 <- coef(fs)["adopt", 1]; r0 <- fs$r.squared; b1 <- coef(fl)["adopt", 1]; r1 <- fl$r.squared; r_or <- fo$r.squared
var_y <- var(N$log_sales); var_x <- var(N$adopt); tau_x <- var(resid(lm(adopt ~ x, N)))
tau <- tr$nova$tau
rmax <- c(r13 = min(1.3 * r1, 1), oracle = r_or, one = 1)
tab <- data.frame(choice = names(rmax), rmax = unname(rmax),
                  delta_bd = oster_delta(b0, r0, b1, r1, rmax),
                  delta_bd_exact = oster_delta_exact(b0, r0, b1, r1, rmax, var_y, var_x, tau_x, 0),
                  beta_delta1 = oster_beta(b0, r0, b1, r1, rmax, 1),
                  delta_truth = (b1 - tau) * (r1 - r0) / ((b0 - b1) * (rmax - r1)),
                  delta_truth_exact = oster_delta_exact(b0, r0, b1, r1, rmax, var_y, var_x, tau_x, tau))
stopifnot(all(abs(oster_beta(b0, r0, b1, r1, rmax, tab$delta_truth) - tau) < 1e-12))
W1 <- dg$sales_x * N$x; W2 <- dg$sales_u * N$u_management
ost <- list(b0 = b0, r0 = r0, b1 = b1, r1 = r1, var_y = var_y, var_x = var_x, tau_x = tau_x, r_oracle = r_or, table = tab,
            delta_dgp = (dg$adopt_u / dg$sales_u) / (dg$adopt_x / dg$sales_x),
            delta_sample = (cov(W2, N$adopt) / var(W2)) / (cov(W1, N$adopt) / var(W1)),
            rmax_delta1_zero = r1 + (r1 - r0) * b1 / (b0 - b1))

## ---- Part 2: the IV block ----------------------------------------------------------------------
IV_PAR <- list(n = 8000L, tau = 0.20, beta_z = 0.06, mu = 2, a0 = -1.2, pz = 1.5, gx = 0.7, gu = 0.9, bx = 0.45, bu = 0.65, sd_e = 0.75)
draw_iv <- function(n = IV_PAR$n, P = IV_PAR) {
  x <- rnorm(n); u <- rnorm(n); e <- rnorm(n, sd = P$sd_e); ua <- runif(n)
  z <- sample(rep(0:1, each = n / 2))
  d <- as.integer(ua < plogis(P$a0 + P$pz * z + P$gx * x + P$gu * u))
  y <- P$mu + P$tau * d + P$beta_z * z + P$bx * x + P$bu * u + e
  list(x = x, u = u, z = z, d = d, y = y)
}
RANGES <- list(`010` = c(0, 0.10), `003` = c(0, 0.03), sym010 = c(-0.10, 0.10))   # names used in the registry keys

set.seed(233021)  # IV block
V <- draw_iv()
fit <- tsls(V$y, V$d, V$z, cbind(1, V$x))
o <- ols(V$y, cbind(1, V$d, V$x)); itt <- ols(V$y, cbind(1, V$z, V$x))
uci <- lapply(RANGES, function(g) {
  u <- conley_uci(fit, g)
  e1 <- tsls(V$y - g[1] * V$z, V$d, V$z, cbind(1, V$x)); e2 <- tsls(V$y - g[2] * V$z, V$d, V$z, cbind(1, V$x))
  list(range = g, lo = u[["lo"]], hi = u[["hi"]], lo_ends = min(e1$lo, e2$lo), hi_ends = max(e1$hi, e2$hi), grid = attr(u, "grid"))
})
lower_at <- function(g) tsls(V$y - g * V$z, V$d, V$z, cbind(1, V$x))$lo
gamma_bd <- if (fit$lo <= 0) 0 else uniroot(lower_at, c(0, 1), tol = 1e-12)$root

## ---- Monte Carlo of the IV block --------------------------------------------------------------
R <- 1000L
set.seed(233221)  # Monte Carlo of the IV block
t0 <- proc.time()[["elapsed"]]
inside <- function(lo, hi, v) as.numeric(lo <= v && v <= hi)
draws <- t(vapply(seq_len(R), function(r) {
  G <- draw_iv(); f <- tsls(G$y, G$d, G$z, cbind(1, G$x))
  cov_u <- vapply(RANGES, function(g) {
    e1 <- tsls(G$y - g[1] * G$z, G$d, G$z, cbind(1, G$x)); e2 <- tsls(G$y - g[2] * G$z, G$d, G$z, cbind(1, G$x))
    inside(min(e1$lo, e2$lo), max(e1$hi, e2$hi), IV_PAR$tau)
  }, numeric(1))
  c(tsls_est = f$est, fs_est = f$fs_est, tsls_cover = inside(f$lo, f$hi, IV_PAR$tau), cov_u)
}, numeric(3 + length(RANGES))))
colnames(draws) <- c("tsls_est", "fs_est", "tsls_cover", paste0("uci_", names(RANGES), "_cover"))
secs <- proc.time()[["elapsed"]] - t0
mc <- list(R = R, seed = 233221, seconds = secs)
for (k in colnames(draws)) {
  v <- draws[, k]
  if (grepl("_cover$", k)) { mc[[k]] <- mean(v); mc[[paste0(k, "_mcse")]] <- sqrt(mean(v) * (1 - mean(v)) / R) }
  else { mc[[paste0(k, "_mean")]] <- mean(v); mc[[paste0(k, "_mean_mcse")]] <- sd(v) / sqrt(R) }
}

iv <- list(data = data.frame(merchant_id = sprintf("C%04d", seq_along(V$x)), x = V$x, called = V$z, adopt = V$d, log_sales = V$y,
                             u_management = V$u),
           par = IV_PAR, seed = 233021,
           tsls = list(est = fit$est, se = fit$se, lo = fit$lo, hi = fit$hi, fs_est = fit$fs_est, fs_se = fit$fs_se, fs_F = fit$fs_F),
           ols = list(est = unname(o$coef[2]), se = unname(o$se[2])), itt = list(est = unname(itt$coef[2]), se = unname(itt$se[2])),
           uci = uci, gamma_bd = gamma_bd, mc = mc, draws = draws)
saveRDS(list(ost = ost, iv = iv), "res_oster_conley.rds")
tr$ost <- list(delta_dgp = ost$delta_dgp); tr$iv <- list(tau = IV_PAR$tau, beta_z = IV_PAR$beta_z, par = IV_PAR)
saveRDS(tr, "truth23.rds")

cat(sprintf("08 Oster: short %.3f (R2 %.4f), long %.3f (R2 %.4f), oracle R2 %.4f; true delta %.3f (DGP), %.3f (sample)\n", b0, r0, b1, r1, r_or,
            ost$delta_dgp, ost$delta_sample))
for (i in seq_len(nrow(tab))) cat(sprintf("    R2max %-6s %.4f: delta_bd %.3f (exact %.3f) | beta at delta 1 %.3f | delta to reach 0.20 %.3f (exact %.3f)\n",
                                          tab$choice[i], tab$rmax[i], tab$delta_bd[i], tab$delta_bd_exact[i], tab$beta_delta1[i], tab$delta_truth[i], tab$delta_truth_exact[i]))
cat(sprintf("08 IV: first stage %.3f (F %.0f) | OLS %.3f | 2SLS %.3f [%.3f, %.3f] | truth %.2f, beta_Z %.2f\n", fit$fs_est, fit$fs_F, o$coef[2], fit$est, fit$lo, fit$hi,
            IV_PAR$tau, IV_PAR$beta_z))
for (k in names(uci)) cat(sprintf("    union over [%.2f, %.2f]: [%.3f, %.3f]\n", uci[[k]]$range[1], uci[[k]]$range[2], uci[[k]]$lo, uci[[k]]$hi))
cat(sprintf("    gamma_bd %.4f | MC (R = %d, %.0f s): 2SLS covers %.3f; unions cover %s; mean first stage %.4f, mean 2SLS %.4f\n", gamma_bd, R, secs,
            mc$tsls_cover, paste(sprintf("%.3f", unlist(mc[grep("^uci_.*_cover$", names(mc))])), collapse = " / "), mc$fs_est_mean, mc$tsls_est_mean))
