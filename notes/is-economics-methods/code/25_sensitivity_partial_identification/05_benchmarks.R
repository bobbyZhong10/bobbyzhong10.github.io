# =====================================================================
# 25_sensitivity_partial_identification / 05_benchmarks.R
# Bounds on the omitted confounder benchmarked against the strongest observed covariate of Nova
# (the inherited regression lm(log_sales ~ adopt + x), nova_sensitivity.rds; x is Nova's only
# observed covariate, baseline performance, so it is also the strongest).
#   Benchmark bound k x: a confounder Z, orthogonal to x, that explains k times as much of the
#   treatment's variation as x does (kd = k) and k times as much of the outcome's (ky = k); its
#   implied partial R2 pair, the adjusted estimate (moved towards zero by the bias), its standard
#   error, t and 95% interval: sensemakr 0.1.6 (sensemakr(..., benchmark_covariates = "x",
#   kd = 1:3)) and the hand formulas of sens_fns.R (bench_r2, bias_bound, adj_se), compared.
#   A benchmark is not an upper bound: nothing in the data says the omitted confounder is weaker
#   than x. The simulation's U shows this: the multipliers U actually has relative to x are
#   computed and the bound at those multipliers is reported beside the oracle estimate. The bound
#   is for a confounder uncorrelated with x, so both multipliers use U_perp, the part of U that x
#   does not explain linearly (the residual of U on x): kd_true = R2(D ~ U_perp) / R2(D ~ x),
#   ky_true = partial R2(Y ~ U_perp | D) / partial R2(Y ~ x | D), the definitions with no other
#   covariate.
#   Extreme scenario: if the confounder explained all (R2_{Y~Z|D,X} = 1), 75% or 50% of the outcome's
#   residual variance, how much of the treatment would it need to explain to bring the estimate to
#   zero: R2_{D~Z|X} = f^2 / (R2_{Y~Z|D,X} + f^2), f^2 = t^2 / df; at R2_{Y~Z|D,X} = 1 this is the
#   partial R2 of the treatment with the outcome. Curves of the adjusted estimate for the figure.
#   Contour grid of the adjusted estimate over the two partial R2 values, for the figure.
# Writes:
#   res_benchmarks.rds   $r2dxj, $r2yxj (x's partial R2 with treatment and outcome), $bounds (kd, ky,
#                        r2dz, r2yz, adj_est, adj_se, adj_t, adj_lo, adj_hi: sensemakr), $hand (same
#                        by hand), $max_abs_diff, $truek (kd, ky, r2dz, r2yz, adj_est, adj_se, adj_lo,
#                        adj_hi, sensemakr's adj_est), $extreme (r2yz, r2dz_cross, curve), $contour
#   truth23.rds          adds $nova$kd_true and $nova$ky_true
# Seeds: none.  Run from this directory after 04:  Rscript 05_benchmarks.R
# =====================================================================
source("sens_fns.R")
suppressPackageStartupMessages(library(sensemakr))

dat <- readRDS("nova_sensitivity.rds")$data; S <- readRDS("res_sensemakr.rds"); tr <- readRDS("truth23.rds")
fit <- lm(log_sales ~ adopt + x, dat)
est <- S$est; se <- S$se; df <- S$df

## ---- 1x, 2x, 3x x: sensemakr and by hand --------------------------------------------------------
sm <- sensemakr(model = fit, treatment = "adopt", benchmark_covariates = "x", kd = 1:3, ky = 1:3, alpha = 0.05)
b <- sm$bounds
stopifnot(nrow(b) == 3L)
bounds <- data.frame(kd = 1:3, ky = 1:3, r2dz = b$r2dz.x, r2yz = b$r2yz.dx, adj_est = b$adjusted_estimate,
                     adj_se = b$adjusted_se, adj_t = b$adjusted_t, adj_lo = b$adjusted_lower_CI, adj_hi = b$adjusted_upper_CI)
r2yxj <- partial_r2(coef(summary(fit))["x", "t value"], df)
fit_dx <- lm(adopt ~ x, dat)
r2dxj <- partial_r2(coef(summary(fit_dx))["x", "t value"], fit_dx$df.residual)
crit <- qt(0.975, df)
bound_at <- function(kd, ky) {
  br <- bench_r2(r2dxj, r2yxj, kd, ky)
  a <- sign(est) * (abs(est) - bias_bound(br$r2yz, br$r2dz, se, df)); s <- adj_se(br$r2yz, br$r2dz, se, df)
  data.frame(kd = kd, ky = ky, r2dz = br$r2dz, r2yz = br$r2yz, adj_est = a, adj_se = s, adj_t = a / s, adj_lo = a - crit * s, adj_hi = a + crit * s)
}
hand <- do.call(rbind, lapply(1:3, function(k) bound_at(k, k)))
max_abs_diff <- max(abs(as.matrix(hand[, -(1:2)]) - as.matrix(bounds[, -(1:2)])))

## ---- the simulation's U relative to x ---------------------------------------------------------
pr2 <- function(m, v) partial_r2(coef(summary(m))[v, "t value"], m$df.residual)
u_perp <- resid(lm(u_management ~ x, dat))          # the part of U that x does not explain linearly
kd_true <- summary(lm(adopt ~ u_perp, dat))$r.squared / summary(fit_dx)$r.squared
ky_true <- pr2(lm(log_sales ~ adopt + u_perp, dat), "u_perp") / pr2(lm(log_sales ~ adopt + x, dat), "x")
tk <- bound_at(kd_true, ky_true)
smk <- sensemakr(model = fit, treatment = "adopt", benchmark_covariates = "x", kd = kd_true, ky = ky_true, alpha = 0.05)
truek <- c(as.list(tk), list(adj_est_sensemakr = smk$bounds$adjusted_estimate))

## ---- extreme scenario -----------------------------------------------------------------------------
f2 <- S$t^2 / df
r2yz_x <- c(1, 0.75, 0.5)
r2dz_cross <- f2 / (r2yz_x + f2)
r2d_grid <- seq(0, 0.5, by = 0.0025)
curve <- data.frame(r2dz = r2d_grid, sapply(r2yz_x, function(ry) est - bias_bound(ry, r2d_grid, se, df)))
names(curve)[-1] <- paste0("adj_r2yz_", c("100", "075", "050"))

## ---- contour grid ---------------------------------------------------------------------------------
pts_d <- c(bounds$r2dz, tr$nova$r2dz, S$rv); pts_y <- c(bounds$r2yz, tr$nova$r2yz, S$rv)
xmax <- ceiling(max(0.4, 1.15 * max(pts_d)) * 20) / 20; ymax <- ceiling(max(0.4, 1.15 * max(pts_y)) * 20) / 20
gx <- seq(0, xmax, length.out = 121); gy <- seq(0, ymax, length.out = 121)
z <- outer(gx, gy, function(rd, ry) est - bias_bound(ry, rd, se, df))

res <- list(r2dxj = r2dxj, r2yxj = r2yxj, bounds = bounds, hand = hand, max_abs_diff = max_abs_diff, truek = truek,
            extreme = list(r2yz = r2yz_x, r2dz_cross = r2dz_cross, curve = curve),
            contour = list(r2dz = gx, r2yz = gy, adj = z))
saveRDS(res, "res_benchmarks.rds")
tr$nova$kd_true <- kd_true; tr$nova$ky_true <- ky_true
saveRDS(tr, "truth23.rds")

cat(sprintf("05_benchmarks: x has R2_D~x %.4f, R2_Y~x|D %.4f | max |sensemakr - hand| %.1e\n", r2dxj, r2yxj, max_abs_diff))
for (i in 1:3) cat(sprintf("    %dx x: R2_D~Z|X %.4f R2_Y~Z|D,X %.4f -> adjusted %.3f (se %.3f) [%.3f, %.3f]\n", i, bounds$r2dz[i], bounds$r2yz[i],
                           bounds$adj_est[i], bounds$adj_se[i], bounds$adj_lo[i], bounds$adj_hi[i]))
cat(sprintf("    U (the part x does not explain) is kd %.2f, ky %.2f times x -> bound %.3f [%.3f, %.3f] (oracle %.3f) | extreme: R2_D~Z|X to reach zero %.4f / %.4f / %.4f\n",
            kd_true, ky_true, tk$adj_est, tk$adj_lo, tk$adj_hi, readRDS("res_sensemakr.rds")$true$oracle_est, r2dz_cross[1], r2dz_cross[2], r2dz_cross[3]))
