# =====================================================================
# 25_sensitivity_partial_identification / 05_benchmarks.R
# Bounds on the omitted confounder benchmarked against the strongest observed covariate of Nova
# (the regression lm(log_sales ~ adopt + x), nova_sensitivity.rds; x is Nova's only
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
#   Sampling error of the benchmark: sensemakr's interval takes the partial R2 pair at k x as known,
#   but the pair is computed from x's two partial R2 values, which are estimated from the same 8,000
#   merchants. boot_bench() draws the merchants again with replacement, recomputes the regression, x's
#   two partial R2 values and the adjusted estimates at 1x, 2x and 3x in every draw, and returns the
#   standard deviations over the draws and the 95% percentile intervals. The adjusted estimates are a
#   function of the sums of products of (1, D, x, Y), so a draw enters through these sums, each
#   merchant weighted by the number of times it is drawn (adj_from_sums()); the same formulas on the
#   original sample and on one draw refitted with lm() are compared.
#   Extreme scenario: if the confounder explained all (R2_{Y~Z|D,X} = 1), 75% or 50% of the outcome's
#   residual variance, how much of the treatment would it need to explain to bring the estimate to
#   zero: R2_{D~Z|X} = f^2 / (R2_{Y~Z|D,X} + f^2), f^2 = t^2 / df; at R2_{Y~Z|D,X} = 1 this is the
#   partial R2 of the treatment with the outcome. Curves of the adjusted estimate for the figure.
#   Contour grid of the adjusted estimate over the two partial R2 values, for the figure.
# Writes:
#   res_benchmarks.rds   $r2dxj, $r2yxj (x's partial R2 with treatment and outcome), $bounds (kd, ky,
#                        r2dz, r2yz, adj_est, adj_se, adj_t, adj_lo, adj_hi: sensemakr), $hand (same
#                        by hand), $max_abs_diff, $truek (kd, ky, r2dz, r2yz, adj_est, adj_se, adj_lo,
#                        adj_hi, sensemakr's adj_est), $extreme (r2yz, r2dz_cross, curve), $contour,
#                        $boot (seed, B, table: k, se, lo, hi; diff_sample, diff_refit: the two
#                        comparisons of adj_from_sums())
#   truth.rds            adds $nova$kd_true and $nova$ky_true
# Seeds: 233301 for the bootstrap (100,000 draws, about 15 seconds); nothing else is random.
# Run from this directory after 04:  Rscript 05_benchmarks.R
# =====================================================================
source("sens_fns.R")
suppressPackageStartupMessages(library(sensemakr))

dat <- readRDS("nova_sensitivity.rds")$data; S <- readRDS("res_sensemakr.rds"); tr <- readRDS("truth.rds")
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

## ---- sampling error of the benchmark: bootstrap of the merchants --------------------------------
n <- nrow(dat); V <- cbind(one = 1, D = dat$adopt, x = dat$x, Y = dat$log_sales)
pr <- c("D.D", "x.x", "Y.Y", "D.x", "D.Y", "x.Y", "one.D", "one.x", "one.Y")
PR <- vapply(strsplit(pr, ".", fixed = TRUE), function(p) V[, p[1]] * V[, p[2]], numeric(n)); colnames(PR) <- pr
adj_from_sums <- function(S, ks = 1:3) {               # S: one row per sample of size n, sums of the columns of PR
  cv <- function(a, b) S[, paste0(a, ".", b)] / n - S[, paste0("one.", a)] * S[, paste0("one.", b)] / n^2
  sDD <- cv("D", "D"); sxx <- cv("x", "x"); sYY <- cv("Y", "Y"); sDx <- cv("D", "x"); sDY <- cv("D", "Y"); sxY <- cv("x", "Y")
  det <- sDD * sxx - sDx^2
  bD <- (sxx * sDY - sDx * sxY) / det; bx <- (sDD * sxY - sDx * sDY) / det      # lm(log_sales ~ adopt + x)
  s2 <- (sYY - bD * sDY - bx * sxY) / df
  seD <- sqrt(s2 * sxx / det); r2y <- partial_r2(bx / sqrt(s2 * sDD / det), df); r2d <- sDx^2 / (sDD * sxx)
  vapply(ks, function(k) { br <- bench_r2(r2d, r2y, k, k); sign(bD) * (abs(bD) - bias_bound(br$r2yz, br$r2dz, seD, df)) }, numeric(nrow(S)))
}
draw_counts <- function(m) vapply(seq_len(m), function(i) tabulate(sample.int(n, n, replace = TRUE), n), integer(n))
boot_bench <- function(seed, B, chunk = 500L) {
  set.seed(seed)
  a <- do.call(rbind, lapply(seq_len(B / chunk), function(i) adj_from_sums(crossprod(draw_counts(chunk), PR))))
  data.frame(k = 1:3, se = apply(a, 2, sd), lo = apply(a, 2, quantile, 0.025, names = FALSE), hi = apply(a, 2, quantile, 0.975, names = FALSE))
}
BOOT_SEED <- 233301; BOOT_B <- 100000L
boot <- list(seed = BOOT_SEED, B = BOOT_B, table = boot_bench(BOOT_SEED, BOOT_B))
boot$diff_sample <- max(abs(vapply(1:3, function(k) adj_from_sums(t(colSums(PR)), k), numeric(1)) - bounds$adj_est))
set.seed(BOOT_SEED); w1 <- draw_counts(1); d1 <- dat[rep(seq_len(n), w1), ]     # the first draw, refitted with lm()
c1 <- coef(summary(lm(log_sales ~ adopt + x, d1)))
refit <- vapply(1:3, function(k) {
  br <- bench_r2(summary(lm(adopt ~ x, d1))$r.squared, partial_r2(c1["x", "t value"], df), k, k)
  c1["adopt", "Estimate"] - bias_bound(br$r2yz, br$r2dz, c1["adopt", "Std. Error"], df)
}, numeric(1))
boot$diff_refit <- max(abs(vapply(1:3, function(k) adj_from_sums(crossprod(w1, PR), k), numeric(1)) - refit))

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
            contour = list(r2dz = gx, r2yz = gy, adj = z), boot = boot)
saveRDS(res, "res_benchmarks.rds")
tr$nova$kd_true <- kd_true; tr$nova$ky_true <- ky_true
saveRDS(tr, "truth.rds")

cat(sprintf("05_benchmarks: x has R2_D~x %.4f, R2_Y~x|D %.4f | max |sensemakr - hand| %.1e\n", r2dxj, r2yxj, max_abs_diff))
for (i in 1:3) cat(sprintf("    %dx x: R2_D~Z|X %.4f R2_Y~Z|D,X %.4f -> adjusted %.3f (se %.3f) [%.3f, %.3f]\n", i, bounds$r2dz[i], bounds$r2yz[i],
                           bounds$adj_est[i], bounds$adj_se[i], bounds$adj_lo[i], bounds$adj_hi[i]))
cat(sprintf("    bootstrap of the merchants (%d draws, seed %d): max |sums - sensemakr| %.1e, max |sums - lm refit| %.1e\n", boot$B, boot$seed, boot$diff_sample, boot$diff_refit))
for (i in 1:3) cat(sprintf("    %dx x: se %.4f, 95%% percentile interval [%.4f, %.4f]\n", i, boot$table$se[i], boot$table$lo[i], boot$table$hi[i]))
cat(sprintf("    U (the part x does not explain) is kd %.2f, ky %.2f times x -> bound %.3f [%.3f, %.3f] (oracle %.3f) | extreme: R2_D~Z|X to reach zero %.4f / %.4f / %.4f\n",
            kd_true, ky_true, tk$adj_est, tk$adj_lo, tk$adj_hi, readRDS("res_sensemakr.rds")$true$oracle_est, r2dz_cross[1], r2dz_cross[2], r2dz_cross[3]))
