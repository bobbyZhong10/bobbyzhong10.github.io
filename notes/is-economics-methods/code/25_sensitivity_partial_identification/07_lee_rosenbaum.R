# =====================================================================
# 25_sensitivity_partial_identification / 07_lee_rosenbaum.R
# Part 1, attrition block L (its own data, nova_attrition.rds): Lee bounds and Manski bounds when a
# randomized rollout loses outcomes selectively. Notation of chapter 18, 3.8: R_i(d) = 1 if merchant
# i's outcome would be recorded under treatment status d; R_i = R_i(D_i); q_d = P(R_i = 1 | D_i = d).
# DGP (ATT_PAR, draw_att() below), 8,000 Nova merchants, exactly 4,000 given the AI assistant at
# random (complete randomization):
#   x, u ~ U(-sqrt(3), sqrt(3)) (sd 1; baseline performance observed, management capability not),
#   e ~ U(-1.3, 1.3), w ~ N(0, 1)
#   Y_i(0) = 2 + 0.45 x + 0.65 u + e,   Y_i(1) = Y_i(0) + 0.20 (next quarter's log sales; the same
#   effect for every merchant, so the effect for the always-recorded merchants and the average effect
#   are both 0.20)
#   retention: latent nu_i = -u_i + w_i; R_i(d) = 1{nu_i <= c_d} with c_0 = 0.75 < c_1 = 1.60.
#   Monotone selection holds BY CONSTRUCTION: the same nu_i is compared with a higher threshold under
#   treatment, so R_i(1) >= R_i(0) for every merchant (the assistant keeps some struggling stores
#   open and closes none). Lee bounds rest on this; the data carry R0 and R1, and the tests check it.
#   Selection is on u, which also raises sales, so the merchants kept only by the treatment are
#   weaker on average: the complete-case comparison is biased downward.
#   q_d exactly: (2 sqrt(3))^-1 times the integral of Phi(c_d + u) over [-sqrt(3), sqrt(3)].
#   The support of Y is [2 - 1.1 sqrt(3) - 1.3, 2.2 + 1.1 sqrt(3) + 1.3]; Manski's bounds use it as the
#   known range of the outcome.
# Estimates: complete-case difference (OLS on the recorded, classical se, t interval); lee_bounds()
#   and manski_bounds() (sens_fns.R); bootstrap standard errors of the two Lee bounds (1,000 resamples
#   within each arm, arm sizes fixed as in the design), the Imbens-Manski interval for the effect and
#   the wider interval [lo - 1.96 se_lo, hi + 1.96 se_hi] for the identified set. Seed
#   dependence: the bootstrap runs with seed 233101 (the results the chapter prints) and again with
#   233102, 233103, 233104 on the same data (numbers.json holds the ranges over the four seeds).
# Monte Carlo: R = 1,000 new samples from set.seed(233211): coverage of 0.20 by the complete-case
#   interval, the Lee bounds and the Manski bounds; how often Lee is narrower; mean bounds (the
#   population identified sets up to Monte Carlo error).
#
# Part 2, Rosenbaum bounds on the Nova data of 01_dgp.R (nova_sensitivity.rds, seed 1515):
#   adopters matched 1:1 to non-adopters on baseline performance x (pair_match(): greedy nearest
#   neighbour without replacement, adopters in decreasing x, caliper 0.1 sd of x; unmatched adopters
#   dropped). Sign test on the within-pair differences in log sales. Rosenbaum's model: within a
#   pair, the two merchants' odds of adopting may differ by at most a factor Gamma because of u; Gamma
#   bounds the within-pair odds of treatment and says nothing directly about the size of the bias
#   in the outcome. rosenbaum_p() gives the upper bound of the one-sided p-value at Gamma;
#   gamma_star() the breakdown Gamma_bd at alpha = 0.05, for no effect and for the true 0.20 (test
#   applied to the differences minus 0.20).
#   Simulation truth: Nova's adoption odds are exp(0.7 x + 0.9 u); for a matched pair the u part of
#   the odds ratio is exp(0.9 |u_t - u_c|): its quantiles over the pairs and the share above
#   Gamma_bd (U is normal, so no finite Gamma holds for every pair). Observed benchmark: the odds
#   ratio for one standard deviation of x from a logit of adoption on x.
# Writes:
#   nova_attrition.rds     $data (merchant_id, x, treat, retained, log_sales (NA if not recorded),
#                          and the simulation's R0, R1, log_sales_latent (Y_i(D_i) for all),
#                          u_management), $par, $seed, $support (ymin, ymax)
#   res_lee_rosenbaum.rds  $att: n, n per arm, n recorded, q0, q1, p_trim, cc (est, se, lo, hi),
#                          lee (c(lo, hi)), manski (c(lo, hi)), manski_arms, boot (by seed), im,
#                          set_ci, im_c, full_diff (the difference in means had no outcome been
#                          lost: the experiment's estimate without attrition; the sample effect is
#                          exactly 0.20 for every merchant), mc (R, seed, rates, means and the sd of the two bounds,
#                          each with its Monte Carlo se; sd's se is sd / sqrt(2 (R - 1))); $ros: caliper, pairs
#                          (t, c, x_t, x_c, diff, u_t, u_c), counts, mean_diff, mean_diff_se,
#                          p_g1_log10, log10 p at Gamma 1.5, 2, 2.5, gamma_bd_0, gamma_bd_truth,
#                          p_curve, pair odds-ratio quantiles, bench (logit coefficient, odds ratio)
#   truth.rds              adds $att (tau, par, q0, q1, p_trim, ymin, ymax) and $ros (or_u_1sd)
# Seeds: set.seed(233011) for block L; bootstrap 233101 (and 233102-233104 for the seed ranges); Monte Carlo
#   233211 (the Nova data of 01_dgp.R use seed 1515). Part 2 draws no random numbers.
# Run from this directory:  Rscript 07_lee_rosenbaum.R   (about 30 seconds)
# =====================================================================
source("sens_fns.R")

ATT_PAR <- list(n = 8000L, tau = 0.20, mu = 2, bx = 0.45, bu = 0.65, a = 1.3, bnu = 1.0, c0 = 0.75, c1 = 1.60)
r3 <- sqrt(3)
ymin <- ATT_PAR$mu - (ATT_PAR$bx + ATT_PAR$bu) * r3 - ATT_PAR$a
ymax <- ATT_PAR$mu + ATT_PAR$tau + (ATT_PAR$bx + ATT_PAR$bu) * r3 + ATT_PAR$a

draw_att <- function(n = ATT_PAR$n, P = ATT_PAR) {
  x <- runif(n, -r3, r3); u <- runif(n, -r3, r3); e <- runif(n, -P$a, P$a); w <- rnorm(n)
  treat <- sample(rep(0:1, each = n / 2))
  y0 <- P$mu + P$bx * x + P$bu * u + e
  nu <- -P$bnu * u + w
  R0 <- as.integer(nu <= P$c0); R1 <- as.integer(nu <= P$c1)
  retained <- ifelse(treat == 1, R1, R0); ylat <- y0 + P$tau * treat
  list(x = x, u = u, treat = treat, R0 = R0, R1 = R1, retained = retained, ylat = ylat,
       y = ifelse(retained == 1, ylat, NA_real_))
}
cc_fit <- function(A) {
  k <- A$retained == 1; o <- ols(A$y[k], cbind(1, A$treat[k])); ci <- o$coef[2] + c(-1, 1) * qt(0.975, sum(k) - 2) * o$se[2]
  list(est = unname(o$coef[2]), se = unname(o$se[2]), lo = ci[1], hi = ci[2])
}

## ---- block L: one sample ---------------------------------------------------------------------
set.seed(233011)  # block L
A <- draw_att()
saveRDS(list(data = data.frame(merchant_id = sprintf("L%04d", seq_along(A$x)), x = A$x, treat = A$treat, retained = A$retained,
                               log_sales = A$y, R0 = A$R0, R1 = A$R1, log_sales_latent = A$ylat, u_management = A$u),
             par = ATT_PAR, seed = 233011, support = c(ymin = ymin, ymax = ymax)), "nova_attrition.rds")
cc <- cc_fit(A)
lee <- lee_bounds(A$y, A$treat, A$retained)
man <- manski_bounds(A$y, A$treat, A$retained, ymin, ymax)

# bootstrap within arms (the seed of the printed results and three more on the same data)
boot_lee <- function(seed, B = 1000L) {
  set.seed(seed)
  i1 <- which(A$treat == 1); i0 <- which(A$treat == 0)
  bb <- t(vapply(seq_len(B), function(b) {
    ii <- c(i1[sample.int(length(i1), replace = TRUE)], i0[sample.int(length(i0), replace = TRUE)])
    as.numeric(lee_bounds(A$y[ii], A$treat[ii], A$retained[ii]))
  }, numeric(2)))
  se <- apply(bb, 2, sd); im <- im_ci(lee[["lo"]], lee[["hi"]], se[1], se[2])
  z <- qnorm(0.975)
  list(seed = seed, B = B, se_lo = se[[1]], se_hi = se[[2]], im = c(lo = im[["lo"]], hi = im[["hi"]]), im_c = attr(im, "c"),
       set_ci = c(lo = lee[["lo"]] - z * se[[1]], hi = lee[["hi"]] + z * se[[2]]))
}
boots <- lapply(c(233101, 233102, 233103, 233104), boot_lee)
bm <- boots[[1]]

## ---- Monte Carlo -----------------------------------------------------------------------------
R <- 1000L
set.seed(233211)  # Monte Carlo of block L
t0 <- proc.time()[["elapsed"]]
draws <- t(vapply(seq_len(R), function(r) {
  G <- draw_att(); c1 <- cc_fit(G); l <- lee_bounds(G$y, G$treat, G$retained); m <- manski_bounds(G$y, G$treat, G$retained, ymin, ymax)
  c(cc_est = c1$est, cc_cover = as.numeric(c1$lo <= ATT_PAR$tau && ATT_PAR$tau <= c1$hi),
    lee_lo = l[["lo"]], lee_hi = l[["hi"]], man_lo = m[["lo"]], man_hi = m[["hi"]],
    lee_cover = as.numeric(l[["lo"]] <= ATT_PAR$tau && ATT_PAR$tau <= l[["hi"]]),
    man_cover = as.numeric(m[["lo"]] <= ATT_PAR$tau && ATT_PAR$tau <= m[["hi"]]),
    lee_narrower = as.numeric(diff(l) < diff(m)), q0 = attr(l, "q0"), q1 = attr(l, "q1"))
}, numeric(11)))
secs <- proc.time()[["elapsed"]] - t0
pr <- function(v) c(mean(v), sqrt(mean(v) * (1 - mean(v)) / length(v)))
mn <- function(v) c(mean(v), sd(v) / sqrt(length(v)))
mc <- list(R = R, seed = 233211, seconds = secs)
for (k in c("cc_cover", "lee_cover", "man_cover", "lee_narrower")) { p <- pr(draws[, k]); mc[[sub("man_", "manski_", k)]] <- p[1]; mc[[paste0(sub("man_", "manski_", k), "_mcse")]] <- p[2] }
for (k in c("cc_est", "lee_lo", "lee_hi", "man_lo", "man_hi")) { m <- mn(draws[, k]); kk <- paste0(sub("man_", "manski_", k), "_mean"); mc[[kk]] <- m[1]; mc[[paste0(kk, "_mcse")]] <- m[2] }
m <- mn(draws[, "lee_hi"] - draws[, "lee_lo"]); mc$lee_width_mean <- m[1]; mc$lee_width_mean_mcse <- m[2]
m <- mn(draws[, "man_hi"] - draws[, "man_lo"]); mc$manski_width_mean <- m[1]; mc$manski_width_mean_mcse <- m[2]
for (k in c("lee_lo", "lee_hi")) { s_ <- sd(draws[, k]); mc[[paste0(k, "_sd")]] <- s_; mc[[paste0(k, "_sd_mcse")]] <- s_ / sqrt(2 * (R - 1)) }

q_exact <- vapply(c(ATT_PAR$c0, ATT_PAR$c1), function(cc_) integrate(function(u) pnorm(cc_ + ATT_PAR$bnu * u) / (2 * r3), -r3, r3, rel.tol = 1e-12)$value, numeric(1))

att <- list(n = length(A$x), n_arm = c(t = sum(A$treat == 1), c = sum(A$treat == 0)),
            n_rec = c(t = sum(A$retained[A$treat == 1]), c = sum(A$retained[A$treat == 0])),
            q0 = attr(lee, "q0"), q1 = attr(lee, "q1"), p_trim = attr(lee, "p_trim"), trimmed = attr(lee, "trimmed"),
            cc = cc, lee = c(lo = lee[["lo"]], hi = lee[["hi"]]), manski = c(lo = man[["lo"]], hi = man[["hi"]]),
            manski_arms = attr(man, "arms"), boot = boots, im = bm$im, im_c = bm$im_c, set_ci = bm$set_ci,
            se_lo = bm$se_lo, se_hi = bm$se_hi, full_diff = mean(A$ylat[A$treat == 1]) - mean(A$ylat[A$treat == 0]),
            mc = mc, draws = draws)

## ---- Part 2: Rosenbaum bounds on Nova's matched pairs -------------------------------------------
N <- readRDS("nova_sensitivity.rds")$data; tr <- readRDS("truth.rds"); dg <- tr$nova$dgp
caliper <- 0.1 * sd(N$x)
pm <- pair_match(N$x, N$adopt, caliper)
pairs <- data.frame(t = pm$t, c = pm$c, x_t = N$x[pm$t], x_c = N$x[pm$c], diff = N$log_sales[pm$t] - N$log_sales[pm$c],
                    u_t = N$u_management[pm$t], u_c = N$u_management[pm$c])
tau <- tr$nova$tau
g_grid <- seq(1, 4, by = 0.01)
p_curve <- data.frame(gamma = g_grid, log10p_0 = log10(rosenbaum_p(pairs$diff, g_grid)), log10p_truth = log10(rosenbaum_p(pairs$diff - tau, g_grid)))
or_u <- exp(dg$adopt_u * abs(pairs$u_t - pairs$u_c))
gbd0 <- gamma_star(pairs$diff, 0.05); gbdt <- gamma_star(pairs$diff - tau, 0.05)
lg <- glm(adopt ~ x, family = binomial, data = N)
ros <- list(caliper = caliper, pairs = pairs, n_adopters = sum(N$adopt == 1), n_pairs = nrow(pairs),
            n_unmatched = sum(N$adopt == 1) - nrow(pairs), n_pos = sum(pairs$diff > 0), share_pos = mean(pairs$diff > 0),
            n_pos_truth = sum(pairs$diff - tau > 0), share_pos_truth = mean(pairs$diff - tau > 0),
            mean_diff = mean(pairs$diff), mean_diff_se = sd(pairs$diff) / sqrt(nrow(pairs)),
            max_abs_dx = max(abs(pairs$x_t - pairs$x_c)),
            p_g1_log10 = log10(rosenbaum_p(pairs$diff, 1)), p_g1_truth_log10 = log10(rosenbaum_p(pairs$diff - tau, 1)),
            log10p_0 = setNames(log10(rosenbaum_p(pairs$diff, c(1.5, 2, 2.5))), c("g150", "g200", "g250")),
            gamma_bd_0 = gbd0, gamma_bd_truth = gbdt, p_curve = p_curve,
            or_u_q = setNames(quantile(or_u, c(0.5, 0.75, 0.9), names = FALSE), c("q50", "q75", "q90")),
            or_u_share_above_bd0 = mean(or_u > gbd0), or_u_share_above_bdtruth = mean(or_u > gbdt),
            bench = list(logit_x = unname(coef(lg)["x"]), logit_x_se = sqrt(vcov(lg)["x", "x"]), sd_x = sd(N$x),
                         or_x_1sd = exp(unname(coef(lg)["x"]) * sd(N$x))))

saveRDS(list(att = att, ros = ros), "res_lee_rosenbaum.rds")
tr$att <- list(tau = ATT_PAR$tau, par = ATT_PAR, q0 = q_exact[1], q1 = q_exact[2], p_trim = (q_exact[2] - q_exact[1]) / q_exact[2],
               ymin = ymin, ymax = ymax)
tr$ros <- list(or_u_1sd = exp(dg$adopt_u), or_x_1sd = exp(dg$adopt_x))
saveRDS(tr, "truth.rds")

cat(sprintf("07 block L: recorded %d/%d (treated) and %d/%d (control): q1 %.4f q0 %.4f trim %.4f (exact %.4f)\n", att$n_rec[["t"]], att$n_arm[["t"]],
            att$n_rec[["c"]], att$n_arm[["c"]], att$q1, att$q0, att$p_trim, tr$att$p_trim))
cat(sprintf("    complete case %.3f [%.3f, %.3f] | Lee [%.3f, %.3f] (bootstrap se %.3f, %.3f; IM %.3f, %.3f, c %.3f) | Manski [%.3f, %.3f] | truth %.2f\n",
            cc$est, cc$lo, cc$hi, lee[["lo"]], lee[["hi"]], bm$se_lo, bm$se_hi, bm$im[["lo"]], bm$im[["hi"]], bm$im_c, man[["lo"]], man[["hi"]], ATT_PAR$tau))
cat(sprintf("    four bootstrap seeds: se_lo %.4f-%.4f, se_hi %.4f-%.4f\n", min(sapply(boots, `[[`, "se_lo")), max(sapply(boots, `[[`, "se_lo")),
            min(sapply(boots, `[[`, "se_hi")), max(sapply(boots, `[[`, "se_hi"))))
cat(sprintf("    MC (R = %d, %.0f s): cover truth cc %.4f, Lee %.4f, Manski %.4f; Lee narrower %.4f; mean Lee [%.3f, %.3f], Manski [%.3f, %.3f], cc %.3f\n",
            R, secs, mc$cc_cover, mc$lee_cover, mc$manski_cover, mc$lee_narrower, mc$lee_lo_mean, mc$lee_hi_mean, mc$manski_lo_mean, mc$manski_hi_mean, mc$cc_est_mean))
cat(sprintf("07 Rosenbaum: %d pairs of %d adopters (caliper %.3f); mean difference %.3f (se %.3f); %.1f%% positive; log10 p at Gamma 1: %.1f\n",
            ros$n_pairs, ros$n_adopters, caliper, ros$mean_diff, ros$mean_diff_se, 100 * ros$share_pos, ros$p_g1_log10))
cat(sprintf("    Gamma_bd: no effect %.3f, true effect %.3f | pair odds ratio from u: median %.2f, q75 %.2f, q90 %.2f | x benchmark OR per sd %.2f\n",
            gbd0, gbdt, ros$or_u_q[["q50"]], ros$or_u_q[["q75"]], ros$or_u_q[["q90"]], ros$bench$or_x_1sd))
