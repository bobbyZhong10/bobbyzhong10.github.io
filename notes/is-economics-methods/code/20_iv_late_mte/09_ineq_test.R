# ============================================================================
# 09_ineq_test.R  --  a test of the LATE assumptions through density inequalities
# ----------------------------------------------------------------------------
# Implication tested (Kitagawa 2015, eq. 1.1, p. 2044): under independence of Z, exclusion and
# monotonicity, for every outcome set B
#   P(Y in B, D = 1 | Z = 1) - P(Y in B, D = 1 | Z = 0) = P(Y1 in B, complier) >= 0
#   P(Y in B, D = 0 | Z = 0) - P(Y in B, D = 0 | Z = 1) = P(Y0 in B, complier) >= 0
# i.e. the complier densities of Y1 and Y0 that the data identify must be non-negative.
# Statistic (the chapter's simplified construction, derived): B = the 10 decile bins of the pooled outcome,
# 20 moments theta_k (10 bins x 2 treatment arms), each a difference of two sample means; t_k = -theta_k / se_k
# (unequal-variance se); T = max_k t_k (large when some estimated complier density is negative).
# Bootstrap: Gaussian multipliers xi_i ~ N(0,1) applied to the centred moment contributions, at the least-
# favourable null where every inequality binds (theta = 0); T*_b = max_k (-theta*_bk / se_k); B = 999;
# p = (1 + #{T* >= T}) / (B + 1). Non-binding moments make the test conservative.
# Failing to reject does not establish the assumptions: the test sees only violations that push an
# identified complier density below zero; many violations (for example a direct effect of Z that shifts
# compliers' outcomes inside the range of the other types) leave every inequality satisfied.
#
# DGPs (parameters in ineq_params(), added_fns.R; n = 5,000 firms per sample; engagement points):
#   valid      the chapter's Meridian equations of 01_dgp.R (a0 = -0.20, a1 = 1.40, Z ~ Bernoulli(0.5),
#              Y0 = 60 + 5 W - 12 U + e0, tau = 6 - 8 U + e_tau): independence, exclusion, monotonicity hold
#   violation  the same draws, Y + delta Z with delta = -3 (0.36 sd of Y0): the encouragement contact itself
#              lowers engagement whether or not the firm adopts. Breaks EXCLUSION only (Z stays random;
#              D(1) >= D(0) for every firm).
#   half       the same with delta = -1.5 (power at half the violation; Monte Carlo only)
#   The three share every draw within a sample (common random numbers), so they differ only by delta Z.
# Seeds: single sample 183011 (data), bootstrap 183501; the single-sample p-values are re-run with the
# bootstrap seeds 183101, 183201, 183301 (range over bootstrap seeds, same data). Monte Carlo: R = 200
# samples, data seed 183100 + r; inside a replication the bootstrap continues that stream (seed = NULL), and
# the valid, violation and half tests use the same multipliers (paired).
# Seed coincidence: the extra bootstrap seeds 183101 and 183201 are also the
# Monte Carlo data seeds of r = 1 and r = 101. Here they seed only the bootstrap multipliers of the single-sample
# re-runs, never a data draw, so no sample is reused.
# Size: the bootstrap is centred at the least-favourable null (every inequality binding), while in the valid DGP
# most inequalities hold with slack; the test is therefore conservative by construction and its rejection rate in
# the valid design is near 0, not 0.05. That row shows no over-rejection; it is not a calibrated size.
# Writes res_ineq.rds. Run from this directory:  Rscript 09_ineq_test.R   (about a minute)
# ============================================================================
# Rscript writes spaces in --file= as "~+~"; decode them so paths with spaces work.
here <- dirname(gsub("~+~", " ", sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE))
if (length(here) == 0 || here == "") here <- "."
source(file.path(here, "added_fns.R"))
prm <- ineq_params(); K <- prm$n_bins; B <- prm$B
t_start <- proc.time()[["elapsed"]]

## ---- single sample ------------------------------------------------------------------------------
set.seed(183011)
s <- gen_ineq(prm)
y_viol <- s$y + prm$delta * s$z
one <- function(yy, delta) {
  st <- late_ineq_stat(yy, s$d, s$z, K)
  ts <- late_ineq_test(yy, s$d, s$z, K, B, seed = 183501)
  ps <- vapply(c(183101, 183201, 183301), function(sd) late_ineq_test(yy, s$d, s$z, K, B, seed = sd)$p, numeric(1))
  list(stat = ts$stat, p = ts$p, p_seeds = ps, p_min = min(c(ts$p, ps)), p_max = max(c(ts$p, ps)),
       cells = st$cells, n_neg = sum(st$cells$theta < 0), min_theta = min(st$cells$theta),
       defiers = sum(s$d1 < s$d0), z_in_y = delta)
}
valid <- one(s$y, 0)
viol <- one(y_viol, prm$delta)
# same-sample comparison: the Wald estimate under each DGP (the violation also moves the IV estimate)
w_valid <- wald_by_cell(s$y, s$d, s$z, rep(1, prm$n)); w_viol <- wald_by_cell(y_viol, s$d, s$z, rep(1, prm$n))
cse_valid <- cell_se(s$y, s$d, s$z, rep(1, prm$n)); cse_viol <- cell_se(y_viol, s$d, s$z, rep(1, prm$n))
complier_late_pop <- prm$t0 - prm$t1 * (pnorm(prm$a0) + pnorm(prm$a0 + prm$a1)) / 2

## ---- Monte Carlo -------------------------------------------------------------------------------
R <- 200L
mc <- t(vapply(seq_len(R), function(r) {
  set.seed(183100 + r)
  g <- gen_ineq(prm)
  xi_state <- .Random.seed                                  # the three tests share one multiplier draw
  pv <- late_ineq_test(g$y, g$d, g$z, K, B, seed = NULL)$p
  .Random.seed <<- xi_state
  pf <- late_ineq_test(g$y + prm$delta * g$z, g$d, g$z, K, B, seed = NULL)$p
  .Random.seed <<- xi_state
  ph <- late_ineq_test(g$y + prm$delta_half * g$z, g$d, g$z, K, B, seed = NULL)$p
  c(valid = pv, viol = pf, half = ph)
}, numeric(3)))
rate <- function(p) mean(p < 0.05)
mcse <- function(p) sqrt(rate(p) * (1 - rate(p)) / R)
mcres <- list(R = R, seed0 = 183100L,
              valid_rate = rate(mc[, "valid"]), valid_mcse = mcse(mc[, "valid"]),
              viol_rate = rate(mc[, "viol"]), viol_mcse = mcse(mc[, "viol"]),
              viol_half_rate = rate(mc[, "half"]), viol_half_mcse = mcse(mc[, "half"]),
              valid_p_mean = mean(mc[, "valid"]), viol_p_median = median(mc[, "viol"]),
              valid_rate10 = mean(mc[, "valid"] < 0.10), valid_rate10_mcse = sqrt(mean(mc[, "valid"] < 0.10) * (1 - mean(mc[, "valid"] < 0.10)) / R),
              p = mc)

res <- list(params = prm, valid = valid, viol = viol, mc = mcres,
            wald = list(valid = list(est = w_valid$wald, se = cse_valid$wald_se),
                        viol = list(est = w_viol$wald, se = cse_viol$wald_se), late_pop = complier_late_pop,
                        fs = w_valid$fs),
            # sd of Y0 in the population: Var(5 W - 12 U + e0), Cov(W, U) = rho_wu E[qnorm(U) U] = rho_wu / (2 sqrt(pi))
            sd_y0 = sqrt(prm$b_w^2 + prm$g0^2 / 12 - 2 * prm$b_w * prm$g0 * prm$rho_wu / (2 * sqrt(pi)) + prm$sd_e0^2),
            runtime_sec = proc.time()[["elapsed"]] - t_start)
saveRDS(res, file.path(here, "res_ineq.rds"))

cat("=== LATE density-inequality test (n =", prm$n, ", bins =", K, ", B =", B, ") ===\n")
cat(sprintf("single sample (seed 183011): valid T = %.3f p = %.3f [range over 4 bootstrap seeds %.3f-%.3f]\n",
            valid$stat, valid$p, valid$p_min, valid$p_max))
cat(sprintf("                           violation T = %.3f p = %.3f [range %.3f-%.3f]; delta = %.1f\n",
            viol$stat, viol$p, viol$p_min, viol$p_max, prm$delta))
cat(sprintf("Monte Carlo (R = %d): rejection at 5%%: valid %.3f (mcse %.3f) | violation %.3f (%.3f) | half %.3f (%.3f)\n",
            R, mcres$valid_rate, mcres$valid_mcse, mcres$viol_rate, mcres$viol_mcse, mcres$viol_half_rate, mcres$viol_half_mcse))
cat(sprintf("Wald on the single sample: valid %.3f (SE %.3f), violation %.3f (SE %.3f); complier LATE %.3f\n",
            w_valid$wald, cse_valid$wald_se, w_viol$wald, cse_viol$wald_se, complier_late_pop))
