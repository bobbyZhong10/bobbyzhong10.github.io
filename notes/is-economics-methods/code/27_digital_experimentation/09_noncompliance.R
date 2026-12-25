# ------------------------------------------------------------------
# 09_noncompliance.R -- non-compliance in a Lumen experiment: ITT, first stage, Wald complier effect, and the biased
# per-protocol and as-treated comparisons (chapter 27, Section 6.6).
#
# ESTIMAND: super-population. Users are drawn from the DGP below; each Monte Carlo replication draws a new sample of
# 20,000 users. Target: the population complier average effect CACE = E[tau_i | complier] (analytic below). Standard
# errors are sampling standard errors (Neyman two-sample for ITT and first stage; HC1 for the just-identified 2SLS).
# DGP (Lumen primitives of 01_dgp.R; seed 253021 for the single sample, 25320000 + r for replication r = 1..1,000;
# draw order: v, y0 noise, eta, then the assignment):
#   v ~ N(0, 1); y0 = 5 + 5 v + N(0, 3.317^2) (14-day revenue);
#   the treatment arm is shown an offer (a delivery-fee pass); a user takes it up when shown iff
#   C = 1{g0 + 0.5 v + eta > 0}, eta ~ N(0, 1), g0 = qnorm(0.4) sqrt(1.25), so P(C) = 0.40 (compliers);
#   Z by complete randomization, 10,000 / 10,000; one-sided non-compliance D = Z C (the control arm cannot get the pass);
#   unit effect tau_i = 0.5 + 0.3 v; y = y0 + D tau_i. Z moves y only through D (exclusion).
# Analytic values (c = qnorm(0.4), lambda = dnorm(c) / pnorm(c)):
#   E[v | C] = (0.5 / sqrt(1.25)) lambda = 0.4319;  E[v | never-taker] = -(0.5 / sqrt(1.25)) dnorm(c) / (1 - pnorm(c))
#   CACE = 0.5 + 0.3 E[v | C] = 0.6296; first stage = P(C) = 0.40; ITT = 0.40 CACE = 0.2518; ATE = 0.5.
#   Per-protocol  PP = E[y | Z=1, D=1] - E[y | Z=0] = CACE + 5 E[v | C]                                  (bias +2.16)
#   As-treated    AT = E[y | D=1] - E[y | D=0], with D = 0 = the control arm plus the treatment arm's never-takers (bias +2.70)
# Direction of the two biases: users with a high persistent value v both spend more without the pass (y0 rises with
# 5 v) and take the pass up more often (C rises with 0.5 v). PP compares the self-selected high-v takers with the whole
# control arm, so it adds the gap 5 E[v | C] > 0; AT also puts the low-v never-takers of the treatment arm into its
# comparison group, which lowers E[y | D = 0] further, so its upward bias is larger still.
# Writes res_noncompliance.rds. Run from this directory: Rscript 09_noncompliance.R
# ------------------------------------------------------------------
if (!file.exists("added_fns.R")) stop("09_noncompliance.R: run it from the chapter 27 code directory", call. = FALSE)
source("added_fns.R")

g1 <- 0.5; pc <- 0.40; sg <- sqrt(1 + g1^2); cc <- qnorm(pc); g0 <- cc * sg
t0 <- 0.5; t1 <- 0.3; nn <- 20000L
lam_c <- dnorm(cc) / pnorm(cc); ev_c <- g1 / sg * lam_c; ev_n <- -g1 / sg * dnorm(cc) / (1 - pnorm(cc))
truth_cace <- t0 + t1 * ev_c
truths <- list(cace = truth_cace, fs = pc, itt = pc * truth_cace, ate = t0, ev_c = ev_c, ev_n = ev_n,
               pp = truth_cace + 5 * ev_c,
               at = (5 + 5 * ev_c + truth_cace) - (0.5 * 5 + 0.5 * (1 - pc) * (5 + 5 * ev_n)) / (0.5 + 0.5 * (1 - pc)))
truths$pp_bias <- truths$pp - truth_cace; truths$at_bias <- truths$at - truth_cace

draw_nc <- function(seed) {
  set.seed(seed)
  v <- rnorm(nn); y0 <- 5 + 5 * v + rnorm(nn, 0, 3.317); C <- as.integer(g0 + g1 * v + rnorm(nn) > 0)
  z <- integer(nn); z[sample.int(nn, nn %/% 2L)] <- 1L
  d <- z * C; taui <- t0 + t1 * v
  list(y = y0 + d * taui, d = d, z = z, C = C, taui = taui)
}
analyse <- function(x) {
  w <- wald_est(x$y, x$d, x$z)
  pp <- dim_est(c(x$y[x$z == 1 & x$d == 1], x$y[x$z == 0]), c(rep(1L, sum(x$z == 1 & x$d == 1)), rep(0L, sum(x$z == 0))))
  at <- dim_est(x$y, x$d)
  list(w = w, pp = pp, at = at)
}

## ---- single sample (seed 253021) ---------------------------------------------------------------------------
x <- draw_nc(253021); a1 <- analyse(x); w <- a1$w
single <- list(itt = list(est = w$itt, se = w$itt_se), fs = list(est = w$fs, se = w$fs_se),
               cace = list(est = w$est, se = w$se, lo = w$lo, hi = w$hi), tsls = list(est = w$tsls, se = w$se),
               pp = a1$pp, at = a1$at,
               sample_cace = mean(x$taui[x$C == 1]), sample_complier_share = mean(x$C),
               n = nn, n_takers = sum(x$d), n_treated_arm = sum(x$z))

## ---- Monte Carlo: 1,000 fresh samples (seeds 25320000 + r) ---------------------------------------------------
R <- 1000L
mc <- t(vapply(seq_len(R), function(r) {
  a <- analyse(draw_nc(25320000L + r))
  c(itt = a$w$itt, fs = a$w$fs, wald = a$w$est, wald_se = a$w$se, cover = a$w$lo <= truth_cace && truth_cace <= a$w$hi,
    pp = a$pp$est, at = a$at$est, tsls_gap = abs(a$w$tsls - a$w$est))
}, numeric(8)))
mm <- function(k) mc_mean(mc[, k])
cov_w <- mc_rate(mc[, "cover"] == 1)
mcl <- list(R = R, wald_mean = mm("wald")$mean, wald_mcse = mm("wald")$mcse, wald_sd = mm("wald")$sd,
            wald_se_mean = mean(mc[, "wald_se"]), wald_se_mcse = sd(mc[, "wald_se"]) / sqrt(R),
            wald_cover_rate = cov_w$rate, wald_cover_mcse = cov_w$mcse,
            itt_mean = mm("itt")$mean, itt_mcse = mm("itt")$mcse, fs_mean = mm("fs")$mean, fs_mcse = mm("fs")$mcse,
            pp_mean = mm("pp")$mean, pp_mcse = mm("pp")$mcse, at_mean = mm("at")$mean, at_mcse = mm("at")$mcse,
            tsls_gap_max = max(mc[, "tsls_gap"]))

res <- c(single, list(truth = truth_cace, truths = truths, mc = mcl,
                      params = list(n = nn, g0 = g0, g1 = g1, complier_share = pc, tau0 = t0, tau1 = t1,
                                    seeds = c(run = 253021, mc_first = 25320001, mc_last = 25321000))))
saveRDS(res, "res_noncompliance.rds")

f4 <- function(v) sprintf("%.4f", v)
cat(sprintf("09 non-compliance: n = %d, truth CACE %.4f, ITT %.4f, first stage %.2f, PP %.4f, AT %.4f\n", nn,
            truth_cace, truths$itt, pc, truths$pp, truths$at))
cat("  single: ITT", f4(w$itt), "(", f4(w$itt_se), ") FS", f4(w$fs), "(", f4(w$fs_se), ") Wald", f4(w$est), "(", f4(w$se),
    ") [", f4(w$lo), f4(w$hi), "] 2SLS", f4(w$tsls), "| PP", f4(a1$pp$est), "AT", f4(a1$at$est), "\n")
cat("  MC (R = 1,000): Wald mean", f4(mcl$wald_mean), "(mcse", f4(mcl$wald_mcse), ") coverage", f4(cov_w$rate),
    "| PP", f4(mcl$pp_mean), "AT", f4(mcl$at_mean), "ITT", f4(mcl$itt_mean), "FS", f4(mcl$fs_mean), "\n")
