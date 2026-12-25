# ============================================================================
# 08_cov_iv.R  --  what 2SLS estimates when the instrument is random only within size tiers
# ----------------------------------------------------------------------------
# A new data block (not Meridian's meridian_data.rds): Meridian's customer-success team assigned the
# encouragement with probabilities that differ by client size tier, so Z is independent of the potential
# outcomes only GIVEN the tier.
#
# DGP (seed 183001, n = 40,000 firms; parameters in cov_params(), added_fns.R; outcome in engagement points):
#   tier x in {1 small, 2 medium, 3 large},  P(x) = (0.5, 0.3, 0.2)
#   Z | x ~ Bernoulli(p_x),  p_x = (0.2, 0.8, 0.3)               (random within tier)
#   U ~ U(0,1) independent of (x, Z)                              (resistance to adoption)
#   D(z) = 1{U < Phi(a0_x + a1_x z)},  a0 = (-0.8, -0.2, 0.4), a1 = (1.2, 1.0, 0.8) > 0
#        -> D(1) >= D(0) for every firm: monotonicity holds in every tier by construction
#   Y0 = b0_x - 12 U + e0,  b0 = (55, 62, 65),  e0 ~ N(0, 3^2)
#   tau = 6 - 8 U + e_tau,  e_tau ~ N(0, 1.5^2)                   (the chapter's MTE line 6 - 8u)
#   Y = Y0 + D tau;  Z enters nothing but D (exclusion)
# Cell LATEs differ because the complier window [Phi(a0_x), Phi(a0_x + a1_x)) sits at different
# resistance levels: LATE_x = 6 - 8 (P_x(0) + P_x(1)) / 2.
#
# Four estimators on the same sample:
#   unsat    2SLS with the tier entering linearly (instruments 1, x, Z; regressors 1, x, D)
#   dummies  2SLS with tier dummies as controls and Z alone as the instrument
#   sat      saturated 2SLS: tier dummies as controls, Z x tier dummies as instruments
#   kappa    kappa-weighted complier LATE (Abadie-type kappa; formula and SE derived in added_fns.R, D4-D5)
# Population values are analytic (cov_truth(); derivations D1-D4 in added_fns.R): the linear-covariate
# 2SLS converges to 4.352, outside the range of the three cell LATEs (2.531, 1.164, -0.161), because the
# linear control cannot absorb the medium tier's baseline (b0 = 62 is off the line through 55 and 65 at
# the tier weights) and the medium tier is the one encouraged most; the instrument then compares outcome
# LEVELS across tiers (net weights P_x r_x / den on each tier's level, D3).
# Standard errors: HC1 for every 2SLS; delta method (influence function) for kappa.
# Monte Carlo: R = 500 fresh samples of the same DGP, seeds 18340000 + r; for the
# linear-tier, dummies, saturated and kappa estimators the mean, its mcse, the distance from its own target and the
# coverage of that target by the 95 % interval (HC1, or delta method for kappa). The single sample
# (seed 183001) is an illustration; the targets stay the analytic population values.
# Writes meridian_cov.rds (data and parameters), truth_added.rds (population values), res_cov_iv.rds.
# Run from this directory:  Rscript 08_cov_iv.R   (about two minutes)
# ============================================================================
# Rscript writes spaces in --file= as "~+~"; decode them so paths with spaces work.
here <- dirname(gsub("~+~", " ", sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE))
if (length(here) == 0 || here == "") here <- "."
source(file.path(here, "added_fns.R"))

prm <- cov_params()
set.seed(183001)
dat <- gen_cov_block(prm$n, prm)
saveRDS(list(dat = dat, params = c(prm, seed = 183001)), file.path(here, "meridian_cov.rds"))

## ---- population values (analytic) ---------------------------------------------------------
tr <- cov_truth(prm)
late_sample <- vapply(prm$cells, function(x) mean(dat$tau[dat$x == x & dat$type == "complier"]), numeric(1))
truth <- c(tr, list(late_cells_sample = late_sample,
                    late_sample = mean(dat$tau[dat$type == "complier"])))
saveRDS(truth, file.path(here, "truth_added.rds"))

## ---- estimators ------------------------------------------------------------------------------------
y <- dat$y; d <- dat$d; z <- dat$z; x <- dat$x
unsat <- tsls_unsat(y, d, z, x)
dumm  <- tsls_dummies(y, d, z, x)
sat   <- tsls_sat(y, d, z, x)
kap   <- kappa_late(y, d, z, x)
ols   <- ols_hc1(y, cbind(1, d)); ols_x <- ols_hc1(y, cbind(1, x, d))

## cross-check of the own 2SLS against fixest (coefficients)
suppressMessages(library(fixest))
dat$z1 <- z * (x == 1); dat$z2 <- z * (x == 2); dat$z3 <- z * (x == 3)
fx_unsat <- coef(feols(y ~ x | d ~ z, data = dat))["fit_d"]
fx_sat   <- coef(feols(y ~ 1 | x | d ~ z1 + z2 + z3, data = dat))["fit_d"]
fx_dumm  <- coef(feols(y ~ 1 | x | d ~ z, data = dat))["fit_d"]
fixest_check <- c(unsat = unname(fx_unsat - unsat$est), sat = unname(fx_sat - sat$est), dummies = unname(fx_dumm - dumm$est))

## ---- cells, weights, decompositions ---------------------------------------------------------
wb <- wald_by_cell(y, d, z, x); cs <- cell_se(y, d, z, x)
cells <- cbind(wb, late_true = tr$late_cells, late_sample = late_sample, cs[, -1],
               complier_true = tr$complier, always_true = tr$always, never_true = tr$never,
               complier_sample = vapply(prm$cells, function(v) mean(dat$type[x == v] == "complier"), numeric(1)),
               pz_true = prm$pz, px_true = prm$P, px_sample = wb$n / length(y))
mom <- cell_moments(y, d, z, x)
dec_s <- lin2sls_decomp(mom$px, mom$pz, mom$x, mom$mY, mom$mD)
dec_p <- tr$decomp
wd <- wb$n * cs$pz * (1 - cs$pz) * wb$fs
weights <- data.frame(cell = wb$cell,
                      sat_w = unname(sat2sls_weights(d, z, x)), sat_w_pop = tr$w_sat,
                      dummies_w = wd / sum(wd), dummies_w_pop = tr$w_dummies,
                      kappa_w = wb$n * wb$fs / sum(wb$n * wb$fs), kappa_w_pop = tr$w_kappa,
                      omega_unsat_pop = dec_p$omega, omega_unsat_sample = dec_s$omega,
                      lambda0_pop = dec_p$lambda[, 1], lambda1_pop = dec_p$lambda[, 2],
                      net_level_pop = dec_p$net_level, net_level_sample = dec_s$net_level,
                      r_pop = dec_p$r)

res <- list(n = prm$n, params = prm, unsat = unsat, dummies = dumm, sat = sat, kappa = kap,
            ols = list(est = unname(ols$coef[2]), se = unname(ols$se[2])),
            ols_x = list(est = unname(ols_x$coef[3]), se = unname(ols_x$se[3])),
            cells = cells, weights = weights, unsat_pop = tr$unsat_pop,
            decomp_pop = dec_p, decomp_sample = dec_s, defiers = sum(dat$d1 < dat$d0),
            fixest_check = fixest_check,
            shares = c(always = mean(dat$type == "always"), complier = mean(dat$type == "complier"),
                       never = mean(dat$type == "never")))
## ---- Monte Carlo over fresh samples -------------------------------------------------------------
targets <- c(unsat = tr$unsat_pop, dummies = tr$late_dummies_weighted, sat = tr$late_sat_weighted, kappa = tr$late)
R_mc <- 500L
draws <- t(vapply(seq_len(R_mc), function(r) {
  set.seed(18340000 + r)
  b <- gen_cov_block(prm$n, prm)
  e <- list(unsat = tsls_unsat(b$y, b$d, b$z, b$x), dummies = tsls_dummies(b$y, b$d, b$z, b$x),
            sat = tsls_sat(b$y, b$d, b$z, b$x), kappa = kappa_late(b$y, b$d, b$z, b$x))
  unlist(lapply(e, function(v) c(est = unname(v$est), se = unname(v$se))))
}, numeric(8)))
mc <- lapply(names(targets), function(k) {
  est <- draws[, paste0(k, ".est")]; se <- draws[, paste0(k, ".se")]; tg <- targets[[k]]
  hit <- abs(est - tg) <= qnorm(0.975) * se
  list(mean = mean(est), mcse = sd(est) / sqrt(R_mc), sd = sd(est), target = tg, dist = mean(est) - tg,
       dist_mcse_units = (mean(est) - tg) / (sd(est) / sqrt(R_mc)), cover = mean(hit),
       cover_mcse = sqrt(mean(hit) * (1 - mean(hit)) / R_mc), avg_se = mean(se))
})
names(mc) <- names(targets)
res$mc <- c(list(R = R_mc, seed0 = 18340000L), mc, list(draws = draws))
saveRDS(res, file.path(here, "res_cov_iv.rds"))

## ---- console --------------------------------------------------------------------------------
f <- function(e) sprintf("%.3f (SE %.3f)", e$est, e$se)
cat("=== Stratified encouragement (seed 183001, n =", prm$n, ") ===\n")
print(transform(cells[, c("cell", "n", "pz", "fs", "rf", "wald", "wald_se", "late_true")]), digits = 4)
cat(sprintf("cell LATE range [%.3f, %.3f]\n", min(tr$late_cells), max(tr$late_cells)))
cat("linear tier  2SLS :", f(unsat), sprintf("  population %.3f  (B = %.3f)\n", tr$unsat_pop, dec_p$B))
cat("dummies      2SLS :", f(dumm),  sprintf("  target %.3f\n", tr$late_dummies_weighted))
cat("saturated    2SLS :", f(sat),   sprintf("  target %.3f\n", tr$late_sat_weighted))
cat("kappa complier LATE:", f(kap),  sprintf("  target %.3f (sample oracle %.3f)\n", tr$late, truth$late_sample))
cat("net level weights (population):", sprintf("%.3f", dec_p$net_level), "\n")
cat("defiers:", res$defiers, " | own 2SLS minus fixest:", sprintf("%.1e", fixest_check), "\n")
cat(sprintf("Monte Carlo (R = %d): %s\n", R_mc, paste(sprintf("%s mean %.3f (mcse %.3f) target %.3f cover %.3f",
    names(targets), sapply(mc, `[[`, "mean"), sapply(mc, `[[`, "mcse"), targets, sapply(mc, `[[`, "cover")), collapse = " | ")))
