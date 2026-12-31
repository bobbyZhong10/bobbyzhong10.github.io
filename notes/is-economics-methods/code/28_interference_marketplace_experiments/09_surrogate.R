# =====================================================================
# 28_interference_marketplace_experiments / 09_surrogate.R
# Block "surrogate" (Section 6.8): the effect of a two-week free-delivery pass on spend in weeks 3 to 12, estimated
# at the end of week two from surrogates and an earlier cohort. The world, the four cases and the estimators are
# described in the header of surrogate_fns.R.
#
# Experiment: 20,000 users, 10,000 with the pass; 1,000 users of each arm, drawn at random, are followed to week 12.
# (The simulation records y for everyone, which gives the benchmark of a twelve-week experiment of the same size.)
# History: 5,000 users of an earlier cohort without the pass.
# Unlike the blocks of 04 to 06, repeated sampling here draws both samples anew from the same population: the index is
# estimated on the history, so the sampling of the history is part of the error.
#
#   exact      bias and standard deviation of every estimator over repeated samples (closed form, sur_exact)
#   coverage   1,000,000 repeated samples per case (sur_mc, drawn through sample means and covariance matrices)
#   bootstrap  40,000 resamples of the registered samples of case 1 (index on x and w1)
#
# Writes:
#   vela_surrogate.rds  base draws of the registered experiment and history (surrogate_case() builds the four cases)
#   res_surrogate.rds   $reg (registered estimates by case), $exact, $mc, $boot, $check (coefficient on d given the
#                       surrogates in twelve-week data), $history (precision of the index by size of the history), $two_type, $par
# Seeds: 263031 (registered samples), 263040 + case (coverage), 263035 (bootstrap).
# Run from this directory:  Rscript 09_surrogate.R   (about two minutes)
# =====================================================================
source("surrogate_fns.R")
SEED_BASE <- 263031L                       # block surrogate: registered samples
SEED_MC <- 263040L                         # block surrogate: Monte Carlo, + case
SEED_BOOT <- 263035L                       # block surrogate: bootstrap
R_MC <- 1000000L; B_BOOT <- 40000L
sets <- list(w1 = c("x", "w1"), w12 = c("x", "w1", "w2"))

base <- sur_base(SEED_BASE)
saveRDS(base, "vela_surrogate.rds")

reg <- exact <- check <- list()
for (k in 1:4) {
  s <- surrogate_case(base, k); E <- s$E; H <- s$H
  r <- list(direct = direct_est(E$y, E$d), followed = followed_est(E), effect_w1 = direct_est(E$w1, E$d), effect_w2 = direct_est(E$w2, E$d))
  for (v in names(sets)) {
    ix <- index_est(E, H, sets[[v]]); r[[paste0("index_", v)]] <- ix
    r[[paste0("corrected_", v)]] <- corrected_est(E, drop(as.matrix(E[, sets[[v]]]) %*% ix$psi))
    b <- summary(lm(reformulate(c("d", sets[[v]]), "y"), E))$coefficients["d", 1:2]
    check[[paste0("case", k, "_", v)]] <- list(est = b[[1]], se = b[[2]])
    exact[[paste0("case", k, "_", v)]] <- sur_exact(k, sets[[v]])
  }
  reg[[k]] <- r
}
history <- lapply(c(n1250 = 1250, n5000 = 5000, n20000 = 20000, inf = Inf), function(n) sur_exact(1, sets$w1, n_his = n)[c("sd", "sd_fixed", "sd_history")])
boot <- { s <- surrogate_case(base, 1); index_boot(s$E, s$H, sets$w1, B_BOOT, SEED_BOOT) }
mc <- lapply(1:4, function(k) sur_mc(k, R_MC, SEED_MC + k))

saveRDS(list(reg = reg, exact = exact, mc = mc, boot = boot, check = check, history = history, two_type = two_type(),
             par = c(SUR_PAR, list(R = R_MC, B = B_BOOT, seed_base = SEED_BASE, seed_mc = SEED_MC, seed_boot = SEED_BOOT)), cases = SUR_CASES),
        "res_surrogate.rds")

f <- function(e) sprintf("%.2f (%.2f)", e$est, e$se)
for (k in 1:4) {
  x1 <- exact[[paste0("case", k, "_w1")]]; x2 <- exact[[paste0("case", k, "_w12")]]; r <- reg[[k]]; m <- mc[[k]]
  cat(sprintf("case %d truth %.2f | direct %s | index w1 %s limit %.2f | index w1,w2 %s limit %.2f | corrected %s | followed %s\n", k, x1$tau,
              f(r$direct), f(r$index_w1), x1$limit, f(r$index_w12), x2$limit, f(r$corrected_w1), f(r$followed)))
  cat(sprintf("   sd: direct %.3f index w1 %.3f w12 %.3f corrected %.3f followed %.3f\n", x1$sd_direct, x1$sd, x2$sd, x1$sd_corrected, x1$sd_followed))
  print(round(m[, c("bias", "sd", "mean_se", "cover", "cover_limit")], 4))
}
cat(sprintf("bootstrap se %.4f (mcse %.4f), analytic %.4f\n", boot[["se"]], boot[["mcse"]], reg[[1]]$index_w1$se))
