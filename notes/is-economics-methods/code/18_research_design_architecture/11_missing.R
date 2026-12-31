# =====================================================================
# 18_research_design_architecture / 11_missing.R
# Block R, missing values of a covariate (Sections 3.11, 4.10 and 6.9). Account managers pick merchants
# for the onboarding by a capability score x; sales in the month after (thousand USD) depend on the
# onboarding (effect 1) and on x (2 per point). The score comes from a questionnaire that only part of the
# merchants answer (r = 1). Four recording rules (miss in moderator_missing_fns.R):
#   mcar  the same probability for everybody          mar   depends on sales
#   on_x  depends on the score itself                 both  depends on sales and on the score
# One sample of 2,000 merchants under rule mar, every estimator of the coefficient on d; and the exact
# probability limit of every estimator under every rule (integration on a grid, no simulation error).
# Writes res_missing.rds: $sample (est, se, lo, hi per estimator), $n, $n_recorded, $mi (combined and
# single-imputation results with the outcome), $mi_no_y, $ipw, $limits (rule x estimator), $theorem7
# (closed forms for the mcar share), $par.
# Seed: set.seed(161501), used by no other block; 12_missing_mc.R has its own.
# Run from this directory:  Rscript 11_missing.R   (about 10 seconds)
# =====================================================================
source("moderator_missing_fns.R")

set.seed(161501)   # block R, sample
z <- gen_R(R_PAR$n, miss$mar)
a <- simple_fits(z); w <- ipw(z); m0 <- mi(z, R_PAR$M, use_y = FALSE); m1 <- mi(z, R_PAR$M)
s <- rbind(a, ipw = w[c("est", "se")], mi_no_y = m0[c("est", "se")], mi = m1[c("est", "se")])
s <- cbind(s, lo = s[, "est"] - qnorm(0.975) * s[, "se"], hi = s[, "est"] + qnorm(0.975) * s[, "se"])

g <- grid_R(); lim <- t(sapply(miss, limits_R, g = g))
# the integrals are converged: a coarser grid gives the same limits
stopifnot(max(abs(t(sapply(miss, limits_R, g = grid_R(step = 0.1))) - lim)) < 1e-8)

saveRDS(list(sample = s, n = nrow(z), n_recorded = sum(z$r), mi = m1, mi_no_y = m0, ipw = w, limits = lim,
             theorem7 = theorem7(lim[["mcar", "share"]]), par = R_PAR), "res_missing.rds")
cat(nrow(z), "merchants,", sum(z$r), "scores recorded\n"); print(round(s, 3)); print(round(lim, 4))
print(round(theorem7(0.6), 4)); print(round(m1, 4)); print(round(w, 4))
