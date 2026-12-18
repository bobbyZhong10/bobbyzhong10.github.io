# ------------------------------------------------------------------
# 08_strat_adjust.R -- stratification and regression adjustment on the same Lumen users (chapter 27 added block).
#
# ESTIMAND: finite population, as in 07: the 4,000 users of lumen_design.rds with the potential outcomes of
# lumen_outcomes_added.rds (additive effect tau = 0.30); randomness from the assignment only. Variances are
# randomization variances; the exact ones (Neyman) are registered next to the Monte Carlo ones:
#   complete randomization (CR), n1 = n0 = 2,000:   Var(DIM) = S^2(y0) n / (n1 n0)
#   stratified randomization, floor(n_g / 2) treated in segment g:   Var = sum_g (n_g/n)^2 S_g^2 (1/n1g + 1/n0g)
# Estimators on the same data (one CR assignment, seed 253011; Monte Carlo over 2,000 CR assignments, seed 253012):
#   unadj     difference in means (DIM), Neyman standard error (= HC2, Lin 2013, remark (v), p. 307)
#   poststrat stratified estimator on CR data (post-stratification on segment)
#   lin       Lin's interacted estimator with the single pre-period covariate x_pre, HC2 (Lin 2013, section 2.2, p. 298;
#             Theorem 1 and Corollary 1.1, p. 302: not less precise than DIM asymptotically)
#   cuped     CUPED with x_pre, pooled theta = cov(y, x_pre) / var(x_pre) (the formula of 03_cuped.R; Deng et al. 2013 is
#             not on disk, so the method is implemented from that formula)
#   lin_all   Lin's estimator with x_pre, eng, tenure, ltv and segment dummies
# and the stratified design (2,000 stratified assignments, seed 253013): strat = stratified estimator.
# Why CUPED and Lin should not differ materially here: CUPED with one pre-period covariate is regression adjustment
# without treatment-covariate interactions (one pooled slope); the interactions of Lin's estimator buy precision only
# when the arms differ in size and the covariate is correlated with the unit effect (Lin 2013, section 4.2 item (3),
# p. 301). Here the arms are equal and the effect is additive, so the two agree up to O(1/n).
# Monte Carlo standard errors: variance around the Monte Carlo mean, mcse = sd((x - mean)^2) / sqrt(R); paired
# differences sd(e_A^2 - e_B^2) / sqrt(R); independent designs sqrt(mcse_A^2 + mcse_B^2) (task-26-evidence/thresholds.md).
# Reads lumen_design.rds, lumen_outcomes_added.rds; writes res_strat_adjust.rds. Run from this directory.
# ------------------------------------------------------------------
if (!file.exists("added_fns.R")) stop("08_strat_adjust.R: run it from the chapter 27 code directory", call. = FALSE)
source("added_fns.R")
rule <- lumen_design_rule(".")
des <- readRDS("lumen_design.rds"); out <- readRDS("lumen_outcomes_added.rds")
stopifnot(identical(des$id, out$id))
y0 <- out$y0; y1 <- out$y1; tau <- mean(y1 - y0); n <- rule$n; n1 <- rule$n1; n0 <- n - n1
x <- des$x_pre; s <- des$segment; G <- sort(unique(s))
Xall <- cbind(x_pre = des$x_pre, eng = des$eng, tenure = des$tenure, ltv = des$ltv,
              model.matrix(~ factor(s))[, -1, drop = FALSE])
z975 <- qnorm(0.975)

## ---- exact randomization variances -------------------------------------------------------------------------
ng <- as.numeric(table(s)); n1g <- floor(rule$share_block * ng); n0g <- ng - n1g
S2g <- tapply(y0, s, var)
V_cr <- var(y0) * n / (n1 * n0)
V_strat <- sum((ng / n)^2 * S2g * (1 / n1g + 1 / n0g))
R2_strata <- summary(lm(y0 ~ factor(s)))$r.squared; R2_xpre <- cor(y0, x)^2; R2_all <- summary(lm(y0 ~ Xall))$r.squared

estimate_all <- function(y, w) {
  e <- list(unadj = dim_est(y, w), poststrat = strat_est(y, w, s), lin = lin_est(y, w, cbind(x)),
            cuped = cuped_est(y, w, x), lin_all = lin_est(y, w, Xall))
  c(sapply(e, `[[`, "est"), sapply(e, `[[`, "se"), theta = e$cuped$theta)
}
nm <- c("unadj", "poststrat", "lin", "cuped", "lin_all")

## ---- one experiment on the same data (seed 253011, complete randomization) ------------------------------------
set.seed(253011); w <- integer(n); w[sample.int(n, n1)] <- 1L
y <- ifelse(w == 1L, y1, y0)
run_v <- estimate_all(y, w)
run <- lapply(setNames(seq_along(nm), nm), function(j) list(est = unname(run_v[j]), se = unname(run_v[length(nm) + j])))
run$theta <- unname(run_v["theta"])

## ---- Monte Carlo: 2,000 complete randomizations (seed 253012) ---------------------------------------------------
R <- 2000L
set.seed(253012)
mc <- t(vapply(seq_len(R), function(r) {
  w <- integer(n); w[sample.int(n, n1)] <- 1L
  estimate_all(ifelse(w == 1L, y1, y0), w)
}, numeric(2 * length(nm) + 1)))
est <- mc[, seq_along(nm)]; se <- mc[, length(nm) + seq_along(nm)]; colnames(est) <- colnames(se) <- nm

## ---- Monte Carlo: 2,000 stratified randomizations (seed 253013) -------------------------------------------------
set.seed(253013)
mcs <- t(vapply(seq_len(R), function(r) {
  w <- assign_strat(s, rule$share_block)
  z <- strat_est(ifelse(w == 1L, y1, y0), w, s); c(z$est, z$se)
}, numeric(2)))

## ---- summaries ---------------------------------------------------------------------------------------------
e2 <- sweep(est, 2, colMeans(est))^2
V <- apply(est, 2, var); Vm <- apply(e2, 2, sd) / sqrt(R)
cover <- abs(est - tau) <= z975 * se
ratio_paired <- function(A, Bn) {                                  # var(A) / var(B) on the same draws, delta method
  rt <- V[A] / V[Bn]; list(ratio = unname(rt), mcse = unname(rt * sd(e2[, A] / V[A] - e2[, Bn] / V[Bn]) / sqrt(R)))
}
es2 <- (mcs[, 1] - mean(mcs[, 1]))^2
V_s <- var(mcs[, 1]); V_s_mcse <- sd(es2) / sqrt(R)
cov_s <- mc_rate(abs(mcs[, 1] - tau) <= z975 * mcs[, 2])
rt_s <- V_s / V[["unadj"]]

strat <- list(R = R, n_strata = length(G), shares = rule$share_block, n_g = ng, n1_g = n1g, R2_strata = R2_strata,
              var_cr = V[["unadj"]], var_cr_mcse = Vm[["unadj"]], var_strat = V_s, var_strat_mcse = V_s_mcse,
              var_diff_mcse = sqrt(Vm[["unadj"]]^2 + V_s_mcse^2),
              var_ratio = rt_s, var_ratio_mcse = rt_s * sqrt((V_s_mcse / V_s)^2 + (Vm[["unadj"]] / V[["unadj"]])^2),
              var_cr_exact = V_cr, var_strat_exact = V_strat,
              var_poststrat = V[["poststrat"]], var_poststrat_mcse = Vm[["poststrat"]],
              var_ratio_poststrat = ratio_paired("poststrat", "unadj")$ratio,
              var_ratio_poststrat_mcse = ratio_paired("poststrat", "unadj")$mcse,
              cover_strat_rate = cov_s$rate, cover_strat_mcse = cov_s$mcse,
              cover_poststrat_rate = mean(cover[, "poststrat"]), cover_poststrat_mcse = mc_rate(cover[, "poststrat"])$mcse,
              se_strat_mean = mean(mcs[, 2]), se_strat_mcse = sd(mcs[, 2]) / sqrt(R),
              se_poststrat_mean = mean(se[, "poststrat"]), se_poststrat_mcse = sd(se[, "poststrat"]) / sqrt(R),
              strat_mean = mean(mcs[, 1]), strat_mcse = sd(mcs[, 1]) / sqrt(R),
              run_poststrat = run$poststrat)
dl <- e2[, "lin"] - e2[, "unadj"]; dlc <- e2[, "lin"] - e2[, "cuped"]
adjust <- list(R = R, tau = tau, tol_lc = 0.01, R2_xpre = R2_xpre, R2_all = R2_all,
               var_unadj = V[["unadj"]], var_unadj_mcse = Vm[["unadj"]],
               var_lin = V[["lin"]], var_lin_mcse = Vm[["lin"]], var_cuped = V[["cuped"]], var_cuped_mcse = Vm[["cuped"]],
               var_lin_all = V[["lin_all"]], var_lin_all_mcse = Vm[["lin_all"]],
               var_diff_mcse = sd(dl) / sqrt(R),
               lin_cuped_gap = abs(V[["lin"]] - V[["cuped"]]) / V[["unadj"]],
               lin_cuped_gap_mcse = sd(dlc) / sqrt(R) / V[["unadj"]],
               var_ratio = lapply(setNames(c("lin", "cuped", "lin_all"), c("lin", "cuped", "lin_all")),
                                  function(e) ratio_paired(e, "unadj")),
               cover = c(setNames(as.list(colMeans(cover[, c("unadj", "lin", "cuped", "lin_all")])),
                                  paste0(c("unadj", "lin", "cuped", "lin_all"), "_rate")),
                         setNames(lapply(c("unadj", "lin", "cuped", "lin_all"), function(e) mc_rate(cover[, e])$mcse),
                                  paste0(c("unadj", "lin", "cuped", "lin_all"), "_mcse"))),
               se_mean = as.list(colMeans(se)), se_mcse = as.list(apply(se, 2, sd) / sqrt(R)),
               est_mean = as.list(colMeans(est)), est_mcse = as.list(apply(est, 2, sd) / sqrt(R)),
               lin_minus_cuped_sd = sd(est[, "lin"] - est[, "cuped"]),
               run = run)
saveRDS(list(strat = strat, adjust = adjust,
             params = list(n = n, n1 = n1, tau = tau, R = R, seeds = c(run = 253011, mc_cr = 253012, mc_strat = 253013))),
        "res_strat_adjust.rds")

f4 <- function(v) sprintf("%.4f", v)
cat(sprintf("08 stratification and adjustment: n = %d, R = %d, tau = %.2f\n", n, R, tau))
cat("  variance (MC; exact): DIM", f4(V[["unadj"]]), f4(V_cr), "| stratified design", f4(V_s), f4(V_strat), "\n")
cat("  ratios to DIM: stratified", f4(rt_s), "post-strat", f4(strat$var_ratio_poststrat), "Lin", f4(adjust$var_ratio$lin$ratio),
    "CUPED", f4(adjust$var_ratio$cuped$ratio), "Lin all", f4(adjust$var_ratio$lin_all$ratio), "\n")
cat("  |var Lin - var CUPED| / var DIM", sprintf("%.2e", adjust$lin_cuped_gap), "(mcse", sprintf("%.1e", adjust$lin_cuped_gap_mcse), ")\n")
cat("  coverage: DIM", f4(adjust$cover$unadj_rate), "Lin", f4(adjust$cover$lin_rate), "CUPED", f4(adjust$cover$cuped_rate),
    "Lin all", f4(adjust$cover$lin_all_rate), "post-strat", f4(strat$cover_poststrat_rate), "stratified", f4(cov_s$rate), "\n")
cat("  run: DIM", f4(run$unadj$est), "(", f4(run$unadj$se), ") post-strat", f4(run$poststrat$est), "(", f4(run$poststrat$se),
    ") Lin", f4(run$lin$est), "(", f4(run$lin$se), ") CUPED", f4(run$cuped$est), "(", f4(run$cuped$se), ") theta", f4(run$theta),
    "Lin all", f4(run$lin_all$est), "(", f4(run$lin_all$se), ")\n")
