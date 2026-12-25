# ============================================================================
# 10_diagnostics.R  --  design diagnostics for the Meridian encouragement (data of 01_dgp.R, read only)
# ----------------------------------------------------------------------------
# Reads meridian_data.rds (written by 01_dgp.R, seed 404, n = 30,000) and res_iv.rds without changing them.
# No random numbers are drawn.
#   (1) Balance: regress Z on the pre-treatment covariates -- firm size W (standardised) and indicators of
#       size quintiles 2 to 5 (cut at the sample quintiles of W) -- with an intercept; HC1 covariance; joint
#       Wald test that the five slopes are zero, chi-square(5) (the F form W / 5 against F(5, n - 6) too).
#       Also the standardised mean difference of W between Z = 1 and Z = 0 (pooled sd).
#       W is the only pre-treatment covariate the Meridian data hold: the joint test on W and its quintile
#       indicators is still a test on ONE covariate (its shape), not balance across several characteristics.
#   (2) First stage and reduced form by size quintile (wald_by_cell, cell_se): first stage, ITT, their ratio,
#       standard errors (difference in means, unequal variances; Wald by the delta method), cell F.
#   (3) Overall first-stage F of D on Z, two variance estimators: IID (classical) and HC1; with one
#       instrument and one endogenous regressor the HC1 version is the effective F. Both must reproduce
#       res_iv.rds (F_iid 9483, eff_F 9486).
#   (4) Visual IV: the line through the origin fitted to the five (first stage, reduced form) points with
#       weights n_g p_g (1 - p_g) has slope sum w fs rf / sum w fs^2, which equals the saturated 2SLS with
#       quintile-interacted instruments (derivation D1 in added_fns.R).
# Writes res_diag.rds. Run from this directory:  Rscript 10_diagnostics.R
# ============================================================================
# Rscript writes spaces in --file= as "~+~"; decode them so paths with spaces work.
here <- dirname(gsub("~+~", " ", sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE))
if (length(here) == 0 || here == "") here <- "."
source(file.path(here, "added_fns.R"))

old <- readRDS(file.path(here, "meridian_data.rds")); iv <- readRDS(file.path(here, "res_iv.rds"))
dat <- old$dat; n <- nrow(dat)
W <- dat$W; Z <- dat$Z; D <- dat$D; Y <- dat$Y

## ---- (1) balance ------------------------------------------------------------------------------------
qb <- quantile(W, seq(0, 1, 0.2), names = FALSE); qb[1] <- -Inf; qb[6] <- Inf
q <- cut(W, qb, labels = FALSE)
Xb <- cbind(W = W, q2 = as.numeric(q == 2), q3 = as.numeric(q == 3), q4 = as.numeric(q == 4), q5 = as.numeric(q == 5))
bal <- balance_test(Z, Xb)
sp <- sqrt((var(W[Z == 1]) + var(W[Z == 0])) / 2)
bal$smd_W <- (mean(W[Z == 1]) - mean(W[Z == 0])) / sp
bal$mean_W_z1 <- mean(W[Z == 1]); bal$mean_W_z0 <- mean(W[Z == 0])
bal$share_z1 <- mean(Z)
# W alone (the single-covariate version of the regression)
bal$W_only <- balance_test(Z, cbind(W = W))[c("wald", "p_joint")]

## ---- (2) first stage and reduced form by size quintile ----------------------------------------
fsrf <- cbind(wald_by_cell(Y, D, Z, q), cell_se(Y, D, Z, q)[, -1])
fsrf$W_mean <- vapply(1:5, function(k) mean(W[q == k]), numeric(1))
fsrf$late_true <- vapply(1:5, function(k) mean(dat$tau[q == k & dat$is_complier]), numeric(1))   # sample oracle
fsrf$complier_true <- vapply(1:5, function(k) mean(dat$is_complier[q == k]), numeric(1))

## ---- (3) overall first-stage F, two variance estimators -----------------------------------------
fs_hc <- ols_hc1(D, cbind(1, Z))
e <- D - drop(cbind(1, Z) %*% fs_hc$coef)
se_iid <- sqrt(sum(e^2) / (n - 2) / sum((Z - mean(Z))^2))
Fst <- list(coef = unname(fs_hc$coef[2]), se_hc1 = unname(fs_hc$se[2]), se_iid = se_iid,
            hc1 = unname((fs_hc$coef[2] / fs_hc$se[2])^2), iid = unname((fs_hc$coef[2] / se_iid)^2))

## ---- (4) visual IV ----------------------------------------------------------------------------------
w <- fsrf$n * fsrf$pz * (1 - fsrf$pz)
vis <- list(slope = sum(w * fsrf$fs * fsrf$rf) / sum(w * fsrf$fs^2),
            sat2sls = tsls_sat(Y, D, Z, q)$est, sat2sls_se = tsls_sat(Y, D, Z, q)$se,
            unweighted_slope = sum(fsrf$fs * fsrf$rf) / sum(fsrf$fs^2),
            weights = unname(sat2sls_weights(D, Z, q)))

res <- list(balance = bal, fs_rf = fsrf, F = Fst, visual_iv = vis,
            legacy_F_iid = iv$F_iid, legacy_eff_F = unname(iv$eff_F), quintile_breaks = qb[2:5], n = n)
saveRDS(res, file.path(here, "res_diag.rds"))

cat("=== Design diagnostics on meridian_data.rds (n =", n, ") ===\n")
print(bal$coef, digits = 4)
cat(sprintf("joint Wald (HC1) = %.3f on %d df, p = %.3f | F form %.3f, p = %.3f | SMD(W) = %.4f\n",
            bal$wald, bal$df, bal$p_joint, bal$F, bal$p_F, bal$smd_W))
print(fsrf[, c("cell", "n", "W_mean", "fs", "fs_se", "rf", "rf_se", "wald", "wald_se", "fs_F")], digits = 4)
cat(sprintf("first-stage F: IID %.2f, HC1 %.2f (res_iv.rds: %.2f, %.2f)\n", Fst$iid, Fst$hc1, iv$F_iid, iv$eff_F))
cat(sprintf("visual IV slope %.4f = saturated 2SLS %.4f (SE %.4f)\n", vis$slope, vis$sat2sls, vis$sat2sls_se))
