# ------------------------------------------------------------------
# 11_panel_var.R -- block D6: a bivariate panel VAR of promotion spend X_it (hundreds of USD a month) and GMV Y_it
# (thousands of USD a month), 1,000 merchants, 10 months (T = 9 regression periods). Three worlds, one generator
# (gen_D6 in pvar_fns.R):
#   main    A_1 = [0.5 0.2; 0.3 0.6] (rows: equations X, Y), B = [1 0; 0.5 1]: the promotion budget is fixed before the
#           month starts, and USD 100 of promotion raises the GMV of the same month by USD 500 (beta = 0.5, as in D3)
#   null    promotion has no effect on GMV: A_1 = [0.5 0.2; 0 0.6], B = I; the budget still follows last month's GMV
#   driver  promotion has no effect on GMV; an unrecorded variable F_it raises promotion now (loading 1) and GMV next
#           month (loading 0.6), so promotion Granger-causes GMV with coefficient 0.6 / 2 = 0.3 (Theorem 10)
# The design was fixed before any sample was drawn. One sample of `main` (seed 1171): within estimates, one-step GMM with
# the levels of both variables at lags 2 to 4 as instruments, one column per month and lag (r = 42 per equation) and one
# column per lag (collapsed, r = 6), tests, and the responses under the two orderings with bands from resampled merchants
# (seed 1172, collapsed set). Exact values for all worlds: limits of the within estimator, asymptotic SDs of GMM,
# responses, variance shares, and the pooled limit when slopes differ across merchants.
# Monte Carlo: 12_panel_var_mc.R. Reads nothing; writes nimbus_D6.rds, res_d6.rds. About 4 minutes (bootstrap).
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("dyn_fns.R"); source("pvar_fns.R")
suppressPackageStartupMessages(library(plm))

vars <- c("x", "y"); ord <- list(xy = c("x", "y"), yx = c("y", "x"))
P_D6 <- list(N = 1000, T = 10, mu = c(10, 20), sd_m = c(2, 3), cor_m = 0.5, sd_lambda = c(1, 2),
             worlds = list(main = list(A = rbind(c(0.5, 0.2), c(0.3, 0.6)), B = rbind(c(1, 0), c(0.5, 1))),
                           null = list(A = rbind(c(0.5, 0.2), c(0, 0.6)), B = diag(2)),
                           driver = list(A = rbind(0, c(0, 0.6, 0.6), 0),                    # state (X, Y, F)
                                         B = rbind(c(1, 0, 1), c(0, 1, 0), c(0, 0, 1)))))
run <- list(max_lag = 4, H = 12, R_boot = 50000, R_mc = 40000, R_band = 10000, B_band = 199,
            seed = list(D6 = 1171, boot = 1172, mc_main = 1181, mc_null = 1182, mc_driver = 1183, band = 1191))
args <- commandArgs(TRUE)                                    # checks only: Rscript 11_panel_var.R <R_boot> <bootstrap seed>
if (length(args) >= 1) run$R_boot <- as.integer(args[1])
if (length(args) >= 2) run$seed$boot <- as.integer(args[2])
nam <- function(M) { dimnames(M) <- list(vars, vars); M }

## ---- exact values ----------------------------------------------------------------------------------
TT <- P_D6$T - 1; H <- run$H; W <- P_D6$worlds
Vm <- diag(P_D6$sd_m) %*% matrix(c(1, P_D6$cor_m, P_D6$cor_m, 1), 2) %*% diag(P_D6$sd_m)
pf <- 1 / 2                                                      # pi = c_X / (1 + c_X^2) of Theorem 10 with c_X = 1
red <- list(main = list(A = nam(W$main$A), S = nam(W$main$B %*% t(W$main$B))),
            null = list(A = nam(W$null$A), S = nam(W$null$B %*% t(W$null$B))),
            driver = list(A = nam(rbind(c(0, 0), c(0.6 * pf, 0.6))),                         # Theorem 10 (i), a = 0
                          S = nam(diag(c(2, 1 + 0.6^2 * ((1 - pf)^2 + pf^2))))))
exact <- lapply(setNames(names(W), names(W)), function(w) list(
  A = red[[w]]$A, Sigma = red[[w]]$S, corr = red[[w]]$S[1, 2] / sqrt(red[[w]]$S[1, 1] * red[[w]]$S[2, 2]),
  eigen = sort(abs(eigen(red[[w]]$A)$values), decreasing = TRUE), fe_plim = fe_plim_var(red[[w]]$A, red[[w]]$S, TT),
  gmm_asd = nam(t(gmm_asd(W[[w]]$A, W[[w]]$B, Vm, red[[w]]$S, P_D6$N, P_D6$T, run$max_lag)))))    # rows: equations
exact$irf <- lapply(ord, function(o) irf(t(red$main$A), chol_B(red$main$S, o), H))      # xy: the true structural responses
exact$irf_driver <- lapply(ord, function(o) irf(t(red$driver$A), chol_B(red$driver$S, o), H))
exact$irf_fe <- irf(t(exact$main$fe_plim), chol_B(red$main$S, ord$xy), H)               # true Sigma, limit of the within slopes
exact$fevd <- lapply(exact$irf, fevd)
exact$long_run <- solve(diag(2) - red$main$A) %*% W$main$B                             # sums of the responses over all horizons
exact$het <- nam(het_limit(list(rbind(c(0.5, 0.2), c(0, 0.4)), rbind(c(0.5, 0.2), c(0, 0.8))), diag(2), c(0.5, 0.5)))

## ---- one sample of the main world ------------------------------------------------------------------
set.seed(run$seed$D6); d6 <- gen_D6(P_D6)
saveRDS(d6, "nimbus_D6.rds")
V6 <- pvar_array(d6, vars)
fit <- list(FE = pvar_fe(V6), GMM42 = pvar_gmm(V6, max_lag = run$max_lag),
            GMM6 = pvar_gmm(V6, max_lag = run$max_lag, collapse = TRUE))
fit2 <- pvar_gmm(V6, p = 2, max_lag = run$max_lag, collapse = TRUE)                    # one more lag
# m_1, m_2 and the two-step Hansen J of each equation (plm::pgmm on the month-demeaned data, the same instruments)
dm <- d6; for (v in vars) dm[[v]] <- d6[[v]] - stats::ave(d6[[v]], d6$t)
pdm <- pdata.frame(dm, index = c("id", "t"))
diag_eq <- lapply(list(GMM42 = FALSE, GMM6 = TRUE), function(coll) lapply(setNames(vars, vars), function(v) {
  f <- stats::as.formula(paste(v, "~ lag(x, 1) + lag(y, 1) | lag(x, 2:4) + lag(y, 2:4)"))
  g <- function(model) gmm_summary(pgmm(f, pdm, effect = "individual", model = model, transformation = "d", collapse = coll),
                                   "lag(x, 1)")
  one <- g("onestep"); two <- g("twosteps")
  c(one[c("r", "m1", "m1_p", "m2", "m2_p")], two[c("J", "J_df", "J_p")])
}))
resp <- lapply(ord, function(o) irf(fit$GMM6$coef, chol_B(fit$GMM6$Sigma, o), H))
resp_fe <- irf(fit$FE$coef, chol_B(fit$FE$Sigma, ord$xy), H)
set.seed(run$seed$boot)
draws <- boot_irf(V6, ord, H, run$R_boot, max_lag = run$max_lag, collapse = TRUE)       # [h, variable, shock, ordering, draw]
band <- apply(draws, 1:4, stats::quantile, probs = c(0.025, 0.975)); bsd <- apply(draws, 1:4, stats::sd)

lag2 <- grep("_l2$", colnames(fit2$vcov), value = TRUE)
res <- list(P = P_D6, run = run, exact = exact, fit = fit, diag_eq = diag_eq, fit2 = fit2,
            tests = c(lapply(fit, granger, cause = "x", eq = "y"),
                      list(GMM6_yx = granger(fit$GMM6, "y", "x"), VAR2_xy = granger(fit2, "x", "y"),
                           VAR2_lag2 = wald_zero(fit2, lag2))),
            eigen = lapply(fit, function(f) sort(Mod(eigen(t(f$coef))$values), decreasing = TRUE)),
            irf = resp, irf_fe = resp_fe, band = band, bsd = bsd, fevd = lapply(resp, fevd))
saveRDS(res, "res_d6.rds")

## ---- report ----------------------------------------------------------------------------------------
cat(sprintf("=== D6: %d merchants, %d months, seed %d ===\n", P_D6$N, P_D6$T, run$seed$D6))
for (e in vars) for (j in vars) {
  k <- paste0(j, "_l1")
  cat(sprintf("a_%s%s: truth %.2f, limit of FE %.4f, asymptotic SD of GMM42 %.4f\n", toupper(e), toupper(j), red$main$A[e, j],
              exact$main$fe_plim[e, j], exact$main$gmm_asd[e, j]))
  for (n in names(fit)) cat(sprintf("    %-5s %.4f (%.4f)\n", n, fit[[n]]$coef[k, e], fit[[n]]$se[k, e]))
}
print(res$tests); print(res$eigen); print(lapply(fit, `[[`, "Sigma")); str(diag_eq)
for (o in names(ord)) {
  cat("GMV after a one-SD promotion shock, ordering", o, "\n")
  print(round(cbind(truth = exact$irf$xy[, "y", "x"], limit = exact$irf[[o]][, "y", "x"], est = resp[[o]][, "y", "x"],
                    lo = band[1, , "y", "x", o], hi = band[2, , "y", "x", o], sd = bsd[, "y", "x", o]), 4))
}
cat("the same, X first, from the within estimates (sample; limit with the true Sigma)\n")
print(round(cbind(resp_fe[, "y", "x"], exact$irf_fe[, "y", "x"]), 4))
cat("Saved nimbus_D6.rds, res_d6.rds\n")
