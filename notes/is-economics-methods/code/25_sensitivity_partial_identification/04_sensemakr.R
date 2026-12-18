# =====================================================================
# 25_sensitivity_partial_identification / 04_sensemakr.R
# sensemakr on the inherited Nova regression (nova_sensitivity.rds, seed 1515, not redrawn),
# reconciled with the hand formulas of sens_fns.R (design 5.7: the inherited RV 0.287 was computed
# by hand in 02_sensitivity_bounds.R; here sensemakr 0.1.6 computes it again).
#   Regression: lm(log_sales ~ adopt + x), the inherited "naive adjusted" fit (0.696, se 0.023).
#   Robustness value RV: the common partial R2 that an omitted confounder would need with the
#   treatment (R2_{D~Z|X}) AND with the outcome (R2_{Y~Z|D,X}), equal on both sides, to bring the
#   estimate to zero (alpha = 0) or its 95% interval to zero (RV_alpha, alpha = 0.05). It bounds
#   equal strengths, not the strength of one variable on one side.
#   Partial R2 of the treatment with the outcome, R2_{Y~D|X} = t^2 / (t^2 + df): the share of the
#   outcome's residual variance a confounder must explain if it explains all of the treatment's.
#   Simulation truth (Nova's U is in the data): U's own partial R2 with treatment and outcome, the
#   actual bias (naive minus oracle) and the bias formula at U's partial R2 values, which reproduce
#   each other exactly (an identity of least squares).
# Writes:
#   res_sensemakr.rds   $rv, $rv_alpha, $r2yd_x, $f2yd_x, $est, $se, $t, $df (sensemakr), $hand (same
#                       fields by hand), $stats (sensemakr's sensitivity_stats), $true (r2dz, r2yz,
#                       bias_formula, bias_actual, oracle_est, oracle_se)
#   truth23.rds         creates the file with $nova: the inherited DGP constants read from the lines
#                       of 01_dgp.R, tau, U's partial R2 values, the actual bias, the oracle R2
# Seeds: none (no random numbers).  Run from this directory after 01 to 03:  Rscript 04_sensemakr.R
# =====================================================================
source("sens_fns.R")
suppressPackageStartupMessages(library(sensemakr))

D <- readRDS("nova_sensitivity.rds"); dat <- D$data

## ---- the inherited DGP constants, read from 01_dgp.R (not retyped) ----------------------------
src <- readLines("01_dgp.R", warn = FALSE)
grab <- function(pattern) {
  hit <- Filter(length, regmatches(src, regexec(pattern, src)))
  if (length(hit) != 1L) stop("04_sensemakr: 01_dgp.R has ", length(hit), " lines matching ", pattern, call. = FALSE)
  as.numeric(hit[[1]][-1])
}
num <- "(-?[0-9.]+)"
adopt_c <- grab(paste0("^adopt <- rbinom\\(N, 1, plogis\\(", num, " \\+ ", num, "\\*x \\+ ", num, "\\*u_management\\)\\)$"))
sales_c <- grab(paste0("^log_sales <- ", num, " \\+ tau\\*adopt \\+ ", num, "\\*x \\+ ", num, "\\*u_management \\+ rnorm\\(N, sd=", num, "\\)$"))
nc_c <- grab(paste0("^pre_policy_complaints <- ", num, "\\*u_management \\+ ", num, "\\*x \\+ rnorm\\(N, sd=", num, "\\)$"))
dgp <- list(seed = grab("^set\\.seed\\(([0-9]+)\\)$"), n = grab("^N <- ([0-9]+)$"), tau = grab(paste0("^tau <- ", num, "$")),
            adopt_a0 = adopt_c[1], adopt_x = adopt_c[2], adopt_u = adopt_c[3],
            sales_mu = sales_c[1], sales_x = sales_c[2], sales_u = sales_c[3], sales_sd = sales_c[4],
            nc_u = nc_c[1], nc_x = nc_c[2], nc_sd = nc_c[3])
stopifnot(dgp$tau == D$truth, dgp$n == nrow(dat))

## ---- sensemakr and the hand formulas ----------------------------------------------------------
fit <- lm(log_sales ~ adopt + x, dat)
sm <- sensemakr(model = fit, treatment = "adopt", q = 1, alpha = 0.05)
ss <- sm$sensitivity_stats
cf <- coef(summary(fit))["adopt", ]; df <- fit$df.residual
hand <- list(est = cf[["Estimate"]], se = cf[["Std. Error"]], t = cf[["t value"]], df = df,
             r2yd_x = partial_r2(cf[["t value"]], df), rv = rv(cf[["t value"]], df),
             rv_alpha = rv(cf[["t value"]], df, alpha = 0.05))

## ---- simulation truth: the omitted U itself -----------------------------------------------------
fit_or <- lm(log_sales ~ adopt + x + u_management, dat)
fit_d <- lm(adopt ~ x + u_management, dat)
r2yz <- partial_r2(coef(summary(fit_or))["u_management", "t value"], fit_or$df.residual)
r2dz <- partial_r2(coef(summary(fit_d))["u_management", "t value"], fit_d$df.residual)
true <- list(r2dz = r2dz, r2yz = r2yz, bias_formula = bias_bound(r2yz, r2dz, hand$se, df),
             bias_actual = unname(coef(fit)["adopt"] - coef(fit_or)["adopt"]),
             oracle_est = unname(coef(fit_or)["adopt"]), oracle_se = coef(summary(fit_or))["adopt", "Std. Error"])

res <- list(rv = as.numeric(ss$rv_q), rv_alpha = as.numeric(ss$rv_qa), r2yd_x = ss$r2yd.x, f2yd_x = ss$f2yd.x,
            est = ss$estimate, se = ss$se, t = ss$t_statistic, df = ss$dof, hand = hand, stats = ss, true = true)
saveRDS(res, "res_sensemakr.rds")

truth <- list(nova = list(tau = D$truth, dgp = dgp, r2dz = r2dz, r2yz = r2yz, bias_actual = true$bias_actual,
                          rmax_oracle = summary(fit_or)$r.squared))
saveRDS(truth, "truth23.rds")

cat(sprintf("04_sensemakr: estimate %.3f (se %.3f, t %.2f, df %d) | RV sensemakr %.6f hand %.6f | RV_0.05 %.6f / %.6f | partial R2 %.6f / %.6f\n",
            res$est, res$se, res$t, as.integer(res$df), res$rv, hand$rv, res$rv_alpha, hand$rv_alpha, res$r2yd_x, hand$r2yd_x))
cat(sprintf("    simulation's U: R2_D~U|X %.4f, R2_Y~U|D,X %.4f | bias formula %.6f, naive - oracle %.6f\n",
            r2dz, r2yz, true$bias_formula, true$bias_actual))
