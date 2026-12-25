# tests/test_reproduce.R
# The numbers that chapter 27 prints from scripts 01 to 06, read from the stored lumen_params.rds, res_cuped.rds, res_power.rds, res_peek.rds and res_interf.rds, each rounded to the digits the
# chapter prints and compared with the printed value. The order-probability cap 0.95 is a DGP constant of
# 05_interference.R (four pmin(..., 0.95) lines). Nothing is recomputed: scripts 01 to 06 are not run.
# Run from the code directory:  Rscript tests/test_reproduce.R
p <- readRDS("lumen_params.rds"); cu <- readRDS("res_cuped.rds"); pw <- readRDS("res_power.rds")
pk <- readRDS("res_peek.rds"); it <- readRDS("res_interf.rds")
rnd <- function(v, printed, digits) isTRUE(all.equal(round(unname(v), digits), printed, tolerance = 0))

## ---- 15,000-per-arm opening run, plain (Sections 1 and 6.1): 0.059, SE 0.069, t 0.86, p 0.392 ---------------------------
stopifnot(rnd(cu$plain["est"], 0.059, 3), rnd(cu$plain["se"], 0.069, 3), rnd(cu$plain["t"], 0.86, 2),
          rnd(cu$plain["p"], 0.392, 3), rnd(pw$diff_run, 0.059, 3), rnd(pw$se_run, 0.069, 3), rnd(pw$p_run, 0.392, 3))
## ---- CUPED on the same run (Section 6.3): 0.107, SE 0.050, t 2.14, theta 0.692 -----------------------------------------------
stopifnot(rnd(cu$cuped["est"], 0.107, 3), rnd(cu$cuped["se"], 0.050, 3), rnd(cu$cuped["t"], 2.14, 2),
          rnd(cu$cuped["theta"], 0.692, 3))
## ---- variance-reduction factor, 1 - rho^2, rho (Section 6.3): 0.526, 0.518, 0.694 ------------------------------------------
stopifnot(rnd(cu$vr_emp, 0.526, 3), rnd(cu$one_minus_rho2, 0.518, 3), rnd(cu$rho, 0.694, 3), rnd(p$rho_corr, 0.694, 3))
## ---- n per arm for 80 % power: 56,516 plain, 29,265 CUPED -----------------------------------------------------------
stopifnot(cu$n_plain == 56516, cu$n_cuped == 29265, pw$n_needed == 56516)
## ---- DGP primitives: effect 0.1, relative lift 2 %, SD of Y(0) 6.00 ---------------------------------------------------
stopifnot(p$delta == 0.1, rnd(p$rel_lift, 0.02, 2), rnd(p$sd_Y0, 6.00, 2))
## ---- interference (Sections 3.5 and 6.5): user-level A/B 0.129, true global effect 0.040, ratio 3.2 ------------------------------
stopifnot(rnd(it$userAB["mean"], 0.129, 3), rnd(it$true_ate, 0.040, 3), rnd(it$userAB["mean"] / it$true_ate, 3.2, 1))
## ---- naive peeking false-positive rate at 14 looks (Section 6.4): 0.21 --------------------------------------------------
stopifnot(pk$naive_curve$looks[5] == 14, rnd(pk$naive_curve$fpr[5], 0.21, 2))
## ---- mSPRT exact type I error by number of looks: rises to 0.008 at 14 looks, below 0.01 throughout --------------------------
stopifnot(identical(pk$msprt_curve$looks, pk$naive_curve$looks), pk$msprt_curve$fpr[5] == pk$msprt_typeI,
          rnd(pk$msprt_typeI, 0.008, 3), all(diff(pk$msprt_curve$fpr) > 0), all(pk$msprt_curve$fpr < 0.01))
## ---- design of the opening run (Sections 1 and 6.1): MDE 0.194 (3.9 %), power 0.303, simulated power 0.306 ---------------
stopifnot(rnd(pw$mde_run, 0.194, 3), rnd(100 * pw$mde_run_rel, 3.9, 1), rnd(pw$power_run, 0.303, 3),
          abs(pw$emp_power_run - 0.306) <= 5e-4 + 1e-12)
## ---- power table (Section 6.2) and the fixed-sample test at 40,000 per arm (Sections 3.3 and 6.4): 0.654 ----------------
stopifnot(pw$curve$n == c(5000, 10000, 15000, 25000, 40000, 56500, 80000, 120000),
          rnd(pw$curve$power, c(0.13, 0.22, 0.30, 0.46, 0.65, 0.80, 0.92, 0.98), 2), rnd(pw$curve$power[5], 0.654, 3))
## ---- CUPED p value on the opening run 0.032; simulated power 0.305 plain, 0.502 CUPED (Section 6.3) ---------------------
stopifnot(rnd(cu$cuped["p"], 0.032, 3), rnd(cu$power["plain"], 0.305, 3), rnd(cu$power["cuped"], 0.502, 3))
## ---- naive peeking at 1, 2, 5 and 10 looks 0.049, 0.082, 0.145, 0.193; mSPRT power 0.312 (Section 6.4) -------------------
stopifnot(abs(pk$naive_curve$fpr[1:4] - c(0.049, 0.082, 0.145, 0.193)) <= 5e-4 + 1e-12,
          abs(pk$msprt_power - 0.312) <= 5e-4 + 1e-12)
## ---- interference: order probabilities 0.20 and 0.35, bias of the user-level A/B 0.089 (Section 6.5) ---------------------
stopifnot(it$params["p0"] == 0.20, it$params["p1"] == 0.35, rnd(it$userAB["bias"], 0.089, 3))
## ---- order-probability cap 0.95: a constant of 05_interference.R ------------------------------------------------
src <- readLines("05_interference.R")
stopifnot(sum(grepl("pmin\\(.*, 0\\.95\\)", src)) == 4)
cat("test_reproduce: OK\n")
