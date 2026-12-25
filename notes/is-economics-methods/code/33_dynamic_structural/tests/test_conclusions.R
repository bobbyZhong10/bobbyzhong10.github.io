# ------------------------------------------------------------------
# tests/test_conclusions.R -- the chapter's conclusions, with direction, from the stored results.
# Run from the chapter code directory (tests/run_tests.R does this; covers() comes from chapter_kit.R).
# ------------------------------------------------------------------
source("numbers_def.R")
D <- readRDS("dgp.rds"); C <- readRDS("ccp.rds"); n <- collect_numbers33()
th <- D$truth$theta1; RC <- D$truth$RC

## ---- the stored policy is the fixed point at the true parameters and rises with staleness (3.2, 6.1) ----
p_true <- upgrade_prob33(th, RC, D$beta, D$xs, D$Tr)
stopifnot(max(abs(p_true - D$sol$Pup)) < 1e-10, all(diff(D$sol$Pup) > 0))
stopifnot(all(abs(rowSums(D$Tr$Pk) - 1) < 1e-12), all(abs(rowSums(D$Tr$P0) - 1) < 1e-12))
stopifnot(all(D$Tr$P0[, 1:3] == rep(D$pj, each = D$K)))         # after an upgrade the next state is 0, 1 or 2

## ---- panel: every merchant starts at x = 0; the highest levels do not occur, x = 15 rarely (6.1) ----
first <- !duplicated(D$dat$mid)
stopifnot(all(D$dat$x[first] == 0), n$panel_x_max == 15, n$panel_n_at_x_max < 10)
visits <- tabulate(D$dat$x + 1, D$K)
freq <- vapply(D$xs, function(x) mean(D$dat$i[D$dat$x == x]), numeric(1))
often <- visits >= 200                                          # levels with plentiful observations
stopifnot(max(abs(freq - D$sol$Pup)[often]) < 0.03)             # dots and curve agree there
stopifnot(n$panel_upgrade_rate < n$cf_base_true)                # 30 periods from x = 0 against the steady state

## ---- opening puzzle: the myopic fit looks acceptable, its parameters are wrong (1, 6.2) ----
p_my <- upgrade_prob33(D$myopic[1], D$myopic[2], 0, D$xs, D$Tr)
stopifnot(max(abs(p_my - plogis(D$myopic[1] * D$xs - D$myopic[2]))) < 1e-12)   # beta = 0 is a static logit
stopifnot(max(abs(freq - p_my)[visits >= 1000]) < 0.05)         # roughly matches where most observations lie
stopifnot(covers(c(2.5, 3), n$myopic_theta1_ratio))             # nearly triple the truth
stopifnot(covers(c(49, 50), n$loglik_gap))                      # the dynamic model fits better, equal number of parameters

## ---- the stored estimates maximize their likelihoods; both dynamic estimators are near the truth (6.3, 6.4) ----
for (h in list(c(0.002, 0), c(-0.002, 0), c(0, 0.03), c(0, -0.03)))
  stopifnot(loglik33(D$nfxp$par + h, D$beta, D) < n$loglik_nfxp, loglik33(D$myopic + h, 0, D) < n$loglik_myopic)
stopifnot(all(abs(D$nfxp$par - c(th, RC)) < 2 * D$nfxp$se))
stopifnot(all(abs(C$ccp - D$nfxp$par) < 2 * D$nfxp$se))
for (est in list(D$nfxp$par, unname(C$ccp))) stopifnot(all(abs(est - c(th, RC)) < abs(D$myopic - c(th, RC))))

## ---- fixed subsidy: the dynamic model is close, the myopic model overstates by more than 70% (4.5, 6.5) ----
stopifnot(n$cf_delta_true > 0, abs(n$cf_ratio_nfxp - 1) < 0.05, covers(c(1.7, 1.8), n$cf_ratio_myopic))
for (k in c("true", "nfxp", "myopic"))
  stopifnot(abs(n[[paste0("cf_sub_", k)]] - n[[paste0("cf_base_", k)]] - n[[paste0("cf_delta_", k)]]) < 1e-12)
# the rates at the true parameters, recomputed with the stationary distribution solved as a linear system
# instead of by iteration; the subsidy of 1.2 is 30% of the true RC, so the subsidized cost is 0.7 RC
rate <- function(p) {
  P <- p * D$Tr$P0 + (1 - p) * D$Tr$Pk
  d <- solve(rbind(t(P)[-1, ] - diag(D$K)[-1, ], 1), c(rep(0, D$K - 1), 1))
  sum(d * p)
}
stopifnot(abs(rate(p_true) - n$cf_base_true) < 1e-8,
          abs(rate(upgrade_prob33(th, 0.7 * RC, D$beta, D$xs, D$Tr)) - n$cf_sub_true) < 1e-8)

## ---- normalization: data and fixed-subsidy effect do not move with kappa, the 30% cut does (7) ----
stopifnot(all(C$norm_check[, "ccp_gap"] < 1e-12), max(abs(C$norm_check[, "d_fixed"] - n$cf_delta_true)) < 1e-10)
stopifnot(n$norm_prop_km1 < n$norm_prop_k0, n$norm_prop_k0 < n$norm_prop_kp1,
          abs(n$norm_prop_k0 - n$cf_delta_true) < 1e-10)        # at kappa = 0 the cut and the subsidy coincide
