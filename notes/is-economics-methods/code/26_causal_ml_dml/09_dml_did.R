# ==================================================================================================
# 26_causal_ml_dml / 09_dml_did.R  --  Task 35 block 3: DML for difference-in-differences (R 4.6.1)
#
# Setting (Halcyon, a new two-period panel): Halcyon observes each merchant's log GMV in a quarter before
# (t = 1) and a quarter after (t = 2) an opt-in ads programme opens; D = 1 for the merchants who opt in at the
# start of quarter 2. The untreated growth of a merchant depends on its pre-period characteristics X, and so
# does the decision to opt in: unconditional parallel trends fails, parallel trends conditional on X holds.
# Levels may differ freely between the groups (alpha depends on D), which DiD removes.
#
# DGP (did_draw(), did_fun() in added_fns.R), n = 8000 merchants, p = 10:
#   X ~ N(0, Sigma), Sigma_ij = 0.5^|i-j|; then U ~ U(0,1), eta ~ N(0, 0.5^2), eps1, eps2 ~ N(0, 0.3^2)
#   h(X) = 0.7 X1 X3 + 0.6 (X2^2 - 1)  in scenario "nl"  (the chapter's case: a logit and an OLS linear in X
#                                       are both misspecified; the constructed contrast)
#   h(X) = 0.7 X3 + 0.6 X2              in scenario "lin" (both parametric nuisance models correct, up to the
#                                       clipping of p, which binds for almost no unit)
#   p(X) = min(max(plogis(-0.2 + 0.3 X1 + 0.5 h(X)), 0.05), 0.95);  D = 1{U < p(X)}
#   trend(X) = 0.05 + 0.10 X1 + 0.20 h(X) + 0.05 X4;  tau(X) = 0.10 - 0.04 X1
#   alpha = 0.5 X1 + 0.3 X2 + 0.4 D + eta;  y1 = alpha + eps1;  y2 = alpha + trend(X) + tau(X) D + eps2
#   Conditional parallel trends: E[y2(0) - y1 | X, D] = trend(X). Target: ATT = E[tau(X) | D = 1] =
#   E[p tau] / E[p] (population; from 4,000,000 draws of X); the sample ATT is registered beside it.
#   The two scenarios are drawn from the same seed (same X, U, eta, eps): only the nuisance functions differ,
#   so the comparison isolates misspecification (G9, paired variants).
# Estimators (covariates: intercept + X1..X10): unconditional DiD; outcome regression (DRDID::reg_did_panel);
#   normalised IPW (DRDID::std_ipw_did_panel); doubly robust with parametric nuisances (DRDID::drdid_panel =
#   drdid(estMethod = "trad"), Sant'Anna and Zhao 2020 as implemented in DRDID 1.4.1); doubly robust with
#   5-fold cross-fitted xgboost nuisances (dml_did: p by binary:logistic, m = E[dy | X, D = 0] by squared
#   error on the training-fold controls; eta 0.1, max_depth 5, min_child_weight 10, 200 rounds).
#   Check on the registered panel: dml_did without cross-fitting, logit p and OLS m, equals drdid_panel.
# Monte Carlo: R = 300 samples, both scenarios each, all five estimators; bias, sd, mean SE, RMSE, coverage.
#
# Seeds: 243201 registered panel (brief); 243202 its cross-fitting folds (learner seeds 20 * 243202 + k, + 10);
#   243302 population ATT; 243600 + r, r = 1..300, Monte Carlo sample r (243601-243900), its folds
#   100 * (243600 + r) + 1 (24,360,101-24,390,001), learner seeds 20 x fold seed + k (+ 10).
# Writes: did_panel_added.rds, res_dml_did.rds.
# Run from this directory:  Rscript 09_dml_did.R   (about 2 minutes on 18 cores)
# ==================================================================================================
suppressPackageStartupMessages({ library(xgboost); library(DRDID); library(parallel) })
source("added_fns.R")
t_start <- proc.time()[["elapsed"]]
n <- 8000L; scen <- c("lin", "nl"); ests <- c("unc", "or", "ipw", "drpar", "drml")
learners <- list(p = lrn_xgb(objective = "binary:logistic"), m = lrn_xgb())
z <- qnorm(0.975)
truth <- did_truth_pop(4e6, 243302)
att_pop <- c(lin = truth$lin$att, nl = truth$nl$att)
for (s in scen) cat(sprintf("population ATT %-3s %.5f (MC se %.1e); population bias of the unconditional DiD %.5f\n",
                            s, truth[[s]]$att, truth[[s]]$att_mcse, truth[[s]]$unc_bias))

## ---- registered panel ----------------------------------------------------------------------------------------
pan <- did_draw(n, 243201)
saveRDS(pan, "did_panel_added.rds")
panel <- identity <- meta <- list()
for (s in scen) {
  p <- pan[[s]]; Xd <- as.matrix(p[, paste0("X", 1:10)]); dy <- p$y2 - p$y1
  par <- did_param(p$y1, p$y2, p$D, Xd)
  ml <- dml_did(dy, p$D, Xd, learners, folds = 5, seed = 243202)
  own <- dml_did(dy, p$D, Xd, list(p = lrn_logit(), m = lrn_ols()), folds = 1, seed = 243202)
  e <- c(par$unc$est, par$or$est, par$ipw$est, par$drpar$est, ml$est)
  se <- c(par$unc$se, par$or$se, par$ipw$se, par$drpar$se, ml$se)
  panel[[s]] <- data.frame(estimator = ests, est = e, se = se, lo = e - z * se, hi = e + z * se)
  identity[[s]] <- c(own = own$est, drdid = par$drpar$est, diff = own$est - par$drpar$est, own_se = own$se)
  meta[[s]] <- c(att_sample = mean(p$tau[p$D == 1]), share_treated = mean(p$D), n_treated = sum(p$D),
                 n_clip_lo = sum(p$ps == 0.05), n_clip_hi = sum(p$ps == 0.95), drml_n_trim = ml$n_trim,
                 drml_rmse_p = sqrt(mean((ml$p_hat - p$ps)^2)),
                 drml_rmse_m = sqrt(mean((ml$m_hat - p$trend)^2)))
  cat(sprintf("panel %-3s (ATT %.5f, sample ATT %.5f, share treated %.3f):\n", s, att_pop[[s]], meta[[s]][["att_sample"]], mean(p$D)))
  for (j in seq_along(ests)) cat(sprintf("   %-6s %.5f (SE %.5f) [%.5f, %.5f]\n", ests[j], e[j], se[j], e[j] - z * se[j], e[j] + z * se[j]))
  cat(sprintf("   own DR (no cross-fitting, logit + OLS) minus drdid_panel: %.2e\n", identity[[s]][["diff"]]))
}

## ---- Monte Carlo -------------------------------------------------------------------------------------------------
R <- 300L; seeds <- 243600 + seq_len(R)
mc_one <- function(r) {
  pd <- did_draw(n, seeds[r]); out <- NULL
  for (s in scen) {
    p <- pd[[s]]; Xd <- as.matrix(p[, paste0("X", 1:10)])
    par <- did_param(p$y1, p$y2, p$D, Xd)
    ml <- dml_did(p$y2 - p$y1, p$D, Xd, learners, folds = 5, seed = 100 * seeds[r] + 1)
    out <- rbind(out, data.frame(r = r, scen = s, estimator = ests,
                                 est = c(par$unc$est, par$or$est, par$ipw$est, par$drpar$est, ml$est),
                                 se = c(par$unc$se, par$or$se, par$ipw$se, par$drpar$se, ml$se)))
  }
  out
}
workers <- max(1L, min(17L, parallel::detectCores() - 1L))
t_mc <- proc.time()[["elapsed"]]
cl <- parallel::makePSOCKcluster(workers)
invisible(parallel::clusterCall(cl, setwd, getwd()))
invisible(parallel::clusterEvalQ(cl, { suppressPackageStartupMessages({ library(xgboost); library(DRDID) }); source("added_fns.R"); NULL }))
parallel::clusterExport(cl, c("seeds", "n", "scen", "ests", "learners"))
res_list <- parallel::clusterApplyLB(cl, seq_len(R), mc_one)
parallel::stopCluster(cl)
stopifnot(!any(vapply(res_list, inherits, logical(1), "try-error")))
reps <- do.call(rbind, res_list); rownames(reps) <- NULL
sec_mc <- proc.time()[["elapsed"]] - t_mc
summ <- do.call(rbind, lapply(scen, function(s) do.call(rbind, lapply(ests, function(e) {
  x <- reps[reps$scen == s & reps$estimator == e, ]; tv <- att_pop[[s]]
  cv <- mean(abs(x$est - tv) <= z * x$se)
  data.frame(scen = s, estimator = e, bias = mean(x$est) - tv, bias_mcse = sd(x$est) / sqrt(R), sd = sd(x$est),
             mean_se = mean(x$se), rmse = sqrt(mean((x$est - tv)^2)), cover = cv, cover_mcse = sqrt(cv * (1 - cv) / R))
}))))
cat(sprintf("Monte Carlo, R = %d, n = %d  [%d workers, %.0f s]\n", R, n, workers, sec_mc))
for (i in seq_len(nrow(summ))) with(summ[i, ], cat(sprintf("   %-3s %-6s bias %8.5f (MC se %.5f)  sd %.5f  mean SE %.5f  RMSE %.5f  coverage %.3f (MC se %.3f)\n",
                                                          scen, estimator, bias, bias_mcse, sd, mean_se, rmse, cover, cover_mcse)))

res <- list(truth = list(att_pop = att_pop, att_pop_mcse = c(lin = truth$lin$att_mcse, nl = truth$nl$att_mcse),
                         unc_bias_pop = c(lin = truth$lin$unc_bias, nl = truth$nl$unc_bias),
                         share_pop = c(lin = truth$lin$share, nl = truth$nl$share), N = truth$lin$N, seed = 243302),
            panel = panel, identity = identity, panel_meta = meta,
            mc = list(R = R, n = n, seeds = seeds, reps = reps, summary = summ),
            meta = list(n = n, p = 10L, seed = 243201, fold_seed = 243202, workers = workers, sec_mc = sec_mc,
                        R_version = R.version.string, sec_total = proc.time()[["elapsed"]] - t_start))
saveRDS(res, "res_dml_did.rds")
cat(sprintf("did_panel_added.rds, res_dml_did.rds written  [%.0f s]\n", res$meta$sec_total))
