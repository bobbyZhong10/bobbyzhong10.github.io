# ==================================================================================================
# 26_causal_ml_dml / 07_repeated_splits.R  --  Task 35 block 1: repeated cross-fitting (R 4.6.1)
#
# Question: how much does a DML estimate on the Halcyon data move when only the random fold assignment
# changes, and how does the median over S splits, with its adjusted SE, behave?
#
# (a) Halcyon sample (the stored halcyon.rds, n = 10000, p = 20; not regenerated). PLR by 5-fold
#     cross-fitting (dml_plr), repeated over S = 20 fold assignments, with two nuisance learners:
#       rf  : ranger, 1000 trees, mtry 8, min.node.size 5 (the learner of the chapter's 6.3), all threads;
#       xgb : xgboost, eta 0.1, max_depth 5, min_child_weight 10, 200 rounds, one thread (the Monte Carlo
#             learner below).
#     Both learners use the same 20 partitions (paired by design: the split is held fixed while the learner
#     changes). S = 20 by the brief's rule (one split took 23.5 s <= 60 s; task-35-evidence/thresholds.md).
#     Aggregation: median_agg() (brief): est = median(est_s), se = sqrt(median(se_s^2 + (est_s - est)^2)).
#     DoubleML 1.0.2's convention is registered beside it (median_agg_dml_convention()).
#     Truth: res_dml.rds$theta_plr_true (sample overlap-weighted effect, 0.144 in the text); the population PLR
#     target E[e(1-e) tau] / E[e(1-e)] from 4,000,000 draws of X.
# (b) Monte Carlo: R = 200 fresh samples of the Halcyon DGP (halcyon_draw(), the functional forms of 01_dgp.R),
#     n = 10000 each, S = 20 splits each, learner xgb (ranger at the chapter's spec is about 28 s per fit on
#     one thread, about 6 hours for this design). Target: the population PLR target. Coverage of the split-1
#     interval, of all single-split intervals, and of the median-aggregated interval.
#
# Seeds (G9, G22; none of the chapter's old seeds 1313, 7, 1001-1005, 2001-2005, 5001-5300):
#   243000 + s, s = 1..20      fold assignment of split s (brief); learner seeds 20 * (243000 + s) + k (l) and
#                              + 10 + k (m), k = 1..5 (4,860,021-4,860,415); xgboost draws nothing
#   243301                     population PLR target (8 chunks of 500,000 draws)
#   243400 + r, r = 1..200     Monte Carlo sample r; its split s uses fold seed 100 * (243400 + r) + s
#                              (24,340,101-24,360,020); learner seeds 20 x fold seed + k (+ 10)
# Reads: halcyon.rds, res_dml.rds (stored; old scripts not run, G27). Writes: res_splits.rds.
# Run from this directory:  Rscript 07_repeated_splits.R   (about 30 minutes on 18 cores)
# ==================================================================================================
suppressPackageStartupMessages({ library(ranger); library(xgboost); library(parallel) })
source("added_fns.R")
t_start <- proc.time()[["elapsed"]]
h <- readRDS("halcyon.rds"); old <- readRDS("res_dml.rds")
X <- as.matrix(h[, paste0("X", 1:20)]); Y <- h$Y; D <- h$D; n <- nrow(h)
S <- 20L; K <- 5L; split_seeds <- 243000 + seq_len(S)
nu <- halcyon_nuisance(X)
stopifnot(max(abs(nu$e - h$e_true)) == 0, max(abs(nu$tau - h$tau_true)) == 0)
truth_sample <- old$theta_plr_true
pop <- plr_target_pop(4e6, 243301)
cat(sprintf("PLR target: sample %.5f (res_dml.rds), population %.5f (MC se %.1e, N = %d)\n",
            truth_sample, pop$theta, pop$mcse, pop$N))

## ---- (a) Halcyon sample, S splits, two learners -------------------------------------------------------------
run_splits <- function(learner, label) {
  est <- se <- rmse_l0 <- rmse_m0 <- secs <- numeric(S)
  for (s in seq_len(S)) {
    t0 <- proc.time()[["elapsed"]]
    f <- dml_plr(Y, D, X, learner, folds = K, seed = split_seeds[s])
    est[s] <- f$est; se[s] <- f$se
    rmse_l0[s] <- sqrt(mean((f$l_hat - nu$l0)^2)); rmse_m0[s] <- sqrt(mean((f$m_hat - nu$e)^2))
    secs[s] <- proc.time()[["elapsed"]] - t0
    cat(sprintf("  %s split %2d (seed %d): %.5f (SE %.5f)  [%.1f s]\n", label, s, split_seeds[s], est[s], se[s], secs[s]))
  }
  list(est = est, se = se, rmse_l0 = rmse_l0, rmse_m0 = rmse_m0, agg = median_agg(est, se),
       agg_dml = median_agg_dml_convention(est, se, n), sec = secs)
}
cat("(a) ranger, chapter spec\n"); rf <- run_splits(lrn_ranger(threads = 0), "rf ")
cat("(a) xgboost\n");              xgb <- run_splits(lrn_xgb(), "xgb")
z <- qnorm(0.975)
for (L in list(list("rf", rf), list("xgb", xgb))) {
  b <- L[[2]]
  cat(sprintf("%-3s: S = %d estimates in [%.5f, %.5f], IQR %.5f, median SE %.5f; median %.5f, adjusted SE %.5f, interval [%.5f, %.5f]\n",
              L[[1]], S, min(b$est), max(b$est), IQR(b$est), median(b$se), b$agg$est, b$agg$se,
              b$agg$est - z * b$agg$se, b$agg$est + z * b$agg$se))
}

## ---- (b) Monte Carlo -------------------------------------------------------------------------------------------
R <- 200L; n_mc <- 10000L; data_seeds <- 243400 + seq_len(R)
mc_one <- function(r) {
  dr <- halcyon_draw(n_mc, data_seeds[r])
  out <- data.frame(r = r, s = seq_len(S), est = NA_real_, se = NA_real_)
  for (s in seq_len(S)) {
    f <- dml_plr(dr$Y, dr$D, dr$X, lrn_xgb(), folds = K, seed = 100 * data_seeds[r] + s)
    out$est[s] <- f$est; out$se[s] <- f$se
  }
  out$theta_sample <- plr_target(dr$e, dr$tau)
  out
}
workers <- max(1L, min(17L, parallel::detectCores() - 1L))
t_mc <- proc.time()[["elapsed"]]
cl <- parallel::makePSOCKcluster(workers)
invisible(parallel::clusterCall(cl, setwd, getwd()))
invisible(parallel::clusterEvalQ(cl, { suppressPackageStartupMessages(library(xgboost)); source("added_fns.R"); NULL }))
parallel::clusterExport(cl, c("data_seeds", "n_mc", "S", "K"))
res_list <- parallel::clusterApplyLB(cl, seq_len(R), mc_one)
parallel::stopCluster(cl)
stopifnot(!any(vapply(res_list, inherits, logical(1), "try-error")))
reps <- do.call(rbind, res_list); rownames(reps) <- NULL
sec_mc <- proc.time()[["elapsed"]] - t_mc
tgt <- pop$theta
cov <- abs(reps$est - tgt) <= z * reps$se
s1 <- reps$s == 1L
per_r <- tapply(cov, reps$r, mean)
agg <- do.call(rbind, lapply(split(reps, reps$r), function(d) {
  a <- median_agg(d$est, d$se)
  data.frame(r = d$r[1], est = a$est, se = a$se, se_dml = median_agg_dml_convention(d$est, d$se, n_mc)$se,
             med_se = median(d$se), sd_split = sd(d$est), range_split = max(d$est) - min(d$est),
             iqr_split = IQR(d$est), theta_sample = d$theta_sample[1])
}))
rownames(agg) <- NULL
cov_ag <- abs(agg$est - tgt) <= z * agg$se
cov_dml <- abs(agg$est - tgt) <= z * agg$se_dml
rate_mcse <- function(c) sqrt(c * (1 - c) / R)
summ <- list(
  bias_s1 = mean(reps$est[s1]) - tgt, bias_s1_mcse = sd(reps$est[s1]) / sqrt(R), sd_s1 = sd(reps$est[s1]),
  mean_se_s1 = mean(reps$se[s1]), cover_s1 = mean(cov[s1]), cover_s1_mcse = rate_mcse(mean(cov[s1])),
  cover_all = mean(cov), cover_all_mcse = sd(per_r) / sqrt(R),
  bias_agg = mean(agg$est) - tgt, bias_agg_mcse = sd(agg$est) / sqrt(R), sd_agg = sd(agg$est),
  mean_se_agg = mean(agg$se), cover_agg = mean(cov_ag), cover_agg_mcse = rate_mcse(mean(cov_ag)),
  cover_diff = mean(cov_ag) - mean(cov[s1]), cover_diff_mcse = sd(cov_ag - cov[s1]) / sqrt(R),
  cover_agg_dml = mean(cov_dml), cover_agg_dml_mcse = rate_mcse(mean(cov_dml)),
  spread_sd_over_se = mean(agg$sd_split / agg$med_se), spread_range_over_se = mean(agg$range_split / agg$med_se),
  spread_iqr_over_se = mean(agg$iqr_split / agg$med_se), se_ratio_agg = mean(agg$se / agg$med_se),
  theta_sample_mean = mean(agg$theta_sample), theta_sample_sd = sd(agg$theta_sample))
cat(sprintf("(b) MC, R = %d, n = %d, S = %d: split 1 bias %.5f (MC se %.5f), sd %.5f, mean SE %.5f, coverage %.3f (MC se %.3f)\n",
            R, n_mc, S, summ$bias_s1, summ$bias_s1_mcse, summ$sd_s1, summ$mean_se_s1, summ$cover_s1, summ$cover_s1_mcse))
cat(sprintf("    all single splits: coverage %.3f (MC se %.3f); aggregated: bias %.5f, sd %.5f, mean SE %.5f, coverage %.3f (MC se %.3f); difference %.3f (MC se %.3f)\n",
            summ$cover_all, summ$cover_all_mcse, summ$bias_agg, summ$sd_agg, summ$mean_se_agg, summ$cover_agg,
            summ$cover_agg_mcse, summ$cover_diff, summ$cover_diff_mcse))
cat(sprintf("    spread across splits: sd / median SE %.3f, range / median SE %.3f; adjusted SE / median SE %.4f  [%d workers, %.0f s]\n",
            summ$spread_sd_over_se, summ$spread_range_over_se, summ$se_ratio_agg, workers, sec_mc))

res <- list(
  meta = list(S = S, K = K, n = n, split_seeds = split_seeds, truth_sample = truth_sample, truth_pop = pop$theta,
              truth_pop_mcse = pop$mcse, truth_pop_N = pop$N, truth_pop_seed = 243301, R_version = R.version.string,
              learners = c(rf = "ranger: 1000 trees, mtry 8, min.node.size 5",
                           xgb = "xgboost: eta 0.1, max_depth 5, min_child_weight 10, 200 rounds"),
              sec_rf = sum(rf$sec), sec_xgb = sum(xgb$sec), sec_mc = sec_mc, workers = workers,
              sec_total = proc.time()[["elapsed"]] - t_start),
  rf = rf, xgb = xgb,
  mc = list(R = R, n = n_mc, S = S, K = K, data_seeds = data_seeds, target = tgt, reps = reps, agg = agg, summary = summ))
saveRDS(res, "res_splits.rds")
cat(sprintf("res_splits.rds written  [%.0f s]\n", res$meta$sec_total))
