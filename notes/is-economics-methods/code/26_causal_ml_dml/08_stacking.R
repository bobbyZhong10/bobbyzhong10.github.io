# ==================================================================================================
# 26_causal_ml_dml / 08_stacking.R  --  Task 35 block 2: stacked nuisance learners in DML (R 4.6.1)
#
# Question: does a stack of three learners predict the nuisances l(X) = E[Y | X] and m(X) = E[D | X] of the
# Halcyon PLR better than its best single member, and what does it do to the DML estimate?
#
# Data: the stored halcyon.rds (n = 10000, p = 20). Outer cross-fitting: 5 folds (dml_plr). Inside each outer
# training set, stack_fit() draws V = 5 inner folds, collects each learner's inner out-of-fold predictions Z,
# fits the weights with SuperLearner's method.NNLS on Z (non-negative least squares, normalised to sum 1; the
# outer test fold never enters), refits the three learners on the whole outer training set and predicts the
# outer test fold with the weighted combination.
# Library: glmnet (lasso on the 20 raw X, 10-fold CV, lambda.min), ranger (1000 trees, mtry 8, min.node.size
# 5; the chapter's 6.3 learner), xgboost (eta 0.1, max_depth 5, min_child_weight 10, 200 rounds).
# The single-learner DML estimates reuse the same outer folds and the same refitted learners.
# Prediction quality: out-of-fold RMSE against the true nuisances l0 = g0 + e tau and m0 = e (from X by the
# formulas of 01_dgp.R, halcyon_nuisance()); MSE against the observed Y and D, with paired SEs of the
# differences stack minus learner. Truth for the estimate: res_dml.rds$theta_plr_true (0.144 in the text).
#
# Seeds: 243101 outer folds (brief); inner folds, glmnet CV folds and ranger seeds of outer fold k use the
#   learner seed 20 * 243101 + k (l) and 20 * 243101 + 10 + k (m), k = 1..5 (4,862,021-4,862,035).
# Reads: halcyon.rds, res_dml.rds. Writes: res_stacking.rds.
# Run from this directory:  Rscript 08_stacking.R   (about 3 minutes)
# ==================================================================================================
suppressPackageStartupMessages({ library(ranger); library(xgboost); library(glmnet); library(SuperLearner) })
source("added_fns.R")
t_start <- proc.time()[["elapsed"]]
h <- readRDS("halcyon.rds"); old <- readRDS("res_dml.rds")
X <- as.matrix(h[, paste0("X", 1:20)]); Y <- h$Y; D <- h$D; n <- nrow(h)
nu <- halcyon_nuisance(X)
stopifnot(max(abs(nu$e - h$e_true)) == 0, max(abs(nu$tau - h$tau_true)) == 0)
lib <- stack_library(threads = 0); K <- 5L; V <- 5L; seed <- 243101
f <- dml_plr(Y, D, X, stack_learner(lib, V = V), folds = K, seed = seed)

nm <- c(names(lib), "stack")
oof <- list(l = matrix(NA_real_, n, 4, dimnames = list(NULL, nm)), m = matrix(NA_real_, n, 4, dimnames = list(NULL, nm)))
coef <- list(l = matrix(NA_real_, K, 3, dimnames = list(NULL, names(lib))), m = matrix(NA_real_, K, 3, dimnames = list(NULL, names(lib))))
Z <- vfold <- list(l = vector("list", K), m = vector("list", K))
for (nuis in c("l", "m")) for (k in seq_len(K)) {
  ex <- if (nuis == "l") f$extra_l[[k]] else f$extra_m[[k]]
  te <- f$fold == k
  oof[[nuis]][te, 1:3] <- ex$lib_pred; oof[[nuis]][te, 4] <- ex$pred
  coef[[nuis]][k, ] <- ex$coef; Z[[nuis]][[k]] <- ex$Z; vfold[[nuis]][[k]] <- ex$vfold
}
stopifnot(identical(oof$l[, 4], f$l_hat), identical(oof$m[, 4], f$m_hat), !anyNA(oof$l), !anyNA(oof$m))

z <- qnorm(0.975)
est <- do.call(rbind, lapply(seq_along(nm), function(j) {
  pe <- plr_from_preds(Y, D, oof$l[, j], oof$m[, j])
  data.frame(learner = nm[j], est = pe$est, se = pe$se, lo = pe$est - z * pe$se, hi = pe$est + z * pe$se)
}))
stopifnot(est$est[4] == f$est, est$se[4] == f$se)
quality <- data.frame(learner = nm, rmse_l0 = sqrt(colMeans((oof$l - nu$l0)^2)), rmse_m0 = sqrt(colMeans((oof$m - nu$e)^2)),
                      mse_y = colMeans((Y - oof$l)^2), mse_d = colMeans((D - oof$m)^2), row.names = NULL)
# paired differences, stack minus learner j (unit-level squared errors; SE = sd / sqrt(n))
pdiff <- function(target, P, j) { dlt <- (target - P[, 4])^2 - (target - P[, j])^2; c(est = mean(dlt), se = sd(dlt) / sqrt(n)) }
diffs <- do.call(rbind, lapply(1:3, function(j) data.frame(
  learner = names(lib)[j],
  mse_y = pdiff(Y, oof$l, j)[["est"]], mse_y_se = pdiff(Y, oof$l, j)[["se"]],
  mse_d = pdiff(D, oof$m, j)[["est"]], mse_d_se = pdiff(D, oof$m, j)[["se"]],
  sq_l0 = pdiff(nu$l0, oof$l, j)[["est"]], sq_l0_se = pdiff(nu$l0, oof$l, j)[["se"]],
  sq_m0 = pdiff(nu$e, oof$m, j)[["est"]], sq_m0_se = pdiff(nu$e, oof$m, j)[["se"]])))

for (j in seq_along(nm))
  cat(sprintf("%-8s PLR %.5f (SE %.5f) [%.5f, %.5f]  RMSE vs true l %.4f, m %.4f;  MSE vs Y %.5f, D %.5f\n", nm[j],
              est$est[j], est$se[j], est$lo[j], est$hi[j], quality$rmse_l0[j], quality$rmse_m0[j], quality$mse_y[j], quality$mse_d[j]))
for (nuis in c("l", "m")) {
  W <- coef[[nuis]]
  cat(sprintf("weights for %s (rows = outer folds):\n", nuis)); print(round(W, 4))
}
res <- list(meta = list(seed = seed, K = K, V = V, n = n, learners = names(lib), truth_sample = old$theta_plr_true,
                        R_version = R.version.string, sec = proc.time()[["elapsed"]] - t_start),
            fold = f$fold, oof = oof, coef = coef, Z = Z, vfold = vfold, est = est, quality = quality, diffs = diffs)
saveRDS(res, "res_stacking.rds")
cat(sprintf("res_stacking.rds written  [%.0f s]\n", res$meta$sec))
