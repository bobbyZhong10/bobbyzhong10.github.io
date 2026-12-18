# tests/test_added_fns.R
# Helpers of the Task 35 additions (added_fns.R). Run from the code directory:  Rscript tests/test_added_fns.R
# Seeds: 243901-243912 (toys of this test only). set.seed(1313) is used once, inside halcyon_draw(), to check
# that the generator reproduces the stored halcyon.rds (the chapter's own data, not a new block).
suppressPackageStartupMessages({ library(DRDID); library(sandwich) })
source("added_fns.R")

## ---- 1. median_agg on five hand-computed values (brief) --------------------------------------------------
est <- c(0.10, 0.12, 0.11, 0.15, 0.09); se <- c(0.010, 0.012, 0.011, 0.009, 0.010)
# median(est) = 0.11; se_s^2 + (est_s - 0.11)^2 = 2.00e-4, 2.44e-4, 1.21e-4, 1.681e-3, 5.00e-4; median 2.44e-4
a <- median_agg(est, se)
stopifnot(identical(names(a)[1:2], c("est", "se")), abs(a$est - 0.11) < 1e-15, abs(a$se - sqrt(2.44e-4)) < 1e-15,
          a$se >= median(se))
# even S: est 1..4, se 1 -> median 2.5; 1 + 2.25, 1 + 0.25, 1 + 0.25, 1 + 2.25 -> median 2.25 -> se 1.5
b <- median_agg(1:4, rep(1, 4)); stopifnot(b$est == 2.5, abs(b$se - 1.5) < 1e-15)
# se >= median(se_s) for any input (each term is at least se_s^2)
set.seed(243901)
for (i in 1:200) { k <- sample(2:25, 1); e <- rnorm(k); s <- rexp(k); stopifnot(median_agg(e, s)$se >= median(s)) }
# DoubleML 1.0.2's convention, as read from its source: sqrt(median(n se_s^2 + (est_s - med)^2) / n)
c1 <- median_agg_dml_convention(est, se, n = 100)
stopifnot(abs(c1$est - 0.11) < 1e-15, abs(c1$se - sqrt(median(100 * se^2 + (est - 0.11)^2) / 100)) < 1e-15, c1$se <= a$se)
# ... and as DoubleML actually computes it (PLR, linear learners, 5 repetitions)
suppressPackageStartupMessages({ library(DoubleML); library(mlr3); library(mlr3learners) })
lgr::get_logger("mlr3")$set_threshold("error")
set.seed(243902)
nn <- 400; Xt <- matrix(rnorm(nn * 3), nn, 3); dt <- 0.5 * Xt[, 1] + rnorm(nn); yt <- 0.3 * dt + Xt[, 2] + rnorm(nn)
dmd <- DoubleMLData$new(data.frame(y = yt, d = dt, Xt), y_col = "y", d_cols = "d")
set.seed(243903)
plr <- DoubleMLPLR$new(dmd, ml_l = lrn("regr.lm"), ml_m = lrn("regr.lm"), n_folds = 3, n_rep = 5); plr$fit()
ac <- as.vector(plr$all_coef); as_ <- as.vector(plr$all_se)
stopifnot(length(ac) == 5L, abs(plr$coef[["d"]] - median_agg(ac, as_)$est) < 1e-12,
          abs(plr$se[["d"]] - median_agg_dml_convention(ac, as_, nn)$se) < 1e-12)

## ---- 2. dml_plr algebra: no cross-fitting with OLS nuisances = OLS coefficient and HC0 SE (FWL) ------------
set.seed(243904)
nn <- 500; Xt <- matrix(rnorm(nn * 4), nn, 4); dt <- rbinom(nn, 1, plogis(Xt[, 1]))
yt <- as.vector(0.2 * dt + Xt %*% c(1, -1, 0.5, 0) + rnorm(nn))
f <- dml_plr(yt, dt, Xt, lrn_ols(), folds = 1, seed = 243905)
o <- lm(yt ~ dt + Xt); V0 <- sandwich::vcovHC(o, type = "HC0")
stopifnot(identical(names(f)[1:2], c("est", "se")), abs(f$est - coef(o)[["dt"]]) < 1e-10,
          abs(f$se - sqrt(V0["dt", "dt"])) < 1e-10)
pp <- plr_from_preds(yt, dt, f$l_hat, f$m_hat); stopifnot(pp$est == f$est, pp$se == f$se)

## ---- 3. folds, and no leakage across the outer folds (with a mutation the check must catch) ----------------
set.seed(243906)
nn <- 300; Xt <- matrix(rnorm(nn * 3), nn, 3); yt <- Xt[, 1] + rnorm(nn); dt <- rbinom(nn, 1, 0.5)
fold <- make_folds(nn, 5, 243907)
set.seed(243907); stopifnot(identical(fold, sample(rep(1:5, length.out = nn))), all(table(fold) == 60L))
stopifnot(identical(make_folds(nn, 1, 243907), rep(1L, nn)), identical(make_folds(nn, fold, 1), fold))
# changing y in fold 2 must leave the fold-2 predictions unchanged (and change the others)
heldout_invariant <- function(dml) {
  y2 <- yt; y2[fold == 2] <- y2[fold == 2] + 100
  p0 <- dml(yt, dt, Xt, lrn_ols(), folds = fold, seed = 243908)$l_hat
  p1 <- dml(y2, dt, Xt, lrn_ols(), folds = fold, seed = 243908)$l_hat
  isTRUE(max(abs(p0[fold == 2] - p1[fold == 2])) < 1e-12) && isTRUE(max(abs(p0[fold != 2] - p1[fold != 2])) > 1e-6)
}
stopifnot(heldout_invariant(dml_plr))
# mutant: cross_fit trains on every row (including the fold it predicts); the check must fail
mut_cf <- cross_fit
mtxt <- sub("train & fold != k", "train", paste(deparse(body(cross_fit), width.cutoff = 500L), collapse = "\n"), fixed = TRUE)
body(mut_cf) <- parse(text = mtxt)[[1]]
stopifnot(!identical(deparse(body(mut_cf)), deparse(body(cross_fit))))
dml_mut <- dml_plr; e_mut <- new.env(parent = environment(dml_plr)); e_mut$cross_fit <- mut_cf
environment(dml_mut) <- e_mut
stopifnot(!heldout_invariant(dml_mut))

## ---- 4. stacking: SuperLearner's NNLS on out-of-fold predictions (with a mutation the check must catch) ----
set.seed(243909)
nn <- 400; Xt <- matrix(rnorm(nn * 5), nn, 5, dimnames = list(NULL, paste0("X", 1:5)))
yt <- sin(Xt[, 1]) + Xt[, 2] * Xt[, 3] + rnorm(nn, 0, 0.5)
newX <- matrix(rnorm(50 * 5), 50, 5, dimnames = list(NULL, paste0("X", 1:5)))
lib <- list(glmnet = lrn_glmnet(), ranger = lrn_ranger(num.trees = 50, threads = 1), xgboost = lrn_xgb(nrounds = 30))
sf <- stack_fit(yt, Xt, newX, lib, V = 5, seed = 243910)
stopifnot(all(sf$coef >= 0), abs(sum(sf$coef) - 1) < 1e-12, length(sf$pred) == 50L,
          max(abs(sf$pred - drop(sf$lib_pred %*% sf$coef))) < 1e-12)
set.seed(243910); stopifnot(identical(sf$vfold, sample(rep(1:5, length.out = nn))))
# the check: Z equals predictions recomputed fold by fold from learners that never saw the predicted rows, and
# the weights are SuperLearner's method.NNLS fitted on that Z
oof_ok <- function(fit, y, X, lib, seed) {
  Zr <- matrix(NA_real_, length(y), length(lib))
  for (v in sort(unique(fit$vfold))) {
    va <- fit$vfold == v
    for (j in seq_along(lib)) Zr[va, j] <- lib[[j]](y[!va], X[!va, , drop = FALSE], X[va, , drop = FALSE], seed)
  }
  w <- SuperLearner::method.NNLS()$computeCoef(Z = Zr, Y = y, libraryNames = names(lib), verbose = FALSE,
                                               obsWeights = rep(1, length(y)))$coef
  isTRUE(max(abs(Zr - fit$Z)) < 1e-10) && isTRUE(max(abs(w - fit$coef)) < 1e-10)
}
stopifnot(oof_ok(sf, yt, Xt, lib, 243910))
# mutant: Z from in-sample predictions (each learner fitted on all rows, then predicting the same rows)
mut_sf <- stack_fit
stxt <- sub("lib[[j]](y[!va], X[!va, , drop = FALSE], X[va, , drop = FALSE], seed)", "lib[[j]](y, X, X, seed)[va]",
            paste(deparse(body(stack_fit), width.cutoff = 500L), collapse = "\n"), fixed = TRUE)
body(mut_sf) <- parse(text = stxt)[[1]]
stopifnot(!identical(deparse(body(mut_sf)), deparse(body(stack_fit))))
sm <- mut_sf(yt, Xt, newX, lib, V = 5, seed = 243910)
stopifnot(!oof_ok(sm, yt, Xt, lib, 243910), max(abs(sm$coef - sf$coef)) > 0.01)
# the same combination as SuperLearner::SuperLearner() with the same library and folds
env <- new.env(parent = asNamespace("SuperLearner"))   # wrappers here; SuperLearner's "All" screen found in the parent
for (j in names(lib)) local({
  f <- lib[[j]]
  assign(paste0("SL.t35_", j), function(Y, X, newX, family, obsWeights, ...)
    list(pred = f(Y, as.matrix(X), as.matrix(newX), 243910), fit = structure(list(), class = "t35fit")), envir = env)
})
sl <- suppressWarnings(SuperLearner::SuperLearner(Y = yt, X = as.data.frame(Xt), newX = as.data.frame(newX),
  SL.library = paste0("SL.t35_", names(lib)), method = "method.NNLS",
  cvControl = list(V = 5L, validRows = split(seq_len(nn), sf$vfold)), control = list(saveFitLibrary = FALSE), env = env))
stopifnot(max(abs(unname(sl$coef) - unname(sf$coef))) < 1e-10, max(abs(as.vector(sl$SL.predict) - sf$pred)) < 1e-10)
# stack_learner() is stack_fit() behind the learner interface used by dml_plr
sl2 <- stack_learner(lib, V = 5)(yt, Xt, newX, 243910); stopifnot(identical(sl2$pred, sf$pred))

## ---- 5. dml_did: the doubly robust DiD score (no cross-fitting, parametric nuisances) = DRDID ---------------
pd <- did_draw(1500L, 243911)$nl; Xd <- as.matrix(pd[, paste0("X", 1:10)]); dy <- pd$y2 - pd$y1
long <- rbind(data.frame(id = pd$id, t = 1L, y = pd$y1, d = pd$D, pd[, paste0("X", 1:10)]),
              data.frame(id = pd$id, t = 2L, y = pd$y2, d = pd$D, pd[, paste0("X", 1:10)]))
fx <- as.formula(paste("~", paste0("X", 1:10, collapse = " + ")))
ref <- DRDID::drdid(yname = "y", tname = "t", idname = "id", dname = "d", xformla = fx, data = long, panel = TRUE,
                    estMethod = "trad")
own <- dml_did(dy, pd$D, Xd, list(p = lrn_logit(), m = lrn_ols()), folds = 1, seed = 243912)
stopifnot(identical(names(own)[1:2], c("est", "se")), abs(own$est - ref$ATT) < 1e-6)
# m = 0: the normalised IPW DiD of DRDID
lrn_zero <- function(y, X, newX, seed) rep(0, nrow(newX))
ipw <- dml_did(dy, pd$D, Xd, list(p = lrn_logit(), m = lrn_zero), folds = 1, seed = 243912)
stopifnot(abs(ipw$est - DRDID::std_ipw_did_panel(pd$y2, pd$y1, pd$D, cbind(1, Xd))$ATT) < 1e-6)
# no covariate information (p = share treated, m = 0): the unconditional DiD
lrn_mean <- function(y, X, newX, seed) rep(mean(y), nrow(newX))
unc <- dml_did(dy, pd$D, Xd, list(p = lrn_mean, m = lrn_zero), folds = 1, seed = 243912)
stopifnot(abs(unc$est - (mean(dy[pd$D == 1]) - mean(dy[pd$D == 0]))) < 1e-12, abs(did_unc(dy, pd$D)$est - unc$est) < 1e-12)
# cross-fitted: the m-learner sees only training-fold controls (check with a learner that records its rows)
seen <- new.env(); seen$rows <- list()
lrn_spy <- function(y, X, newX, seed) { seen$rows[[length(seen$rows) + 1]] <- X[, 1]; rep(mean(y), nrow(newX)) }
cf <- dml_did(dy, pd$D, Xd, list(p = lrn_mean, m = lrn_spy), folds = 5, seed = 243912)
for (k in 1:5) stopifnot(setequal(seen$rows[[k]], Xd[cf$fold != k & pd$D == 0, 1]))

## ---- 6. the generators are the chapter's DGP --------------------------------------------------------------
# Equal to machine precision, not bit for bit: halcyon.rds was written under R 4.5.3, and the product
# X %*% chol(Sigma) rounds differently under R 4.6.1 (max |dX| = 4.4e-16, one ulp; amendment of 2026-12-15 in
# thresholds.md, found on the first run of this test, before any registered run). D is identical.
h <- halcyon_draw(10000L, 1313); st <- readRDS("halcyon.rds"); Xs <- as.matrix(st[, paste0("X", 1:20)])
stopifnot(max(abs(h$X - Xs)) < 1e-14, identical(as.integer(h$D), st$D), max(abs(h$Y - st$Y)) < 1e-14,
          max(abs(h$e - st$e_true)) < 1e-14, max(abs(h$tau - st$tau_true)) < 1e-14)
nu <- halcyon_nuisance(Xs)
stopifnot(max(abs(nu$e - st$e_true)) == 0, max(abs(nu$tau - st$tau_true)) == 0,
          abs(plr_target(nu$e, nu$tau) - readRDS("res_dml.rds")$theta_plr_true) < 1e-12,
          abs(mean(st$Y - nu$g0 - nu$tau * st$D)) < 0.01, abs(sd(st$Y - nu$g0 - nu$tau * st$D) - 0.30) < 0.01)
# DiD panel: both scenarios share X and the shocks; conditional parallel trends holds by construction,
# unconditional parallel trends fails
big <- did_draw(200000L, 243912)
xc <- paste0("X", 1:10)
stopifnot(identical(big$lin[, xc], big$nl[, xc]), identical(big$lin$U, big$nl$U),
          max(abs((big$lin$y1 - big$lin$alpha) - (big$nl$y1 - big$nl$alpha))) < 1e-12)
for (s in c("lin", "nl")) {
  b <- big[[s]]; u <- (b$y2 - b$y1) - b$trend - b$tau * b$D
  se_u <- sqrt(var(u[b$D == 1]) / sum(b$D) + var(u[b$D == 0]) / sum(1 - b$D))
  stopifnot(abs(mean(u[b$D == 1]) - mean(u[b$D == 0])) < 4 * se_u,
            mean(b$trend[b$D == 1]) - mean(b$trend[b$D == 0]) > 0.1,
            all(b$ps >= 0.05 & b$ps <= 0.95), identical(b$D, as.integer(b$U < b$ps)))
}

cat("test_added_fns: OK\n")
