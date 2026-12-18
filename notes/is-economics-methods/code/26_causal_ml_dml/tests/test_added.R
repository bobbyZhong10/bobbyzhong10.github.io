# tests/test_added.R
# Conclusions of the Task 35 blocks. Every threshold was fixed before the first registered run in
# sdd_causal/task-35-evidence/thresholds.md (R1-R3, S1-S4, D1-D3 there; the comments below name them).
# D1 was withdrawn and replaced by D1' by the controller's ruling of 2026-12-15 (thresholds.md, Ruling 1).
# Run from the code directory:  Rscript tests/test_added.R
# Seeds: none drawn here; 243101 and 20 * 243101 + 1 are re-set only to check that the stored folds are the
# ones those seeds give.
source("../../tools/R/chapter_kit.R")
source("added_fns.R")
z <- qnorm(0.975)
ci <- function(est, se) c(lo = est - z * se, hi = est + z * se)
old <- readRDS("res_dml.rds"); h <- readRDS("halcyon.rds"); X <- as.matrix(h[, paste0("X", 1:20)])

## ==== repeated splits (res_splits.rds) ======================================================================
rs <- readRDS("res_splits.rds"); m <- rs$meta
stopifnot(m$S == 20L, m$K == 5L, m$n == 10000L, identical(m$split_seeds, 243000 + 1:20),
          m$truth_sample == old$theta_plr_true)
## R2: the aggregation is the brief's formula; it is never narrower than the median single-split SE
for (L in c("rf", "xgb")) {
  b <- rs[[L]]
  a <- median_agg(b$est, b$se)
  stopifnot(length(b$est) == 20L, all(b$se > 0), b$agg$est == median(b$est), b$agg$est == a$est, b$agg$se == a$se,
            b$agg$se >= median(b$se), b$agg_dml$se == median_agg_dml_convention(b$est, b$se, m$n)$se)
}
## R1 (brief): the median-aggregated interval of the chapter's learner covers the PLR target 0.144
stopifnot(covers(ci(rs$rf$agg$est, rs$rf$agg$se), m$truth_sample))
## R3: the Monte Carlo, recomputed from its per-sample table
mc <- rs$mc; rp <- mc$reps
stopifnot(mc$R == 200L, mc$S == 20L, mc$n == 10000L, identical(mc$data_seeds, 243400 + 1:200),
          nrow(rp) == 200L * 20L, all(table(rp$r) == 20L), length(unique(rp$r)) == 200L, mc$target == m$truth_pop)
cov <- abs(rp$est - mc$target) <= z * rp$se
s1 <- rp$s == 1L
per_r <- tapply(cov, rp$r, mean)
ag <- do.call(rbind, lapply(split(rp, rp$r), function(d) { a <- median_agg(d$est, d$se); data.frame(est = a$est, se = a$se) }))
cov_ag <- abs(ag$est - mc$target) <= z * ag$se
sm <- mc$summary
stopifnot(max(abs(ag$est - mc$agg$est)) == 0, max(abs(ag$se - mc$agg$se)) == 0,
          all(mc$agg$se >= tapply(rp$se, rp$r, median)),
          sm$cover_s1 == mean(cov[s1]), sm$cover_all == mean(cov), abs(sm$cover_all_mcse - sd(per_r) / sqrt(200)) < 1e-15,
          sm$cover_agg == mean(cov_ag), sm$cover_diff == mean(cov_ag) - mean(cov[s1]),
          sm$bias_s1 == mean(rp$est[s1]) - mc$target, sm$bias_agg == mean(ag$est) - mc$target)

## ==== stacking (res_stacking.rds) ===========================================================================
st <- readRDS("res_stacking.rds")
set.seed(243101); stopifnot(identical(st$fold, sample(rep(1:5, length.out = nrow(h)))))
## S1, S2 (brief): weights non-negative, summing to 1 in every outer fold, for both nuisances
for (nu in c("l", "m")) {
  W <- st$coef[[nu]]
  stopifnot(nrow(W) == 5L, ncol(W) == 3L, all(W >= 0), all(abs(rowSums(W) - 1) < 1e-12))
}
## S3 (brief): the stacked DML interval covers the PLR target
e <- st$est[st$est$learner == "stack", ]
stopifnot(st$meta$truth_sample == old$theta_plr_true, covers(c(e$lo, e$hi), st$meta$truth_sample))
## S4 (i): no leakage on the registered run. Each fold's weights are method.NNLS on that fold's stored inner
## out-of-fold matrix Z; the stack's outer prediction is the refitted learners' predictions times those weights
for (nu in c("l", "m")) for (k in 1:5) {
  tr <- st$fold != k; te <- st$fold == k; yk <- if (nu == "l") h$Y[tr] else h$D[tr]
  w <- SuperLearner::method.NNLS()$computeCoef(Z = st$Z[[nu]][[k]], Y = yk, libraryNames = st$meta$learners,
                                               verbose = FALSE, obsWeights = rep(1, sum(tr)))$coef
  stopifnot(nrow(st$Z[[nu]][[k]]) == sum(tr), max(abs(w - st$coef[[nu]][k, ])) < 1e-12,
            max(abs(st$oof[[nu]][te, 4] - drop(st$oof[[nu]][te, 1:3] %*% st$coef[[nu]][k, ]))) < 1e-12)
}
## ... and for outer fold 1, nuisance l, Z is recomputed from learners that never saw the rows they predict
lib <- stack_library(); k <- 1; tr <- st$fold != k; Xk <- X[tr, ]; yk <- h$Y[tr]; sd1 <- 20 * 243101 + 1
vf <- st$vfold$l[[1]]
set.seed(sd1); stopifnot(identical(vf, sample(rep(1:5, length.out = sum(tr)))))
Zr <- matrix(NA_real_, sum(tr), 3)
for (v in 1:5) { va <- vf == v; for (j in 1:3) Zr[va, j] <- lib[[j]](yk[!va], Xk[!va, ], Xk[va, ], sd1) }
stopifnot(max(abs(Zr - st$Z$l[[1]])) < 1e-10)
## the four estimates come from the stored out-of-fold predictions (same outer folds, same refits)
for (j in 1:4) {
  pe <- plr_from_preds(h$Y, h$D, st$oof$l[, j], st$oof$m[, j])
  stopifnot(st$est$learner[j] == colnames(st$oof$l)[j], pe$est == st$est$est[j], pe$se == st$est$se[j])
}

## ==== DML-DiD (did_panel_added.rds, res_dml_did.rds) ========================================================
pan <- readRDS("did_panel_added.rds"); dd <- readRDS("res_dml_did.rds")
re <- did_draw(8000L, 243201)
stopifnot(isTRUE(all.equal(re$lin, pan$lin, tolerance = 0)), isTRUE(all.equal(re$nl, pan$nl, tolerance = 0)))
## D1 (brief) WITHDRAWN by controller ruling of 2026-12-15 (thresholds.md, Ruling 1). It asserted that the
## cross-fitted ML interval on the registered panel (scenario nl) covers the true ATT; on the registered draw it
## does not ([0.09667, 0.14996] against 0.09466). That fact stays registered (dd_nl_drml_interval_covers_att,
## dd_nl_drml_est_minus_att_over_se) and is reported. Replaced by D1' (Monte Carlo, below, with D3).
r <- dd$panel$nl; j <- r$estimator == "drml"
stopifnot(sum(j) == 1L)
## D2 (brief): without cross-fitting and with parametric nuisances dml_did is DRDID's doubly robust DiD
fx <- as.formula(paste("~", paste0("X", 1:10, collapse = " + ")))
for (s in c("lin", "nl")) {
  p <- pan[[s]]; Xd <- as.matrix(p[, paste0("X", 1:10)])
  own <- dml_did(p$y2 - p$y1, p$D, Xd, list(p = lrn_logit(), m = lrn_ols()), folds = 1, seed = 243202)
  long <- rbind(data.frame(id = p$id, t = 1L, y = p$y1, d = p$D, p[, paste0("X", 1:10)]),
                data.frame(id = p$id, t = 2L, y = p$y2, d = p$D, p[, paste0("X", 1:10)]))
  ref <- DRDID::drdid(yname = "y", tname = "t", idname = "id", dname = "d", xformla = fx, data = long, panel = TRUE,
                      estMethod = "trad")
  rr <- dd$panel[[s]]
  stopifnot(abs(own$est - ref$ATT) < 1e-6, abs(ref$ATT - rr$est[rr$estimator == "drpar"]) < 1e-12,
            abs(dd$identity[[s]][["diff"]]) < 1e-6)
}
## D3: Monte Carlo contrasts (margins from the pilot, thresholds.md section 3)
mm <- dd$mc; sm <- mm$summary
stopifnot(mm$R == 300L, identical(mm$seeds, 243600 + 1:300), nrow(mm$reps) == 300L * 2L * 5L)
g <- function(s, e, col) sm[[col]][sm$scen == s & sm$estimator == e]
for (s in c("lin", "nl")) {
  for (e in c("unc", "or", "ipw", "drpar", "drml")) {            # the summary is the per-sample table's
    x <- mm$reps[mm$reps$scen == s & mm$reps$estimator == e, ]; tv <- dd$truth$att_pop[[s]]
    stopifnot(nrow(x) == 300L, g(s, e, "bias") == mean(x$est) - tv, g(s, e, "sd") == sd(x$est),
              g(s, e, "cover") == mean(abs(x$est - tv) <= z * x$se), g(s, e, "mean_se") == mean(x$se))
  }
  stopifnot(g(s, "unc", "cover") <= 0.05, abs(g(s, "unc", "bias")) >= 5 * g(s, "unc", "mean_se"))
}
## D1' (ruling 1): over the 300 panels the cross-fitted DR estimator (nl) covers the ATT at least 85% of the time
## and its |bias| is at most 0.25 of its mean standard error
stopifnot(g("nl", "drml", "cover") >= 0.85, abs(g("nl", "drml", "bias")) <= 0.25 * g("nl", "drml", "mean_se"))
stopifnot(abs(g("nl", "drpar", "bias")) >= 5 * g("nl", "drpar", "sd"), g("nl", "drpar", "cover") <= 0.20,
          abs(g("nl", "drml", "bias")) <= 0.35 * g("nl", "drml", "sd"), g("nl", "drml", "cover") >= 0.85)
for (e in c("or", "ipw", "drpar", "drml"))
  stopifnot(abs(g("lin", e, "bias")) <= 0.35 * g("lin", e, "sd"), g("lin", e, "cover") >= 0.88)

cat("test_added: OK\n")
