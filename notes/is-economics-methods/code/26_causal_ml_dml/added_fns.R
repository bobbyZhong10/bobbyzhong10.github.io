# ==================================================================================================
# 26_causal_ml_dml / added_fns.R  --  helpers of the Task 35 additions (R 4.6.1)
#   Repeated cross-fitting with median aggregation, stacking of nuisance learners, DML for
#   difference-in-differences. Sourced by 07 to 11 and by the tests; defines functions only and draws
#   nothing when sourced. The chapter's old scripts (01 to 06, 03b) are neither sourced nor run (G27).
#
# Learners: a learner is function(y, X, newX, seed) returning predictions for the rows of newX (or, for
#   stack_learner(), a list whose $pred is that vector). X and newX are numeric matrices with the same
#   columns. Factories: lrn_ranger(), lrn_xgb(), lrn_glmnet(), lrn_ols(), lrn_logit(); stacking:
#   stack_library(), stack_fit(), stack_learner().
# Cross-fitting: make_folds(n, folds, seed), cross_fit(y, X, fold, learner, seed_base, train).
#   Learner seeds: 20 * seed + k for the first nuisance (l in the PLR, p in the DiD) and 20 * seed + 10 + k
#   for the second (m), k = 1..K (K <= 10). folds = 1 means no cross-fitting (fit and predict on all rows).
# PLR: plr_from_preds(), dml_plr(y, d, X, learner, folds, seed) -> list(est, se, l_hat, m_hat, fold, ...).
#   The estimator and its influence-function SE are those of the chapter's 4.1 and 03_dml.R lines 47-55.
# Aggregation over S splits: median_agg(est, se) -> list(est, se), the formula of the Task 35 brief:
#   est = median(est_s), se = sqrt(median(se_s^2 + (est_s - est)^2)), se_s the standard error of split s.
#   (The idea of median aggregation over splits is Chernozhukov et al. 2018's; this formula, on the
#   standard-error scale, is the chapter's and differs from their equation (3.14), p. C30.)
#   median_agg_dml_convention(est, se, n): their equation (3.14) as DoubleML 1.0.2 implements it, read from its source
#   (DoubleML private method agg_cross_fit): sqrt(median(n se_s^2 + (est_s - est)^2) / n).
# DiD: did_fun(), did_draw(), did_truth_pop(), did_unc(), did_from_preds(), did_param(),
#   dml_did(dy, d, X, learners, folds, seed) -> list(est, se, p_hat, m_hat, fold, n_trim).
#   The score is the doubly robust DiD of chapter 21, 4.6 (two periods, never-treated controls), with
#   normalised (Hajek) weights and DRDID's trimming rule (p capped at 1 - 1e-6; controls with p >= 0.995 get
#   weight 0), so that without cross-fitting and with a logit p and an OLS m it is DRDID::drdid_panel
#   (Sant'Anna and Zhao 2020's traditional DR estimator as implemented in DRDID 1.4.1); with cross-fitted
#   nuisances it is the DML version (orthogonal in p and m; derived in the chapter).
# Halcyon DGP: halcyon_nuisance(X), halcyon_draw(n, seed), plr_target(e, tau), plr_target_pop(N, seed).
#   Transcribed from 01_dgp.R lines 21-55 (read, not run); tests/test_added_fns.R checks that
#   halcyon_draw(10000, 1313) reproduces the stored halcyon.rds exactly.
# Seeds: none drawn at source time; every function that draws takes its seed as an argument.
# ==================================================================================================

## ---- learners -----------------------------------------------------------------------------------------------
lrn_ranger <- function(num.trees = 1000, mtry = 8, min.node.size = 5, threads = 0) {
  force(num.trees); force(mtry); force(min.node.size); force(threads)
  function(y, X, newX, seed) {
    f <- ranger::ranger(x = X, y = as.numeric(y), num.trees = num.trees, mtry = min(mtry, ncol(X)),
                        min.node.size = min.node.size, seed = seed, num.threads = threads)
    stats::predict(f, data = newX, num.threads = threads)$predictions
  }
}

# xgboost, deterministic (no row or column subsampling, one thread); the seed is not used
lrn_xgb <- function(eta = 0.1, max_depth = 5, min_child_weight = 10, nrounds = 200, objective = "reg:squarederror") {
  force(eta); force(max_depth); force(min_child_weight); force(nrounds); force(objective)
  function(y, X, newX, seed) {
    par <- list(objective = objective, nthread = 1, subsample = 1, colsample_bytree = 1, eta = eta,
                max_depth = max_depth, min_child_weight = min_child_weight)
    b <- xgboost::xgb.train(params = par, data = xgboost::xgb.DMatrix(X, label = as.numeric(y), nthread = 1),
                            nrounds = nrounds, verbose = 0)
    as.vector(stats::predict(b, xgboost::xgb.DMatrix(newX, nthread = 1)))
  }
}

# lasso on the columns of X, penalty by 10-fold CV (folds drawn from the seed), lambda.min
lrn_glmnet <- function(nfolds = 10) {
  force(nfolds)
  function(y, X, newX, seed) {
    set.seed(seed); foldid <- sample(rep(seq_len(nfolds), length.out = length(y)))
    cv <- glmnet::cv.glmnet(X, as.numeric(y), alpha = 1, foldid = foldid)
    as.vector(stats::predict(cv, newx = newX, s = "lambda.min"))
  }
}

lrn_ols <- function() function(y, X, newX, seed) {
  b <- stats::lm.fit(cbind(1, X), as.numeric(y))$coefficients
  as.vector(cbind(1, newX) %*% b)
}

lrn_logit <- function() function(y, X, newX, seed) {
  f <- suppressWarnings(stats::glm.fit(cbind(1, X), as.numeric(y), family = stats::binomial(),
                                       control = stats::glm.control(epsilon = 1e-12, maxit = 100)))
  as.vector(stats::plogis(cbind(1, newX) %*% f$coefficients))
}

## ---- cross-fitting -----------------------------------------------------------------------------------------
make_folds <- function(n, folds, seed) {
  if (length(folds) > 1L) { stopifnot(length(folds) == n); return(as.integer(folds)) }
  K <- as.integer(folds)
  if (K == 1L) return(rep(1L, n))
  set.seed(seed)
  sample(rep(seq_len(K), length.out = n))
}

# Out-of-fold predictions: the rows of fold k are predicted by a learner fitted on the other folds (restricted
# to `train`); with a single fold the learner is fitted on all `train` rows and predicts every row.
cross_fit <- function(y, X, fold, learner, seed_base, train = NULL) {
  n <- length(y)
  if (is.null(train)) train <- rep(TRUE, n)
  K <- max(fold); stopifnot(K <= 10L)
  pred <- rep(NA_real_, n); extra <- vector("list", K)
  for (k in seq_len(K)) {
    te <- fold == k
    rows <- if (K == 1L) train else train & fold != k
    out <- learner(y[rows], X[rows, , drop = FALSE], X[te, , drop = FALSE], seed_base + k)
    if (is.list(out)) { pred[te] <- out$pred; extra[[k]] <- out } else pred[te] <- out
  }
  stopifnot(!anyNA(pred))
  list(pred = pred, extra = extra)
}

## ---- PLR ---------------------------------------------------------------------------------------------------
# theta = sum(Dt Yt) / sum(Dt^2); SE from psi_b = Dt (Yt - theta Dt), J = mean(Dt^2) (03_dml.R lines 47-55)
plr_from_preds <- function(y, d, l_hat, m_hat) {
  yt <- y - l_hat; dt <- d - m_hat; n <- length(y)
  est <- sum(dt * yt) / sum(dt * dt)
  psi_b <- dt * (yt - est * dt); J <- mean(dt^2)
  list(est = est, se = sqrt(mean(psi_b^2) / J^2 / n))
}

# learner: one learner for both nuisances, or list(l = , m = )
dml_plr <- function(y, d, X, learner, folds, seed) {
  n <- length(y); fold <- make_folds(n, folds, seed)
  ll <- if (is.function(learner)) learner else learner$l
  lm_ <- if (is.function(learner)) learner else learner$m
  l <- cross_fit(y, X, fold, ll, 20 * seed)
  m <- cross_fit(d, X, fold, lm_, 20 * seed + 10)
  r <- plr_from_preds(y, d, l$pred, m$pred)
  list(est = r$est, se = r$se, l_hat = l$pred, m_hat = m$pred, fold = fold, extra_l = l$extra, extra_m = m$extra)
}

## ---- aggregation over repeated splits ----------------------------------------------------------------------
median_agg <- function(est, se) {
  stopifnot(length(est) == length(se), length(est) >= 1L, all(se >= 0))
  m <- stats::median(est)
  list(est = m, se = sqrt(stats::median(se^2 + (est - m)^2)))
}

median_agg_dml_convention <- function(est, se, n) {
  m <- stats::median(est)
  list(est = m, se = sqrt(stats::median(n * se^2 + (est - m)^2) / n))
}

## ---- stacking ------------------------------------------------------------------------------------------------
# The library of the chapter's stack: lasso, the chapter's random forest (6.3), boosting
stack_library <- function(threads = 0)
  list(glmnet = lrn_glmnet(), ranger = lrn_ranger(threads = threads), xgboost = lrn_xgb())

# Z: out-of-fold predictions of each learner over V inner folds of (y, X); weights: SuperLearner's
# method.NNLS on Z (non-negative least squares, normalised to sum 1); prediction for newX: the learners refitted
# on all of (y, X), combined with those weights.
stack_fit <- function(y, X, newX, lib, V = 5, seed) {
  y <- as.numeric(y); n <- length(y); L <- length(lib)
  set.seed(seed); vfold <- sample(rep(seq_len(V), length.out = n))
  Z <- matrix(NA_real_, n, L, dimnames = list(NULL, names(lib)))
  for (v in seq_len(V)) {
    va <- vfold == v
    for (j in seq_len(L)) Z[va, j] <- lib[[j]](y[!va], X[!va, , drop = FALSE], X[va, , drop = FALSE], seed)
  }
  nn <- SuperLearner::method.NNLS()$computeCoef(Z = Z, Y = y, libraryNames = names(lib), verbose = FALSE,
                                                obsWeights = rep(1, n))
  lib_pred <- matrix(NA_real_, nrow(newX), L, dimnames = list(NULL, names(lib)))
  for (j in seq_len(L)) lib_pred[, j] <- lib[[j]](y, X, newX, seed)
  pred <- as.vector(SuperLearner::method.NNLS()$computePred(lib_pred, nn$coef))
  list(pred = pred, lib_pred = lib_pred, coef = nn$coef, Z = Z, vfold = vfold, cvRisk = nn$cvRisk)
}

stack_learner <- function(lib, V = 5) {
  force(lib); force(V)
  function(y, X, newX, seed) stack_fit(y, X, newX, lib, V, seed)
}

## ---- Halcyon DGP (01_dgp.R) -----------------------------------------------------------------------------------
halcyon_nuisance <- function(X) {
  X1 <- X[, 1]; X2 <- X[, 2]; X3 <- X[, 3]
  h_conf <- 0.7 * X1 * X3 + 0.6 * (X2^2 - 1)
  e <- stats::plogis(0.40 * X1 + 0.32 * X3 + 0.50 * h_conf)
  e <- pmin(pmax(e, 0.05), 0.95)
  g0 <- 0.20 * X3 + 0.15 * X1 + 0.50 * h_conf + 0.10 * X[, 6]
  tau <- 0.12 - 0.10 * X1 - 0.06 * X2 + 0.03 * X1 * X2
  list(e = e, g0 = g0, tau = tau, l0 = g0 + e * tau)
}

halcyon_draw <- function(n, seed, p = 20L) {
  set.seed(seed)
  Sigma <- outer(1:p, 1:p, function(i, j) 0.5^abs(i - j))
  X <- matrix(stats::rnorm(n * p), n, p) %*% chol(Sigma)
  colnames(X) <- paste0("X", 1:p)
  nu <- halcyon_nuisance(X)
  D <- stats::rbinom(n, 1, nu$e)
  Y <- nu$g0 + nu$tau * D + stats::rnorm(n, 0, 0.30)
  list(X = X, D = D, Y = Y, e = nu$e, tau = nu$tau, g0 = nu$g0, l0 = nu$l0)
}

# the PLR target under heterogeneous effects: E[e(1-e) tau] / E[e(1-e)] (chapter section 2; 03_dml.R line 20)
plr_target <- function(e, tau) { w <- e * (1 - e); sum(w * tau) / sum(w) }

# its population value from N draws of X (chunks), with the Monte Carlo se of the ratio (delta method)
plr_target_pop <- function(N, seed, chunk = 500000L, p = 20L) {
  set.seed(seed); Lc <- chol(outer(1:p, 1:p, function(i, j) 0.5^abs(i - j)))
  a <- w <- numeric(0)
  for (b in seq_len(ceiling(N / chunk))) {
    X <- matrix(stats::rnorm(chunk * p), chunk, p) %*% Lc
    nu <- halcyon_nuisance(X); ww <- nu$e * (1 - nu$e)
    a <- c(a, ww * nu$tau); w <- c(w, ww)
  }
  th <- sum(a) / sum(w)
  list(theta = th, mcse = sqrt(mean((a - th * w)^2) / length(w)) / mean(w), N = length(w))
}

## ---- DiD -------------------------------------------------------------------------------------------------------
# Nuisance functions of the DML-DiD block (09_dml_did.R header): scenario "nl" (nonlinear; a logit and an OLS
# linear in X are misspecified) or "lin" (linear; they are correct up to the clipping of p)
did_fun <- function(X, scen) {
  X1 <- X[, 1]; X2 <- X[, 2]; X3 <- X[, 3]; X4 <- X[, 4]
  h <- if (scen == "nl") 0.7 * X1 * X3 + 0.6 * (X2^2 - 1) else 0.7 * X3 + 0.6 * X2
  list(ps = pmin(pmax(stats::plogis(-0.2 + 0.3 * X1 + 0.5 * h), 0.05), 0.95),
       trend = 0.05 + 0.10 * X1 + 0.20 * h + 0.05 * X4,
       tau = 0.10 - 0.04 * X1)
}

# Two-period panel, both scenarios from one draw (same X, U, eta, eps1, eps2)
did_draw <- function(n, seed, p = 10L) {
  set.seed(seed)
  X <- matrix(stats::rnorm(n * p), n, p) %*% chol(outer(1:p, 1:p, function(i, j) 0.5^abs(i - j)))
  colnames(X) <- paste0("X", 1:p)
  U <- stats::runif(n); eta <- stats::rnorm(n, 0, 0.5)
  e1 <- stats::rnorm(n, 0, 0.3); e2 <- stats::rnorm(n, 0, 0.3)
  out <- list()
  for (s in c("lin", "nl")) {
    f <- did_fun(X, s)
    D <- as.integer(U < f$ps)
    alpha <- 0.5 * X[, 1] + 0.3 * X[, 2] + 0.4 * D + eta
    out[[s]] <- data.frame(id = seq_len(n), X, U = U, D = D, alpha = alpha, y1 = alpha + e1,
                           y2 = alpha + f$trend + f$tau * D + e2, ps = f$ps, trend = f$trend, tau = f$tau)
  }
  out
}

# Population ATT = E[p tau] / E[p] and the population bias of the unconditional DiD,
# E[trend | D = 1] - E[trend | D = 0], per scenario, from N draws of X (Monte Carlo se of the ATT by the delta method)
did_truth_pop <- function(N, seed, chunk = 500000L, p = 10L) {
  set.seed(seed); Lc <- chol(outer(1:p, 1:p, function(i, j) 0.5^abs(i - j)))
  acc <- list(lin = list(), nl = list())
  for (b in seq_len(ceiling(N / chunk))) {
    X <- matrix(stats::rnorm(chunk * p), chunk, p) %*% Lc
    for (s in c("lin", "nl")) { f <- did_fun(X, s); acc[[s]][[b]] <- cbind(ps = f$ps, tau = f$tau, trend = f$trend) }
  }
  out <- list()
  for (s in c("lin", "nl")) {
    M <- do.call(rbind, acc[[s]]); ps <- M[, "ps"]
    att <- sum(ps * M[, "tau"]) / sum(ps)
    out[[s]] <- list(att = att, att_mcse = sqrt(mean((ps * M[, "tau"] - att * ps)^2) / nrow(M)) / mean(ps),
                     unc_bias = sum(ps * M[, "trend"]) / sum(ps) - sum((1 - ps) * M[, "trend"]) / sum(1 - ps),
                     share = mean(ps), N = nrow(M))
  }
  out
}

did_unc <- function(dy, d) {
  d <- as.integer(d)
  list(est = mean(dy[d == 1]) - mean(dy[d == 0]),
       se = sqrt(stats::var(dy[d == 1]) / sum(d) + stats::var(dy[d == 0]) / sum(1 - d)))
}

# ATT = E[w1 (dy - m)] - E[w0 (dy - m)], w1 = D / E[D], w0 = r (1 - D) / E[r (1 - D)], r = p / (1 - p);
# influence function with the nuisances held at their (cross-fitted) values
did_from_preds <- function(dy, d, p_hat, m_hat, trim = 0.995) {
  n <- length(dy); d <- as.integer(d)
  p_hat <- pmin(pmax(p_hat, 0), 1 - 1e-6)
  keep <- d == 1L | p_hat < trim
  w1 <- as.numeric(d == 1L); w0 <- keep * p_hat * (1 - d) / (1 - p_hat)
  r <- dy - m_hat
  t1 <- sum(w1 * r) / sum(w1); t0 <- sum(w0 * r) / sum(w0)
  inf <- w1 * (r - t1) / mean(w1) - w0 * (r - t0) / mean(w0)
  list(est = t1 - t0, se = sqrt(mean(inf^2) / n), n_trim = sum(!keep))
}

# learners = list(p = learner for P(D = 1 | X), m = learner for E[dy | X, D = 0] (fitted on controls only))
dml_did <- function(dy, d, X, learners, folds, seed) {
  n <- length(dy); d <- as.integer(d); fold <- make_folds(n, folds, seed)
  p <- cross_fit(d, X, fold, learners$p, 20 * seed)
  m <- cross_fit(dy, X, fold, learners$m, 20 * seed + 10, train = d == 0L)
  r <- did_from_preds(dy, d, p$pred, m$pred)
  list(est = r$est, se = r$se, p_hat = p$pred, m_hat = m$pred, fold = fold, n_trim = r$n_trim)
}

# The parametric estimators (intercept + X): unconditional DiD (two-sample SE), outcome regression,
# normalised IPW and the traditional DR DiD of DRDID (with their influence-function SEs)
did_param <- function(y1, y2, D, X) {
  Xc <- cbind(1, X)
  or <- DRDID::reg_did_panel(y2, y1, D, Xc); ip <- DRDID::std_ipw_did_panel(y2, y1, D, Xc)
  dr <- DRDID::drdid_panel(y2, y1, D, Xc)
  list(unc = did_unc(y2 - y1, D), or = list(est = or$ATT, se = or$se), ipw = list(est = ip$ATT, se = ip$se),
       drpar = list(est = dr$ATT, se = dr$se))
}
