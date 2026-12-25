# ------------------------------------------------------------------
# added_fns.R -- helpers of scripts 07 to 11 of chapter 27. Base R only (stats).
#
# Design (no argument or line of these functions touches an outcome; tests/test_added_fns.R checks it):
#   lumen_design_rule(dir)          the assignment rules of the Lumen blocks, read from lumen_design.rds only
#   mahal_dist(X, d)                Mahalanobis distance of the covariate mean difference (Morgan and Rubin 2012,
#                                   eqs. 5-6, p. 1271): M = n p (1 - p) (xbar_T - xbar_C)' cov(X)^{-1} (xbar_T - xbar_C)
#   v_a(k, a)                       variance-reduction factor P(chi2_{k+2} <= a) / P(chi2_k <= a) (ibid., Theorem 3.1,
#                                   eq. 9, p. 1271)
#   rerandomize(X, n1, a, seed)     the first complete-randomization draw with M <= a (ibid., eq. 7, p. 1271)
#   rerand_draws(X, n1, a, R)       R accepted draws from the current random stream, with M of every candidate
#   perm_within(d, s, seed)         permute d inside each stratum (treated count per stratum kept)
#   assign_strat(s, share, seed)    stratified randomization: floor(share_g n_g) treated in stratum g
# Estimators (finite-population estimand; standard errors are the usual large-sample ones):
#   dim_est(y, d)                   difference in means, Neyman standard error
#   strat_est(y, d, s)              stratified (post-stratified) estimator, weights n_g / n
#   lin_est(y, d, X)                Lin (2013, section 2.2, p. 298): OLS of y on d, centred X and d x centred X;
#                                   HC2 standard error (ibid., Theorem 2, pp. 306-307; remark (v), p. 307)
#   cuped_est(y, d, x_pre)          CUPED with one pre-period covariate, pooled theta = cov(y, x) / var(x) (the formula
#                                   of 03_cuped.R); estimate = difference in means of y - theta (x - mean x)
#   wald_est(y, d, z)               ITT, first stage, Wald ratio = just-identified 2SLS, HC1 standard error
# Randomization inference:
#   ri_draws(d, s, B, scheme, seed) B permuted assignments (rows): "within" strata or "across" the whole sample
#   ri_stat_many(y, D, s, stat)     statistic for every row of D: "strat" (stratified estimator) or "dim"
#   ri_pvalue(y, d, s, B, seed, scheme, stat)   p = (1 + #{|T_b| >= |T_obs|}) / (B + 1), mcse sqrt(p (1 - p) / B)
#   ri_ci_from_parts(tau_hat, a, cc, alpha)     interval by inverting the randomization test of an additive effect
# Monte Carlo summaries, each with its standard error (R draws):
#   mc_rate       a rate p, sqrt(p (1 - p) / R)
#   mc_mean       a mean, sd / sqrt(R)
#   mc_var        a variance around the Monte Carlo mean, sd((x - mean)^2) / sqrt(R)
#   mc_var_known  a variance with known centre 0, mean(e^2) and sd(e^2) / sqrt(R), also as a ratio to an exact V0
# ------------------------------------------------------------------

## ---- design ----------------------------------------------------------------------------------------------
lumen_design_rule <- function(dir = ".") {
  des <- readRDS(file.path(dir, "lumen_design.rds"))
  cv <- c("x_pre", "eng", "tenure", "ltv")
  pa <- 0.10
  list(covariates = cv, k = length(cv), pa = pa, a = qchisq(pa, length(cv)),
       n = nrow(des), n1 = nrow(des) %/% 2L,
       strata = "segment", share_block = c(0.5, 0.5, 0.5, 0.5), share_capped = c(0.5, 0.5, 0.5, 0.25),
       X = as.matrix(des[, cv]), s = des$segment, id = des$id)
}

mahal_dist <- function(X, d) {
  X <- as.matrix(X); n <- nrow(X); n1 <- sum(d == 1); p <- n1 / n
  dd <- colMeans(X[d == 1, , drop = FALSE]) - colMeans(X[d == 0, , drop = FALSE])
  n * p * (1 - p) * drop(t(dd) %*% solve(cov(X), dd))
}

v_a <- function(k, a) pchisq(a, k + 2) / pchisq(a, k)

# one accepted draw from the current random stream; Si = solve(cov(X)), sx = colSums(X)
.rerand_next <- function(X, n1, a, Si, sx) {
  n <- nrow(X); c0 <- n1 * (n - n1) / n; tries <- 0L; Ms <- numeric(0)
  repeat {
    tries <- tries + 1L
    i <- sample.int(n, n1)
    st <- colSums(X[i, , drop = FALSE])
    dd <- st / n1 - (sx - st) / (n - n1)
    M <- c0 * sum((dd %*% Si) * dd)
    Ms <- c(Ms, M)
    if (M <= a) return(list(i = i, M = M, tries = tries, M_all = Ms))
  }
}

rerandomize <- function(X, n1, a, seed) {
  if (!is.null(seed)) set.seed(seed)
  X <- as.matrix(X)
  r <- .rerand_next(X, n1, a, solve(cov(X)), colSums(X))
  d <- integer(nrow(X)); d[r$i] <- 1L
  attr(d, "M") <- r$M; attr(d, "tries") <- r$tries
  d
}

rerand_draws <- function(X, n1, a, R) {
  X <- as.matrix(X); Si <- solve(cov(X)); sx <- colSums(X)
  idx <- matrix(0L, R, n1); M_acc <- numeric(R); tries <- integer(R); M_all <- vector("list", R)
  for (r in seq_len(R)) {
    z <- .rerand_next(X, n1, a, Si, sx)
    idx[r, ] <- z$i; M_acc[r] <- z$M; tries[r] <- z$tries; M_all[[r]] <- z$M_all
  }
  list(idx = idx, M_acc = M_acc, tries = tries, M_all = unlist(M_all))
}

perm_within <- function(d, s, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  out <- d
  for (g in sort(unique(s))) {
    i <- which(s == g)
    out[i] <- d[i][sample.int(length(i))]
  }
  out
}

assign_strat <- function(s, share, seed = NULL) {
  g <- sort(unique(s))
  if (length(share) != length(g)) stop("assign_strat: one share per stratum", call. = FALSE)
  d0 <- integer(length(s))
  for (j in seq_along(g)) {
    i <- which(s == g[j]); m <- floor(share[j] * length(i))
    if (m > 0) d0[i[seq_len(m)]] <- 1L
  }
  perm_within(d0, s, seed)
}

## ---- estimators ------------------------------------------------------------------------------------------
dim_est <- function(y, d) {
  y1 <- y[d == 1]; y0 <- y[d == 0]
  list(est = mean(y1) - mean(y0), se = sqrt(var(y1) / length(y1) + var(y0) / length(y0)))
}

strat_est <- function(y, d, s) {
  g <- sort(unique(s)); n <- length(y); est <- 0; v <- 0
  for (k in g) {
    i <- s == k; w <- sum(i) / n
    a1 <- y[i & d == 1]; a0 <- y[i & d == 0]
    est <- est + w * (mean(a1) - mean(a0))
    v <- v + w^2 * (var(a1) / length(a1) + var(a0) / length(a0))
  }
  list(est = est, se = sqrt(v))
}

lin_est <- function(y, d, X) {
  X <- as.matrix(X); Xc <- sweep(X, 2, colMeans(X))
  Z <- cbind(1, d, Xc, d * Xc)
  q <- qr(Z)
  if (q$rank < ncol(Z) || any(q$pivot != seq_len(ncol(Z)))) stop("lin_est: design matrix is rank deficient", call. = FALSE)
  b <- qr.coef(q, y); e <- y - drop(Z %*% b)
  h <- rowSums(qr.Q(q)^2)                                  # leverages
  ZtZi <- chol2inv(qr.R(q))
  g <- drop(Z %*% ZtZi[, 2])                               # row 2 of (Z'Z)^{-1} Z'
  list(est = unname(b[2]), se = sqrt(sum(g^2 * e^2 / (1 - h))))
}

cuped_est <- function(y, d, x_pre) {
  theta <- cov(y, x_pre) / var(x_pre)
  yc <- y - theta * (x_pre - mean(x_pre))
  r <- dim_est(yc, d)
  list(est = r$est, se = r$se, theta = theta)
}

wald_est <- function(y, d, z) {
  itt <- dim_est(y, z); fs <- dim_est(d, z)
  Zm <- cbind(1, z); Xm <- cbind(1, d)
  A <- solve(crossprod(Zm, Xm))                            # (Z'X)^{-1}
  b <- drop(A %*% crossprod(Zm, y))
  u <- y - drop(Xm %*% b); n <- length(y)
  V <- A %*% crossprod(Zm * u) %*% t(A) * n / (n - 2)      # HC1
  est <- itt$est / fs$est; se <- sqrt(V[2, 2])
  list(itt = itt$est, itt_se = itt$se, fs = fs$est, fs_se = fs$se, est = est, se = se,
       lo = est - qnorm(0.975) * se, hi = est + qnorm(0.975) * se, tsls = unname(b[2]))
}

## ---- randomization inference -----------------------------------------------------------------------------
ri_draws <- function(d, s, B, scheme = c("within", "across"), seed = NULL) {
  scheme <- match.arg(scheme)
  if (!is.null(seed)) set.seed(seed)
  n <- length(d); D <- matrix(0, B, n)
  for (b in seq_len(B)) D[b, ] <- if (scheme == "within") perm_within(d, s) else d[sample.int(n)]
  D
}

ri_stat_many <- function(y, D, s, stat = c("strat", "dim")) {
  stat <- match.arg(stat)
  D <- if (is.matrix(D)) D else matrix(D, 1L)
  n <- length(y)
  if (stat == "dim") {
    n1 <- rowSums(D); s1 <- drop(D %*% y)
    return(s1 / n1 - (sum(y) - s1) / (n - n1))
  }
  g <- sort(unique(s)); I <- sapply(g, function(k) as.numeric(s == k))
  P <- D %*% cbind(I, I * y)                                # treated counts and sums per stratum
  G <- length(g); ng <- colSums(I); sy <- colSums(I * y)
  n1g <- P[, seq_len(G), drop = FALSE]; s1g <- P[, G + seq_len(G), drop = FALSE]
  if (any(n1g < 1) || any(sweep(n1g, 2, ng, "-") > -1)) stop("ri_stat_many: a stratum has no treated or no control unit", call. = FALSE)
  m1 <- s1g / n1g; m0 <- sweep(-s1g, 2, sy, "+") / sweep(-n1g, 2, ng, "+")
  drop((m1 - m0) %*% (ng / n))
}

# Draws are made in chunks of at most 1,000 rows from one stream (the same draws as a single call with B rows).
ri_pvalue <- function(y, d, s, B, seed = NULL, scheme = c("within", "across"), stat = c("strat", "dim")) {
  scheme <- match.arg(scheme); stat <- match.arg(stat)
  if (!is.null(seed)) set.seed(seed)
  t_obs <- ri_stat_many(y, d, s, stat); thr <- abs(t_obs) - 1e-10 * max(1, abs(t_obs))
  cnt <- 0; done <- 0
  while (done < B) {
    m <- min(1000L, B - done)
    cnt <- cnt + sum(abs(ri_stat_many(y, ri_draws(d, s, m, scheme), s, stat)) >= thr)
    done <- done + m
  }
  p <- (1 + cnt) / (B + 1)
  list(p = p, mcse = sqrt(p * (1 - p) / B), t_obs = t_obs, B = B)
}

# Interval for an additive effect by inverting the randomization test (Morgan and Rubin 2012, section 2.2, pp. 1268-
# 1269): for reference assignment b, a[b] is the difference in observed means and cc[b] the difference in the observed
# assignment's means between b's treated and control units; under H0: tau = t0 the imputed statistic is a[b] - t0 cc[b]
# and the observed one tau_hat - t0. The p-value (1 + #{|a - t0 cc| >= |tau_hat - t0|}) / (B + 1) falls as t0 moves away
# from tau_hat; the end points are found by bisection (60 halvings) between tau_hat and tau_hat -/+ 20 SD(a).
ri_ci_from_parts <- function(tau_hat, a, cc, alpha = 0.05) {
  B <- length(a)
  pv <- function(t0) (1 + sum(abs(a - t0 * cc) >= abs(tau_hat - t0))) / (B + 1)
  w <- 20 * sd(a)
  edge <- function(sgn) {
    inside <- tau_hat; outside <- tau_hat + sgn * w
    if (pv(outside) > alpha) stop("ri_ci_from_parts: interval wider than the search range", call. = FALSE)
    for (it in 1:60) { m <- (inside + outside) / 2; if (pv(m) > alpha) inside <- m else outside <- m }
    (inside + outside) / 2
  }
  c(lo = edge(-1), hi = edge(1))
}

## ---- Monte Carlo summaries -------------------------------------------------------------------------------
mc_rate <- function(x) { r <- mean(x); list(rate = r, mcse = sqrt(r * (1 - r) / length(x))) }
mc_mean <- function(x) list(mean = mean(x), mcse = sd(x) / sqrt(length(x)), sd = sd(x))
mc_var <- function(x) { e2 <- (x - mean(x))^2; list(var = var(x), mcse = sd(e2) / sqrt(length(x))) }
mc_var_known <- function(e, V0 = 1) {
  q <- e^2
  list(var = mean(q), mcse = sd(q) / sqrt(length(q)), ratio = mean(q) / V0, ratio_mcse = sd(q) / sqrt(length(q)) / V0)
}

## ---- the Lumen users of the added blocks (07 population stage) -------------------------------------------
# Built on the primitives of 01_dgp.R (mu0 = 5, beta_v = 5, sd_idio = 3.317): latent value v, four normal pre-period
# covariates, a segment cut from ltv, and additive potential outcomes. Draw order: v, x_pre noise, eng noise, tenure,
# ltv noise, y0 noise.
gen_lumen_users <- function(n, seed, tau = 0.30) {
  set.seed(seed)
  v <- rnorm(n)
  x_pre <- 5 + 5 * v + rnorm(n, 0, 3.317)
  eng <- 0.6 * v + 0.8 * rnorm(n)
  tenure <- 24 + 8 * rnorm(n)
  ltv <- 0.9 * v + sqrt(0.19) * rnorm(n)
  y0 <- 5 + 5 * v + rnorm(n, 0, 3.317)
  segment <- cut(ltv, c(-Inf, qnorm(c(0.4, 0.7, 0.9)), Inf), labels = FALSE)
  id <- seq_len(n)
  list(design = data.frame(id = id, x_pre = x_pre, eng = eng, tenure = tenure, ltv = ltv, segment = segment),
       outcomes = data.frame(id = id, y0 = y0, y1 = y0 + tau))
}
