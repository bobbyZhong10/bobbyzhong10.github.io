# ============================================================================
# int_fns.R  --  hand-coded helpers of the chapter 28 rebuild (interference)
#   sourced by 04_analysis_level.R, 05_exposure_ht.R, 06_switchback_carryover.R and the tests;
#   the inherited Vela scripts 01 to 03 do not use it. Base R only.
#
# Exposure mappings (partial interference: a unit's outcome depends on the assignments in its
# own group only; `market` is the group id, a market for the analysis-level block, a market-by-
# cuisine cell for the exposure block)
#   exposure_map(d, market, rule)       factor of exposure conditions
#     rule "any"         levels d1g1, d1g0, d0g1, d0g0: own assignment d and g = 1 when at least
#                        one OTHER unit of the same group is treated (a unit alone in its group
#                        always has g = 0)
#     rule "saturation"  levels d<d>s<share>: own assignment and the treated share of the group
#                        (own unit included), e.g. d1s0.5, d0s0.5, d0s0
#   draw_assignment(design)             one assignment vector drawn from a design:
#     list(type = "bernoulli", p, market)       each unit treated independently with probability p
#     list(type = "two_stage", market, sat, n_markets)
#                                       complete randomization of the markets: n_markets[k] markets
#                                       get saturation sat[k]; then, inside a market with saturation
#                                       s and n units, exactly round(s n) units are treated
#                                       (complete randomization)
#   exposure_prob(design, rule, R, seed) N x K matrix of exposure probabilities pi_i(e)
#                                       R = 0 (or NULL): analytic, from the design
#                                       R > 0: share of R redrawn assignments in which unit i is in
#                                       condition e; redraw r uses set.seed(seed + r) (the RNG state
#                                       is changed)
#   exposure_pairs(design, rule, e1, e0) joint probabilities P(E_i = a, E_j = b), a, b in {e1, e0},
#                                       for every pair of units in the same group (analytic; design
#                                       "bernoulli", rule "any"). Pairs in different groups have
#                                       independent exposures under a Bernoulli design and are not
#                                       listed.
# Estimation
#   ht_exposure(y, e, pi, e1, e0, pij = NULL) -> list(est, se_cons, var_cons, mu1, mu0, n, n1, n0)
#     Horvitz-Thompson contrast  est = (1/n) sum_i [1{E_i = e1} y_i / pi_i(e1) - 1{E_i = e0} y_i / pi_i(e0)],
#     unbiased for (1/n) sum_i [Y_i(e1) - Y_i(e0)] when the mapping is correct and every unit passed
#     has pi_i(e1) > 0 and pi_i(e0) > 0 (checked: a zero is an error; drop such units before the
#     call and say so). Conservative variance (the chapter's own derivation, the construction that
#     Aronow and Samii 2017 describe, not checked against their text): with s(e1) = 1, s(e0) = -1,
#       Var = (1/n^2) sum_{i,j} sum_{a,b} s(a) s(b) Y_i(a) Y_j(b) [pi_ij(a,b) - pi_i(a) pi_j(b)] / [pi_i(a) pi_j(b)],
#     each term with pi_ij(a,b) > 0 is estimated without bias by 1{E_i = a} 1{E_j = b} / pi_ij(a,b)
#     times the term; a term with pi_ij(a,b) = 0 equals -s(a) s(b) Y_i(a) Y_j(b), which is at most
#     [Y_i(a)^2 + Y_j(b)^2] / 2 (Young's inequality), and each square is estimated without bias by
#     1{E_i = a} y_i^2 / pi_i(a). The own-unit pairs (i = j, a != b) always have pi = 0: together
#     with the diagonal they give sum_i [1{E_i = e1} y_i^2 / pi_i(e1)^2 + 1{E_i = e0} y_i^2 / pi_i(e0)^2].
#     So E[var_cons] >= Var(est). pij: data frame with columns i, j (row indices into y, i != j,
#     each unordered pair once) and p11, p10, p01, p00 = P(E_i = e1, E_j = e1), P(e1, e0),
#     P(e0, e1), P(e0, e0); pairs not listed are taken as independent (pi_ij = pi_i pi_j: their
#     terms are zero). pij = NULL: all units independent.
#   ht_design_var(y1, y0, pi1, pi0, pij) -> list(var, var_cons_expected)
#     the exact design variance of the HT contrast computed from both potential outcomes, and the
#     exact expectation of var_cons (same pair conventions); used to report how conservative
#     var_cons is for a given population
#   design_effect(m, icc)  1 + (m - 1) icc, the variance inflation of a cluster mean of m units
#                          with intracluster correlation icc (m >= 1)
#   icc_anova(y, cluster)  one-way ANOVA estimator of the intracluster correlation (equal or
#                          unequal cluster sizes, n0 = (N - sum m_c^2 / N) / (C - 1))
#   cr1_vcov(fit, cluster) cluster-robust (CR1) covariance of an lm fit, as in 02_design_estimators.R
#   fe_switchback(y, d, market, period, lag = NULL) two-way fixed-effects regression of a market-
#                          period outcome on the current assignment (and, if lag is given, the
#                          previous period's assignment); returns list(est, se, lo, hi): est is the
#                          coefficient on d, or the sum of the coefficients on d and lag; se CR1
#                          by market
#   draw_schedule(M, T, L) a regular switchback with fair coins: each market flips its own coin at
#                          periods 1, L + 1, 2L + 1, ...; M x T 0/1 matrix
#   sw_pi_same(t, L)       P(d_{t-1} = d_t = 1) = P(d_{t-1} = d_t = 0) under draw_schedule, t >= 2:
#                          1/4 at a block start, 1/2 inside a block
#   ht_switchback(y, d, d_lag, pi_same, market) Bojinov, Simchi-Levi and Zhao (2023, eq. 4, p = 1)
#                          per market, averaged over markets: (1/T') sum_t [y_t 1{d_{t-1} = d_t = 1} -
#                          y_t 1{d_{t-1} = d_t = 0}] / pi_t, pi_t = P(d_{t-1} = d_t = 1) = P(= 0)
#                          known from the design; se = sd of the market estimates / sqrt(M)
#                          (markets are randomized independently, so this is conservative)
#   mc_mean(x), mc_cover(hit), mc_sd(x): Monte Carlo summaries with their standard errors
# Seeds: none here (exposure_prob with R > 0 sets seed + r for redraw r).
# ============================================================================

.num_ok <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v)

exposure_map <- function(d, market, rule = c("any", "saturation")) {
  rule <- match.arg(rule)
  if (!is.numeric(d) || anyNA(d) || !all(d %in% c(0, 1))) stop("exposure_map: d must be 0/1 without NA", call. = FALSE)
  if (length(market) != length(d) || anyNA(market)) stop("exposure_map: market must be as long as d, without NA", call. = FALSE)
  d <- as.integer(d)
  if (rule == "any") {
    others <- ave(d, market, FUN = sum) - d
    g <- as.integer(others > 0)
    return(factor(paste0("d", d, "g", g), levels = c("d1g1", "d1g0", "d0g1", "d0g0")))
  }
  s <- ave(as.numeric(d), market, FUN = mean)
  lab <- paste0("d", d, "s", as.character(round(s, 4)))
  key <- unique(data.frame(lab, d, s))
  key <- key[order(-key$d, -key$s), ]
  factor(lab, levels = key$lab)
}

.check_design <- function(design) {
  if (!is.list(design) || is.null(design$type)) stop("design must be a list with an element type", call. = FALSE)
  if (is.null(design$market) || anyNA(design$market)) stop("design$market is missing", call. = FALSE)
  if (design$type == "bernoulli") {
    if (!.num_ok(design$p) || design$p <= 0 || design$p >= 1) stop("design$p must be in (0, 1)", call. = FALSE)
  } else if (design$type == "two_stage") {
    nm <- length(unique(design$market))
    if (length(design$sat) != length(design$n_markets) || sum(design$n_markets) != nm || any(design$sat < 0 | design$sat > 1))
      stop("two_stage: sat and n_markets must match and n_markets must sum to the number of markets", call. = FALSE)
  } else stop("design$type must be bernoulli or two_stage", call. = FALSE)
  invisible(TRUE)
}

draw_assignment <- function(design) {
  .check_design(design)
  mk <- design$market
  if (design$type == "bernoulli") return(rbinom(length(mk), 1, design$p))
  ids <- sort(unique(mk))
  s_m <- sample(rep(design$sat, design$n_markets))          # complete randomization of markets
  names(s_m) <- ids
  d <- integer(length(mk))
  for (m in ids) {
    idx <- which(mk == m); n1 <- round(s_m[[as.character(m)]] * length(idx))
    if (n1 > 0) d[idx[sample.int(length(idx), n1)]] <- 1L
  }
  d
}

exposure_prob <- function(design, rule = c("any", "saturation"), R = 0, seed = NULL) {
  rule <- match.arg(rule)
  .check_design(design)
  mk <- design$market; N <- length(mk)
  if (!is.null(R) && R > 0) {
    if (!.num_ok(seed)) stop("exposure_prob: R > 0 needs a seed", call. = FALSE)
    cnt <- NULL
    for (r in seq_len(R)) {
      set.seed(seed + r)
      e <- exposure_map(draw_assignment(design), mk, rule)
      tab <- outer(as.character(e), if (is.null(cnt)) levels(e) else colnames(cnt), "==")
      if (is.null(cnt)) { cnt <- tab * 1; colnames(cnt) <- levels(e) } else {
        new <- setdiff(levels(e), colnames(cnt))
        if (length(new)) stop("exposure_prob: redraws produced different exposure levels", call. = FALSE)
        cnt <- cnt + tab
      }
    }
    return(cnt / R)
  }
  n <- as.numeric(ave(rep(1, N), mk, FUN = sum))
  if (design$type == "bernoulli" && rule == "any") {
    p <- design$p; q <- 1 - p
    out <- cbind(d1g1 = p * (1 - q^(n - 1)), d1g0 = p * q^(n - 1), d0g1 = q * (1 - q^(n - 1)), d0g0 = q^n)
    return(out)
  }
  if (design$type == "two_stage" && rule == "saturation") {
    M <- sum(design$n_markets)
    labs <- character(0); cols <- list()
    for (k in seq_along(design$sat)) {
      s <- design$sat[k]; pk <- design$n_markets[k] / M
      n1 <- round(s * n); s_real <- n1 / n
      if (length(unique(round(s_real, 10))) != 1L) stop("exposure_prob: markets of unequal size give different realized saturations", call. = FALSE)
      sr <- as.character(round(s_real[1], 4))
      if (s_real[1] > 0) { labs <- c(labs, paste0("d1s", sr)); cols[[length(cols) + 1]] <- pk * n1 / n }
      if (s_real[1] < 1) { labs <- c(labs, paste0("d0s", sr)); cols[[length(cols) + 1]] <- pk * (n - n1) / n }
    }
    out <- do.call(cbind, cols); colnames(out) <- labs
    return(out)
  }
  stop("exposure_prob: no analytic form for this design and rule; use R > 0", call. = FALSE)
}

exposure_pairs <- function(design, rule = "any", e1, e0) {
  .check_design(design)
  if (design$type != "bernoulli" || rule != "any") stop("exposure_pairs: analytic only for a bernoulli design and rule any", call. = FALSE)
  lv <- c("d1g1", "d1g0", "d0g1", "d0g0")
  if (!(e1 %in% lv) || !(e0 %in% lv) || e1 == e0) stop("exposure_pairs: e1, e0 must be two different levels of rule any", call. = FALSE)
  p <- design$p; q <- 1 - p; mk <- design$market
  # joint probability of (E_i, E_j) = ((ad, ag), (bd, bg)) for two units of one group of size n
  joint1 <- function(ad, ag, bd, bg, n) {
    Q <- q^(n - 2)                                   # all n - 2 other units untreated
    pd <- (if (ad == 1) p else q) * (if (bd == 1) p else q)
    pg <- if (ad == 1 && bd == 1) as.numeric(ag == 1 && bg == 1) else
      if (ad == 1 && bd == 0) (bg == 1) * (if (ag == 0) Q else 1 - Q) else
        if (ad == 0 && bd == 1) (ag == 1) * (if (bg == 0) Q else 1 - Q) else
          if (ag != bg) 0 else if (ag == 0) Q else 1 - Q
    pd * pg
  }
  dg <- function(lab) c(as.integer(substr(lab, 2, 2)), as.integer(substr(lab, 4, 4)))
  a1 <- dg(e1); a0 <- dg(e0)
  out <- list()
  for (m in unique(mk)) {
    idx <- which(mk == m); n <- length(idx)
    if (n < 2) next
    pr <- t(combn(idx, 2))
    out[[length(out) + 1]] <- data.frame(i = pr[, 1], j = pr[, 2],
      p11 = joint1(a1[1], a1[2], a1[1], a1[2], n), p10 = joint1(a1[1], a1[2], a0[1], a0[2], n),
      p01 = joint1(a0[1], a0[2], a1[1], a1[2], n), p00 = joint1(a0[1], a0[2], a0[1], a0[2], n))
  }
  if (!length(out)) return(data.frame(i = integer(0), j = integer(0), p11 = numeric(0), p10 = numeric(0), p01 = numeric(0), p00 = numeric(0)))
  do.call(rbind, out)
}

.ht_args <- function(y, e, pi, e1, e0) {
  if (!is.numeric(y) || anyNA(y) || !all(is.finite(y))) stop("ht_exposure: y must be finite numeric", call. = FALSE)
  if (length(e) != length(y)) stop("ht_exposure: e must be as long as y", call. = FALSE)
  if (!is.matrix(pi) || nrow(pi) != length(y) || !all(c(e1, e0) %in% colnames(pi))) stop("ht_exposure: pi must be a matrix with one row per unit and columns e1, e0", call. = FALSE)
  p1 <- pi[, e1]; p0 <- pi[, e0]
  if (any(!(p1 > 0)) || any(!(p0 > 0)))
    stop("ht_exposure: ", sum(!(p1 > 0) | !(p0 > 0)), " unit(s) have zero probability of e1 or e0; drop them before the call", call. = FALSE)
  list(p1 = p1, p0 = p0, I1 = as.character(e) == e1, I0 = as.character(e) == e0)
}

ht_exposure <- function(y, e, pi, e1, e0, pij = NULL) {
  a <- .ht_args(y, e, pi, e1, e0); n <- length(y)
  z1 <- a$I1 * y / a$p1; z0 <- a$I0 * y / a$p0
  est <- mean(z1 - z0)
  v <- sum(a$I1 * y^2 / a$p1^2 + a$I0 * y^2 / a$p0^2)          # diagonal plus own-unit bound
  if (!is.null(pij) && nrow(pij)) {
    i <- pij$i; j <- pij$j
    if (any(i == j) || any(i < 1 | j < 1 | i > n | j > n)) stop("ht_exposure: pij rows must name two different units", call. = FALSE)
    Ia <- list("1" = a$I1, "0" = a$I0); Pa <- list("1" = a$p1, "0" = a$p0); sg <- c("1" = 1, "0" = -1)
    for (ab in c("11", "10", "01", "00")) {
      ka <- substr(ab, 1, 1); kb <- substr(ab, 2, 2); pj <- pij[[paste0("p", ab)]]
      pi_i <- Pa[[ka]][i]; pi_j <- Pa[[kb]][j]
      pos <- pj > 0
      t_pos <- sg[[ka]] * sg[[kb]] * Ia[[ka]][i] * Ia[[kb]][j] * y[i] * y[j] * (pj - pi_i * pi_j) / ifelse(pos, pj * pi_i * pi_j, 1)
      t_zero <- Ia[[ka]][i] * y[i]^2 / (2 * pi_i) + Ia[[kb]][j] * y[j]^2 / (2 * pi_j)
      v <- v + 2 * sum(ifelse(pos, t_pos, t_zero))               # ordered pairs (i, j) and (j, i)
    }
  }
  v <- v / n^2
  list(est = est, se_cons = sqrt(max(v, 0)), var_cons = v, mu1 = mean(z1), mu0 = mean(z0), n = n, n1 = sum(a$I1), n0 = sum(a$I0))
}

ht_design_var <- function(y1, y0, pi1, pi0, pij = NULL) {
  n <- length(y1)
  if (length(y0) != n || length(pi1) != n || length(pi0) != n || any(!(pi1 > 0)) || any(!(pi0 > 0))) stop("ht_design_var: bad arguments", call. = FALSE)
  # diagonal: Var of y1 I1/pi1 - y0 I0/pi0 for one unit
  v <- sum(y1^2 * (1 - pi1) / pi1 + y0^2 * (1 - pi0) / pi0 + 2 * y1 * y0)
  ev <- sum(y1^2 / pi1 + y0^2 / pi0)                               # E of the diagonal part of var_cons
  if (!is.null(pij) && nrow(pij)) {
    i <- pij$i; j <- pij$j
    Y <- list("1" = y1, "0" = y0); P <- list("1" = pi1, "0" = pi0); sg <- c("1" = 1, "0" = -1)
    for (ab in c("11", "10", "01", "00")) {
      ka <- substr(ab, 1, 1); kb <- substr(ab, 2, 2); pj <- pij[[paste0("p", ab)]]
      pi_i <- P[[ka]][i]; pi_j <- P[[kb]][j]
      term <- sg[[ka]] * sg[[kb]] * Y[[ka]][i] * Y[[kb]][j] * (pj - pi_i * pi_j) / (pi_i * pi_j)
      v <- v + 2 * sum(term)
      ev <- ev + 2 * sum(ifelse(pj > 0, term, (Y[[ka]][i]^2 + Y[[kb]][j]^2) / 2))
    }
  }
  list(var = v / n^2, var_cons_expected = ev / n^2)
}

design_effect <- function(m, icc) {
  if (!.num_ok(m) || !.num_ok(icc) || m < 1) stop("design_effect: m >= 1 and icc must be finite numbers", call. = FALSE)
  1 + (m - 1) * icc
}

icc_anova <- function(y, cluster) {
  f <- factor(cluster); C <- nlevels(f); N <- length(y); m <- tabulate(f)
  if (C < 2 || any(m < 1)) stop("icc_anova: need at least two clusters", call. = FALSE)
  mb <- tapply(y, f, mean); gm <- mean(y)
  msb <- sum(m * (mb - gm)^2) / (C - 1)
  msw <- sum((y - mb[as.integer(f)])^2) / (N - C)
  n0 <- (N - sum(m^2) / N) / (C - 1)
  s2b <- (msb - msw) / n0
  s2b / (s2b + msw)
}

cr1_vcov <- function(fit, cluster) {
  X <- model.matrix(fit); e <- resid(fit)
  keep <- !is.na(coef(fit)); X <- X[, keep, drop = FALSE]
  bread <- solve(crossprod(X)); meat <- crossprod(rowsum(X * e, cluster))
  G <- length(unique(cluster)); n <- nrow(X); k <- ncol(X)
  bread %*% meat %*% bread * G / (G - 1) * (n - 1) / (n - k)
}

fe_switchback <- function(y, d, market, period, lag = NULL) {
  dat <- data.frame(y = y, d = d, market = factor(market), period = factor(period))
  if (!is.null(lag)) dat$lag <- lag
  f <- if (is.null(lag)) y ~ d + market + period else y ~ d + lag + market + period
  fit <- lm(f, dat)
  V <- cr1_vcov(fit, dat$market)
  cvec <- setNames(numeric(ncol(V)), colnames(V)); cvec["d"] <- 1
  if (!is.null(lag)) cvec["lag"] <- 1
  b <- coef(fit)[colnames(V)]
  est <- sum(cvec * b); se <- sqrt(drop(t(cvec) %*% V %*% cvec))
  list(est = est, se = se, lo = est - qnorm(0.975) * se, hi = est + qnorm(0.975) * se, n = nrow(dat))
}

ht_switchback <- function(y, d, d_lag, pi_same, market) {
  if (any(!(pi_same > 0))) stop("ht_switchback: every period used needs P(two equal assignments) > 0", call. = FALSE)
  z <- (d == 1 & d_lag == 1) * y / pi_same - (d == 0 & d_lag == 0) * y / pi_same
  tau_c <- tapply(z, market, mean)
  M <- length(tau_c); est <- mean(tau_c); se <- sd(tau_c) / sqrt(M)
  list(est = est, se = se, lo = est - qnorm(0.975) * se, hi = est + qnorm(0.975) * se, tau_market = tau_c)
}

draw_schedule <- function(M, T, L) {
  # a regular switchback (Bojinov, Simchi-Levi and Zhao 2023, Definition 1, with fair coins): each
  # market flips its own fair coin at periods 1, L + 1, 2L + 1, ...; the coin holds for the L
  # periods of the block. Returns an M x T 0/1 matrix.
  if (T %% L != 0) stop("draw_schedule: T must be a multiple of L", call. = FALSE)
  nb <- T / L
  coins <- matrix(rbinom(M * nb, 1, 0.5), M, nb)
  coins[, rep(seq_len(nb), each = L), drop = FALSE]
}

sw_pi_same <- function(t, L) {
  # P(d_{t-1} = d_t = 1) (= P(d_{t-1} = d_t = 0)) in the design of draw_schedule, for t >= 2:
  # 1/4 when t starts a block (two independent fair coins), 1/2 inside a block (one coin)
  if (any(t < 2)) stop("sw_pi_same: t must be at least 2", call. = FALSE)
  ifelse((t - 1) %% L == 0, 0.25, 0.5)
}

mc_mean <- function(x) c(mean = mean(x), mcse = sd(x) / sqrt(length(x)))
mc_cover <- function(hit) { r <- mean(hit); c(rate = r, mcse = sqrt(r * (1 - r) / length(hit))) }
mc_sd <- function(x) {                       # SD of the draws and its Monte Carlo SE (delta method on the variance)
  R <- length(x); v <- var(x); e2 <- (x - mean(x))^2
  c(sd = sqrt(v), mcse = sd(e2) / sqrt(R) / (2 * sqrt(v)))
}
