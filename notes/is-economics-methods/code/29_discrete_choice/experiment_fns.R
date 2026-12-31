# ------------------------------------------------------------------
# experiment_fns.R -- functions for the choice experiment of chapter 29 (sections 3.6, 4.6 and 6.7). Base R only.
# Sourced by 05_choice_experiment.R and by the tests; nothing runs here and no random number is drawn on loading.
#
# Data of an experiment: a list with one row per task in every element,
#   W, R, G, P   matrices with one column per profile: Western (0/1), rating, guarantee (0/1), price in dollars
#   choice       0 = neither, 1 or 2 = the profile chosen;  id = respondent (tasks of a respondent are consecutive)
# Order of the coefficients everywhere: const, western, rating, guarantee, price (price enters with its own sign,
# so its coefficient is -alpha).
# ------------------------------------------------------------------
LEVELS <- list(W = c(0, 1), R = c(3.8, 4.2, 4.6), G = c(0, 1))      # the price levels are set by the design
K_NAMES <- c("const", "western", "rating", "guarantee", "price")

## ---- one experiment ------------------------------------------------
# coef: vector (common tastes) or matrix with one row per respondent; prices: the price levels of the design
draw_experiment <- function(n_resp, n_task, prices, coef) {
  n <- n_resp * n_task
  pick <- function(v) matrix(sample(v, 2 * n, replace = TRUE), n, 2)
  d <- list(W = pick(LEVELS$W), R = pick(LEVELS$R), G = pick(LEVELS$G), P = pick(prices),
            id = rep(seq_len(n_resp), each = n_task))
  if (is.matrix(coef)) coef <- coef[d$id, , drop = FALSE] else coef <- matrix(coef, n, 5, byrow = TRUE)
  V <- coef[, 1] + coef[, 2] * d$W + coef[, 3] * d$R + coef[, 4] * d$G + coef[, 5] * d$P
  U <- cbind(0, V) - log(-log(matrix(runif(3 * n), n, 3)))          # neither has utility 0; Type-I EV draws
  d$choice <- max.col(U, ties.method = "first") - 1L
  d
}
design_matrices <- function(d) lapply(1:2, function(j) cbind(1, d$W[, j], d$R[, j], d$G[, j], d$P[, j]))

## ---- conditional logit by Newton's method ---------------------------
# X: list with one matrix per inside option (rows = choice situations); the last option of the model is the outside
# option with utility 0. Y: matrix of choice counts, one column per inside option; n: choices per situation.
clogit <- function(X, Y, n = rep(1, nrow(Y)), start = rep(0, ncol(X[[1]])), tol = 1e-10, maxit = 50) {
  J <- length(X); b <- start
  loglik <- function(b) {
    V <- vapply(X, function(x) drop(x %*% b), numeric(nrow(Y)))
    m <- pmax(0, do.call(pmax, lapply(seq_len(J), function(j) V[, j])))
    sum(Y * V) - sum(n * (m + log(exp(-m) + rowSums(exp(V - m)))))
  }
  l0 <- loglik(b)
  for (it in seq_len(maxit)) {
    E <- vapply(X, function(x) exp(drop(x %*% b)), numeric(nrow(Y)))
    P <- E / (1 + rowSums(E))
    score <- 0; H <- 0; xbar <- 0
    for (j in seq_len(J)) {
      score <- score + drop(crossprod(X[[j]], Y[, j] - n * P[, j]))
      H <- H + crossprod(X[[j]], X[[j]] * (n * P[, j]))
      xbar <- xbar + X[[j]] * P[, j]
    }
    H <- H - crossprod(xbar, xbar * n)
    step <- solve(H, score); h <- 1
    while ((l1 <- loglik(b + h * step)) < l0 - 1e-9 * abs(l0) && h > 1e-6) h <- h / 2
    b <- b + h * step; l0 <- l1
    if (sum(score * step) < tol) break
  }
  list(b = b, V = solve(H), loglik = l0, iterations = it)
}
fit_experiment <- function(d, start = rep(0, 5)) {
  f <- clogit(design_matrices(d), cbind(d$choice == 1L, d$choice == 2L) * 1, start = start)
  names(f$b) <- K_NAMES; dimnames(f$V) <- list(K_NAMES, K_NAMES)
  f
}

## ---- willingness to pay: ratio of a coefficient to -price, delta method (chapter 10, section 3.2) ----
wtp <- function(f, k) {
  a <- -f$b[["price"]]; w <- f$b[[k]] / a
  grad <- c(1 / a, w / a)                                            # derivatives in beta_k and in the price coefficient
  c(est = w, se = sqrt(drop(t(grad) %*% f$V[c(k, "price"), c(k, "price")] %*% grad)))
}

## ---- average marginal component effect -------------------------------
# difference in means over the 2 n profiles shown, with the standard error clustered by respondent and the usual one
amce_dim <- function(x, y, id) {                                     # x: 0/1 attribute, y: chosen (0/1), id: respondent
  n1 <- sum(x); n0 <- length(x) - n1
  m1 <- sum(y * x) / n1; m0 <- sum(y * (1 - x)) / n0
  psi <- x * (y - m1) / n1 - (1 - x) * (y - m0) / n0                 # contribution of each row to the estimate
  s <- rowsum(psi, id); g <- length(s)
  c(est = m1 - m0, se = sqrt(g / (g - 1) * sum(s^2)), se_iid = sqrt(sum(psi^2)))
}
amce_experiment <- function(d, attribute = "G")
  amce_dim(c(d[[attribute]]), c(d$choice == 1L, d$choice == 2L) * 1, c(d$id, d$id))

# exact value: average over all pairs of profiles and, with heterogeneous tastes, over the nodes of the distribution
all_profiles <- function(prices) as.matrix(expand.grid(const = 1, W = LEVELS$W, R = LEVELS$R, G = LEVELS$G, P = prices))
amce_exact <- function(prices, coef, attribute = "G", weight = 1) {
  if (!is.matrix(coef)) coef <- matrix(coef, 1)
  A <- all_profiles(prices); hi <- A[, attribute] == 1
  mean_chosen <- vapply(seq_len(nrow(coef)), function(r) {
    e <- exp(drop(A %*% coef[r, ]))
    s <- rowMeans(outer(e, e, function(a, b) a / (1 + a + b)))       # P(chosen | own profile), other profile averaged out
    c(mean(s[hi]), mean(s[!hi]), mean(s))
  }, numeric(3))
  m <- drop(mean_chosen %*% (weight / sum(weight)))
  c(amce = m[1] - m[2], mean1 = m[1], mean0 = m[2], chosen = m[3])
}
# limit of the conditional logit when the choice probabilities are averages over tastes (the pseudo-true value)
clogit_limit <- function(prices, coef, weight) {
  A <- all_profiles(prices); g <- expand.grid(i = seq_len(nrow(A)), k = seq_len(nrow(A)))
  E <- exp(A %*% t(coef)); w <- weight / sum(weight)
  den <- 1 + E[g$i, , drop = FALSE] + E[g$k, , drop = FALSE]
  Y <- cbind((E[g$i, , drop = FALSE] / den) %*% w, (E[g$k, , drop = FALSE] / den) %*% w)
  b <- clogit(list(A[g$i, ], A[g$k, ]), Y)$b
  names(b) <- K_NAMES; b
}

## ---- mixed logit: Western part-worth normal, price coefficient lognormal, common to the tasks of a respondent ----
# Gauss-Hermite nodes for a standard normal variable, by the eigenvalues of the Jacobi matrix
gh <- function(k) {
  J <- matrix(0, k, k); i <- seq_len(k - 1); J[cbind(i, i + 1)] <- J[cbind(i + 1, i)] <- sqrt(i)
  e <- eigen(J, symmetric = TRUE); list(x = e$values, w = e$vectors[1, ]^2)
}
lognormal_par <- function(mean, sd) { s2 <- log(1 + (sd / mean)^2); c(m = log(mean) - s2 / 2, s = sqrt(s2)) }
taste_nodes <- function(k) {
  g <- gh(k); e <- expand.grid(b = seq_len(k), a = seq_len(k))
  list(zb = g$x[e$b], za = g$x[e$a], w = g$w[e$b] * g$w[e$a])
}
# par: const, mean of the Western part-worth, rating, guarantee, log sd of the Western part-worth, m and log s of log(alpha_i)
mixed_eval <- function(par, d, nodes, posterior = FALSE) {
  X <- design_matrices(d); n <- length(d$choice); Tt <- n / max(d$id); N <- max(d$id); K <- length(nodes$w)
  bi <- par[2] + exp(par[5]) * nodes$zb; ai <- exp(par[6] + exp(par[7]) * nodes$za)
  base <- par[c(1, 3, 4)]
  E <- lapply(1:2, function(j) exp(drop(X[[j]][, c(1, 3, 4)] %*% base) + tcrossprod(X[[j]][, 2], bi) - tcrossprod(X[[j]][, 5], ai)))
  P0 <- 1 / (1 + E[[1]] + E[[2]])
  sum_tasks <- function(M) { dim(M) <- c(Tt, N * K); s <- .colSums(M, Tt, N * K); dim(s) <- c(N, K); s }
  chosen <- P0; for (j in 1:2) { r <- d$choice == j; chosen[r, ] <- (P0 * E[[j]])[r, ] }
  L <- sum_tasks(log(chosen)); mx <- L[cbind(seq_len(N), max.col(L))]
  joint <- exp(L - mx) * rep(nodes$w, each = N); Li <- rowSums(joint); post <- joint / Li
  if (posterior) return(list(alpha = drop(post %*% ai), western = drop(post %*% bi)))
  res <- lapply(1:2, function(j) (d$choice == j) - P0 * E[[j]])      # chosen minus probability, by node
  part <- function(k) sum_tasks(X[[1]][, k] * res[[1]] + X[[2]][, k] * res[[2]])
  Sw <- part(2); Sp <- part(5)
  g <- cbind(rowSums(post * part(1)), rowSums(post * Sw), rowSums(post * part(3)), rowSums(post * part(4)),
             drop((post * Sw) %*% (exp(par[5]) * nodes$zb)), -drop((post * Sp) %*% ai),
             -drop((post * Sp) %*% (ai * exp(par[7]) * nodes$za)))
  list(loglik = sum(mx + log(Li)), score = g)
}
fit_mixed <- function(d, start, nodes) {
  last <- new.env()
  at <- function(p) { if (!identical(last$p, p)) { last$v <- mixed_eval(p, d, nodes); last$p <- p }; last$v }
  o <- optim(start, function(p) -at(p)$loglik, function(p) -colSums(at(p)$score), method = "BFGS",
             control = list(maxit = 200, reltol = 1e-11))
  h <- 1e-4; H <- sapply(seq_along(start), function(k) {
    e <- replace(numeric(length(start)), k, h)
    (colSums(mixed_eval(o$par - e, d, nodes)$score) - colSums(mixed_eval(o$par + e, d, nodes)$score)) / (2 * h) })
  list(par = o$par, V = solve((H + t(H)) / 2), loglik = -o$value, convergence = o$convergence,
       grad = max(abs(colSums(mixed_eval(o$par, d, nodes)$score))))
}
# ratio of the mean coefficients and mean of the individual ratios for the guarantee, delta method
mixed_wtp <- function(f) {
  p <- f$par; s <- exp(p[7])
  r1 <- p[4] * exp(-p[6] - s^2 / 2); r2 <- p[4] * exp(-p[6] + s^2 / 2)
  g1 <- c(0, 0, 0, r1 / p[4], 0, -r1, -r1 * s^2); g2 <- c(0, 0, 0, r2 / p[4], 0, -r2, r2 * s^2)
  rbind(ratio_of_means = c(est = r1, se = sqrt(drop(t(g1) %*% f$V %*% g1))),
        mean_of_ratios = c(est = r2, se = sqrt(drop(t(g2) %*% f$V %*% g2))))
}

## ---- market choices and the pooled likelihood -------------------------
# grid: the product data of 01_dgp_logit_cf.R (300 markets, 4 brands). The market sample keeps the counts of each market.
market_X <- function(grid) {
  g <- grid[order(grid$m, grid$j), ]
  lapply(1:4, function(j) { x <- g[g$j == j, ]; cbind(diag(4)[rep(j, nrow(x)), ], x$rating, x$price) })
}
draw_market <- function(X, coef, n_orders, shift = 0) {              # shift: xi by market (rows) and brand, or 0
  M <- nrow(X[[1]]); V <- vapply(X, function(x) drop(x %*% coef), numeric(M)) + shift
  n <- drop(rmultinom(1, n_orders, rep(1, M))); E <- exp(cbind(V, 0))
  Y <- t(vapply(seq_len(M), function(m) drop(rmultinom(1, n[m], E[m, ])), numeric(5)))
  list(Y = Y[, 1:4], n = n)
}
# theta: four brand intercepts, rating, price (market); relative scale kappa; survey intercept; western, guarantee
POOL_NAMES <- c("dA", "dB", "dC", "dD", "rating", "price", "kappa", "const_s", "western", "guarantee")
pooled_logit <- function(XR, mk, d, start, tol = 1e-10, maxit = 100) {
  XS <- design_matrices(d); YS <- cbind(d$choice == 1L, d$choice == 2L) * 1; nS <- rep(1, nrow(YS)); nR <- mk$n
  index <- function(th) lapply(XS, function(x) drop(x[, c(3, 5, 2, 4)] %*% th[c(5, 6, 9, 10)]))   # before the scale
  ll <- function(V, Y, n) { m <- pmax(0, do.call(pmax, V)); W <- 0; for (v in V) W <- W + exp(v - m)
    s <- 0; for (j in seq_along(V)) s <- s + sum(Y[, j] * V[[j]]); s - sum(n * (m + log(exp(-m) + W))) }
  loglik <- function(th) { ix <- index(th)
    ll(lapply(XR, function(x) drop(x %*% th[1:6])), mk$Y, nR) + ll(lapply(ix, function(v) th[8] + th[7] * v), YS, nS) }
  info <- function(V, G, Y, n) {                                     # score and expected information, dV/dtheta in G
    E <- lapply(V, exp); den <- 1; for (e in E) den <- den + e
    s <- 0; H <- 0; gbar <- 0
    for (j in seq_along(V)) { p <- E[[j]] / den
      s <- s + drop(crossprod(G[[j]], Y[, j] - n * p)); H <- H + crossprod(G[[j]], G[[j]] * (n * p)); gbar <- gbar + G[[j]] * p }
    list(s = s, H = H - crossprod(gbar, gbar * n))
  }
  GR <- lapply(XR, function(x) cbind(x, 0, 0, 0, 0)); th <- start; l0 <- loglik(th)
  for (it in seq_len(maxit)) {
    ix <- index(th); k <- th[7]
    GS <- Map(function(x, v) cbind(0, 0, 0, 0, k * x[, 3], k * x[, 5], v, 1, k * x[, 2], k * x[, 4]), XS, ix)
    a <- info(lapply(XR, function(x) drop(x %*% th[1:6])), GR, mk$Y, nR)
    b <- info(lapply(ix, function(v) th[8] + k * v), GS, YS, nS)
    s <- a$s + b$s; H <- a$H + b$H; step <- solve(H, s); h <- 1
    while ((l1 <- loglik(th + h * step)) < l0 - 1e-9 * abs(l0) && h > 1e-6) h <- h / 2
    th <- th + h * step; l0 <- l1
    if (sum(s * step) < tol) break
  }
  names(th) <- POOL_NAMES
  list(b = th, V = structure(solve(H), dimnames = list(POOL_NAMES, POOL_NAMES)), loglik = l0, iterations = it)
}
# market logit, survey logit, pooled logit and the likelihood ratio test of equal ratios (one degree of freedom)
pool_both <- function(XR, mk, d, start_market, start_survey) {
  r <- clogit(XR, mk$Y, mk$n, start = start_market); s <- fit_experiment(d, start_survey)
  names(r$b) <- c("dA", "dB", "dC", "dD", "rating", "price"); dimnames(r$V) <- list(names(r$b), names(r$b))
  k0 <- s$b[["price"]] / r$b[["price"]]
  p <- pooled_logit(XR, mk, d, c(r$b, k0, s$b[["const"]], s$b[["western"]] / k0, s$b[["guarantee"]] / k0))
  list(market = r, survey = s, pooled = p, lr = 2 * (r$loglik + s$loglik - p$loglik))
}
