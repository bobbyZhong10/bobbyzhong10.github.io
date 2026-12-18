# ------------------------------------------------------------------
# tests/test_fns.R -- chapter 6 ("networks, social learning and collective action"), Task 26:
# the theory functions of network_fns.R.
#
# Rule of this file: every closed form is checked against something computed another way -- a power series,
# a hand-written ODE solver, an exhaustive enumeration, a numerical optimisation of each player's own payoff
# (mutual best responses), numerical integration, or igraph's own implementation -- never against a
# rearrangement of the same formula. No random numbers: every graph and parameter is fixed below.
# Directions and thresholds: task-26-evidence/thresholds.md (written before the first registered run).
# ------------------------------------------------------------------
source("network_fns.R")
suppressPackageStartupMessages(library(igraph))

errs <- function(expr) inherits(tryCatch({ force(expr); NULL }, error = function(e) e), "error")
adj <- function(n, edges, w = 1) {
  G <- matrix(0, n, n); w <- rep_len(w, nrow(edges))
  for (k in seq_len(nrow(edges))) { G[edges[k, 1], edges[k, 2]] <- w[k]; G[edges[k, 2], edges[k, 1]] <- w[k] }
  G
}
amat <- function(g) { G <- as.matrix(as_adjacency_matrix(g)); dimnames(G) <- NULL; G }
G5 <- adj(5, rbind(c(1, 2), c(1, 4), c(1, 5), c(2, 3)), c(1, 1, 1, 2))      # the weighted graph of block N0
graphs <- list(G5 = G5, petersen = amat(make_graph("Petersen")), frucht = amat(make_graph("Frucht")),
               kite = amat(make_graph("Krackhardt_Kite")), ring8 = amat(make_lattice(8, nei = 2, periodic = TRUE)),
               star6 = amat(make_star(6, mode = "undirected")))
rho_of <- function(G) max(abs(eigen(G, symmetric = TRUE, only.values = TRUE)$values))

## ---- 1. Bonacich centrality: (I - d G)^(-1) 1 against the power series sum_k d^k G^k 1; error when d rho >= 1 ----
for (nm in names(graphs)) {
  G <- graphs[[nm]]; rho <- rho_of(G)
  for (f in c(0.2, 0.5, 0.9)) {
    d <- f / rho; b <- bonacich_c(G, d)
    s <- rep(1, nrow(G)); term <- s
    for (k in 1:5000) { term <- d * drop(G %*% term); s <- s + term; if (max(abs(term)) < 1e-16) break }
    stopifnot(max(abs(b - s)) < 1e-10)
    g <- graph_from_adjacency_matrix(G, mode = "undirected", weighted = TRUE)
    stopifnot(max(abs(b - alpha_centrality(g, alpha = d, exo = 1, weights = E(g)$weight))) < 1e-8)  # igraph's own solver
  }
  stopifnot(errs(bonacich_c(G, 1 / rho)), errs(bonacich_c(G, 1.2 / rho)), !errs(bonacich_c(G, 0.999 / rho)))
}
## eigenvector centrality (scaled to max 1) against igraph and against power iteration
for (nm in c("G5", "petersen", "frucht", "kite")) {
  G <- graphs[[nm]]; v <- eigen_c(G)
  g <- graph_from_adjacency_matrix(G, mode = "undirected", weighted = TRUE)
  stopifnot(max(abs(v - eigen_centrality(g, weights = E(g)$weight)$vector)) < 1e-8)
  x <- rep(1, nrow(G)); for (k in 1:20000) x <- drop((G + diag(nrow(G))) %*% x) / max(drop((G + diag(nrow(G))) %*% x))
  stopifnot(max(abs(v - x)) < 1e-8)
}

## ---- 2. linear-quadratic game: the closed form is a Nash equilibrium (each player's own payoff maximised
##         numerically, others fixed), proportional to Bonacich; error outside the existence region ----------------
lq_payoff <- function(i, xi, x, G, a, cost, comp) { x[i] <- xi; a * xi - cost / 2 * xi^2 + comp * xi * sum(G[i, ] * x) }
for (nm in c("G5", "petersen", "kite", "star6")) {
  G <- graphs[[nm]]; rho <- rho_of(G)
  for (pr in list(c(a = 1, cost = 1, f = 0.5), c(a = 2, cost = 1.5, f = 0.8), c(a = 0.7, cost = 2, f = 0.2))) {
    comp <- pr[["f"]] * pr[["cost"]] / rho
    eq <- lq_equilibrium(G, a = pr[["a"]], cost = pr[["cost"]], comp = comp)
    br <- vapply(seq_len(nrow(G)), function(i) optimize(function(z) -lq_payoff(i, z, eq$x, G, pr[["a"]], pr[["cost"]], comp),
                                                         c(0, 100), tol = 1e-12)$minimum, 0)
    stopifnot(max(abs(br - eq$x)) < 1e-6, all(eq$x > 0), abs(eq$total - sum(eq$x)) < 1e-12)
    ratio <- eq$x / bonacich_c(G, comp / pr[["cost"]])
    stopifnot(max(abs(ratio - pr[["a"]] / pr[["cost"]])) < 1e-10)                  # x* = (a / cost) b(G, comp / cost)
  }
  stopifnot(errs(lq_equilibrium(G, a = 1, cost = 1, comp = 1 / rho)), errs(lq_equilibrium(G, a = 1, cost = 2, comp = 2.5 / rho)))
}

## ---- 3. intercentrality = drop in total equilibrium effort when a player is removed (exhaustive, to 1e-8) --------
for (nm in names(graphs)) {
  G <- graphs[[nm]]; rho <- rho_of(G)
  for (f in c(0.2, 0.5, 0.9)) for (pr in list(c(a = 1, cost = 1), c(a = 3, cost = 2))) {
    comp <- f * pr[["cost"]] / rho
    tot <- lq_equilibrium(G, a = pr[["a"]], cost = pr[["cost"]], comp = comp)$total
    drop_i <- vapply(seq_len(nrow(G)), function(i)
      tot - lq_equilibrium(G[-i, -i, drop = FALSE], a = pr[["a"]], cost = pr[["cost"]], comp = comp)$total, 0)
    ic <- intercentrality(G, comp / pr[["cost"]])
    stopifnot(max(abs(pr[["a"]] / pr[["cost"]] * ic - drop_i)) < 1e-8)
  }
}
## block N0's graph: the key player is not the player with the most ties
ic5 <- intercentrality(G5, 0.2); deg5 <- rowSums(G5 > 0)
stopifnot(sum(ic5 == max(ic5)) == 1, sum(deg5 == max(deg5)) == 1, which.max(ic5) != which.max(deg5))

## ---- 4. Bass model: closed form against a hand-written RK4 solution of dF/dt = (p + q F)(1 - F), to 1e-6;
##         peak time = argmax of the density; no interior peak when q <= p ----------------------------------------
rk4 <- function(p, q, tmax, h = 0.005) {
  fr <- function(F) (p + q * F) * (1 - F)
  n <- round(tmax / h); F <- numeric(n + 1)
  for (k in 1:n) { y <- F[k]; k1 <- fr(y); k2 <- fr(y + h / 2 * k1); k3 <- fr(y + h / 2 * k2); k4 <- fr(y + h * k3)
                   F[k + 1] <- y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4) }
  list(t = (0:n) * h, F = F)
}
for (pq in list(c(0.03, 0.38), c(0.01, 0.5), c(0.1, 0.3), c(0.2, 0.1), c(0.05, 0.05))) {
  p <- pq[1]; q <- pq[2]; s <- rk4(p, q, 40)
  stopifnot(max(abs(bass_F(s$t, p, q) - s$F)) < 1e-6)
  pk <- bass_peak(p, q)
  dens <- function(t) (p + q * bass_F(t, p, q)) * (1 - bass_F(t, p, q))
  if (q > p) {
    am <- optimize(dens, c(0, 100), maximum = TRUE, tol = 1e-12)$maximum
    stopifnot(pk$interior == 1, abs(pk$t_peak - am) < 1e-5, abs(pk$F_peak - bass_F(am, p, q)) < 1e-6,
              abs(pk$f_peak - dens(am)) < 1e-9)
  } else {
    tg <- seq(0, 100, by = 0.01)
    stopifnot(pk$interior == 0, pk$t_peak == 0, all(dens(tg[-1]) <= dens(0)))
  }
}

## ---- 5. threshold contagion: the final state equals the complement of the largest set of non-seeds whose
##         members all have more than a share 1 - q of their neighbours inside it (exhaustive over subsets) -----------
two_cliques <- adj(8, rbind(c(1, 2), c(1, 3), c(1, 4), c(2, 3), c(2, 4), c(3, 4), c(5, 6), c(5, 7), c(5, 8), c(6, 7),
                            c(6, 8), c(7, 8), c(4, 5)))
cg <- list(petersen = graphs$petersen, frucht = graphs$frucht, kite = graphs$kite, ring8 = graphs$ring8,
           star6 = graphs$star6, two_cliques = two_cliques, G5 = (G5 > 0) * 1)
for (nm in names(cg)) {
  G <- cg[[nm]]; n <- nrow(G)
  for (q in c(0.25, 1 / 3, 0.4, 0.5, 2 / 3)) for (sd in list(1L, c(1L, 2L), c(1L, n), 4L)) {
    rest <- setdiff(seq_len(n), sd); keep <- rep(FALSE, n)
    for (m in 1:(2^length(rest) - 1)) {
      Tset <- rest[bitwAnd(m, 2^(seq_along(rest) - 1)) > 0]
      if (cohesion(G, Tset) > 1 - q + 1e-12) keep[Tset] <- TRUE                  # union of all such sets
    }
    stopifnot(!any(keep) || cohesion(G, which(keep)) > 1 - q + 1e-12)            # the union is itself such a set
    sp <- threshold_spread(G, q, sd)
    stopifnot(identical(sp$adopted, !keep))
  }
}
stopifnot(abs(cohesion(two_cliques, 1:4) - 0.75) < 1e-15, cohesion(two_cliques, 1:8) == 1)

## ---- 6. cascades (binary signals): the three probabilities sum to 1; they equal an exhaustive Bayesian
##         enumeration of action histories for n <= 6 (both tie rules); the wrong cascade falls with precision -------
enum_cascade <- function(prec, n, tie) {
  llr <- c(H = log(prec / (1 - prec)), L = -log(prec / (1 - prec))); eps <- 1e-9
  act <- function(z, s) if (z > eps) 1 else if (z < -eps) 0 else if (tie == "coin") 0.5 else as.numeric(s == "H")
  pA <- function(l, V) { ps <- if (V == 1) c(H = prec, L = 1 - prec) else c(H = 1 - prec, L = prec)
                         sum(ps * c(act(l + llr[["H"]], "H"), act(l + llr[["L"]], "L"))) }
  paths <- list(c(l = 0, pr = 1))
  for (t in seq_len(n)) {
    nxt <- list()
    for (pp in paths) {
      a1 <- pA(pp[["l"]], 1); a0 <- pA(pp[["l"]], 0)
      if (a1 > 0) nxt[[length(nxt) + 1]] <- c(l = pp[["l"]] + log(a1 / a0), pr = pp[["pr"]] * a1)
      if (a1 < 1) nxt[[length(nxt) + 1]] <- c(l = pp[["l"]] + log((1 - a1) / (1 - a0)), pr = pp[["pr"]] * (1 - a1))
    }
    paths <- nxt
  }
  up <- sum(vapply(paths, function(pp) if (pp[["l"]] + llr[["L"]] > eps) pp[["pr"]] else 0, 0))
  down <- sum(vapply(paths, function(pp) if (pp[["l"]] + llr[["H"]] < -eps) pp[["pr"]] else 0, 0))
  c(correct = up, wrong = down, none = 1 - up - down)
}
for (tie in c("coin", "own")) for (prec in c(0.55, 0.6, 0.7, 0.8, 0.9)) {
  for (n in 1:6) {
    cf <- cascade_probs(prec, n, tie = tie); en <- enum_cascade(prec, n, tie)
    stopifnot(abs(sum(cf[c("correct", "wrong", "none")]) - 1) < 1e-12, max(abs(cf[c("correct", "wrong", "none")] - en)) < 1e-12)
  }
  for (n in c(10, 20, Inf)) { cf <- cascade_probs(prec, n, tie = tie); stopifnot(abs(sum(cf[c("correct", "wrong", "none")]) - 1) < 1e-12) }
}
pg <- seq(0.51, 0.99, by = 0.01)
for (tie in c("coin", "own")) for (n in c(2, 6, 20, Inf)) {
  w <- vapply(pg, function(p) cascade_probs(p, n, tie = tie)[["wrong"]], 0)
  stopifnot(all(diff(w) < 0))
}
## the agent-level simulator used by block N3 agrees with the enumeration path by path: on all 2^n signal profiles
## with the coin flips fixed, its classification reproduces the enumerated probabilities (own rule: no coins)
for (prec in c(0.6, 0.8)) for (n in 2:6) {
  S <- as.matrix(expand.grid(rep(list(0:1), n))); ps <- apply(S, 1, function(s) prec^sum(s) * (1 - prec)^sum(1 - s))
  cl <- cascade_play(S, prec, tie = "own")
  stopifnot(abs(sum(ps[cl == "correct"]) - enum_cascade(prec, n, "own")[["correct"]]) < 1e-12,
            abs(sum(ps[cl == "wrong"]) - enum_cascade(prec, n, "own")[["wrong"]]) < 1e-12)
}

## ---- 7. career concerns: closed-form efforts against numerical maximisation of the agent's own payoff, with the
##         market's posterior computed by sequential normal updating (not by the closed-form weights) ---------------
career_num <- function(t, eq, delta, va, vn, cost) {
  T <- length(eq)
  obj <- function(et) {
    e <- eq; e[t] <- et; m <- 0; v <- va; val <- 0                     # prior mean 0; expected output y = 0 + e (actual)
    for (s in seq_len(T)) {
      if (s > t) val <- val + delta^(s - t) * m                         # wage at s = posterior mean + e*_s (e*_s fixed)
      K <- v / (v + vn); m <- m + K * (e[s] - eq[s] - m); v <- v * vn / (v + vn)   # market subtracts the conjectured e*
    }
    val - cost * et^2 / 2
  }
  optimize(obj, c(-10, 10), maximum = TRUE, tol = 1e-12)$maximum
}
for (pr in list(c(0.9, 1, 1, 1), c(0.9, 1, 4, 1), c(0.95, 2, 1, 0.5), c(0.8, 0.5, 3, 2))) {
  for (T in c(2, 3, 5)) {
    e <- career_effort(delta = pr[1], var_ability = pr[2], var_noise = pr[3], cost = pr[4], T = T)
    en <- vapply(seq_len(T), function(t) career_num(t, e, pr[1], pr[2], pr[3], pr[4]), 0)
    stopifnot(length(e) == T, max(abs(e - en)) < 1e-6, e[T] == 0, all(diff(e) < 0))
  }
  e2 <- career_effort(pr[1], pr[2], pr[3], pr[4], T = 2)[1]
  stopifnot(abs(e2 - pr[1] * pr[2] / (pr[2] + pr[3]) / pr[4]) < 1e-12)
}

## ---- 8. reputation premium: at the minimum price chapter 2's Theorem 16 cutoff (T - R)/(T - P) equals delta;
##         discounted sums (2,000 periods) say honest above it and cheating below; premium falls with delta --------
for (pr in list(c(0.9, 10, 6, 100, 0), c(0.95, 10, 6, 100, 0), c(0.8, 5, 4, 1, 0.3))) {
  rp <- reputation_premium(delta = pr[1], c_high = pr[2], c_low = pr[3], q = pr[4], punish = pr[5])
  Tm <- (rp$p_min - pr[3]) * pr[4]; Rm <- (rp$p_min - pr[2]) * pr[4]; Pm <- pr[5]
  stopifnot(abs((Tm - Rm) / (Tm - Pm) - pr[1]) < 1e-12)
  hv <- function(p) sum(((p - pr[2]) * pr[4]) * pr[1]^(0:2000))
  cv <- function(p) (p - pr[3]) * pr[4] + sum(Pm * pr[1]^(1:2000))
  stopifnot(hv(rp$p_min + 0.01) > cv(rp$p_min + 0.01), hv(rp$p_min - 0.01) < cv(rp$p_min - 0.01))
}
dg <- seq(0.5, 0.99, by = 0.01)
stopifnot(all(diff(vapply(dg, function(d) reputation_premium(d, 10, 6)$premium, 0)) < 0))

## ---- 9. commons: Nash use satisfies each user's first-order condition (to 1e-8) and is a mutual best response;
##         it exceeds the optimum for n >= 2; the Pigou tax restores the optimum ------------------------------------
for (pr in list(c(n = 5, a = 10, b = 1, c = 2), c(n = 2, a = 6, b = 0.5, c = 1), c(n = 20, a = 3, b = 2, c = 0.5), c(n = 1, a = 5, b = 1, c = 1))) {
  n <- pr[["n"]]; ce <- commons_eq(n, pr[["a"]], pr[["b"]], pr[["c"]])
  pay <- function(xi, xo, tax) xi * (pr[["a"]] - pr[["b"]] * (xi + xo)) - (pr[["c"]] + tax) * xi
  for (tax in c(0, ce$tax_pigou)) {
    xs <- if (tax == 0) ce$x_nash else commons_eq(n, pr[["a"]], pr[["b"]], pr[["c"]], tax = tax)$x_nash
    xo <- (n - 1) * xs
    stopifnot(abs(numDeriv::grad(function(z) pay(z, xo, tax), xs)) < 1e-8,
              abs(optimize(function(z) -pay(z, xo, tax), c(0, 100), tol = 1e-12)$minimum - xs) < 1e-6)
  }
  W <- function(X) X * (pr[["a"]] - pr[["b"]] * X) - pr[["c"]] * X
  Xo <- optimize(W, c(0, 100), maximum = TRUE, tol = 1e-12)$maximum
  stopifnot(abs(Xo - ce$X_opt) < 1e-6, abs(numDeriv::grad(W, ce$X_opt)) < 1e-8,
            abs(commons_eq(n, pr[["a"]], pr[["b"]], pr[["c"]], tax = ce$tax_pigou)$X_nash - ce$X_opt) < 1e-10)
  if (n >= 2) stopifnot(ce$X_nash > ce$X_opt, ce$tax_pigou > 0) else stopifnot(abs(ce$X_nash - ce$X_opt) < 1e-12, ce$tax_pigou == 0)
}

## ---- 10. public good (Cobb-Douglas u = a ln x + (1 - a) ln G): Nash by mutual best responses; Nash total below the
##          Samuelson total; redistribution among contributors leaves the total unchanged (1e-10) --------------------
pg_br_ok <- function(w, a, eq) {
  all(vapply(seq_along(w), function(i) {
    Go <- eq$G - eq$g[i]
    u <- function(g) a * log(w[i] - g) + (1 - a) * log(Go + g)
    lo <- if (Go > 0) 0 else 1e-9
    br <- optimize(u, c(lo, w[i] - 1e-12), maximum = TRUE, tol = 1e-12)$maximum
    abs(br - eq$g[i]) < 1e-6
  }, TRUE))
}
cases <- list(list(w = c(10, 10), a = 0.5), list(w = c(12, 8), a = 0.5), list(w = c(16, 4), a = 0.5),
              list(w = c(5, 7, 9, 11, 30), a = 0.6), list(w = c(3, 3, 3, 3), a = 0.8))
for (cs in cases) {
  eq <- pg_nash(cs$w, cs$a)
  stopifnot(pg_br_ok(cs$w, cs$a, eq), abs(sum(eq$g) - eq$G) < 1e-12, all(eq$g >= 0), all(eq$g[eq$contributor == 0] == 0),
            eq$G < pg_samuelson(cs$w, cs$a))
}
e1 <- pg_nash(c(10, 10), 0.5); e2 <- pg_nash(c(12, 8), 0.5); e3 <- pg_nash(c(16, 4), 0.5)
stopifnot(abs(e1$G - e2$G) < 1e-10, all(e2$contributor == 1), e3$contributor[2] == 0, e3$G > e1$G)
w4 <- c(5, 7, 9, 11, 13); e4 <- pg_nash(w4, 0.5); cn <- which(e4$contributor == 1)    # contributors: 9, 11, 13
stopifnot(length(cn) == 3, pg_br_ok(w4, 0.5, e4))
w5 <- w4; w5[cn[1]] <- w5[cn[1]] + 0.5; w5[cn[2]] <- w5[cn[2]] - 0.5                    # 9.5, 10.5: both still give
e5 <- pg_nash(w5, 0.5); stopifnot(abs(e5$G - e4$G) < 1e-10, all(e5$contributor == e4$contributor), pg_br_ok(w5, 0.5, e5))
## Samuelson: every interior weighted optimum has G = (1 - a) W; there sum of MRS = 1
for (wt in list(c(1, 1), c(1, 3), c(2, 1))) {
  w <- c(12, 8); a <- 0.5; W <- sum(w)
  obj <- function(z) { x <- W * plogis(z[1]) * c(plogis(z[2]), 1 - plogis(z[2])); G <- W - sum(x)
                       -sum(wt * (a * log(x) + (1 - a) * log(G))) }
  o <- optim(c(0, 0), obj, method = "BFGS", control = list(reltol = 1e-15, maxit = 5000))
  x <- W * plogis(o$par[1]) * c(plogis(o$par[2]), 1 - plogis(o$par[2])); G <- W - sum(x)
  stopifnot(abs(G - pg_samuelson(w, a)) < 1e-5, abs(sum((1 - a) / G / (a / x)) - 1) < 1e-5)
}

## ---- 11. warm glow (u = a ln x + (1 - a) ln G + glow ln g): the symmetric closed form is a Nash equilibrium;
##          glow = 0 is the pure public good; per-capita giving -> 0 without glow, stays positive with it ----------
for (pr in list(c(0.8, 0.05), c(0.8, 0), c(0.6, 0.2))) for (n in c(1, 2, 5, 50)) {
  a <- pr[1]; gl <- pr[2]; w <- 10; wg <- warm_glow_eq(n, w, a, gl)
  Go <- (n - 1) * wg$g
  u <- function(g) a * log(w - g) + (1 - a) * log(Go + g) + (if (gl > 0) gl * log(g) else 0)
  br <- optimize(u, c(1e-9, w - 1e-9), maximum = TRUE, tol = 1e-12)$maximum
  stopifnot(abs(br - wg$g) < 1e-6, abs(wg$G - n * wg$g) < 1e-12)
}
for (n in c(1, 2, 7)) stopifnot(abs(warm_glow_eq(n, 10, 0.8, 0)$G - pg_nash(rep(10, n), 0.8)$G) < 1e-12)
stopifnot(warm_glow_eq(1e6, 10, 0.8, 0)$g < 1e-5,
          abs(warm_glow_eq(1e9, 10, 0.8, 0.05)$g - 0.05 * 10 / (0.8 + 0.05)) < 1e-6)

## ---- 12. Tullock contest p_i = x_i^r / sum x_j^r: the symmetric point satisfies the first-order condition and
##          is a global best response inside the participation range r <= n/(n - 1); total effort (n-1)V/n rises -----
for (n in c(2, 3, 5, 10)) for (r in c(0.5, 1, n / (n - 1))) {
  V <- 1000; te <- tullock_eq(n, V, r)
  pay <- function(z) { if (z == 0) return(0); z^r / (z^r + (n - 1) * te$x^r) * V - z }
  stopifnot(te$exists == 1, abs(numDeriv::grad(pay, te$x)) < 1e-8, te$payoff >= -1e-9,
            pay(te$x) >= max(vapply(seq(0, V, length.out = 20001), pay, 0)) - 1e-9)
  if (r <= 1) stopifnot(abs(optimize(function(z) -pay(z), c(0, V), tol = 1e-12)$minimum - te$x) < 1e-5)
}
stopifnot(tullock_eq(2, 1000, 2.5)$exists == 0, all(diff(vapply(2:30, function(n) tullock_eq(n, 1000)$total, 0)) > 0))

## ---- 13. two-player tournament (Lazear and Rosen), normal noise: win probability by numerical integration;
##          the closed-form effort satisfies the first-order condition and is a global best response ------------------
pwin <- function(ei, ej, sigma) integrate(function(u) dnorm(u, 0, sigma) * pnorm(ei - ej + u, 0, sigma), -Inf, Inf,
                                          rel.tol = 1e-12, abs.tol = 0)$value
for (pr in list(c(20, 10, 0.05), c(35, 10, 0.05), c(10, 5, 0.1), c(30, 20, 0.02))) {
  te <- tournament_effort(dW = pr[1], sigma = pr[2], cost = pr[3])
  pay <- function(z) pr[1] * pwin(z, te$e, pr[2]) - pr[3] * z^2 / 2
  stopifnot(te$soc_sufficient == 1, abs(numDeriv::grad(pay, te$e)) < 1e-7,
            abs(optimize(function(z) -pay(z), c(0, 10 * te$e + 10), tol = 1e-12)$minimum - te$e) < 1e-5,
            abs(te$g0 - integrate(function(u) dnorm(u, 0, pr[2])^2, -Inf, Inf, rel.tol = 1e-12)$value) < 1e-12)
}
stopifnot(all(diff(vapply(c(5, 10, 20, 30), function(d) tournament_effort(d, 10, 0.05)$e, 0)) > 0),
          abs(tournament_effort(tournament_effort(1, 10, 0.05)$dW_first_best, 10, 0.05)$e - 1 / 0.05) < 1e-9)

## ---- 14. contest with n entrants, quality e + Gumbel noise (scale s), best entry wins V: win probability and
##          expected best quality by numerical integration; first-order condition and global best response ----------
dgum <- function(u, s) exp(-(u / s + exp(-u / s))) / s; pgum <- function(u, s) exp(-exp(-u / s))
for (pr in list(c(1000, 20, 1), c(1000, 10, 1), c(500, 5, 2))) {
  V <- pr[1]; s <- pr[2]; cs <- pr[3]; ce <- contest_entry(1:12, V, s, cs)
  for (n in 2:12) {
    es <- ce$effort[n]
    pw <- function(z) integrate(function(u) dgum(u, s) * pgum(z - es + u, s)^(n - 1), -Inf, Inf, rel.tol = 1e-12)$value
    pay <- function(z) V * pw(z) - cs * z^2 / 2
    stopifnot(abs(numDeriv::grad(pay, es)) < 1e-6 * V, abs(optimize(function(z) -pay(z), c(0, 10 * es + 10), tol = 1e-12)$minimum - es) < 1e-4)
    eb <- integrate(function(y) y * n * pgum(y - es, s)^(n - 1) * dgum(y - es, s), -Inf, Inf, rel.tol = 1e-12)$value
    stopifnot(abs(eb - ce$best[n]) < 1e-6 * s)
  }
  stopifnot(ce$effort[1] == 0, all(diff(ce$effort[2:12]) < 0))
}
k_bar <- contest_kappa_bar()
stopifnot(abs(k_bar$kappa_bar - min(vapply(2:200, function(n) log(1 + 1 / n) / ((n - 1) / n^2 - n / (n + 1)^2), 0))) < 1e-12)
best_k <- function(kappa) contest_entry(1:200, V = kappa * 10^2, s = 10, cost = 1)$best
stopifnot(all(diff(best_k(k_bar$kappa_bar * 0.999)) > 0), any(diff(best_k(k_bar$kappa_bar * 1.001)) < 0))

## ---- 15. reviews with self-selected posting (post iff experience > cutoff): posted mean against numerical
##          integration; the ratings a selection-aware reader needs against the inverse Fisher-type variance ---------
for (pr in list(c(3, 1, 3), c(3.5, 1, 3), c(4, 1, 3), c(3.5, 0.5, 4))) {
  Q <- pr[1]; sg <- pr[2]; cc <- pr[3]; rv <- review_selection(Q, sg, cc)
  pi_n <- integrate(function(r) dnorm(r, Q, sg), cc, Inf, rel.tol = 1e-12)$value
  m_n <- integrate(function(r) r * dnorm(r, Q, sg), cc, Inf, rel.tol = 1e-12)$value / pi_n
  v_n <- integrate(function(r) (r - m_n)^2 * dnorm(r, Q, sg), cc, Inf, rel.tol = 1e-12)$value / pi_n
  dm <- numDeriv::grad(function(qq) review_selection(qq, sg, cc)$posted_mean, Q)
  stopifnot(abs(rv$post_prob - pi_n) < 1e-10, abs(rv$posted_mean - m_n) < 1e-8, abs(rv$posted_var - v_n) < 1e-8,
            rv$bias > 0, abs(rv$var_ratio - v_n / sg^2) < 1e-8, abs(dm - rv$var_ratio) < 1e-7)   # m'(Q) = Var / sigma^2
  nd <- review_needed(h = 0.1, sigma = sg, Q = Q, cutoff = cc)
  stopifnot(abs(nd$k_nosel - (sg / 0.1)^2) < 1e-9, abs(nd$k_sel - (v_n / sg^2)^(-1) * (sg / 0.1)^2) < 1e-6,
            nd$k_sel > nd$k_nosel, abs(nd$buyers_sel - nd$k_sel / pi_n) < 1e-6)
}
stopifnot(all(diff(vapply(seq(2, 5, by = 0.25), function(Q) review_selection(Q, 1, 3)$bias, 0)) < 0))
