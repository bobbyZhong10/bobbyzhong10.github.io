# ------------------------------------------------------------------
# duopoly_fns.R -- functions for the two-platform block of chapter 34, section 2.3 (05_twosided_duopoly.R).
# Platforms A and B sit at the two ends of a Hotelling line [0, 1]; group 1 = merchants, group 2 = cardholders.
# A member of group i on platform k gets alpha_i n_j^k - p_i^k - t_i * (distance to k), plus a stand-alone value
# large enough that every member joins some platform (full coverage). The models are those of Armstrong (2006)
# §4 (both sides single-home) and §5 (competitive bottleneck). The fee formula of model "hs" is
# Armstrong's, rederived for this chapter; the closed forms of model "cb" and of the merger are derived for this
# chapter from the platforms' first-order conditions. All are checked against numerical solutions.
#
# Model "hs" (both sides single-home). par = hs_par(alpha, f, t).
#   Demand: n_i^A = 1/2 + (alpha_i (2 n_j^A - 1) - (p_i^A - p_i^B)) / (2 t_i), clamped to [0, 1]; n_i^B = 1 - n_i^A.
#   Closed form (shared market): p_i = f_i + t_i - alpha_j, profit (t_1 + t_2 - alpha_1 - alpha_2) / 2 each.
#   Shared-market region: 4 t_1 t_2 > (alpha_1 + alpha_2)^2, where each platform's profit is concave in its own
#   fees (Hessian H below); below it the symmetric candidate is a saddle and no equilibrium shares both sides.
# Model "cb" (competitive bottleneck: merchants multihome, cardholders single-home). par = cb_par(alpha, f, a1, b1, t2).
#   Merchants decide about each platform separately: n_1^k = a_1 + b_1 (alpha_1 n_2^k - p_1^k) in [0, 1];
#   cardholders: n_2^A = 1/2 + (alpha_2 (n_1^A - n_1^B) - (p_2^A - p_2^B)) / (2 t_2) in [0, 1].
#   Closed form: p_1 = f_1 - alpha_2 / 2 + n_1 / b_1 = (f_1 + a_1/b_1 + (alpha_1 - alpha_2)/2) / 2,
#   p_2 = f_2 + t_2 - alpha_1 n_1 - alpha_1 alpha_2 b_1 / 2.
#   Shared-market region: t_2 > b_1 ((alpha_1 + alpha_2)^2 + 4 alpha_1 alpha_2) / 8 and 0 < n_1 < 1.
#
#   hs_par, cb_par                  parameter lists
#   hs_demand, cb_demand            A's members given both fee pairs (corner-aware; unique when the
#                                   allocation map is a contraction: alpha_1 alpha_2 < t_1 t_2, resp.
#                                   alpha_1 alpha_2 b_1 < t_2)
#   hs_demand_grid, cb_demand_grid  the same, vectorised over A's fees (for the grid search)
#   hs_profit, cb_profit            A's profit; B's profit is the same function with the fee pairs swapped
#   hs_closed, cb_closed            closed forms (and region flags)
#   num_grad, num_hess              central differences
#   best_response                   global grid search over own fees, then Nelder-Mead, then a FOC polish
#   br_iterate                      Gauss-Seidel best-response iteration
#   br_path                         the same iteration for a fixed number of rounds, every round kept
#   foc_solve                       both platforms' FOCs solved jointly with nleqslv
#   mg_cs                           consumer surplus per member of each side before / after a merger that
#                                   moves every user to A at unchanged fees (closed form or integrate())
# No random numbers.
# ------------------------------------------------------------------

hs_par <- function(alpha, f, t) list(model = "hs", alpha = alpha, f = f, t = t)
cb_par <- function(alpha, f, a1, b1, t2) list(model = "cb", alpha = alpha, f = f, a1 = a1, b1 = b1, t2 = t2)

.clamp01 <- function(x) pmin(1, pmax(0, x))

## ---- model hs ---------------------------------------------------------------------------------------------
hs_demand <- function(pA, pB, par) {
  a <- par$alpha; t <- par$t; d <- pA - pB
  D <- t[1] * t[2] - a[1] * a[2]
  if (D <= 0) stop("hs_demand: alpha_1 alpha_2 >= t_1 t_2, the consumer allocation is not unique")
  n <- c(0.5 - (t[2] * d[1] + a[1] * d[2]) / (2 * D), 0.5 - (a[2] * d[1] + t[1] * d[2]) / (2 * D))
  if (all(n >= 0 & n <= 1)) return(n)
  n2 <- .clamp01(n[2])
  for (k in 1:100000) {
    n1 <- .clamp01(0.5 + (a[1] * (2 * n2 - 1) - d[1]) / (2 * t[1]))
    n2_new <- .clamp01(0.5 + (a[2] * (2 * n1 - 1) - d[2]) / (2 * t[2]))
    if (abs(n2_new - n2) <= 1e-16) { n2 <- n2_new; break }
    n2 <- n2_new
  }
  c(.clamp01(0.5 + (a[1] * (2 * n2 - 1) - d[1]) / (2 * t[1])), n2)
}

hs_demand_grid <- function(P1, P2, pB, par, tol = 1e-15) {
  a <- par$alpha; t <- par$t; d1 <- P1 - pB[1]; d2 <- P2 - pB[2]
  n2 <- rep(0.5, length(P1))
  for (k in 1:10000) {
    n1 <- .clamp01(0.5 + (a[1] * (2 * n2 - 1) - d1) / (2 * t[1]))
    n2_new <- .clamp01(0.5 + (a[2] * (2 * n1 - 1) - d2) / (2 * t[2]))
    done <- max(abs(n2_new - n2)) < tol
    n2 <- n2_new
    if (done) break
  }
  cbind(.clamp01(0.5 + (a[1] * (2 * n2 - 1) - d1) / (2 * t[1])), n2)
}

hs_profit <- function(pA, pB, par) sum(hs_demand(pA, pB, par) * (pA - par$f))

hs_closed <- function(par) {
  a <- par$alpha; t <- par$t; S <- sum(a); D <- t[1] * t[2] - a[1] * a[2]
  p <- par$f + t - rev(a)
  list(p = p, n = c(0.5, 0.5), margin = p - par$f, profit = (sum(t) - S) / 2,
       H = -matrix(c(2 * t[2], S, S, 2 * t[1]), 2, 2) / (2 * D),
       share_lhs = 4 * t[1] * t[2], share_rhs = S^2, shared = (4 * t[1] * t[2] > S^2) && D > 0)
}

## ---- model cb ---------------------------------------------------------------------------------------------
cb_demand <- function(pA, pB, par) {
  a <- par$alpha; a1 <- par$a1; b1 <- par$b1; t2 <- par$t2
  K <- a[1] * a[2] * b1
  if (t2 <= K) stop("cb_demand: alpha_1 alpha_2 b_1 >= t_2, the consumer allocation is not unique")
  d1 <- pA[1] - pB[1]; d2 <- pA[2] - pB[2]
  n2A <- 0.5 - (a[2] * b1 * d1 + d2) / (2 * (t2 - K))
  n1A <- a1 + b1 * (a[1] * n2A - pA[1]); n1B <- a1 + b1 * (a[1] * (1 - n2A) - pB[1])
  n <- c(n1A, n1B, n2A)
  if (all(n >= 0 & n <= 1)) return(n)
  n2A <- .clamp01(n2A)
  for (k in 1:100000) {
    n1A <- .clamp01(a1 + b1 * (a[1] * n2A - pA[1])); n1B <- .clamp01(a1 + b1 * (a[1] * (1 - n2A) - pB[1]))
    n2_new <- .clamp01(0.5 + (a[2] * (n1A - n1B) - d2) / (2 * t2))
    if (abs(n2_new - n2A) <= 1e-16) { n2A <- n2_new; break }
    n2A <- n2_new
  }
  c(.clamp01(a1 + b1 * (a[1] * n2A - pA[1])), .clamp01(a1 + b1 * (a[1] * (1 - n2A) - pB[1])), n2A)
}

cb_demand_grid <- function(P1, P2, pB, par, tol = 1e-15) {
  a <- par$alpha; a1 <- par$a1; b1 <- par$b1; t2 <- par$t2; d2 <- P2 - pB[2]
  n2A <- rep(0.5, length(P1))
  for (k in 1:10000) {
    n1A <- .clamp01(a1 + b1 * (a[1] * n2A - P1)); n1B <- .clamp01(a1 + b1 * (a[1] * (1 - n2A) - pB[1]))
    n2_new <- .clamp01(0.5 + (a[2] * (n1A - n1B) - d2) / (2 * t2))
    done <- max(abs(n2_new - n2A)) < tol
    n2A <- n2_new
    if (done) break
  }
  cbind(.clamp01(a1 + b1 * (a[1] * n2A - P1)), .clamp01(a1 + b1 * (a[1] * (1 - n2A) - pB[1])), n2A)
}

cb_profit <- function(pA, pB, par) {
  n <- cb_demand(pA, pB, par)
  n[1] * (pA[1] - par$f[1]) + n[3] * (pA[2] - par$f[2])
}

cb_closed <- function(par) {
  a <- par$alpha; f <- par$f; a1 <- par$a1; b1 <- par$b1; t2 <- par$t2
  p1 <- (f[1] + a1 / b1 + (a[1] - a[2]) / 2) / 2
  n1 <- a1 + b1 * (a[1] / 2 - p1)
  p2 <- f[2] + t2 - a[1] * n1 - a[1] * a[2] * b1 / 2
  bound <- b1 * (sum(a)^2 + 4 * a[1] * a[2]) / 8
  list(p = c(p1, p2), n1 = n1, n2 = 0.5, margin = c(p1, p2) - f, profit = n1 * (p1 - f[1]) + (p2 - f[2]) / 2,
       pigou_p1 = f[1] - a[2] / 2, markup1 = n1 / b1, disc_own = a[1] * n1, disc_rival = a[1] * a[2] * b1 / 2,
       bound_t2 = bound, shared = t2 > bound && n1 > 0 && n1 < 1)
}

## ---- numerical tools --------------------------------------------------------------------------------------
num_grad <- function(fn, x, h = 1e-4) {
  vapply(seq_along(x), function(i) {
    e <- replace(numeric(length(x)), i, h)
    (fn(x + e) - fn(x - e)) / (2 * h)
  }, numeric(1))
}

num_hess <- function(fn, x, h = 1e-3) {
  k <- length(x); H <- matrix(0, k, k); f0 <- fn(x)
  for (i in 1:k) for (j in 1:k) {
    ei <- replace(numeric(k), i, h); ej <- replace(numeric(k), j, h)
    H[i, j] <- if (i == j) (fn(x + ei) - 2 * f0 + fn(x - ei)) / h^2 else
      (fn(x + ei + ej) - fn(x + ei - ej) - fn(x - ei + ej) + fn(x - ei - ej)) / (4 * h^2)
  }
  H
}

.profit_fn <- function(model) switch(model, hs = hs_profit, cb = cb_profit, stop("unknown model ", model))

# Box of A's own fees outside which a side is pinned at 0 or 1 whatever the other side does.
.br_box <- function(model, pB, par) {
  if (model == "hs") {
    W <- par$t + par$alpha + 0.5
    list(lo = pB - W, hi = pB + W)
  } else {
    W2 <- par$t2 + par$alpha[2] + 0.5
    list(lo = c(-(1 - par$a1) / par$b1 - 0.5, pB[2] - W2),
         hi = c(par$alpha[1] + par$a1 / par$b1 + 0.5, pB[2] + W2))
  }
}

best_response <- function(model, pB, par, n_grid = 81) {
  prof <- .profit_fn(model)
  bx <- .br_box(model, pB, par)
  g <- expand.grid(p1 = seq(bx$lo[1], bx$hi[1], length.out = n_grid),
                   p2 = seq(bx$lo[2], bx$hi[2], length.out = n_grid))
  N <- if (model == "hs") hs_demand_grid(g$p1, g$p2, pB, par) else cb_demand_grid(g$p1, g$p2, pB, par)
  gp <- if (model == "hs") N[, 1] * (g$p1 - par$f[1]) + N[, 2] * (g$p2 - par$f[2]) else
    N[, 1] * (g$p1 - par$f[1]) + N[, 3] * (g$p2 - par$f[2])
  k <- which.max(gp); x0 <- c(g$p1[k], g$p2[k])
  nm <- optim(x0, function(x) -prof(x, pB, par), method = "Nelder-Mead",
              control = list(reltol = 1e-15, abstol = -Inf, maxit = 5000))
  best <- nm$par; best_val <- prof(best, pB, par)
  pol <- nleqslv::nleqslv(best, function(x) num_grad(function(y) prof(y, pB, par), x, h = 1e-2),
                          control = list(xtol = 1e-15, ftol = 1e-14, maxit = 200))
  # accept the polish when it reached a root of the gradient: nleqslv may report code 3 ("stalled") at the
  # root when the central-difference gradient's rounding noise exceeds ftol
  if ((pol$termcd %in% c(1, 2) || max(abs(pol$fvec)) < 1e-10) && sum(abs(pol$x - best)) < 0.5) {
    v <- prof(pol$x, pB, par)
    if (v >= best_val - 1e-12) { best <- pol$x; best_val <- v }
  }
  list(p = best, profit = best_val, grid_profit = gp[k])
}

br_iterate <- function(model, pA0, pB0, par, tol = 1e-12, max_rounds = 2000) {
  pA <- pA0; pB <- pB0
  for (r in 1:max_rounds) {
    pA_new <- best_response(model, pB, par)$p
    pB_new <- best_response(model, pA_new, par)$p
    ch <- max(abs(c(pA_new - pA, pB_new - pB)))
    pA <- pA_new; pB <- pB_new
    if (ch < tol) return(list(pA = pA, pB = pB, rounds = r, converged = TRUE, last_change = ch))
  }
  list(pA = pA, pB = pB, rounds = max_rounds, converged = FALSE, last_change = ch)
}

# One row per round: A's fees, B's fees (B answers A's new fees) and the largest change of a fee since the round
# before. A platform that does best by ceding both sides has many best responses; the path takes the one that
# best_response() returns.
br_path <- function(model, pA0, pB0, par, rounds) {
  out <- matrix(NA_real_, rounds, 5, dimnames = list(NULL, c("pA1", "pA2", "pB1", "pB2", "change")))
  old <- c(pA0, pB0)
  for (r in seq_len(rounds)) {
    pA <- best_response(model, old[3:4], par)$p
    pB <- best_response(model, pA, par)$p
    out[r, ] <- c(pA, pB, max(abs(c(pA, pB) - old)))
    old <- c(pA, pB)
  }
  out
}

foc_solve <- function(model, start, par) {
  prof <- .profit_fn(model)
  F <- function(x) {
    pA <- x[1:2]; pB <- x[3:4]
    c(num_grad(function(y) prof(y, pB, par), pA, h = 1e-2), num_grad(function(y) prof(y, pA, par), pB, h = 1e-2))
  }
  s <- nleqslv::nleqslv(start, F, control = list(xtol = 1e-15, ftol = 1e-14, maxit = 500))
  list(pA = s$x[1:2], pB = s$x[3:4], termcd = s$termcd, fvec = s$fvec)
}

## ---- merger -----------------------------------------------------------------------------------------------
# Consumer surplus per member of side 1 and side 2. "pre": the symmetric duopoly at fees p (each platform
# serves half of each side; a member at x pays the mismatch t_i * distance). "post": the merged firm closes B
# and serves everyone from A (at 0) at the same fees, so each member reaches the whole other side.
mg_cs <- function(par, p, v, regime = c("pre", "post"), method = c("closed", "integrate")) {
  regime <- match.arg(regime); method <- match.arg(method)
  a <- par$alpha; t <- par$t
  if (method == "closed") {
    if (regime == "pre") return(v + a / 2 - p - t / 4)
    return(v + a - p - t / 2)
  }
  vapply(1:2, function(i) {
    j <- 3 - i
    if (regime == "pre") {
      nA <- hs_demand(p, p, par); nB <- 1 - nA
      integrate(function(x) v[i] + a[i] * nA[j] - p[i] - t[i] * x, 0, nA[i], rel.tol = 1e-13)$value +
        integrate(function(x) v[i] + a[i] * nB[j] - p[i] - t[i] * (1 - x), nA[i], 1, rel.tol = 1e-13)$value
    } else {
      integrate(function(x) v[i] + a[i] * 1 - p[i] - t[i] * x, 0, 1, rel.tol = 1e-13)$value
    }
  }, numeric(1))
}
