# ------------------------------------------------------------------
# c0x_fns.R -- functions for the C0 extension of chapter 4 (block C0x: monopsony, partial cartel, naked
# exclusion, innovation incentives). Deterministic: no random numbers. All money in USD; Cirrus primitives
# a = 12 (inverse demand p = a - q), marginal cost 2.
#
# Interface:
#   ms_linear(r, w0, slope)          -> list(L, w, elas, markdown, inv_elas, L_comp, dwl, worker_surplus, rent):
#                                       monopsony with constant MRP r and inverse labour supply w(L) = w0 + slope L
#   ms_opt(r, wfun, dwfun, upper)    -> list(L, w, elas, markdown, inv_elas): any inverse supply wfun with
#                                       derivative dwfun; root of r = w(L) + L w'(L) on (0, upper)
#   ms_min_wage(wbar, r, w0, slope)  -> list(wbar, L, w, dwl, binding) under a wage floor wbar <= r
#   ms_ce_wage(r, E)                 -> r E / (1 + E): the monopsony wage under supply L = A w^E
#   cartel_k(k, n, a, cost, gam)     -> list(k, x, p, Q_cartel, q_member, q_fringe, pi_member, pi_fringe, Q, cs):
#                                       k of n firms (cost cost q + gam q^2 / 2) form a price-leading cartel,
#                                       n - k price takers; closed form
#   cartel_price_num(k, n, a, cost, gam)  the cartel price by numerical maximisation (optimize), for the tests
#   cartel_stability(n, a, cost, gam)     data.frame k = 0..n: p, pi_member, pi_fringe, internal, external, stable
#   excl_setup(a, cost, N, cE, Fent) -> list(N, m, pm, cs_m, cs_e, delta, profit_monopoly, profit_per_merchant,
#                                       entrant_profit_per_free, ...): naked-exclusion market with N merchants
#   excl_payoff(sign, i, x, S)       -> merchant i's payoff in signing profile sign (0/1) at payment x
#   excl_equilibria(x, S)            -> list(profiles, j): every pure Nash equilibrium of the signing game, found
#                                       by enumerating all 2^N profiles; j = number of signers in each
#   monopoly_profit(a, cost)         -> (a - cost)^2 / 4
#   arrow_values(a, cost, c1)        -> list(V_M, V_C, V_S, drastic): value of lowering marginal cost from cost to
#                                       c1 for a monopolist, a Bertrand innovator in a competitive industry, a planner
#   cournot2(a, c1, c2)              -> list(q, p, profit): Cournot duopoly with costs c1, c2 (closed form)
#   cournot2_br(a, c1, c2)           -> equilibrium quantities by best-response iteration (for the tests)
#   gn_values(a, cost, c1)           -> list(cournot, bertrand): Gilbert-Newbery willingness to pay for the patent
#
# Models (notation of the text: wage w declared locally, labour supply elasticity E_Lw; profits pi with superscripts):
#   (a) max_L (r - w(L)) L. FOC r = w + L w'(L), so (r - w) / w = L w' / w = 1 / E_Lw, E_Lw = (dL/dw)(w / L).
#       Linear supply: L^m = (r - w0) / (2 slope), w^m = (r + w0) / 2, L^c = (r - w0) / slope.
#   (b) x = p - cost, A = a - cost, beta = 1 + (n - k) / gam. Fringe supply (p - cost) / gam. Cartel output
#       Q_C = A - beta x, cartel profit x Q_C - gam Q_C^2 / (2k) (equal split), FOC
#       x = A (k + gam beta) / (beta (2k + gam beta)). Member profit = cartel profit / k, fringe profit x^2 / (2 gam).
#       Stability (d'Aspremont et al. 1983): internal pi^C(k) >= pi^F(k - 1); external pi^F(k) >= pi^C(k + 1).
#   (c) Merchant demand (a - p) / N. Signed merchants are captive (monopoly price (a + cost) / 2); free merchants buy
#       from the entrant at price cost (Bertrand, entrant cost cE < cost). The entrant enters iff the number of free
#       merchants s satisfies s (cost - cE)(a - cost) / N - Fent >= 0, i.e. s >= m.
#   (d) Non-drastic iff (a + c1) / 2 > cost. V_M = pi^m(c1) - pi^m(cost), V_C = (cost - c1)(a - cost),
#       V_S = integral_{c1}^{cost} (a - z) dz. Gilbert-Newbery: incumbent pays pi^m(c1) - pi_I^d, entrant pi_E^d.
# ------------------------------------------------------------------

## ---- (a) monopsony ------------------------------------------------------------------------------------------
ms_linear <- function(r, w0, slope = 1) {
  L <- (r - w0) / (2 * slope); w <- w0 + slope * L
  elas <- (1 / slope) * w / L
  L_comp <- (r - w0) / slope
  list(L = L, w = w, elas = elas, markdown = (r - w) / w, inv_elas = 1 / elas, L_comp = L_comp,
       dwl = 0.5 * (L_comp - L) * (r - w), worker_surplus = 0.5 * L * (w - w0), rent = (r - w) * L,
       wage_share = w / r)
}

ms_opt <- function(r, wfun, dwfun, upper) {
  foc <- function(L) r - wfun(L) - L * dwfun(L)
  L <- uniroot(foc, c(0, upper), tol = 1e-14)$root
  w <- wfun(L); inv_elas <- L * dwfun(L) / w
  list(L = L, w = w, elas = 1 / inv_elas, markdown = (r - w) / w, inv_elas = inv_elas)
}

ms_min_wage <- function(wbar, r, w0, slope = 1) {
  if (wbar > r) stop("ms_min_wage: a floor above MRP is outside this function (employment would be zero)")
  m <- ms_linear(r, w0, slope)
  if (wbar <= m$w) return(list(wbar = wbar, L = m$L, w = m$w, dwl = m$dwl, binding = 0))
  L <- (wbar - w0) / slope                       # marginal expenditure is flat at wbar up to the supply curve
  list(wbar = wbar, L = L, w = wbar, dwl = 0.5 * (m$L_comp - L) * (r - wbar), binding = 1)
}

ms_ce_wage <- function(r, E) r * E / (1 + E)

## ---- (b) partial cartel: dominant cartel and competitive fringe ----------------------------------------------
cartel_k <- function(k, n, a, cost, gam) {
  A <- a - cost
  if (k == 0) {
    x <- A * gam / (n + gam); qf <- x / gam
    return(list(k = 0, x = x, p = cost + x, Q_cartel = 0, q_member = NA_real_, q_fringe = qf,
                pi_member = NA_real_, pi_fringe = x^2 / (2 * gam), Q = n * qf, cs = 0.5 * (n * qf)^2))
  }
  be <- 1 + (n - k) / gam
  x <- A * (k + gam * be) / (be * (2 * k + gam * be))
  Qc <- A - be * x
  Pi <- x * Qc - gam / (2 * k) * Qc^2
  qf <- x / gam; Q <- Qc + (n - k) * qf
  list(k = k, x = x, p = cost + x, Q_cartel = Qc, q_member = Qc / k, q_fringe = if (k < n) qf else NA_real_,
       pi_member = Pi / k, pi_fringe = if (k < n) x^2 / (2 * gam) else NA_real_, Q = Q, cs = 0.5 * Q^2)
}

cartel_price_num <- function(k, n, a, cost, gam) {
  prof <- function(p) {
    Qc <- max(a - p - (n - k) * (p - cost) / gam, 0)
    p * Qc - (cost * Qc + gam / (2 * k) * Qc^2)
  }
  # search up to the price at which the fringe takes the whole market (residual demand zero): above it the
  # profit is flat at zero and golden-section search can stall there
  p_choke <- (a + (n - k) * cost / gam) / (1 + (n - k) / gam)
  optimize(prof, c(cost, p_choke), maximum = TRUE, tol = 1e-12)$maximum
}

cartel_stability <- function(n, a, cost, gam) {
  rows <- lapply(0:n, function(k) cartel_k(k, n, a, cost, gam))
  st <- data.frame(k = 0:n, p = sapply(rows, `[[`, "p"), Q = sapply(rows, `[[`, "Q"),
                   pi_member = sapply(rows, `[[`, "pi_member"), pi_fringe = sapply(rows, `[[`, "pi_fringe"))
  st$internal <- c(NA, st$pi_member[2:(n + 1)] >= st$pi_fringe[1:n])
  st$external <- c(NA, c(st$pi_fringe[2:n] >= st$pi_member[3:(n + 1)], TRUE))
  st$stable <- c(FALSE, st$internal[-1] & st$external[-1])
  st
}

## ---- (c) naked exclusion -------------------------------------------------------------------------------------
excl_setup <- function(a, cost, N, cE, Fent) {
  pm <- (a + cost) / 2
  per_free <- (cost - cE) * (a - cost) / N       # entrant's margin times a free merchant's demand at price cost
  m <- ceiling(Fent / per_free - 1e-12)
  if (m * per_free - Fent < 0) m <- m + 1
  cs_m <- (a - pm)^2 / (2 * N); cs_e <- (a - cost)^2 / (2 * N)
  list(a = a, cost = cost, N = N, cE = cE, Fent = Fent, pm = pm, m = m, cs_m = cs_m, cs_e = cs_e,
       delta = cs_e - cs_m, profit_per_merchant = (pm - cost) * (a - pm) / N,
       profit_monopoly = (pm - cost) * (a - pm), entrant_profit_per_free = per_free)
}

excl_payoff <- function(sign, i, x, S) {
  entry <- sum(sign == 0) >= S$m
  if (sign[i] == 1) x + S$cs_m else if (entry) S$cs_e else S$cs_m
}

excl_equilibria <- function(x, S) {
  N <- S$N
  prof <- as.matrix(expand.grid(rep(list(0:1), N)))
  is_ne <- apply(prof, 1, function(sg) {
    all(vapply(seq_len(N), function(i) {
      alt <- sg; alt[i] <- 1 - sg[i]
      excl_payoff(sg, i, x, S) >= excl_payoff(alt, i, x, S)
    }, logical(1)))
  })
  P <- prof[is_ne, , drop = FALSE]
  list(profiles = unname(P), j = as.numeric(rowSums(P)))
}

## ---- (d) innovation incentives -------------------------------------------------------------------------------
monopoly_profit <- function(a, cost) (a - cost)^2 / 4

arrow_values <- function(a, cost, c1) {
  drastic <- as.numeric((a + c1) / 2 <= cost)
  V_C <- if (drastic == 1) monopoly_profit(a, c1) else (cost - c1) * (a - cost)
  list(c1 = c1, V_M = monopoly_profit(a, c1) - monopoly_profit(a, cost), V_C = V_C,
       V_S = (a - c1)^2 / 2 - (a - cost)^2 / 2, drastic = drastic)
}

cournot2 <- function(a, c1, c2) {
  q <- c((a - 2 * c1 + c2) / 3, (a - 2 * c2 + c1) / 3)
  if (any(q <= 0)) stop("cournot2: a corner solution; outside this function")
  p <- a - sum(q)
  list(q = q, p = p, profit = (p - c(c1, c2)) * q)
}

cournot2_br <- function(a, c1, c2, tol = 1e-14) {
  q <- c(0, 0)
  for (it in 1:10000) {
    qn <- c(max((a - c1 - q[2]) / 2, 0), 0); qn[2] <- max((a - c2 - qn[1]) / 2, 0)
    if (max(abs(qn - q)) < tol) return(qn)
    q <- qn
  }
  stop("cournot2_br: no convergence")
}

gn_values <- function(a, cost, c1) {
  pm1 <- monopoly_profit(a, c1)
  cq <- cournot2(a, cost, c1)                     # firm 1 = incumbent (cost), firm 2 = entrant (c1)
  # Bertrand with cost asymmetry: the entrant prices at cost (non-drastic) and serves the market
  bE <- if ((a + c1) / 2 <= cost) pm1 else (cost - c1) * (a - cost)
  list(cournot = list(pi_monopoly_new = pm1, pi_incumbent = cq$profit[1], pi_entrant = cq$profit[2],
                      q_incumbent = cq$q[1], q_entrant = cq$q[2], p = cq$p,
                      wtp_incumbent = pm1 - cq$profit[1], wtp_entrant = cq$profit[2]),
       bertrand = list(pi_monopoly_new = pm1, pi_incumbent = 0, pi_entrant = bE,
                       wtp_incumbent = pm1, wtp_entrant = bE))
}
