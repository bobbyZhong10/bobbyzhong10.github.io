# ------------------------------------------------------------------
# tests/test_c0x_fns.R -- the functions of c0x_fns.R (C0 extension of chapter 4) against independent computations:
# closed forms against numerical maximisation, root finding, integration and brute force.
# Run from the chapter code directory (tests/run_tests.R does this).
# ------------------------------------------------------------------
source("c0x_fns.R")

## ---- (a) monopsony ---------------------------------------------------------------------------------------
m <- ms_linear(r = 12, w0 = 2, slope = 1)
stopifnot(abs(m$L - 5) < 1e-12, abs(m$w - 7) < 1e-12, abs(m$L_comp - 10) < 1e-12, abs(m$dwl - 12.5) < 1e-12)
# the general solver (root of the first-order condition) agrees with the closed form
o <- ms_opt(r = 12, wfun = function(L) 2 + L, dwfun = function(L) 1 + 0 * L, upper = 10)
stopifnot(abs(o$L - m$L) < 1e-10, abs(o$w - m$w) < 1e-10)
# brute force: no point on a fine grid beats the optimum
Lg <- seq(0, 10, by = 1e-3)
stopifnot(max((12 - (2 + Lg)) * Lg) <= (12 - o$w) * o$L + 1e-12)
# markdown = 1 / E_Lw, E_Lw from the supply function L(w) = w - 2 by numerical differentiation
E_num <- numDeriv::grad(function(w) w - 2, o$w) * o$w / o$L
stopifnot(abs(o$markdown - 1 / E_num) < 1e-10)
# a nonlinear supply curve: the rule still holds at the solver's optimum
o2 <- ms_opt(r = 12, wfun = function(L) 1 + 0.5 * L + 0.1 * L^2, dwfun = function(L) 0.5 + 0.2 * L, upper = 20)
Linv <- function(w) uniroot(function(L) 1 + 0.5 * L + 0.1 * L^2 - w, c(0, 50), tol = 1e-14)$root
E2 <- numDeriv::grad(Linv, o2$w) * o2$w / o2$L
stopifnot(abs(o2$markdown - 1 / E2) < 1e-8, abs(o2$markdown - o2$inv_elas) < 1e-10)
# minimum wage: employment on the supply curve, rising in the floor up to MRP
mw <- ms_min_wage(wbar = 10, r = 12, w0 = 2, slope = 1)
stopifnot(abs(mw$L - 8) < 1e-12, abs(mw$dwl - 2) < 1e-12)
mw0 <- ms_min_wage(wbar = 6, r = 12, w0 = 2, slope = 1)                 # below w^m: not binding
stopifnot(abs(mw0$L - 5) < 1e-12, abs(mw0$w - 7) < 1e-12)
# constant elasticity: w = r E / (1 + E) against numerical maximisation of (r - w) w^E
for (E in c(0.5, 1, 1.4, 2, 4)) {
  wn <- optimize(function(w) (12 - w) * w^E, c(0, 12), maximum = TRUE, tol = 1e-12)$maximum
  stopifnot(abs(ms_ce_wage(12, E) - wn) < 1e-6)
}

## ---- (b) partial cartel --------------------------------------------------------------------------------------
for (k in 1:8) {
  ck <- cartel_k(k, n = 8, a = 12, cost = 2, gam = 2)
  pn <- cartel_price_num(k, n = 8, a = 12, cost = 2, gam = 2)
  stopifnot(abs(ck$p - pn) < 1e-6)
  # market clears: cartel output + fringe output = demand
  fringe_out <- if (k < 8) (8 - k) * ck$q_fringe else 0                     # k = 8: no fringe (q_fringe is NA)
  stopifnot(abs(ck$Q_cartel + fringe_out - (12 - ck$p)) < 1e-10)
  # a fringe firm's output maximises its profit at the cartel price
  if (k < 8) {
    qf <- optimize(function(q) ck$p * q - (2 * q + q^2), c(0, 10), maximum = TRUE, tol = 1e-12)$maximum
    stopifnot(abs(qf - ck$q_fringe) < 1e-6)
  }
}
c0 <- cartel_k(0, n = 8, a = 12, cost = 2, gam = 2)
stopifnot(abs(c0$p - 4) < 1e-12, abs(c0$q_fringe - 1) < 1e-12)
# stability table: the flags are the definitions applied to the profit columns
st <- cartel_stability(n = 8, a = 12, cost = 2, gam = 2)
stopifnot(nrow(st) == 9L, identical(st$k, 0:8))
for (k in 1:8) {
  stopifnot(st$internal[k + 1] == (st$pi_member[k + 1] >= st$pi_fringe[k]))
  ext <- if (k == 8) TRUE else st$pi_fringe[k + 1] >= st$pi_member[k + 2]
  stopifnot(st$external[k + 1] == ext, st$stable[k + 1] == (st$internal[k + 1] && ext))
}

## ---- (c) naked exclusion -------------------------------------------------------------------------------------
S <- excl_setup(a = 12, cost = 2, N = 10, cE = 1, Fent = 3.5)
stopifnot(S$m == 4, abs(S$cs_m - 1.25) < 1e-12, abs(S$cs_e - 5) < 1e-12, abs(S$delta - 3.75) < 1e-12,
          abs(S$profit_monopoly - 25) < 1e-12)
# the enumerator against the analytic characterisation on a small market (N = 4, m = 2)
S4 <- excl_setup(a = 12, cost = 2, N = 4, cE = 1, Fent = 4.5)            # per-merchant entrant profit 2.5: m = 2
stopifnot(S4$m == 2)
e4 <- excl_equilibria(1, S4); stopifnot(setequal(e4$j, c(0, 4)), length(e4$j) == 2L)
e4b <- excl_equilibria(S4$delta + 1, S4); stopifnot(identical(as.numeric(e4b$j), 4))
# a payoff check by hand: with all others signed, a lone free merchant gets CS^m (no entry)
stopifnot(abs(excl_payoff(c(0, 1, 1, 1), 1, 1, S4) - S4$cs_m) < 1e-12,
          abs(excl_payoff(c(1, 1, 1, 1), 1, 1, S4) - (S4$cs_m + 1)) < 1e-12,
          abs(excl_payoff(c(0, 0, 0, 0), 1, 1, S4) - S4$cs_e) < 1e-12)

## ---- (d) innovation ------------------------------------------------------------------------------------------
av <- arrow_values(a = 12, cost = 2, c1 = 1)
stopifnot(abs(av$V_M - integrate(function(z) (12 - z) / 2, 1, 2, rel.tol = 1e-12)$value) < 1e-8,
          abs(av$V_S - integrate(function(z) 12 - z, 1, 2, rel.tol = 1e-12)$value) < 1e-8,
          abs(av$V_C - 10) < 1e-12, av$drastic == 0)
cq <- cournot2(a = 12, c1 = 2, c2 = 1); br <- cournot2_br(a = 12, c1 = 2, c2 = 1)
stopifnot(max(abs(cq$q - br)) < 1e-8, abs(cq$q[1] - 3) < 1e-12, abs(cq$q[2] - 4) < 1e-12, abs(cq$p - 5) < 1e-12)
gn <- gn_values(a = 12, cost = 2, c1 = 1)
stopifnot(abs(gn$cournot$wtp_incumbent - 21.25) < 1e-12, abs(gn$cournot$wtp_entrant - 16) < 1e-12,
          abs(gn$bertrand$wtp_incumbent - 30.25) < 1e-12, abs(gn$bertrand$wtp_entrant - 10) < 1e-12)
