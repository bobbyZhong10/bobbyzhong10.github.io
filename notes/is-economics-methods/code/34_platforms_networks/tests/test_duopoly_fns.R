# ------------------------------------------------------------------
# tests/test_duopoly_fns.R -- the functions of duopoly_fns.R against facts that do not come from them:
# textbook Hotelling (no cross-group gains), the defining equations of the consumer allocation (corners
# included), the closed-form Hessians, central-difference gradients and numerical integration.
# Run from the chapter code directory (tests/run_tests.R does this).
# ------------------------------------------------------------------
source("duopoly_fns.R")
clamp01 <- function(x) min(1, max(0, x))

## ---- (a) demand: textbook Hotelling when alpha = 0; symmetric fees split evenly; fixed point incl. corners ----
par0 <- hs_par(alpha = c(0, 0), f = c(1, 1), t = c(2, 2))
n0 <- hs_demand(c(1.5, 1), c(1, 1), par0)
stopifnot(abs(n0[1] - (0.5 - 0.5 / (2 * 2))) < 1e-12, abs(n0[2] - 0.5) < 1e-12)
par <- hs_par(alpha = c(3, 0.6), f = c(1, 1), t = c(2, 2))
stopifnot(all(abs(hs_demand(c(2, 2), c(2, 2), par) - 0.5) < 1e-12))
for (pa in list(c(2.3, 0.4), c(-3, 0), c(9, 9), c(0, 6), c(3.1, -2))) {
  nA <- hs_demand(pa, c(2.4, 0), par); d <- pa - c(2.4, 0)
  g1 <- clamp01(0.5 + (3 * (2 * nA[2] - 1) - d[1]) / (2 * 2))
  g2 <- clamp01(0.5 + (0.6 * (2 * nA[1] - 1) - d[2]) / (2 * 2))
  stopifnot(abs(nA[1] - g1) < 1e-12, abs(nA[2] - g2) < 1e-12)
}
# the vectorised demand used by the grid search agrees with the scalar one
P1 <- c(2.3, -3, 9, 0, 3.1); P2 <- c(0.4, 0, 9, 6, -2)
V <- hs_demand_grid(P1, P2, c(2.4, 0), par)
for (k in seq_along(P1)) stopifnot(max(abs(V[k, ] - hs_demand(c(P1[k], P2[k]), c(2.4, 0), par))) < 1e-10)

## ---- (a) closed form solves both platforms' FOCs at several points of the shared region ----
for (pp in list(list(a = c(3, 0.6), t = c(2, 2)), list(a = c(3, 0.6), t = c(3, 1.5)),
                list(a = c(1, 1), t = c(1.5, 2)), list(a = c(3, 0.6), t = c(5, 5)))) {
  pr <- hs_par(pp$a, c(1, 0.5), pp$t)
  stopifnot(4 * prod(pp$t) > sum(pp$a)^2)
  cf <- hs_closed(pr)
  stopifnot(cf$shared, max(abs(cf$p - (pr$f + pr$t - rev(pr$alpha)))) < 1e-15)
  g <- num_grad(function(x) hs_profit(x, cf$p, pr), cf$p)
  stopifnot(max(abs(g)) < 1e-8)
  fs <- foc_solve("hs", c(pr$f, pr$f + 0.3), pr)
  stopifnot(max(abs(c(fs$pA, fs$pB) - c(cf$p, cf$p))) < 1e-8)
}

## ---- (a) Hessian: numerical equals closed form; negative definite in the shared region, a saddle below it ----
cf <- hs_closed(par)
Hn <- num_hess(function(x) hs_profit(x, cf$p, par), cf$p)
stopifnot(max(abs(Hn - cf$H)) < 1e-6, all(eigen(Hn, symmetric = TRUE)$values < 0))
part <- hs_par(c(3, 0.6), c(1, 1), c(1.7, 1.7)); cft <- hs_closed(part)
ev <- eigen(num_hess(function(x) hs_profit(x, cft$p, part), cft$p), symmetric = TRUE)$values
stopifnot(!cft$shared, ev[1] > 0, ev[2] < 0)

## ---- best response: textbook Hotelling BR p_i^A = (p_i^B + f_i + t_i) / 2 when alpha = 0 ----
br <- best_response("hs", c(2.5, 3.5), par0)
stopifnot(max(abs(br$p - (c(2.5, 3.5) + 1 + 2) / 2)) < 1e-8)

## ---- (b) demand: fixed point of the three defining equations, corners included ----
parc <- cb_par(alpha = c(3, 0.6), f = c(1, 1), a1 = 0.6, b1 = 0.5, t2 = 2)
nn <- cb_demand(c(1.7, 1.05), c(1.7, 1.05), parc)
stopifnot(abs(nn[3] - 0.5) < 1e-12, abs(nn[1] - 0.5) < 1e-12, abs(nn[1] - nn[2]) < 1e-12)
for (pa in list(c(1.2, 0.3), c(-2, 4), c(5, -3), c(2.5, 1))) {
  pb <- c(1.7, 1.05); nn <- cb_demand(pa, pb, parc)
  e1 <- clamp01(0.6 + 0.5 * (3 * nn[3] - pa[1]))
  e2 <- clamp01(0.6 + 0.5 * (3 * (1 - nn[3]) - pb[1]))
  e3 <- clamp01(0.5 + (0.6 * (nn[1] - nn[2]) - (pa[2] - pb[2])) / (2 * 2))
  stopifnot(abs(nn[1] - e1) < 1e-12, abs(nn[2] - e2) < 1e-12, abs(nn[3] - e3) < 1e-12)
  stopifnot(max(abs(cb_demand_grid(pa[1], pa[2], pb, parc)[1, ] - nn)) < 1e-10)
}

## ---- (b) closed form solves both FOCs; the shared-region bound is where the Hessian stops being definite ----
for (t2 in c(2, 1.5, 3)) {
  pr <- cb_par(c(3, 0.6), c(1, 1), 0.6, 0.5, t2); cf <- cb_closed(pr)
  stopifnot(cf$shared)
  g <- num_grad(function(x) cb_profit(x, cf$p, pr), cf$p)
  stopifnot(max(abs(g)) < 1e-8)
  fs <- foc_solve("cb", c(pr$f + 0.5, pr$f + c(0.6, 0.4)), pr)   # an interior start (at f, f + 0.3 the merchant share is 1)
  stopifnot(max(abs(c(fs$pA, fs$pB) - c(cf$p, cf$p))) < 1e-8)
}
bnd <- cb_closed(parc)$bound_t2
stopifnot(abs(bnd - 0.5 * (3.6^2 + 4 * 3 * 0.6) / 8) < 1e-12)
hess_cb <- function(t2) {
  pr <- cb_par(c(3, 0.6), c(1, 1), 0.6, 0.5, t2); cf <- cb_closed(pr)
  num_hess(function(x) cb_profit(x, cf$p, pr), cf$p)
}
stopifnot(all(eigen(hess_cb(1.5), symmetric = TRUE)$values < 0))
stopifnot(eigen(hess_cb(1.2), symmetric = TRUE)$values[1] > 0)
stopifnot(det(hess_cb(bnd + 0.01)) > 0, det(hess_cb(bnd - 0.01)) < 0)

## ---- (c) consumer surplus: closed form equals numerical integration over users ----
for (tt in c(2, 5)) {
  pr <- hs_par(c(3, 0.6), c(1, 1), c(tt, tt)); cf <- hs_closed(pr)
  for (reg in c("pre", "post"))
    stopifnot(max(abs(mg_cs(pr, cf$p, c(8, 8), reg, "closed") - mg_cs(pr, cf$p, c(8, 8), reg, "integrate"))) < 1e-8)
}
