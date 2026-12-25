# ------------------------------------------------------------------
# 05_twosided_duopoly.R -- chapter 34, section 2.3: two competing Cadence platforms (A and B) and a merger.
# Writes res_duopoly.rds. Uses no random numbers (no seed): every fee, share, profit and surplus is a closed form,
# checked against a numerical FOC solution (nleqslv) and against best-response iteration from five starts, each best
# response a global grid search over the platform's own fees followed by Nelder-Mead and a FOC polish. The
# best-response paths of (a) at t = 1.7 and t = 2.0 are numerical. Functions and the demand systems: duopoly_fns.R.
#
# Setting. Group 1 = merchants, group 2 = cardholders, as in 2.1. Cross-group gains alpha_1 = 3.0 (a merchant
# per cardholder), alpha_2 = 0.6 (a cardholder per merchant), per-member costs f_1 = f_2 = 1.0, and the merchant
# membership demand n_1 = 0.6 + 0.5 u of 2.1 are read from res_twosided.rds (04_twosided.R), not retyped.
# A and B sit at the two ends of a Hotelling line; t_i is group i's mismatch (transport) cost; everyone joins
# some platform (stand-alone value large enough, as in Armstrong 2006 §4). Notation:
# cross-group gains alpha_i as in 2.1, transport cost t as in chapter 4's Hotelling; the text writes fees with
# upright subscripts.
#
# (a) Both sides single-home (model and fee formula of Armstrong 2006 §4; the formula is rederived for this chapter).
#     Equilibrium fees p_i = f_i + t_i - alpha_j; profit (t_1 + t_2 - alpha_1 - alpha_2)/2 per platform.
#     Base t_1 = t_2 = 2.0: merchants 2.4, cardholders 0.0 (cost 1.0).
#     REGION WHERE THE MARKET IS SHARED (both sides split between A and B):
#       4 t_1 t_2 > (alpha_1 + alpha_2)^2   [with t_1 = t_2 = t: t > (alpha_1 + alpha_2)/2 = 1.8 here].
#     There each platform's profit is concave in its own two fees and the symmetric fees above are the
#     equilibrium (checked numerically at every point used). When 4 t_1 t_2 < (alpha_1 + alpha_2)^2 the profit
#     Hessian has a positive eigenvalue, every candidate with both sides shared is a saddle, and no equilibrium
#     shares both sides; the market need not tip. While t_1 t_2 > alpha_1 alpha_2 the allocation at given
#     fees is unique; if one platform takes both sides, the rival can set its fee on each side
#     alpha_i - t_i above that platform's (below it where alpha_i < t_i), win every user and earn
#     alpha_1 + alpha_2 - t_1 - t_2 more than that platform did, so when that is positive cornering
#     both sides is no pure-strategy
#     equilibrium either. At t = 1.7 (difference 0.2) the one-side-cornered cases fail too, no pure-strategy
#     equilibrium exists. Expectation-driven tipping needs t_1 t_2 < alpha_1 alpha_2 (allocation at given fees
#     not unique). Computed at t = 1.7: the symmetric candidate earns -0.1 and a best deviation gains more than
#     0.01; and when the platforms take turns playing best responses for 60 rounds from three starts, the fees
#     keep cycling: in each of the last ten rounds some fee moves by more than 0.5. The same 60 rounds at t = 2.0
#     settle at the closed form (control).
# (b) Competitive bottleneck: merchants multihome (each decides about each platform with 2.1's demand),
#     cardholders single-home (model of Armstrong 2006 §5; closed form derived for this chapter).
#     p_1 = f_1 - alpha_2/2 + n_1/b_1 (2.1's monopoly formula with the platform's own cardholders) = 1.7,
#     n_1 = 0.5, both independent of t_2; p_2 = f_2 + t_2 - alpha_1 n_1 - alpha_1 alpha_2 b_1/2.
#     REGION WHERE THE CARDHOLDER SIDE IS SHARED: t_2 > b_1 ((alpha_1 + alpha_2)^2 + 4 alpha_1 alpha_2)/8 = 1.26,
#     with 0 < n_1 < 1. Two values: t_2 = 2.0 (cardholders 1.05) and t_2 = 1.5 (cardholders 0.55, below cost).
# (c) Merger at unchanged fees: B closes and every user moves to A, fees stay at the duopoly level of (a), so
#     only network size (each user now reaches the whole other side) and lost variety (the average mismatch
#     doubles) change; the merged firm's power to reprice is left out. dCS_i = alpha_i/2 - t_i/4 per member;
#     consumer surplus rises iff t_1 + t_2 < 2 (alpha_1 + alpha_2) (t < 3.6 here). Stand-alone value
#     v_1 = v_2 = 8 enters levels only. Two sets inside the shared region: network effects strong (t = 2.0) and
#     differentiation strong (t = 5.0).
# Usage: Rscript 05_twosided_duopoly.R (from any directory). About ten seconds.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("duopoly_fns.R")

## ---- parameters (cross-group gains, costs and merchant demand from 2.1) ------------------------------------
L <- readRDS("res_twosided.rds")
alpha <- c(L$params$alpha1, L$params$alpha2); f <- c(L$params$f1, L$params$f2)
a1 <- L$params$a1; b1 <- L$params$b1
v <- c(8, 8)
pars <- list(hs_base   = hs_par(alpha, f, c(2, 2)),
             hs_dif    = hs_par(alpha, f, c(5, 5)),
             cb_base   = cb_par(alpha, f, a1, b1, 2),
             cb_fierce = cb_par(alpha, f, a1, b1, 1.5))
par_tip <- hs_par(alpha, f, c(1.7, 1.7))

## ---- every equilibrium: closed form, numerical FOC solution, best-response iteration, global check --------
check_eq <- function(par) {
  model <- par$model
  cf <- if (model == "hs") hs_closed(par) else cb_closed(par)
  if (!cf$shared) stop("parameters outside the shared-market region: ", model)
  prof <- if (model == "hs") hs_profit else cb_profit
  foc <- foc_solve(model, c(cf$p + c(-0.2, 0.1), cf$p + c(0.1, -0.2)), par)
  grad_closed <- c(num_grad(function(y) prof(y, cf$p, par), cf$p), num_grad(function(y) prof(y, cf$p, par), cf$p))
  starts <- list(list(pA = f, pB = f),
                 list(pA = cf$p + 1, pB = cf$p + 1),
                 list(pA = cf$p + c(1, -1), pB = cf$p + c(-1, 1)),
                 list(pA = f - 1, pB = f + 3),
                 list(pA = cf$p + c(2, 2), pB = cf$p - c(2, 2)))
  its <- lapply(starts, function(s) br_iterate(model, s$pA, s$pB, par))
  limits <- t(vapply(its, function(z) c(z$pA, z$pB), numeric(4)))
  colnames(limits) <- c("pA1", "pA2", "pB1", "pB2")
  dev <- best_response(model, cf$p, par, n_grid = 201)
  eq_profit <- prof(cf$p, cf$p, par)
  list(model = model, par = par, closed = cf, foc = foc, grad_closed = grad_closed,
       br = list(starts = starts, limits = limits, rounds = vapply(its, `[[`, integer(1), "rounds"),
                 converged = vapply(its, `[[`, logical(1), "converged"),
                 last_change = vapply(its, `[[`, numeric(1), "last_change")),
       global = list(eq_profit = eq_profit, best_profit = dev$profit, best_p = dev$p, gain = dev$profit - eq_profit))
}
eq <- lapply(pars, check_eq)

## ---- (a) below the region: the symmetric candidate at t = 1.7 is not a best response -----------------------
cft <- hs_closed(par_tip)
H_tip <- num_hess(function(x) hs_profit(x, cft$p, par_tip), cft$p)
dev_tip <- best_response("hs", cft$p, par_tip, n_grid = 201)
tip <- list(par = par_tip, closed = cft, cand_profit = hs_profit(cft$p, cft$p, par_tip),
            hess = H_tip, hess_eig = eigen(H_tip, symmetric = TRUE)$values,
            dev_p = dev_tip$p, dev_n = hs_demand(dev_tip$p, cft$p, par_tip), dev_profit = dev_tip$profit)
tip$gain <- tip$dev_profit - tip$cand_profit

## ---- (a) alternating best responses: no rest point at t = 1.7, convergence at t = 2.0 (control) --------------
br_paths <- function(par, rounds = 60) {
  p <- hs_closed(par)$p; f <- par$f
  starts <- list(list(pA = f, pB = f), list(pA = p + 1, pB = p + 1), list(pA = p + c(1, -1), pB = p + c(-1, 1)))
  paths <- lapply(starts, function(s) br_path("hs", s$pA, s$pB, par, rounds))
  last <- seq(rounds - 9, rounds)
  list(par = par, rounds = rounds, starts = starts, paths = paths,
       change_last10 = vapply(paths, function(z) z[last, "change"], numeric(10)))      # rounds x starts
}
cycle <- list(tip = br_paths(par_tip), base = br_paths(pars$hs_base))

## ---- (c) merger at unchanged fees ----------------------------------------------------------------------------
merger <- function(par) {
  cf <- hs_closed(par); p <- cf$p; a <- par$alpha; t <- par$t
  cs_pre <- mg_cs(par, p, v, "pre", "closed"); cs_post <- mg_cs(par, p, v, "post", "closed")
  list(t = t, p = p, cs_pre = cs_pre, cs_post = cs_post,
       cs_pre_int = mg_cs(par, p, v, "pre", "integrate"), cs_post_int = mg_cs(par, p, v, "post", "integrate"),
       dcs = cs_post - cs_pre, dcs_total = sum(cs_post - cs_pre),
       cs_total_pre = sum(cs_pre), cs_total_post = sum(cs_post),
       min_util_pre = min(v + a / 2 - p - t / 2), min_util_post = min(v + a - p - t),
       income_pre = 2 * sum(0.5 * (p - par$f)), income_post = sum(1 * (p - par$f)))
}
mg <- list(net = merger(pars$hs_base), dif = merger(pars$hs_dif),
           t_cross = sum(alpha), t_shared = sum(alpha) / 2)

## ---- report ----------------------------------------------------------------------------------------------
f3 <- function(x) paste(sprintf("%.3f", x + 0), collapse = ", ")
cat("== Cadence duopoly (chapter 34, 2.3) ==\n")
cat(sprintf("alpha = (%s), f = (%s), merchant demand a1 = %.1f, b1 = %.1f\n", f3(alpha), f3(f), a1, b1))
for (nm in names(eq)) {
  e <- eq[[nm]]
  cat(sprintf("\n[%s] closed-form fees (%s); profit %.3f\n", nm, f3(e$closed$p), e$closed$profit))
  cat(sprintf("  FOC solve vs closed: max |diff| = %.2e (termcd %d); gradient at closed: max %.2e\n",
              max(abs(c(e$foc$pA, e$foc$pB) - c(e$closed$p, e$closed$p))), e$foc$termcd, max(abs(e$grad_closed))))
  cat(sprintf("  BR iteration, 5 starts: converged %s in %s rounds; max |limit - closed| = %.2e\n",
              paste(e$br$converged, collapse = "/"), paste(e$br$rounds, collapse = "/"),
              max(abs(sweep(e$br$limits, 2, c(e$closed$p, e$closed$p))))))
  cat(sprintf("  global best deviation gain against closed form: %.2e\n", e$global$gain))
}
cat(sprintf("\n[tip t = 1.7] candidate (%s), profit %.3f; Hessian eigenvalues (%s); best deviation (%s), shares (%s), profit %.4f, gain %.4f\n",
            f3(cft$p), tip$cand_profit, f3(tip$hess_eig), f3(tip$dev_p), f3(tip$dev_n), tip$dev_profit, tip$gain))
for (nm in names(cycle)) {
  z <- cycle[[nm]]
  cat(sprintf("[best-response path, t = %.1f] %d rounds, 3 starts; largest fee change per round over the last ten rounds: from %.2e to %.2e\n",
              z$par$t[1], z$rounds, min(z$change_last10), max(z$change_last10)))
}
cb <- eq$cb_base$closed
cat(sprintf("\n[bottleneck] bound t2 > %.3f; p1 = %.3f = Pigou fee %.3f + markup n1/b1 %.3f; cardholder discounts alpha1 n1 = %.3f, rival channel %.3f\n",
            cb$bound_t2, cb$p[1], cb$pigou_p1, cb$markup1, cb$disc_own, cb$disc_rival))
for (s in c("net", "dif")) {
  m <- mg[[s]]
  cat(sprintf("[merger %s, t = %.1f] fees (%s); CS pre (%s) -> post (%s); dCS (%s), total %.3f; integration check %.1e; min utility %.3f / %.3f; fee income %.3f -> %.3f\n",
              s, m$t[1], f3(m$p), f3(m$cs_pre), f3(m$cs_post), f3(m$dcs), m$dcs_total,
              max(abs(c(m$cs_pre_int - m$cs_pre, m$cs_post_int - m$cs_post))), m$min_util_pre, m$min_util_post,
              m$income_pre, m$income_post))
}

saveRDS(list(params = list(alpha = alpha, f = f, a1 = a1, b1 = b1, v = v),
             eq = eq, tip = tip, cycle = cycle, mg = mg),
        "res_duopoly.rds")
cat("Saved res_duopoly.rds\n")
