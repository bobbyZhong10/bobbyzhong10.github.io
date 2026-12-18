# ------------------------------------------------------------------
# 08_c0_extension.R -- the C0 extension of chapter 4 (block C0x; deterministic, no random numbers, no seed):
#   (a) monopsony: wage markdown (r - w) / w = 1 / E_Lw, the mirror of Theorem 1          (section 3.7)
#   (b) partial cartel: a price-leading cartel with a competitive fringe; internally and externally stable
#       cartel sizes in the sense of d'Aspremont et al. (1983)                             (section 4.5)
#   (c) naked exclusion: merchants' coordination failure, the payment that buys signatures, two equilibria
#                                                                                           (section 4.6)
#   (d) innovation incentives: Arrow's replacement effect; Gilbert-Newbery preemption       (section 4.10)
# Cirrus primitives throughout: inverse demand p = 12 - q, marginal cost 2, USD. Functions in c0x_fns.R.
# Directions and thresholds of the assertions: sdd_partI/task-43-evidence/thresholds.md (written before the
# first run); tests/test_c0x.R asserts them on res_c0x.rds.
# Reads nothing. Writes res_c0x.rds. Prints the display that section 6.1 of the text reproduces.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("c0x_fns.R")

P <- list(
  # ce_E_cited: labour supply elasticities reported by Dube, Jacobs, Naidu and Suri (2020): "around 0.1" (p. 33)
  # and the precision-weighted experimental average 0.14 (p. 34); used only as inputs to the constant-elasticity rule
  ms = list(r = 12, w0 = 2, slope = 1, min_wage = c(10, 12), ce_E = c(0.5, 1, 1.4, 2, 4), ce_E_cited = c(0.1, 0.14)),
  cartel = list(n = 8, a = 12, cost = 2, gam = 2),
  excl = list(a = 12, cost = 2, N = 10, cE = 1, Fent = 3.5, Fent2 = 4.5, Fent_m1 = 0.5, x_low = 1, x_high = 4),
  innov = list(a = 12, cost = 2, c1 = 1, grid = c(0, 0.5, 1, 1.5))
)

## ---- (a) monopsony ------------------------------------------------------------------------------------------
pm <- P$ms
lin <- ms_linear(pm$r, pm$w0, pm$slope)
opt <- ms_opt(pm$r, wfun = function(L) pm$w0 + pm$slope * L, dwfun = function(L) pm$slope + 0 * L,
              upper = (pm$r - pm$w0) / pm$slope)
mw <- lapply(pm$min_wage, function(wb) ms_min_wage(wb, pm$r, pm$w0, pm$slope))
# constant-elasticity supply L = A w^E: the wage solved numerically from the first-order condition of
# log[(r - w) w^E], i.e. -1 / (r - w) + E / w = 0, against the closed form r E / (1 + E)
w_num <- sapply(pm$ce_E, function(E) uniroot(function(w) -1 / (pm$r - w) + E / w, c(1e-9, pm$r - 1e-9), tol = 1e-14)$root)
ce <- data.frame(E = pm$ce_E, wage_share = ms_ce_wage(pm$r, pm$ce_E) / pm$r, wage_share_num = w_num / pm$r,
                 markdown = (pm$r - w_num) / w_num)
ce_cited <- data.frame(E = pm$ce_E_cited, wage_share = ms_ce_wage(pm$r, pm$ce_E_cited) / pm$r,
                       markdown = 1 / pm$ce_E_cited)
ms <- list(linear = lin, opt = opt, min_wage = mw, ce = ce, ce_cited = ce_cited)

## ---- (b) partial cartel -------------------------------------------------------------------------------------
pc <- P$cartel
st <- cartel_stability(pc$n, pc$a, pc$cost, pc$gam)
rows <- lapply(0:pc$n, function(k) cartel_k(k, pc$n, pc$a, pc$cost, pc$gam))
st$q_member <- sapply(rows, `[[`, "q_member"); st$q_fringe <- sapply(rows, `[[`, "q_fringe")
st$gain_stay <- c(NA, st$pi_member[-1] - st$pi_fringe[-(pc$n + 1)])            # D(k) = pi^C(k) - pi^F(k - 1)
stable_k <- st$k[st$stable]
cartel <- list(table = st[, c("k", "p", "Q", "pi_member", "pi_fringe", "internal", "external", "stable")],
               detail = st, stable_k = stable_k)

## ---- (c) naked exclusion ------------------------------------------------------------------------------------
pe <- P$excl
S <- excl_setup(pe$a, pe$cost, pe$N, pe$cE, pe$Fent)
S2 <- excl_setup(pe$a, pe$cost, pe$N, pe$cE, pe$Fent2)
S1 <- excl_setup(pe$a, pe$cost, pe$N, pe$cE, pe$Fent_m1)
excl <- list(setup = S, setup_F2 = S2, setup_m1 = S1,
             eq_low = excl_equilibria(pe$x_low, S), eq_high = excl_equilibria(pe$x_high, S),
             eq_m1 = excl_equilibria(pe$x_low, S1), eq_low_F2 = excl_equilibria(pe$x_low, S2),
             guarantee_n = S$N - S$m + 1, guarantee_cost = (S$N - S$m + 1) * S$delta,
             guarantee_n_F2 = S2$N - S2$m + 1, guarantee_cost_F2 = (S2$N - S2$m + 1) * S2$delta,
             chicago_buyer_loss = S$N * S$delta, dwl_monopoly = S$N * S$delta - S$profit_monopoly,
             cs_entry = S$N * S$cs_e, entrant_profit = S$N * S$entrant_profit_per_free - S$Fent,
             cs_exclusion = S$N * S$cs_m)
excl$welfare_entry <- excl$cs_entry + excl$entrant_profit
excl$welfare_exclusion <- excl$cs_exclusion + S$profit_monopoly
excl$welfare_loss <- excl$welfare_entry - excl$welfare_exclusion

## ---- (d) innovation -----------------------------------------------------------------------------------------
pv <- P$innov
innov <- list(arrow = arrow_values(pv$a, pv$cost, pv$c1),
              arrow_grid = lapply(pv$grid, function(c1) arrow_values(pv$a, pv$cost, c1)),
              gn = gn_values(pv$a, pv$cost, pv$c1),
              pm_old = (pv$a + pv$cost) / 2, pm_new = (pv$a + pv$c1) / 2,
              pi_m_old = monopoly_profit(pv$a, pv$cost), pi_m_new = monopoly_profit(pv$a, pv$c1),
              drastic_threshold = 2 * pv$cost - pv$a)

saveRDS(list(params = P, ms = ms, cartel = cartel, excl = excl, innov = innov), "res_c0x.rds")
cat("Saved res_c0x.rds\n\n")

## ---- display (section 6.1 reproduces these statements and their printed output) ----------------------------
ms <- ms_linear(r = 12, w0 = 2, slope = 1)                       # MRP 12 USD an hour, labour supply w = 2 + L
round(unlist(ms[c("L", "w", "markdown", "inv_elas", "dwl")]), 4)
st <- cartel_stability(n = 8, a = 12, cost = 2, gam = 2)         # 8 firms, each with cost 2q + q^2
print(round(st[st$k %in% c(0, 2, 3, 4, 8), c("k", "p", "pi_member", "pi_fringe")], 4), row.names = FALSE)
S <- excl_setup(a = 12, cost = 2, N = 10, cE = 1, Fent = 3.5)   # 10 merchants; entrant cost 1, entry cost 3.5
c(m = S$m, delta = S$delta, signers_eq = excl_equilibria(1, S)$j)
av <- arrow_values(a = 12, cost = 2, c1 = 1); gn <- gn_values(a = 12, cost = 2, c1 = 1)   # cost 2 -> 1
c(unlist(av[c("V_M", "V_C", "V_S")]), unlist(gn$cournot[c("wtp_incumbent", "wtp_entrant")]))
