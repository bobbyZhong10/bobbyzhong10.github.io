# ------------------------------------------------------------------
# tests/test_c0x.R -- conclusions of the C0 extension (08_c0_extension.R -> res_c0x.rds). Directions and
# thresholds were fixed before the first run (sdd_partI/task-43-evidence/thresholds.md). The stored results are
# recomputed from the functions on the stored parameters, then the conclusions are asserted.
# Run from the chapter code directory (tests/run_tests.R does this).
# ------------------------------------------------------------------
source("c0x_fns.R")
x <- readRDS("res_c0x.rds"); P <- x$params

## ---- the stored results are what the functions give on the stored parameters ---------------------------------
stopifnot(isTRUE(all.equal(x$ms$linear, ms_linear(P$ms$r, P$ms$w0, P$ms$slope), tolerance = 1e-12)),
          isTRUE(all.equal(x$cartel$table, cartel_stability(P$cartel$n, P$cartel$a, P$cartel$cost, P$cartel$gam),
                           tolerance = 1e-12)),
          isTRUE(all.equal(x$innov$gn, gn_values(P$innov$a, P$innov$cost, P$innov$c1), tolerance = 1e-12)))

## ---- (a) monopsony: wage below MRP, markdown = 1 / E_Lw, employment below competitive --------------------------
ms <- x$ms$opt
stopifnot(ms$w < P$ms$r, abs((P$ms$r - ms$w) / ms$w - 1 / ms$elas) < 1e-10, ms$L < x$ms$linear$L_comp)
# a binding minimum wage raises employment and lowers DWL
for (mw in x$ms$min_wage) stopifnot(mw$L > ms$L, mw$dwl < x$ms$linear$dwl)
# constant elasticity: wage share E / (1 + E), markdown decreasing in E
ce <- x$ms$ce
stopifnot(all(abs(ce$wage_share_num - ce$E / (1 + ce$E)) < 1e-8), all(diff(ce$markdown) < 0))

## ---- (b) partial cartel: stable size exists, +-1 not stable, fringe free-rides --------------------------------
st <- x$cartel$table; n <- P$cartel$n
ks <- st$k[st$stable & st$k >= 1]
stopifnot(length(ks) >= 1L)
for (k in ks) {
  r <- st[st$k == k, ]
  stopifnot(r$pi_member >= st$pi_fringe[st$k == k - 1])                                   # internal
  if (k < n) stopifnot(r$pi_fringe >= st$pi_member[st$k == k + 1])                        # external
  for (kk in c(k - 1, k + 1)) if (kk >= 1 && kk <= n) stopifnot(!st$stable[st$k == kk])
  if (k < n) stopifnot(r$pi_fringe > r$pi_member)                                         # free riding
}
# example facts: price rises with cartel size; the stable cartel's price is below the full cartel's
stopifnot(all(diff(st$p) > 0), all(st$p[st$k %in% ks] < st$p[st$k == n] | ks == n))

## ---- (c) naked exclusion: two equilibria below Delta, one above; Chicago ---------------------------------------
ex <- x$excl
stopifnot(setequal(ex$eq_low$j, c(0, P$excl$N)), length(ex$eq_low$j) == 2L,                # x = 1: all sign, none sign
          identical(as.numeric(ex$eq_high$j), as.numeric(P$excl$N)),                         # x = 4 > Delta: all sign
          !(P$excl$N %in% ex$eq_m1$j))                                                       # m = 1: no coordination failure
stopifnot(P$excl$N * ex$setup$delta > ex$setup$profit_monopoly,                              # Chicago
          ex$guarantee_cost > ex$setup$profit_monopoly,                                      # F = 3.5 (m = 4)
          ex$guarantee_cost_F2 < ex$setup$profit_monopoly,                                   # F = 4.5 (m = 5)
          ex$welfare_loss > 0)

## ---- (d) innovation: Arrow ordering; Gilbert-Newbery preemption --------------------------------------------------
iv <- x$innov
stopifnot(iv$arrow$drastic == 0, iv$arrow$V_S > iv$arrow$V_C, iv$arrow$V_C > iv$arrow$V_M)
for (g in iv$arrow_grid) stopifnot(g$V_S > g$V_C, g$V_C > g$V_M)
stopifnot(iv$gn$cournot$wtp_incumbent > iv$gn$cournot$wtp_entrant,
          iv$gn$cournot$pi_monopoly_new > iv$gn$cournot$pi_incumbent + iv$gn$cournot$pi_entrant,
          iv$gn$bertrand$wtp_incumbent > iv$gn$bertrand$wtp_entrant)
