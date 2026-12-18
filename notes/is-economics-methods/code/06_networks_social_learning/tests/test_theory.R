# ------------------------------------------------------------------
# tests/test_theory.R -- chapter 6, Task 26: the conclusions of blocks N0 (01_theory.R),
# N3 (05_cascades_reviews.R) and N4 (06_contribution_contests.R), read from res_n0.rds, res_n3.rds, res_n4.rds,
# and the number registry collect_numbers37().
#
# Every direction and threshold below was fixed before the first registered run, from the model, and is written
# with its derivation in task-26-evidence/thresholds.md (rule K1.1). Where a stored number is compared with a
# formula, the formula is evaluated here from the stored parameters, not read from the same file.
# ------------------------------------------------------------------
source("network_fns.R")
n0 <- readRDS("res_n0.rds"); n3 <- readRDS("res_n3.rds"); n4 <- readRDS("res_n4.rds")

## ---- N0: hand block ---------------------------------------------------------------------------------------------
P <- n0$params; nw <- n0$network
stopifnot(nw$key_player != nw$max_degree, sum(nw$intercentrality == max(nw$intercentrality)) == 1,
          sum(nw$degree == max(nw$degree)) == 1)                                       # T1: the two differ
stopifnot(max(abs(nw$x / bonacich_c(P$network$G, P$network$comp / P$network$cost) - P$network$a / P$network$cost)) < 1e-10)
drop_ex <- vapply(seq_len(nrow(P$network$G)), function(i) nw$total -
  lq_equilibrium(P$network$G[-i, -i], P$network$a, P$network$cost, P$network$comp)$total, 0)
stopifnot(max(abs(drop_ex - nw$drop)) < 1e-12, max(abs(nw$drop - P$network$a / P$network$cost * nw$intercentrality)) < 1e-8)
stopifnot(nw$decay * nw$rho < 1)
cs <- n0$cascade
stopifnot(abs(cs$pair_up + cs$pair_down + cs$pair_none - 1) < 1e-12, cs$limit_wrong < cs$limit_correct,
          abs(cs$limit_wrong - cs$pair_down / (1 - cs$pair_none)) < 1e-12)
p7 <- P$cascade$prec
stopifnot(abs(cs$pair_up - p7 * (1 + p7) / 2) < 1e-12, abs(cs$pair_none - p7 * (1 - p7)) < 1e-12)   # coin rule
stopifnot(n0$bass$interior == 1, n0$bass$t_peak > 0, n0$bass$F_peak > 0, n0$bass$F_peak < 0.5)
pg <- n0$pg
stopifnot(pg$equal$G < pg$G_samuelson, pg$unequal$G < pg$G_samuelson, pg$poor$G < pg$G_samuelson,
          abs(pg$equal$G - pg$unequal$G) < 1e-10, all(pg$unequal$contributor == 1),        # neutrality
          pg$poor$contributor[2] == 0, pg$poor$G > pg$equal$G)
tl <- n0$tullock
stopifnot(identical(tl$n, c(2, 5, 10)), all(diff(tl$total) > 0), all(diff(tl$x) < 0),
          max(abs(tl$dissipation - (tl$n - 1) / tl$n)) < 1e-12, all(tl$payoff > 0))
cm <- n0$commons
stopifnot(cm$X_nash > cm$X_opt, cm$tax_pigou > 0, abs(cm$X_taxed - cm$X_opt) < 1e-10, cm$welfare_nash < cm$welfare_opt)
stopifnot(n0$career$set2$e[1] < n0$career$set1$e[1])                                   # noisier output, less effort
stopifnot(n0$reputation$set2$premium < n0$reputation$set1$premium,                      # more patient, smaller premium
          P$reputation$set2[["delta"]] > P$reputation$set1[["delta"]])
tn <- n0$tournament
stopifnot(tn$set2$e > tn$set1$e, P$tournament$set2[["dW"]] > P$tournament$set1[["dW"]],
          tn$set1$soc_sufficient == 1, tn$set2$soc_sufficient == 1)

## ---- N3: cascades and reviews ----------------------------------------------------------------------------------
ct <- n3$cascade
stopifnot(all(ct$reps >= 2000), all(diff(ct$closed_wrong) < 0), all(ct$mcse_wrong > 0),
          all(abs(ct$sim_wrong - ct$closed_wrong) <= 3 * ct$mcse_wrong),
          max(abs(ct$closed_correct + ct$closed_wrong + ct$closed_none - 1)) < 1e-12)
for (k in seq_len(nrow(ct))) {
  cf <- cascade_probs(ct$prec[k], n3$n_agents)
  stopifnot(abs(cf[["wrong"]] - ct$closed_wrong[k]) < 1e-15)
}
rv <- n3$reviews$table
stopifnot(all(rv$reps >= 2000), all(rv$min_posts >= n3$reviews$k), all(abs(rv$sim_mean - rv$closed_mean) <= 3 * rv$mcse_mean),
          all(rv$bias > 0), all(diff(rv$bias) < 0), all(diff(rv$Q) > 0),
          all(rv$k_sel > rv$k_nosel), all(abs(rv$var_ratio_sim / rv$var_ratio_closed - 1) < 0.10))

## ---- N4: voluntary contribution and contests -------------------------------------------------------------------
pt <- n4$pg
stopifnot(all(diff(pt$n) > 0), all(diff(pt$g_pure) < 0), tail(pt$g_pure, 1) / pt$g_pure[1] < 0.01,
          all(diff(pt$G_pure) > 0), all(pt$G_pure < n4$limits$G_pure), all(pt$g_glow > n4$limits$g_glow),
          n4$limits$g_glow > 0, all(pt$g_glow > pt$g_pure), all(diff(pt$g_glow) < 0))
kb <- n4$contest$kappa_bar
for (st in c("high_noise", "low_noise")) {
  ce <- n4$contest[[st]]$table; kp <- n4$contest[[st]]$kappa
  stopifnot(ce$effort[1] == 0, all(diff(ce$effort[ce$n >= 2]) < 0), all(ce$payoff > 0), kp < 6 * sqrt(3))
}
stopifnot(n4$contest$high_noise$kappa < kb, all(diff(n4$contest$high_noise$table$best) > 0),
          n4$contest$low_noise$kappa > kb, any(diff(n4$contest$low_noise$table$best) < 0))
lo <- n4$contest$low_noise
stopifnot(lo$n_local_max < lo$n_local_min, lo$table$best[lo$n_local_max] > lo$table$best[lo$n_local_max + 1],
          lo$table$best[lo$n_local_min] < lo$table$best[lo$n_local_min + 1],
          lo$table$best[lo$n_local_min] < lo$table$best[lo$n_local_min - 1])

## ---- registry ----------------------------------------------------------------------------------------------------
source("numbers_def.R"); nums <- collect_numbers37()
mine <- grepl("^n[034]_", names(nums))                      # Task 27 appends dgp_, n1_, n2_ keys to the same function
stopifnot(sum(mine) >= 60, all(vapply(nums, function(z) is.numeric(z) && length(z) == 1 && is.finite(z), TRUE)),
          !anyDuplicated(names(nums)))
