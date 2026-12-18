# ------------------------------------------------------------------
# 06_contribution_contests.R -- chapter 6, block N4 of the Linnet case: voluntary contribution
# and group size; contests and the number of entrants.
#
# Usage (from the chapter code directory):  Rscript 06_contribution_contests.R
# Writes res_n4.rds. Deterministic: closed forms of network_fns.R (header: models and regions of validity), checked
# against numerical best responses and numerical integration in tests/test_fns.R. No random numbers, so the
# block's reserved seed 3704 is not used.
#
# (a) Group size and voluntary contribution (Theorem 8 and the warm-glow model card in 4.3). n Linnet members with
#     10 hours a week each split them between private time x and contributions g to a shared wiki; utility
#     a ln x + (1 - a) ln G (+ glow ln g with warm glow), a = 0.8, glow = 0.05; n = 1, 2, 5, 10, 20, 50, 100, 1,000.
#     Reported: per-capita and total contributions under pure altruism and with warm glow, the Samuelson total
#     (1 - a) n w, and the limits as n grows.
# (b) Contests and the number of entrants (model card in 4.4). A Linnet design contest: prize 1,000 USD to the best
#     entry; quality = effort + Gumbel noise with scale s; effort cost e^2 / 2 (cost 1). High uncertainty s = 20
#     (kappa = V/(s^2 cost) = 2.5) and low uncertainty s = 10 (kappa = 10); n = 1, ..., 50. Reported: per-capita and
#     total effort, expected best quality, entrants' expected payoff; the threshold kappa_bar below which the
#     expected best entry improves with every added entrant, and, in the low-uncertainty setting, where the
#     expected best entry has its local maximum and minimum and from which n it exceeds the local maximum again.
# Parameters are the executor's choices, illustrative; none is a published estimate.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("network_fns.R")

## ---- (a) group size and voluntary contribution ----------------------------------------------------------------
PG <- list(w = 10, a = 0.8, glow = 0.05, n = c(1, 2, 5, 10, 20, 50, 100, 1000))
pg <- do.call(rbind, lapply(PG$n, function(n) {
  pu <- warm_glow_eq(n, PG$w, PG$a, 0); gl <- warm_glow_eq(n, PG$w, PG$a, PG$glow)
  data.frame(n = n, g_pure = pu$g, G_pure = pu$G, g_glow = gl$g, G_glow = gl$G,
             G_samuelson = pg_samuelson(rep(PG$w, n), PG$a), nash_over_samuelson = pu$G / pg_samuelson(rep(PG$w, n), PG$a))
}))
limits <- list(G_pure = PG$w * (1 - PG$a) / PG$a, g_glow = PG$glow * PG$w / (PG$a + PG$glow), g_samuelson = (1 - PG$a) * PG$w)

## ---- (b) contests and the number of entrants -----------------------------------------------------------------
CT <- list(V = 1000, cost = 1, s_high = 20, s_low = 10, n = 1:50)
kb <- contest_kappa_bar()
setting <- function(s) {
  tab <- contest_entry(CT$n, CT$V, s, CT$cost)
  d <- diff(tab$best)
  out <- list(s = s, kappa = tab$kappa[1], table = tab)
  if (any(d < 0)) {
    out$n_local_max <- which(d < 0)[1]                                  # best(n) > best(n + 1) first here
    out$n_local_min <- out$n_local_max + which(d[-(1:out$n_local_max)] > 0)[1]
    out$n_recover <- which(tab$n > out$n_local_min & tab$best > tab$best[out$n_local_max])[1]
  }
  out
}
contest <- list(high_noise = setting(CT$s_high), low_noise = setting(CT$s_low), kappa_bar = kb$kappa_bar,
                kappa_bar_n = kb$n_at, kappa_soc = 6 * sqrt(3), thresholds = kb$thresholds[1:10])

saveRDS(list(params = list(pg = PG, contest = CT), pg = pg, limits = limits, contest = contest), "res_n4.rds")
cat("06_contribution_contests.R: res_n4.rds written\n")
print(pg, digits = 4, row.names = FALSE)
cat(sprintf("  kappa_bar %.4f at n = %d; low noise: local max n = %d, local min n = %d, back above at n = %d\n",
            kb$kappa_bar, kb$n_at, contest$low_noise$n_local_max, contest$low_noise$n_local_min, contest$low_noise$n_recover))
