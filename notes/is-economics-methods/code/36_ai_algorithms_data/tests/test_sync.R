# ------------------------------------------------------------------
# tests/test_sync.R -- the synchronous-update control (06_algo_sync.R -> res34_sync.rds) against the old
# asynchronous block (02_algo_collusion.R -> res26_collusion.rds, not rerun here).
# Run from the chapter code directory (tests/run_tests.R does this). The threshold of assertion (c) was written
# in the task's thresholds.md before the first run.
# ------------------------------------------------------------------
s <- readRDS("res34_sync.rds")
old <- readRDS("res26_collusion.rds")

## ---- the brief's assertion (c): synchronous updating lowers the mean collusion index, to at most half ----
stopifnot(mean(s$sync$delta) < old$Delta_mean,
          mean(s$sync$delta) <= 0.5 * old$Delta_mean)

## ---- nothing else differs from 02_algo_collusion.R ----
stopifnot(identical(s$pNash, old$pNash), identical(s$pMon, old$pMon), identical(s$grid, old$grid),
          identical(s$params, old$params), identical(s$Tmax, old$Tmax), identical(s$m, old$m),
          identical(s$seeds, 1:6))
# 06 reran the six asynchronous sessions with the shared session function: they reproduce the old block exactly
stopifnot(identical(s$async_rerun$pbar, old$pbars))

## ---- per-session results and summaries ----
stopifnot(length(s$sync$pbar) == 6, all(is.finite(s$sync$pbar)),
          all(s$sync$pbar >= min(s$grid)), all(s$sync$pbar <= max(s$grid)),
          isTRUE(all.equal(s$sync$delta, (s$sync$pbar - old$pNash) / (old$pMon - old$pNash), tolerance = 1e-15)))
stopifnot(abs(s$delta_mean_sync - mean(s$sync$delta)) < 1e-15,
          s$delta_min_sync == min(s$sync$delta), s$delta_max_sync == max(s$sync$delta),
          abs(s$delta_mcse_sync - sd(s$sync$delta) / sqrt(6)) < 1e-15,
          max(abs(s$diff - (s$sync$delta - old$Delta_vec))) < 1e-15,
          s$n_sync_below_async == sum(s$sync$delta < old$Delta_vec),
          s$n_supra_sync == sum(s$sync$delta > 0.1))
# tail counts: 50,000 steps per session (t > 0.95 Tmax), and they reproduce each session's mean price
for (v in c("sync", "async_rerun")) for (k in 1:6) {
  cnt <- s[[v]]$tail_cnt[[k]]
  stopifnot(sum(cnt) == 0.05 * old$Tmax,
            abs(sum(cnt * outer(s$grid, s$grid, "+") / 2) / sum(cnt) - s[[v]]$pbar[k]) < 1e-9)
}

## ---- collusion index on profits, recomputed from the tail counts and the logit profits ----
prof1 <- function(p, r) (p - 1) * exp((2 - p) / 0.25) / (exp((2 - p) / 0.25) + exp((2 - r) / 0.25) + 1)
stopifnot(abs(s$pi_nash - prof1(s$pNash, s$pNash)) < 1e-12, abs(s$pi_mon - prof1(s$pMon, s$pMon)) < 1e-12,
          s$pi_mon > s$pi_nash)
for (v in c("sync", "async_rerun")) for (k in 1:6) {
  cnt <- s[[v]]$tail_cnt[[k]]
  own <- outer(s$grid, s$grid, prof1)                                        # firm 1: own price in rows
  pibar <- sum(cnt * (own + t(own)) / 2) / sum(cnt)
  stopifnot(abs(s[[v]]$pibar[k] - pibar) < 1e-12,
            abs(s[[v]]$delta_profit[k] - (pibar - s$pi_nash) / (s$pi_mon - s$pi_nash)) < 1e-10)
}

## ---- one-shot benchmark on the grid (descriptive; added after the first formal run) ----
source("added_fns.R"); env <- ql_env()
for (j in s$grid_ne) stopifnot(which.max(env$PI[, j]) == j)                  # j is a static best response to j
stopifnot(all(sapply(setdiff(1:11, s$grid_ne), function(j) which.max(env$PI[, j]) != j)),
          identical(s$grid_ne_price_hi, env$grid[max(s$grid_ne)]))
