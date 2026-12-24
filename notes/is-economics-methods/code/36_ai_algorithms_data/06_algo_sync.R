# ------------------------------------------------------------------
# 06_algo_sync.R -- the synchronous-update control for the Q-learning pricing block of section 6.2 (Task 54).
#
# Everything is the environment of 02_algo_collusion.R: logit demand (a = 2, a0 = 0, mu = 0.25, cost 1), its
# Bertrand-Nash and monopoly prices, 11 prices on the same grid, learning rate 0.125, discount 0.95,
# exploration exp(-6e-6 t), 1,000,000 steps, Q tables started at mean(PI)/(1 - delta), the mean price over the
# last 5% of steps, Delta = (pbar - pNash)/(pMon - pNash), session seeds 1 to 6. ql_env() (added_fns.R) builds
# it with 02's own lines and this script stops unless it is identical to the one stored in res26_collusion.rds.
#
# The one change (update = "sync" in ql_session): at each step each firm updates every own price p' in the
# current state, with the profit p' would have earned against the rival's actual price and the value of the
# state (p', rival's price) it would have led to; 02 (update = "async") updates only the price charged.
# Direction expected from Asker, Fershtman and Pakes (2024): synchronous updating prices lower.
#
# Seeds (paired variant, as in ruling P18 of the October plan): the six sessions use the session seeds 1 to 6
# of 02_algo_collusion.R, so each synchronous session is paired with the asynchronous session of the same seed.
# Reason: the two rules then draw the same random numbers (exploration uses runif and sample only, and the
# update draws none), so each pair shares its starting state and its exploration moves, and the difference
# within a pair comes from the update rule. The pairs are correlated by construction; they are six paired
# comparisons, not twelve independent sessions. No new seed is used. (02's top-level set.seed(22) feeds no
# draw: every draw happens inside a session after set.seed(seed).)
#
# The six asynchronous sessions are rerun here with the same session function and must reproduce the stored
# mean prices of res26_collusion.rds exactly (environment check); res26_collusion.rds is only read.
#
# Delta is also computed on profits, the measure of Calvano et al. (2020): delta_profit =
# (pibar - piNash)/(piMon - piNash), where pibar is the average profit of the two firms over the same last 5% of
# steps (from the table of price pairs charged in those steps) and piNash, piMon are the profits per firm at the
# Bertrand-Nash and monopoly prices.
# Writes res34_sync.rds. About one and a half minutes (12 sessions of 1,000,000 steps).
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("added_fns.R")

env <- ql_env()
old <- readRDS("res26_collusion.rds")
stopifnot(identical(env$pNash, old$pNash), identical(env$pMon, old$pMon), identical(env$grid, old$grid),
          identical(env$m, old$m), identical(env$Tmax, old$Tmax), identical(env$params, old$params))

# one-shot benchmark on the price grid: the symmetric pairs at which each price is a static best response to itself
br_idx <- apply(env$PI, 2, which.max)          # row (own price) maximising profit against each rival price (column)
grid_ne <- which(br_idx == seq_len(env$m))

# profit benchmarks per firm, and the average profit of the two firms at each price pair of the grid
pi_nash <- env$prof(c(env$pNash, env$pNash))[1]
pi_mon <- env$prof(c(env$pMon, env$pMon))[1]
pi_pair <- (env$PI + t(env$PI)) / 2

seeds <- 1:6
run_all <- function(update) {
  res <- lapply(seeds, function(s) ql_session(env, s, update = update))
  pbar <- vapply(res, `[[`, numeric(1), "pbar")
  pibar <- vapply(res, function(r) sum(r$tail_cnt * pi_pair) / sum(r$tail_cnt), numeric(1))
  list(pbar = pbar, delta = (pbar - env$pNash) / (env$pMon - env$pNash),
       pibar = pibar, delta_profit = (pibar - pi_nash) / (pi_mon - pi_nash),
       tail_sd = vapply(res, `[[`, numeric(1), "tail_sd"),
       mode_share = vapply(res, `[[`, numeric(1), "mode_share"),
       tail_cnt = lapply(res, `[[`, "tail_cnt"))
}
async_rerun <- run_all("async")
if (!identical(async_rerun$pbar, old$pbars))
  stop("the asynchronous rerun does not reproduce res26_collusion.rds: the environment differs")
sync <- run_all("sync")

d <- sync$delta
pair_diff <- d - old$Delta_vec
out <- list(
  seeds = seeds, Tmax = env$Tmax, m = env$m, pNash = env$pNash, pMon = env$pMon, grid = env$grid,
  params = env$params, tail_share = 0.05, pi_nash = pi_nash, pi_mon = pi_mon,
  eps_tail_start = exp(-env$beta * 0.95 * env$Tmax), eps_end = exp(-env$beta * env$Tmax),
  sync = sync, async_rerun = async_rerun,
  delta_mean_sync = mean(d), delta_min_sync = min(d), delta_max_sync = max(d),
  delta_q025_sync = unname(quantile(d, 0.025)), delta_q975_sync = unname(quantile(d, 0.975)),
  delta_sd_sync = sd(d), delta_mcse_sync = sd(d) / sqrt(length(d)),
  delta_mcse_async = sd(old$Delta_vec) / sqrt(length(old$Delta_vec)),
  diff = pair_diff, diff_mean = mean(pair_diff), diff_mcse = sd(pair_diff) / sqrt(length(pair_diff)),
  diff_min = min(pair_diff), diff_max = max(pair_diff),
  n_sync_below_async = sum(d < old$Delta_vec), n_supra_sync = sum(d > 0.1),
  n_below_nash_sync = sum(d < 0),
  bound = 0.5 * old$Delta_mean,
  grid_ne = grid_ne, grid_ne_price_hi = env$grid[max(grid_ne)],
  grid_ne_delta_hi = (env$grid[max(grid_ne)] - env$pNash) / (env$pMon - env$pNash))

cat("== Q-learning pricing: synchronous vs asynchronous updating (same environment, seeds 1 to 6) ==\n")
cat(sprintf("Bertrand-Nash price = %.3f, monopoly price = %.3f, %d prices, %d steps\n",
            env$pNash, env$pMon, env$m, env$Tmax))
cat(sprintf("Async rerun reproduces res26_collusion.rds: mean prices over the last 5%% of steps %s\n",
            paste(sprintf("%.3f", async_rerun$pbar), collapse = ", ")))
cat(sprintf("Sync mean prices over the last 5%% of steps = %s\n", paste(sprintf("%.3f", sync$pbar), collapse = ", ")))
cat(sprintf("Sync collusion index per session = %s\n", paste(sprintf("%.3f", d), collapse = ", ")))
cat(sprintf("Async collusion index per session = %s\n", paste(sprintf("%.3f", old$Delta_vec), collapse = ", ")))
cat(sprintf("Mean Delta: sync %.3f (range %.3f to %.3f, MCSE %.3f); async %.3f (MCSE %.3f); bound %.3f\n",
            out$delta_mean_sync, out$delta_min_sync, out$delta_max_sync, out$delta_mcse_sync,
            old$Delta_mean, out$delta_mcse_async, out$bound))
cat(sprintf("Profit benchmarks per firm: Bertrand-Nash %.4f, monopoly %.4f\n", pi_nash, pi_mon))
cat(sprintf("Collusion index on profits: async %s, mean %.3f; sync %s, mean %.3f\n",
            paste(sprintf("%.3f", async_rerun$delta_profit), collapse = ", "), mean(async_rerun$delta_profit),
            paste(sprintf("%.3f", sync$delta_profit), collapse = ", "), mean(sync$delta_profit)))
cat(sprintf("Paired difference sync - async: mean %.3f (MCSE %.3f), range %.3f to %.3f; sync lower in %d of 6\n",
            out$diff_mean, out$diff_mcse, out$diff_min, out$diff_max, out$n_sync_below_async))
cat(sprintf("One-shot symmetric equilibria on the grid: prices %s (Delta %s)\n",
            paste(sprintf("%.3f", env$grid[grid_ne]), collapse = ", "),
            paste(sprintf("%.3f", (env$grid[grid_ne] - env$pNash) / (env$pMon - env$pNash)), collapse = ", ")))
cat(sprintf("Supra-competitive sync sessions (Delta > 0.1): %d of 6; below Nash (Delta < 0): %d of 6\n",
            out$n_supra_sync, out$n_below_nash_sync))
cat(sprintf("Tail sd of the average price: sync %s; async %s\n",
            paste(sprintf("%.4f", sync$tail_sd), collapse = ", "),
            paste(sprintf("%.4f", async_rerun$tail_sd), collapse = ", ")))
cat(sprintf("Tail share of the modal price pair: sync %s; async %s\n",
            paste(sprintf("%.3f", sync$mode_share), collapse = ", "),
            paste(sprintf("%.3f", async_rerun$mode_share), collapse = ", ")))

saveRDS(out, "res34_sync.rds")
cat("Saved res34_sync.rds\n")
