# ==================================================================================================
# 23_regression_discontinuity / 09_placebo_cutoffs.R  --  placebo cutoffs on block R1 (Task 32)
#   (1) Selection: placebo_cutoffs(score, 80, h). The candidate points are quantiles of the running
#       variable; the drop rule uses h = r1_sharp_h of numbers.json (the old main estimate's MSE-optimal
#       bandwidth, which was estimated from the outcome). No placebo estimate is consulted, and this file
#       reads the outcome column only after the selection (G24; tests/test_added_fns.R checks the line order).
#   (2) rdrobust at each placebo cutoff on its own side of 80 (the true jump never enters a placebo fit):
#       every estimate with its robust bias-corrected 95% interval; how many exclude zero; how many would
#       by chance; any rejection raw and Holm-adjusted.
#   (3) Two constructed violations on the same stored sample, same cutoffs (report-only):
#       V1 5-point display bands, a 0.20 step at 50, 55, ..., 95 (incl. 80): placebo cutoffs can see it;
#       V2 a second programme from score 80 (+0.10 at 80 only): placebo cutoffs cannot see it.
#   (4) Monte Carlo, R = MC_R = 1000 fresh draws of the R1 world (gen_R1), the procedure as a whole in
#       each (own h at 80, own cutoffs): valid design, V1, V2 (paired: same draw, deterministic term
#       added). Also records the main local-linear estimate and the global poly-4 jump (plot block).
# Output: res_placebo_cutoffs.rds.  Run from this directory:  Rscript 09_placebo_cutoffs.R  (about 2 min)
# Seeds: 213200 + r for replication r = 1, ..., 1000 (213201 to 214200); the single-sample parts use the
#   stored aster_R1.rds (seed 101) and draw nothing.
# ==================================================================================================
suppressWarnings(suppressMessages({ library(rdrobust); library(parallel) }))
source("added_fns.R")
c_cut <- 80

## ---- (1) selection: running-variable quantiles, main bandwidth for the drop rule ------------------
h_sel <- jsonlite::read_json("numbers.json")$r1_sharp_h
R1 <- readRDS("aster_R1.rds")
x <- R1$dat$score
pcs <- placebo_cutoffs(x, c_cut, h_sel, k = PC_K)
stopifnot(length(pcs) == PC_M_EXPECTED)
# which quantile j/(k+1) of its side each kept point is (for the key names)
q_index <- vapply(pcs, function(p0) {
  side <- if (p0 < c_cut) x[x < c_cut] else x[x >= c_cut]
  match(p0, stats::quantile(side, seq_len(PC_K) / (PC_K + 1), names = FALSE, type = 7))
}, integer(1))
stopifnot(!anyNA(q_index))

## ---- (2) placebo estimates (the outcome is read from here on) ----------------------------------------
y <- R1$dat$y_sharp
summ <- function(tab) {
  m <- nrow(tab)
  list(m = m, n_excl0 = sum(tab$excl0), share_excl0 = mean(tab$excl0), expected_excl0 = ALPHA * m,
       p_any_indep = 1 - (1 - ALPHA)^m, any_raw = as.integer(any_reject(tab$p_rob, ALPHA, "none")),
       any_holm = as.integer(any_reject(tab$p_rob, ALPHA, "holm")), min_p = min(tab$p_rob),
       holm_min_p = min(stats::p.adjust(tab$p_rob, "holm")))
}
main_rd <- function(yy) {
  r <- rdrobust(yy, x, c = c_cut); ci <- as.numeric(r$ci["Robust", ])
  list(est = r$coef["Conventional", 1], ci_lo = ci[1], ci_hi = ci[2], p_rob = r$pv["Robust", 1], h = r$bws["h", "left"])
}
tab0 <- cbind(placebo_rd(x, y, c_cut, pcs), q_index = q_index)
res <- list(cutoff = c_cut, h_select = h_sel, k = PC_K, alpha = ALPHA,
            main = list(table = tab0, summary = summ(tab0)))

## ---- (3) constructed violations on the same sample and cutoffs ---------------------------------------
y1 <- y + band_steps(x, V1_DELTA); y2 <- y + colocated_step(x, V2_DELTA)
tab1 <- cbind(placebo_rd(x, y1, c_cut, pcs), q_index = q_index)
tab2 <- cbind(placebo_rd(x, y2, c_cut, pcs), q_index = q_index)
dist_edge <- function(p) vapply(p, function(v) min(abs(v - V1_EDGES)), numeric(1))
tab1$dist_edge <- dist_edge(tab1$cutoff)
truth <- R1$meta$tau_true
res$v1 <- list(delta = V1_DELTA, edges = V1_EDGES, target = truth + V1_DELTA, table = tab1, summary = summ(tab1),
               at80 = main_rd(y1))
res$v2 <- list(delta = V2_DELTA, target = truth + V2_DELTA, table = tab2, summary = summ(tab2), at80 = main_rd(y2))

## ---- (4) Monte Carlo ------------------------------------------------------------------------------------
CORES <- max(1L, min(16L, parallel::detectCores() - 2L))
one_rep <- function(r) {
  tryCatch({
    g <- gen_R1(n = 12000, seed = MC_SEED0 + r)
    v0 <- placebo_procedure(g$x, g$y, c_cut)
    v1 <- placebo_procedure(g$x, g$y + band_steps(g$x, V1_DELTA), c_cut)
    v2 <- placebo_procedure(g$x, g$y + colocated_step(g$x, V2_DELTA), c_cut)
    list(valid = v0, v1 = v1, v2 = v2, poly = poly_jump(g$x, g$y, c_cut, PLOT_POLY_P)$jump)
  }, error = function(e) NULL)
}
t0 <- proc.time()[["elapsed"]]
reps <- mclapply(seq_len(MC_R), one_rep, mc.cores = CORES)
cat(sprintf("Monte Carlo: %d replications on %d cores in %.0f s\n", MC_R, CORES, proc.time()[["elapsed"]] - t0))
ok <- !vapply(reps, is.null, logical(1))
reps <- reps[ok]
mcse <- function(p) sqrt(p * (1 - p) / length(reps))
mc_scen <- function(sc, target) {
  L <- lapply(reps, `[[`, sc)
  ar <- mean(vapply(L, `[[`, numeric(1), "any_raw")); ah <- mean(vapply(L, `[[`, numeric(1), "any_holm"))
  nex <- vapply(L, function(v) sum(v$excl0), numeric(1)); m <- vapply(L, `[[`, numeric(1), "m")
  me <- vapply(L, `[[`, numeric(1), "main_est")
  list(any_raw = ar, any_raw_mcse = mcse(ar), any_holm = ah, any_holm_mcse = mcse(ah),
       per_test = sum(nex) / sum(m), mean_n_excl0 = mean(nex), p_ge3 = mean(nex >= 3), p_ge3_mcse = mcse(mean(nex >= 3)),
       mean_m = mean(m), min_m = min(m), max_m = max(m),
       main_mean = mean(me), main_sd = stats::sd(me), main_bias = mean(me) - target,
       main_reject = mean(vapply(L, `[[`, numeric(1), "main_excl0")))
}
mc <- list(R = MC_R, seeds = MC_SEED0 + seq_len(MC_R), n_failed = sum(!ok), cores = CORES,
           valid = mc_scen("valid", truth), v1 = mc_scen("v1", truth + V1_DELTA), v2 = mc_scen("v2", truth + V2_DELTA))
# V1: rejection rate of single placebo cutoffs by distance to the nearest band edge
d1 <- unlist(lapply(reps, function(v) dist_edge(v$v1$cutoffs))); e1 <- unlist(lapply(reps, function(v) v$v1$excl0))
mc$v1$near_rate <- mean(e1[d1 < 0.5]); mc$v1$near_n <- sum(d1 < 0.5)
mc$v1$far_rate <- mean(e1[d1 >= 0.5]); mc$v1$far_n <- sum(d1 >= 0.5)
# plot block: global poly-4 jump and the local-linear estimate across the draws (valid design)
pj <- vapply(reps, `[[`, numeric(1), "poly"); le <- vapply(reps, function(v) v$valid$main_est, numeric(1))
mc$plot <- list(poly_mean = mean(pj), poly_sd = stats::sd(pj), poly_rmse = sqrt(mean((pj - truth)^2)),
                local_mean = mean(le), local_sd = stats::sd(le), local_rmse = sqrt(mean((le - truth)^2)),
                share_poly_farther = mean(abs(pj - truth) > abs(le - truth)), truth = truth)
res$mc <- mc
saveRDS(res, "res_placebo_cutoffs.rds")

## ---- print ---------------------------------------------------------------------------------------------
f3 <- function(v) sprintf("%.3f", v)
cat(sprintf("placebo cutoffs (h = %.4f, m = %d):\n", h_sel, nrow(tab0)))
for (i in seq_len(nrow(tab0))) with(tab0[i, ], cat(sprintf("  %7.3f %-5s est %7.3f  robust CI [%7.3f, %7.3f]  p %.3f%s\n",
  cutoff, side, est, ci_lo, ci_hi, p_rob, if (excl0 == 1L) "  EXCLUDES 0" else "")))
s0 <- res$main$summary
cat(sprintf("excluding 0: %d of %d (expected by chance %.2f); Holm any rejection %d\n", s0$n_excl0, s0$m, s0$expected_excl0, s0$any_holm))
for (v in c("v1", "v2")) cat(sprintf("%s: excluding 0 %d of %d, Holm any %d; RD at 80 %s [%s, %s] (target %s)\n", v,
  res[[v]]$summary$n_excl0, res[[v]]$summary$m, res[[v]]$summary$any_holm, f3(res[[v]]$at80$est), f3(res[[v]]$at80$ci_lo),
  f3(res[[v]]$at80$ci_hi), f3(res[[v]]$target)))
for (sc in c("valid", "v1", "v2")) cat(sprintf("MC %-5s any raw %.3f  Holm %.3f  per test %.3f  P(>=3) %.3f  main mean %.3f\n", sc,
  mc[[sc]]$any_raw, mc[[sc]]$any_holm, mc[[sc]]$per_test, mc[[sc]]$p_ge3, mc[[sc]]$main_mean))
cat(sprintf("MC v1 per cutoff: near an edge %.3f (n %d), far %.3f (n %d)\n", mc$v1$near_rate, mc$v1$near_n, mc$v1$far_rate, mc$v1$far_n))
cat(sprintf("MC plot: poly-4 mean %.3f sd %.3f rmse %.3f | local mean %.3f sd %.3f rmse %.3f\n", mc$plot$poly_mean, mc$plot$poly_sd,
  mc$plot$poly_rmse, mc$plot$local_mean, mc$plot$local_sd, mc$plot$local_rmse))
