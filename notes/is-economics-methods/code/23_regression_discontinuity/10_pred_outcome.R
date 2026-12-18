# ==================================================================================================
# 23_regression_discontinuity / 10_pred_outcome.R  --  continuity of a predicted outcome at 80 (Task 32)
#   Block R1c (aster_R1c.rds): the R1 world with two predetermined covariates, gmv_prev (log monthly GMV
#   in the year before the badge launched) and tenure (years on Aster).
#   (1) Prediction from covariates only: OLS of y on an intercept, gmv_prev and tenure, fitted on all
#       12,000 sellers (both sides, all scores; no score, no treatment indicator). RD (rdrobust defaults)
#       of the prediction at 80: estimate and robust 95% interval. The same with a 2-fold cross-fit
#       (folds from seed 213011), to show whether fitting on the same sample matters.
#   (2) Contrast, violation V3 (sorting on demand; report-only): gen_R1c_viol(seed 213001, sort = TRUE),
#       sellers with true score in [78, 80) and persistent demand a > 0.2 re-reviewed into (80, 81]; and
#       its twin with sort = FALSE (same sellers). Same procedure, plus the RD on y and rddensity at 80.
#   (3) Monte Carlo, R = 1000 (seeds 213200 + r, shared with 09: gen_R1c_viol and gen_R1 are different
#       generators, so the draws are different worlds): rejection rate of the predicted-outcome check
#       under the valid design and under V3 (paired: same draw, sorting on / off).
# Output: res_pred_outcome.rds.  Run from this directory:  Rscript 10_pred_outcome.R  (about 1 min)
# Seeds: 213001 (V3 sample and its twin; paired, G9), 213011 (cross-fit folds), 213201 to 214200 (MC).
# ==================================================================================================
suppressWarnings(suppressMessages({ library(rdrobust); library(rddensity); library(parallel) }))
source("added_fns.R")
c_cut <- 80
quiet <- function(expr) { out <- NULL; invisible(utils::capture.output(out <- suppressWarnings(expr))); out }

folds_for <- function(n) { set.seed(PRED_FOLD_SEED); sample(rep(1:2, length.out = n)) }
check_one <- function(B, density = FALSE) {
  Z <- cbind(gmv_prev = B$gmv_prev, tenure = B$tenure)
  pf <- predict_covs(B$y, Z); pcf <- predict_covs(B$y, Z, folds = folds_for(length(B$y)))
  out <- list(n = length(B$y), coef = pf$coef, r2 = pf$r2, rd = pred_rd(B$x, pf$yhat, c_cut),
              rd_cf = pred_rd(B$x, pcf$yhat, c_cut))
  out$diff_cf_minus_full <- out$rd_cf$est - out$rd$est
  if (density) {
    r <- rdrobust(B$y, B$x, c = c_cut); ci <- as.numeric(r$ci["Robust", ])
    out$y_rd <- list(est = r$coef["Conventional", 1], ci_lo = ci[1], ci_hi = ci[2], p_rob = r$pv["Robust", 1])
    out$density_p <- quiet(rddensity(X = B$x, c = c_cut))$test$p_jk
  }
  out
}

## ---- (1) the chapter's R1c sample ------------------------------------------------------------------------
C <- readRDS("aster_R1c.rds")
stopifnot(C$meta$cutoff == c_cut)
res <- list(cutoff = c_cut, covariates = c("gmv_prev", "tenure"), fold_seed = PRED_FOLD_SEED,
            main = check_one(C), truth = C$meta$jump)

## ---- (2) violation V3 and its twin -----------------------------------------------------------------------
V <- gen_R1c_viol(n = 12000, seed = V3_SEED, sort = TRUE)
Tw <- gen_R1c_viol(n = 12000, seed = V3_SEED, sort = FALSE)
res$v3 <- c(check_one(V, density = TRUE), list(share_moved = V$meta$share_moved, n_moved = sum(V$moved_true),
            seed = V3_SEED, lo = V3_LO, a_min = V3_A_MIN))
res$v3twin <- check_one(Tw, density = TRUE)

## ---- (3) Monte Carlo ------------------------------------------------------------------------------------
CORES <- max(1L, min(16L, parallel::detectCores() - 2L))
one_rep <- function(r) {
  tryCatch({
    s <- MC_SEED0 + r
    f <- function(B) {
      pr <- pred_rd(B$x, predict_covs(B$y, cbind(gmv_prev = B$gmv_prev, tenure = B$tenure))$yhat, c_cut)
      yr <- rdrobust(B$y, B$x, c = c_cut)
      c(pred_est = pr$est, pred_excl0 = pr$excl0, y_est = yr$coef["Conventional", 1])
    }
    rbind(valid = f(gen_R1c_viol(12000, s, sort = FALSE)), v3 = f(gen_R1c_viol(12000, s, sort = TRUE)))
  }, error = function(e) NULL)
}
t0 <- proc.time()[["elapsed"]]
reps <- mclapply(seq_len(MC_R), one_rep, mc.cores = CORES)
cat(sprintf("Monte Carlo: %d replications on %d cores in %.0f s\n", MC_R, CORES, proc.time()[["elapsed"]] - t0))
ok <- !vapply(reps, is.null, logical(1)); reps <- reps[ok]
agg <- function(sc) {
  M <- do.call(rbind, lapply(reps, function(m) m[sc, ]))
  rj <- mean(M[, "pred_excl0"])
  list(reject = rj, reject_mcse = sqrt(rj * (1 - rj) / nrow(M)), pred_mean = mean(M[, "pred_est"]),
       pred_sd = stats::sd(M[, "pred_est"]), y_mean = mean(M[, "y_est"]), y_bias = mean(M[, "y_est"]) - res$truth)
}
res$mc <- list(R = MC_R, seeds = MC_SEED0 + seq_len(MC_R), n_failed = sum(!ok), cores = CORES,
               valid = agg("valid"), v3 = agg("v3"))
saveRDS(res, "res_pred_outcome.rds")

## ---- print ---------------------------------------------------------------------------------------------
f3 <- function(v) sprintf("%.3f", v)
pr1 <- function(lab, o) cat(sprintf("%-8s pred RD %s [%s, %s] p %.3f | cross-fit %s [%s, %s] | R2 %.3f\n", lab, f3(o$rd$est),
  f3(o$rd$ci_lo), f3(o$rd$ci_hi), o$rd$p_rob, f3(o$rd_cf$est), f3(o$rd_cf$ci_lo), f3(o$rd_cf$ci_hi), o$r2))
pr1("R1c", res$main); pr1("V3", res$v3); pr1("V3 twin", res$v3twin)
cat(sprintf("V3: %d sellers moved (%.4f); RD on y %s [%s, %s]; density p %.4f | twin RD on y %s, density p %.3f\n",
  res$v3$n_moved, res$v3$share_moved, f3(res$v3$y_rd$est), f3(res$v3$y_rd$ci_lo), f3(res$v3$y_rd$ci_hi), res$v3$density_p,
  f3(res$v3twin$y_rd$est), res$v3twin$density_p))
for (sc in c("valid", "v3")) cat(sprintf("MC %-5s reject %.3f (mcse %.3f)  pred mean %.4f  y bias %.4f\n", sc,
  res$mc[[sc]]$reject, res$mc[[sc]]$reject_mcse, res$mc[[sc]]$pred_mean, res$mc[[sc]]$y_bias))
