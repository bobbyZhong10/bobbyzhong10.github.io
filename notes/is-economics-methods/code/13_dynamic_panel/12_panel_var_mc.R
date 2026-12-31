# ------------------------------------------------------------------
# 12_panel_var_mc.R -- Monte Carlo of block D6 (worlds and parameters of 11_panel_var.R, read from res_d6.rds).
#   Part A, one run per world (seeds mc_main 1181, mc_null 1182, mc_driver 1183), R_mc = 40,000 samples each: the VAR(1) by
#     the within estimator, by one-step GMM with r = 42 instruments per equation and with the collapsed set (r = 6). Stored:
#     means and SDs of the four coefficients, mean SE, coverage of the nominal 95% interval, and the rejection rate of the
#     Granger test "promotion does not help predict GMV" at 5%.
#   Part B, world `main` (seed band 1191), R_band = 10,000 samples: coverage of the 95% percentile band of the response of GMV
#     to a promotion shock (promotion ordered first), B_band = 199 resamples of the merchants per sample, for both instrument
#     sets; the bootstrap repeats the estimation from second moments (gmm_cov, equal to pvar_gmm). The limits of a band are the
#     5th and the 195th of the 199 ordered draws (quantile type 6).
# Reads res_d6.rds; writes res_d6_mc.rds. About an hour, half of it for part B.
# Other seeds, for checks only: Rscript 12_panel_var_mc.R <offset added to every seed> <output file> <parts: AB, A or B>
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("dyn_fns.R"); source("pvar_fns.R")
r6 <- readRDS("res_d6.rds"); P <- r6$P; run <- r6$run; exact <- r6$exact; vars <- c("x", "y"); z <- stats::qnorm(0.975)
args <- commandArgs(TRUE)
offset <- if (length(args) >= 1) as.integer(args[1]) else 0L
out_file <- if (length(args) >= 2) args[2] else "res_d6_mc.rds"
parts <- if (length(args) >= 3) args[3] else "AB"
res <- list(R_mc = run$R_mc, R_band = run$R_band, B_band = run$B_band,
            seed = lapply(run$seed[c("mc_main", "mc_null", "mc_driver", "band")], "+", offset))

## ---- Part A: the three estimators and the Granger test in the three worlds ----------------------------
mc_world <- function(w) {
  set.seed(res$seed[[paste0("mc_", w)]])
  one <- function(f) c(as.vector(t(f$coef)), as.vector(t(f$se)), granger(f, "x", "y")[["p"]])      # a_XX, a_YX, a_XY, a_YY
  sims <- vapply(seq_len(run$R_mc), function(r) {
    V <- pvar_array(gen_D6(P, w), vars)
    cbind(FE = one(pvar_fe(V)), GMM42 = one(pvar_gmm(V, max_lag = run$max_lag)),
          GMM6 = one(pvar_gmm(V, max_lag = run$max_lag, collapse = TRUE)))
  }, matrix(0, 9, 3))
  truth <- as.vector(exact[[w]]$A); lab <- c("a_xx", "a_yx", "a_xy", "a_yy")
  lapply(setNames(1:3, dimnames(sims)[[2]]), function(k) {
    s <- sims[, k, ]
    list(coef = data.frame(coef = lab, truth = truth, mean = rowMeans(s[1:4, ]), sd = apply(s[1:4, ], 1, stats::sd),
                           mean_se = rowMeans(s[5:8, ]), cover = rowMeans(abs(s[1:4, ] - truth) <= z * s[5:8, ])),
         reject = mean(s[9, ] < 0.05))
  })
}
if (grepl("A", parts)) for (w in names(P$worlds)) {
  res[[w]] <- mc_world(w)
  cat(sprintf("--- world %s, %d samples ---\n", w, run$R_mc))
  for (k in names(res[[w]])) {
    cat(sprintf("%-5s Granger test X -> Y rejects in %.4f\n", k, res[[w]][[k]]$reject))
    print(res[[w]][[k]]$coef, digits = 4, row.names = FALSE)
  }
}

## ---- Part B: coverage of the percentile bands of the impulse response -----------------------------------
if (grepl("B", parts)) {
  set.seed(res$seed$band)
  truth <- exact$irf$xy[, "y", "x"]; N <- P$N
  u <- list(GMM42 = gmm_cov_setup(P$T, 2, run$max_lag), GMM6 = gmm_cov_setup(P$T, 2, run$max_lag, collapse = TRUE))
  path <- function(X) {                                                # response path of GMV, one column per instrument set
    C <- crossprod(X) - N * tcrossprod(colMeans(X))
    vapply(u, function(s) {
      f <- gmm_cov(C, s, N); resp <- f$Sigma[, 1] / sqrt(f$Sigma[1, 1]); A <- t(f$coef); out <- numeric(run$H + 1)
      for (h in seq_along(out)) { out[h] <- resp[2]; resp <- drop(A %*% resp) }      # first column of chol_B(Sigma, c("x", "y"))
      out
    }, numeric(run$H + 1))
  }
  sims <- vapply(seq_len(run$R_band), function(r) {
    V <- pvar_array(gen_D6(P, "main"), vars); X <- matrix(aperm(V, c(1, 3, 2)), N)
    est <- path(X); draws <- replicate(run$B_band, path(X[sample.int(N, N, replace = TRUE), ]))
    q <- apply(draws, 1:2, stats::quantile, probs = c(0.025, 0.975), type = 6)
    cbind(est, q[1, , ] <= truth & truth <= q[2, , ])
  }, matrix(0, run$H + 1, 4))
  res$band <- data.frame(h = 0:run$H, truth = truth, mean_42 = rowMeans(sims[, 1, ]), sd_42 = apply(sims[, 1, ], 1, stats::sd),
                         mean_6 = rowMeans(sims[, 2, ]), sd_6 = apply(sims[, 2, ], 1, stats::sd),
                         cover_42 = rowMeans(sims[, 3, ]), cover_6 = rowMeans(sims[, 4, ]))
  cat(sprintf("--- percentile bands, %d samples, %d resamples ---\n", run$R_band, run$B_band))
  print(res$band, digits = 4, row.names = FALSE)
}
saveRDS(res, out_file)
cat("Saved", out_file, "\n")
