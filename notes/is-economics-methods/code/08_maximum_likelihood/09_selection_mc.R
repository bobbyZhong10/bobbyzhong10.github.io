# ------------------------------------------------------------------
# 09_selection_mc.R -- block C5: Monte Carlo of the selection estimators (Section 6.7).
#
# Reads res_selection.rds (the four designs of 08_selection.R, their exact limits and the seeds). For each design R_mc
# samples of n = 5,000: OLS on the linked households (HC0 standard error), the two-step estimator with the naive OLS and the
# corrected standard error, the MLE with Hessian and sandwich standard errors; nominal 95% intervals for the coefficient of
# hh_size, truth 0.25. The MLE starts from its own probability limit. Each design has its own seed.
#
# Output: res_selection_mc.rds. Nearly all of the chapter's run time is here (about 7 minutes per design).
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("ml_fns.R")
source("selection_fns.R")
rs <- readRDS("res_selection.rds")
design <- rs$design; pop <- rs$pop
j <- 2L                                                                # hh_size in (1, hh_size, fee_usd)
z <- qnorm(0.975)

one_rep <- function(par, start) {
  d <- gen_C5(par); m <- c5_xz(d); s <- d$linked == 1
  Xs <- m$X[s, ]; XXi <- solve(crossprod(Xs)); b <- drop(XXi %*% crossprod(Xs, d$log_spend[s])); e <- d$log_spend[s] - drop(Xs %*% b)
  h <- heckit(d$log_spend, d$linked, m$X, m$Z)
  f <- fit_selection(d$log_spend, d$linked, m$X, m$Z, start = start)
  c(ols = b[j], se_ols = sqrt((XXi %*% crossprod(Xs * e) %*% XXi)[j, j]), two = h$par[j], se_naive = sqrt(h$V_naive[j, j]),
    se_corr = sqrt(h$V_corrected[j, j]), rho = h$rho, se_rho_naive = sqrt(h$V_naive[4, 4]), se_rho_corr = sqrt(h$V_corrected[4, 4]),
    mle = f$beta[j], se_mle = sqrt(f$V_hess[j, j]), se_mle_sand = sqrt(f$V_sand[j, j]), mle_rho = f$rho, ok = h$converged && f$converged)
}
monte_carlo <- function(nm, seed, R = design[[nm]]$R_mc) {
  par <- design[[nm]]; p <- pop[[nm]]
  start <- c(p$mle, p$mle_gamma, log(p$mle_sigma), atanh(p$mle_corr))   # the likelihood's own limit
  set.seed(seed)
  sim <- vapply(seq_len(R), function(i) one_rep(par, start), numeric(13))
  b <- par$beta[j]
  cv <- function(e, s, v = b) mean(abs(sim[e, ] - v) <= z * sim[s, ])
  list(R = R, n_converged = sum(sim["ok", ] == 1), mean_ols = mean(sim["ols", ]), sd_ols = sd(sim["ols", ]), cover_ols = cv("ols", "se_ols"),
       mean_two = mean(sim["two", ]), sd_two = sd(sim["two", ]), mean_se_naive = mean(sim["se_naive", ]), mean_se_corr = mean(sim["se_corr", ]),
       cover_naive = cv("two", "se_naive"), cover_corr = cv("two", "se_corr"), mean_rho = mean(sim["rho", ]), sd_rho = sd(sim["rho", ]),
       reject_rho0 = mean(abs(sim["rho", ]) > z * sim["se_rho_naive", ]), share_two_covers_zero = cv("two", "se_corr", 0),
       mean_mle = mean(sim["mle", ]), sd_mle = sd(sim["mle", ]), mean_se_mle = mean(sim["se_mle", ]), cover_mle = cv("mle", "se_mle"),
       cover_mle_sand = cv("mle", "se_mle_sand"), mean_mle_rho = mean(sim["mle_rho", ]))
}
show_mc <- function(nm, m) {
  cat(sprintf("%-9s MC (%d reps): OLS mean %.4f, coverage %.4f; two-step mean %.4f, sd %.5f, SE naive %.5f, corrected %.5f, coverage %.4f / %.4f; rho sd %.4f, reject rho = 0 %.4f; zero in CI %.4f\n",
              nm, m$R, m$mean_ols, m$cover_ols, m$mean_two, m$sd_two, m$mean_se_naive, m$mean_se_corr, m$cover_naive, m$cover_corr, m$sd_rho,
              m$reject_rho0, m$share_two_covers_zero))
  cat(sprintf("          MLE mean %.4f, sd %.5f, SE %.5f, coverage %.4f (sandwich %.4f); converged %d\n", m$mean_mle, m$sd_mle, m$mean_se_mle,
              m$cover_mle, m$cover_mle_sand, m$n_converged))
}
if (!exists("selection_seeds")) {                                       # set by a seed check outside this folder
  t0 <- proc.time()[["elapsed"]]
  mc <- lapply(names(design), function(nm) { m <- monte_carlo(nm, rs$seed$mc[[nm]]); show_mc(nm, m); m })
  names(mc) <- names(design)
  cat(sprintf("Monte Carlo: %.0f s\n", proc.time()[["elapsed"]] - t0))      # printed, not saved (byte-reproducible .rds)
  saveRDS(mc, "res_selection_mc.rds")
  cat("Saved res_selection_mc.rds\n")
}
