# ============================================================================
# 11_shiftshare.R  --  a shift-share instrument with and without recentring (Monte Carlo)
# ----------------------------------------------------------------------------
# Units: N = 1,000 Meridian client firms selling into K = 100 industries; s_ik = firm i's share of sales in
# industry k (gamma_ik / sum_k gamma_ik, gamma ~ Gamma(0.3, 1): complete shares, each row sums to 1).
# Industries 1 to 25 form group A; s_iA = sum_{k in A} s_ik.
# Shocks: g_k = mu_k + e_k, e_k ~ N(0, 3^2) (industry-level integration pushes).
# Instrument: z_i = sum_k s_ik g_k. Treatment x_i = 2 + z_i + v_i (weekly dashboard hours);
# outcome y_i = 1 + 0.5 x_i + eps_i (engagement points); eps_i = 5 (s_iA - mean s_A) + eta_i,
# v_i = 0.8 eta_i + 0.6 nu_i, eta, nu ~ N(0, 1): firms selling into group A differ in baseline engagement,
# and hours are endogenous (OLS is biased). The estimand is beta = 0.5 in all three cases.
#
# The three cases:
#   exo         shocks as good as random with the same expected shock in every industry, mu_k = 1. The
#               expected instrument E[z_i | s] = sum_k s_ik mu_k = 1 is the same for every firm, so z is
#               uncorrelated with eps although eps depends on the shares.
#   nonrandom   shocks still random, but group-A industries have a larger expected shock, mu_k = 1 + 3 1{k in A}.
#               The expected instrument E[z_i | s] = 1 + 3 s_iA now differs across firms with their exposure
#               and is correlated with eps ("non-random exposure"): the IV is biased.
#   recentered  the nonrandom data with z~_i = z_i - mu^_i, mu^_i = the average of z_i over M re-draws of the
#               full shock vector from its known distribution (g_k ~ N(mu_k, 3^2)), i.e. the expected
#               instrument computed by re-drawing shocks. Main M = 1,000; sensitivity M = 100 (the first
#               100 of the same 1,000 re-draws).
# The construction follows Borusyak and Hull (2023): expected instrument mu_i = E[f_i(g; w) | w], recentred
# instrument z~_i = z_i - mu_i (p. 2164, eq. 4 and the paragraph after it; orthogonality p. 2165), computed
# by drawing counterfactual shocks from a known assignment process and averaging (Section 3.3, p. 2166).
# Estimator: just-identified IV with an intercept (iv_slope, HC1 se); OLS of y on x for comparison.
# Monte Carlo: R = 500 replications, seed 183600 + r; within a replication the draw order is shares, eta, nu,
# industry deviations e_k (shared by exo and nonrandom: common random numbers), then the 1,000 re-draws.
# Inference: unit-level HC1 intervals (iv_slope) ignore that units with overlapping shares share shocks; they
# under-cover here (about 0.8). Beside them, the exposure-robust standard error of Borusyak, Hull and Jaravel (2022):
# the equivalent s_n-weighted shock-level IV regression (Proposition 1, p. 188) and its heteroskedasticity-robust
# standard error (Proposition 5, p. 197); ss_shock_iv() in added_fns.R. For the recentred instrument the shock-level
# instrument is g_n minus its average over the same M re-draws (so z~ = S (g - gbar_M)).
# Runs:
#   main         R = 500, seeds 183600 + r
#   r2000        R = 2,000, seeds 18320000 + r: the finite-shock bias with a smaller mcse
#   more_shocks  K = 400 industries (group A = 1-100, the same 25 % share), everything else equal, R = 500,
#                seeds 18330000 + r; its bias is reported, no test asserts it
# What remains after recentring is the ordinary finite-sample bias of an IV ratio estimator (about -2 % of beta at
# K = 100), not a failure of recentring: the recentred estimator with the exact expected instrument has the same bias.
# Writes res_shiftshare.rds. Run from this directory:  Rscript 11_shiftshare.R   (about three minutes)
# ============================================================================
# Rscript writes spaces in --file= as "~+~"; decode them so paths with spaces work.
here <- dirname(gsub("~+~", " ", sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE))
if (length(here) == 0 || here == "") here <- "."
source(file.path(here, "added_fns.R"))
prm <- ss_params(); Mmax <- max(prm$M); Mmin <- min(prm$M)
t_start <- proc.time()[["elapsed"]]
Fstat <- function(h) (h$est / h$se)^2

# one replication; draw order (fixed): shares, eta, nu, e_k, then the Mmax re-draws. No other random numbers.
one_rep <- function(seed, prm) {
  set.seed(seed)
  u <- gen_ss_units(prm)
  e <- rnorm(prm$K, 0, prm$sd_g)
  out <- c()
  for (cs in c("exo", "nonrandom")) {
    g <- ss_means(prm, cs) + e
    z <- ss_instrument(u$S, g); x <- 2 + prm$pi1 * z + u$v; y <- 1 + prm$beta * x + u$eps
    f <- iv_slope(y, x, z); sh <- ss_shock_iv(y, x, u$S, g)
    out[paste0(cs, c("", "_se", "_F", "_sh_se", "_sh_diff"))] <- c(f$est, f$se, Fstat(iv_slope(x, z, z)), sh$se, sh$est - f$est)
    if (cs == "nonrandom") {
      G <- matrix(rnorm(prm$K * Mmax, 0, prm$sd_g), prm$K) + ss_means(prm, cs)
      mu_big <- ss_expected(u$S, G); mu_small <- ss_expected(u$S, G[, seq_len(Mmin), drop = FALSE])
      mu_true <- ss_instrument(u$S, ss_means(prm, cs))
      fr <- iv_slope(y, x, z - mu_big); fs <- iv_slope(y, x, z - mu_small); ft <- iv_slope(y, x, z - mu_true)
      shr <- ss_shock_iv(y, x, u$S, g - rowMeans(G))
      ols <- coef(lm.fit(cbind(1, x), y))[2]
      out[c("rc", "rc_se", "rc_small", "rc_small_se", "rc_exact", "ols", "mu_err_big", "mu_err_small", "cor_mu_eps",
            "rc_F", "rc_sh_se", "rc_sh_diff")] <-
        c(fr$est, fr$se, fs$est, fs$se, ft$est, ols, sqrt(mean((mu_big - mu_true)^2)), sqrt(mean((mu_small - mu_true)^2)),
          cor(mu_true, u$eps), Fstat(iv_slope(x, z - mu_big, z - mu_big)), shr$se, shr$est - fr$est)
    }
  }
  out
}
run_mc <- function(seeds, prm) t(vapply(seeds, one_rep, numeric(22), prm = prm))

b <- prm$beta
summ <- function(v, truth) {
  m <- mean(v); se <- sd(v) / sqrt(length(v))
  list(mean = m, mcse = se, sd = sd(v), truth = truth, bias = m - truth, bias_mcse_units = (m - truth) / se,
       bias_share = (m - truth) / truth)
}
cover <- function(est, se) { h <- mean(abs(est - b) <= qnorm(0.975) * se); list(rate = h, mcse = sqrt(h * (1 - h) / length(est))) }
summarise <- function(mc, prm) {
  list(params = prm, R = nrow(mc),
       exo = c(summ(mc[, "exo"], b), list(cover = cover(mc[, "exo"], mc[, "exo_se"]),
                                          cover_shock = cover(mc[, "exo"], mc[, "exo_sh_se"]), F_median = median(mc[, "exo_F"]))),
       nonrandom = c(summ(mc[, "nonrandom"], b), list(cover = cover(mc[, "nonrandom"], mc[, "nonrandom_se"]),
                                                      cover_shock = cover(mc[, "nonrandom"], mc[, "nonrandom_sh_se"]),
                                                      F_median = median(mc[, "nonrandom_F"]))),
       recentered = c(summ(mc[, "rc"], b), list(M = Mmax, cover = cover(mc[, "rc"], mc[, "rc_se"]),
                                                cover_shock = cover(mc[, "rc"], mc[, "rc_sh_se"]),
                                                F_median = median(mc[, "rc_F"]), mu_rmse = mean(mc[, "mu_err_big"]))),
       recentered_small = c(summ(mc[, "rc_small"], b), list(M = Mmin, cover = cover(mc[, "rc_small"], mc[, "rc_small_se"]),
                                                            mu_rmse = mean(mc[, "mu_err_small"]))),
       recentered_exact = summ(mc[, "rc_exact"], b),
       ols_nonrandom = summ(mc[, "ols"], b),
       rc_gap_M = summ(mc[, "rc_small"] - mc[, "rc"], 0),
       cor_mu_eps = mean(mc[, "cor_mu_eps"]),
       shock_equiv_maxdiff = max(abs(mc[, c("exo_sh_diff", "nonrandom_sh_diff", "rc_sh_diff")])),
       draws = mc)
}

main <- summarise(run_mc(183600 + seq_len(prm$R), prm), prm)
r2000 <- summarise(run_mc(18320000 + seq_len(2000), prm), prm)
prm4 <- modifyList(prm, list(K = 4L * prm$K, KA = 4L * prm$KA))
more <- summarise(run_mc(18330000 + seq_len(500), prm4), prm4)

res <- c(main, list(r2000 = r2000[c("R", "exo", "nonrandom", "recentered", "recentered_exact", "ols_nonrandom", "shock_equiv_maxdiff")],
                    more_shocks = more[c("params", "R", "exo", "nonrandom", "recentered", "recentered_exact", "ols_nonrandom",
                                         "shock_equiv_maxdiff", "cor_mu_eps")],
                    runtime_sec = proc.time()[["elapsed"]] - t_start))
saveRDS(res, file.path(here, "res_shiftshare.rds"))

show <- function(lab, x) {
  cat(sprintf("--- %s (R = %d, K = %d) ; truth beta = %.1f\n", lab, x$R, x$params$K, b))
  for (k in c("exo", "nonrandom", "recentered", "recentered_exact", "ols_nonrandom")) {
    s <- x[[k]]
    cat(sprintf("%-17s mean %.4f (mcse %.4f) bias %+.4f = %+.1f%% of beta = %+.1f mcse", k, s$mean, s$mcse, s$bias,
                100 * s$bias_share, s$bias_mcse_units))
    if (!is.null(s$cover)) cat(sprintf(" | cover HC1 %.3f, exposure-robust %.3f", s$cover$rate, s$cover_shock$rate))
    cat("\n")
  }
}
show("main", main); show("r2000", r2000); show("more shocks", more)
cat(sprintf("recentred M = 100: mean %.4f (mcse %.4f); shock-level equivalence max |diff| %.1e\n",
            main$recentered_small$mean, main$recentered_small$mcse, max(main$shock_equiv_maxdiff, r2000$shock_equiv_maxdiff, more$shock_equiv_maxdiff)))
