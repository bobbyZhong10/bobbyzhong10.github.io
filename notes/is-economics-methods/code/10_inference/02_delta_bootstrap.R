# ============================================================================
# 02_delta_bootstrap.R  --  WTP = b_time/b_fee: Delta method vs the bootstrap.
# Main sample (fee varies a lot -> strong denominator): Delta and bootstrap
# agree. Weak-denominator variant (fee barely varies): the ratio's sampling
# distribution is skewed/heavy-tailed and the symmetric Delta CI misleads. The
# percentile-t bootstrap is unreliable too, because each resample's Delta SE
# (its studentizer) is distorted along with the denominator; on this sample it
# excludes the truth 0.20. The percentile interval shows the skew, measured by
# the distances from the median to the 97.5% and the 2.5% quantile.
# Both samples use 4,000,000 resamples: with a few thousand, the third decimal
# of the main sample's intervals would depend on the seed, and in the weak sample
# few draws would lie near the 97.5% quantile.
# ============================================================================

H <- readRDS("halcyon.rds")
truth <- H$truth

## WTP point estimate and Delta-method SE from one fitted model
wtp_delta <- function(dat) {
  m  <- lm(sat ~ time + fee, data = dat)
  b  <- coef(m); V <- vcov(m)
  bt <- b["time"]; bf <- b["fee"]
  wtp <- bt / bf
  grad <- c(0, 1/bf, -bt/bf^2)                 # d(wtp)/d(b0,b_time,b_fee)
  se  <- sqrt(as.numeric(t(grad) %*% V %*% grad))
  c(wtp = as.numeric(wtp), se = se, bt = as.numeric(bt), bf = as.numeric(bf),
    se_bf = sqrt(V["fee","fee"]))
}

## nonparametric pairs bootstrap: SE, percentile CI, percentile-t CI, distances from the median.
## A resample matters only through how often it draws each row, so its slopes and its Delta SE
## follow from the count-weighted moments of (time, fee, sat): the values wtp_delta() gives on
## the resampled rows, without refitting lm. `chunk` resamples are handled at a time; the first
## n_keep draws are returned for the figure. `skew = TRUE` adds the moment skewness of all B draws.
boot_wtp <- function(dat, B = 4e6, seed = 1, skew = FALSE, n_keep = 4000, chunk = 500) {
  stopifnot(B %% chunk == 0, B %% n_keep == 0)
  set.seed(seed); n <- nrow(dat)
  base <- wtp_delta(dat); wtp_hat <- base["wtp"]; se_hat <- base["se"]
  z <- scale(as.matrix(dat[, c("time", "fee", "sat")]), scale = FALSE)
  x <- z[, "time"]; f <- z[, "fee"]; y <- z[, "sat"]
  M <- cbind(x, f, y, x*x, f*f, x*f, x*y, f*y, y*y)
  wstar <- sstar <- numeric(B)
  for (first in seq(1, B, by = chunk)) {
    N <- matrix(0, n, chunk)                       # N[i, j]: times resample j draws row i
    for (j in seq_len(chunk)) N[, j] <- tabulate(sample(n, n, replace = TRUE), n)
    A <- crossprod(M, N) / n                       # resample means of the columns of M
    Sxx <- A[4,] - A[1,]^2;       Sff <- A[5,] - A[2,]^2;       Sxf <- A[6,] - A[1,]*A[2,]
    Sxy <- A[7,] - A[1,]*A[3,];   Sfy <- A[8,] - A[2,]*A[3,];   Syy <- A[9,] - A[3,]^2
    det <- Sxx*Sff - Sxf^2
    bt  <- (Sxy*Sff - Sfy*Sxf) / det; bf <- (Sfy*Sxx - Sxy*Sxf) / det
    s2  <- (Syy - bt*Sxy - bf*Sfy) / (n - 3)       # sigma^2-hat / n, with n - 3 degrees of freedom
    Vtt <- s2*Sff/det; Vff <- s2*Sxx/det; Vtf <- -s2*Sxf/det
    k <- first - 1 + seq_len(chunk)
    wstar[k] <- bt / bf
    sstar[k] <- sqrt(Vtt/bf^2 - 2*bt/bf^3*Vtf + bt^2/bf^4*Vff)   # ratio formula of section 3.2
  }
  se_boot <- sd(wstar)
  ci_perc <- quantile(wstar, c(.025, .975)); med <- median(wstar)
  # simulation SE of the 97.5% quantile from n_keep resamples: its spread over batches of n_keep draws
  mcse_ub <- if (B > n_keep) sd(apply(matrix(wstar, n_keep), 2, quantile, .975)) else NA
  tstar   <- (wstar - wtp_hat) / sstar          # studentized
  ci_pt   <- wtp_hat - quantile(tstar, c(.975, .025)) * se_hat
  c(list(wtp_hat = as.numeric(wtp_hat), se_delta = as.numeric(se_hat),
       se_boot = se_boot, ci_delta = wtp_hat + c(-1,1)*1.96*se_hat,
       ci_perc = ci_perc, ci_pt = ci_pt, med = med,
       tail_ub = ci_perc[[2]] - med, tail_lb = med - ci_perc[[1]],
       mcse_ub = mcse_ub, B = B, wstar = wstar[seq_len(n_keep)]),
    if (skew) list(skew = mean((wstar - mean(wstar))^3) / se_boot^3))
}

cat("=== WTP = b_time / b_fee  (truth =", truth$WTP, ") ===\n\n")

cat("--- MAIN sample (fee varies a lot: strong denominator) ---\n")
# moment skewness for the main sample only: in the weak sample a few draws beyond +/-100 decide
# the size and the sign of the third moment
bm <- boot_wtp(H$wtp_main, seed = 101, skew = TRUE)
cat(sprintf("point WTP        = %.4f\n", bm$wtp_hat))
cat(sprintf("Delta SE         = %.4f\n", bm$se_delta))
cat(sprintf("bootstrap SE     = %.4f\n", bm$se_boot))
cat(sprintf("Delta 95%% CI     = [%.4f, %.4f]\n", bm$ci_delta[1], bm$ci_delta[2]))
cat(sprintf("percentile 95%% CI= [%.4f, %.4f]\n", bm$ci_perc[1], bm$ci_perc[2]))
cat(sprintf("percentile-t 95%% CI=[%.4f, %.4f]\n", bm$ci_pt[1], bm$ci_pt[2]))
cat(sprintf("bootstrap skewness = %.3f\n", bm$skew))

cat("\n--- WEAK-denominator variant (fee barely varies: b_fee imprecise) ---\n")
bw <- boot_wtp(H$wtp_weak, seed = 202)
base_w <- wtp_delta(H$wtp_weak)
cat(sprintf("b_fee estimate   = %.4f (SE %.4f)  <- imprecise denominator\n",
            base_w["bf"], base_w["se_bf"]))
cat(sprintf("point WTP        = %.4f\n", bw$wtp_hat))
cat(sprintf("Delta SE         = %.4f\n", bw$se_delta))
cat(sprintf("bootstrap SE     = %.4f\n", bw$se_boot))
cat(sprintf("Delta 95%% CI     = [%.4f, %.4f]  (symmetric, misleading)\n",
            bw$ci_delta[1], bw$ci_delta[2]))
cat(sprintf("percentile 95%% CI= [%.4f, %.4f]\n", bw$ci_perc[1], bw$ci_perc[2]))
cat(sprintf("percentile-t 95%% CI=[%.4f, %.4f]  (distorted studentizer: misses the truth)\n",
            bw$ci_pt[1], bw$ci_pt[2]))
cat(sprintf("median = %.4f; 97.5%% quantile %.4f above it, 2.5%% quantile %.4f below it\n",
            bw$med, bw$tail_ub, bw$tail_lb))
cat(sprintf("simulation SE of the 97.5%% quantile with 4000 resamples = %.4f\n", bw$mcse_ub))

saveRDS(list(main = bm, weak = bw, base_w = base_w), "res_delta.rds")
