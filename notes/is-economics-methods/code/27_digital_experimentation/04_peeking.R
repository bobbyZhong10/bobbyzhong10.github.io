# ------------------------------------------------------------------
# 04_peeking.R -- continuous monitoring, peeking, and always-valid
#                 inference (mSPRT), chapter 27.
#   - naive fixed-0.05 peeking: type-I error inflates with # looks
#     (simulated)
#   - mSPRT (Johari-Pekelis-Walsh-Koomen): an always-valid test whose
#     type-I error stays <= alpha under continuous monitoring (exact,
#     by numerical integration over the looks)
#   - power / median stopping sample size of mSPRT under the true effect
#     (simulated; runs without a rejection count as n_max)
# Writes res_peek.rds
# ------------------------------------------------------------------
set.seed(1414)
p     <- readRDS("lumen_params.rds")
gen   <- p$gen; sigma <- p$sd_Y0; delta <- p$delta
alpha <- 0.05

n_max   <- 40000L          # per-arm sample at the final look
n_looks <- 14L             # one look per day for two weeks
looks   <- round(seq(n_max / n_looks, n_max, length.out = n_looks))

## mSPRT for a two-sample normal mean difference, mixing N(0, tau2). ---
tau2 <- 0.01
msprt_lambda <- function(dbar, n_arm, s2 = sigma^2, tau2 = 0.01) {
  vD <- 2 * s2 / n_arm                        # variance of the mean diff
  sqrt(vD / (vD + tau2)) * exp(tau2 * dbar^2 / (2 * vD * (vD + tau2)))
}

## ---- naive peeking type-I error vs number of looks (A/A) ---------
naive_fpr <- function(K, R = 4000) {
  lk <- round(seq(n_max / K, n_max, length.out = K))
  set.seed(42); crossed <- logical(R)
  for (r in 1:R) {
    d <- gen(2 * n_max)                       # A/A: both arms ~ Y0
    yT <- d$Y0[1:n_max]; yC <- d$Y0[(n_max + 1):(2 * n_max)]
    hit <- FALSE
    for (nk in lk) {
      db <- mean(yT[1:nk]) - mean(yC[1:nk])
      se <- sqrt(var(yT[1:nk]) / nk + var(yC[1:nk]) / nk)
      if (abs(db / se) > qnorm(1 - alpha / 2)) { hit <- TRUE; break }
    }
    crossed[r] <- hit
  }
  mean(crossed)
}
naive_curve <- sapply(c(1, 2, 5, 10, 14), naive_fpr)

## ---- mSPRT type-I error vs number of looks (A/A), exact ----------
# Under the null the running sum S_k = lk[k] * dbar_k is normal with
# variance 2 sigma^2 lk[k] and independent increments, and Lambda >= 1/alpha
# means |S_k| >= b[k]. f holds the density of S_k on the paths that have not
# been rejected before look k; each step integrates it against the normal
# density of the next increment (trapezoid rule, m nodes on [-b[k], b[k]]).
# What is left inside the bounds after the last look is 1 - type-I error.
msprt_exact <- function(K, m = 2001) {
  lk <- round(seq(n_max / K, n_max, length.out = K))
  vD <- 2 * sigma^2 / lk
  b  <- lk * sqrt(2 * vD * (vD + tau2) / tau2 * log(sqrt((vD + tau2) / vD) / alpha))
  stopifnot(all.equal(msprt_lambda(b / lk, lk, tau2 = tau2), rep(1 / alpha, K)))
  nodes <- function(k) seq(-b[k], b[k], length.out = m)
  wts   <- function(x) (x[2] - x[1]) * c(0.5, rep(1, m - 2), 0.5)
  x <- nodes(1); f <- dnorm(x, 0, sigma * sqrt(2 * lk[1]))
  for (k in seq_len(K)[-1]) {
    y <- nodes(k); sd_inc <- sigma * sqrt(2 * (lk[k] - lk[k - 1]))
    f <- drop(outer(y, x, function(u, v) dnorm(u - v, 0, sd_inc)) %*% (f * wts(x)))
    x <- y
  }
  1 - sum(f * wts(x))
}
msprt_curve <- sapply(c(1, 2, 5, 10, 14), msprt_exact)

## ---- mSPRT power and stopping time under the true effect ---------
msprt_run <- function(R = 4000, effect = 0, seed = 99) {
  set.seed(seed)
  reject <- logical(R); stop_n <- rep(n_max, R)
  for (r in 1:R) {
    d <- gen(2 * n_max)
    yT <- d$Y0[1:n_max] + effect; yC <- d$Y0[(n_max + 1):(2 * n_max)]
    hit <- FALSE
    for (nk in looks) {
      db <- mean(yT[1:nk]) - mean(yC[1:nk])
      if (msprt_lambda(db, nk, tau2 = tau2) >= 1 / alpha) {
        hit <- TRUE; stop_n[r] <- nk; break
      }
    }
    reject[r] <- hit
  }
  list(rej = mean(reject), stop_med = median(stop_n))
}
msprt_ab <- msprt_run(effect = delta, seed = 100)  # power + stopping

## for reference: naive fixed-0.05 peeking rejection under the effect
naive_ab_pow <- {
  set.seed(101); R <- 2000; rej <- logical(R)
  for (r in 1:R) {
    d <- gen(2 * n_max)
    yT <- d$Y0[1:n_max] + delta; yC <- d$Y0[(n_max + 1):(2 * n_max)]
    hit <- FALSE
    for (nk in looks) {
      db <- mean(yT[1:nk]) - mean(yC[1:nk])
      se <- sqrt(var(yT[1:nk]) / nk + var(yC[1:nk]) / nk)
      if (abs(db / se) > qnorm(1 - alpha / 2)) { hit <- TRUE; break }
    }
    rej[r] <- hit
  }
  mean(rej)
}

res_peek <- list(
  n_max = n_max, n_looks = n_looks, tau2 = tau2, alpha = alpha,
  naive_curve = data.frame(looks = c(1, 2, 5, 10, 14), fpr = naive_curve),
  msprt_curve = data.frame(looks = c(1, 2, 5, 10, 14), fpr = msprt_curve),  # exact
  msprt_typeI = msprt_curve[5],                                             # 14 looks
  msprt_power = msprt_ab$rej, msprt_stop_median = msprt_ab$stop_med,
  naive_power_peek = naive_ab_pow
)
saveRDS(res_peek, "res_peek.rds")

cat("Naive fixed-0.05 peeking, type-I error vs number of looks (A/A):\n")
print(res_peek$naive_curve)
cat("\nmSPRT, exact type-I error vs number of looks (A/A):\n")
print(res_peek$msprt_curve)
cat(sprintf("\nmSPRT exact type-I error with %d looks (A/A) = %.3f\n",
            n_looks, res_peek$msprt_typeI))
cat(sprintf("mSPRT power under the true effect = %.3f (median stop n = %d/arm)\n",
            msprt_ab$rej, msprt_ab$stop_med))
cat(sprintf("(naive peeking 'power' under the effect = %.3f, but its A/A error is %.3f)\n",
            naive_ab_pow, tail(naive_curve, 1)))
