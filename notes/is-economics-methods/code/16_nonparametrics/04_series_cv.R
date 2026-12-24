# ============================================================================
# 04_series_cv.R  --  the bias-variance tradeoff and how cross-validation picks
# the smoothing. Undersmoothing (small h) -> low bias, high variance; over-
# smoothing (large h) -> high bias, low variance; MSE is U-shaped in h. CV finds
# the bottom. Splines tell the same story with the penalty (effective df).
# ============================================================================

suppressMessages(library(np))
S <- readRDS("solstice.rds"); truth <- S$truth
d <- S$demand; grid <- S$grid; g <- S$g; sigma <- S$sigma

## ---- bias-variance decomposition over a grid of bandwidths -----------------
## at a set of interior evaluation points, Monte-Carlo the estimator and split
## integrated MSE into (bias^2) + (variance). Given the prices X, the local linear
## estimate is a weighted sum of Y with weights L, so over the noise its mean is
## L g(X) and its variance is sigma^2 sum(L^2). Only the prices are drawn, the
## same samples for every bandwidth. They are Latin hypercube draws: each row of X
## is a sample of 600 independent uniform prices, and down each column the R prices
## spread evenly over [1, 9], which makes the simulation error of the means small.
set.seed(31)
epts <- seq(2, 8, length = 25)
hs   <- c(0.15, 0.25, 0.4, 0.6, 0.9, 1.3, 2.0)
R    <- 20000
X    <- 1 + 8 * (replicate(600, sample(R)) - runif(R * 600)) / R  # R x 600, in [1, 9]
sum_e <- sum_e2 <- sum_v <- matrix(0, length(epts), length(hs))   # |epts| x |hs|
for (r in seq_len(R)) {
  Xd <- X[r,]; gX <- g(Xd)
  D  <- outer(epts, Xd, function(x0, x) x - x0); D2 <- D^2        # |epts| x 600
  for (j in seq_along(hs)) {
    W  <- exp(-0.5 * D2 / hs[j]^2)                                # Gaussian kernel
    s0 <- rowSums(W); s1 <- rowSums(W*D); s2 <- rowSums(W*D2)
    L  <- W * (s2 - s1*D) / (s0*s2 - s1^2)                        # local linear weights
    e  <- drop(L %*% gX) - g(epts)                                # error, noise averaged out
    sum_e[,j]  <- sum_e[,j]  + e
    sum_e2[,j] <- sum_e2[,j] + e^2
    sum_v[,j]  <- sum_v[,j]  + sigma^2 * rowSums(L^2)
  }
}
bias  <- sum_e / R
varc  <- colMeans(sum_v / R + sum_e2 / R - bias^2)  # noise part + part from the prices
bias2 <- colMeans(bias^2)
bv <- rbind(bias2 = bias2, variance = varc, mse = bias2 + varc)
colnames(bv) <- hs
cat("=== bias-variance vs bandwidth h (integrated over interior prices) ===\n")
print(round(bv, 5))
h_opt <- hs[which.min(bv["mse",])]
cat(sprintf("MSE-minimizing h on this grid = %.2f\n", h_opt))

## ---- cross-validation picks the bandwidth automatically --------------------
bw <- npregbw(y ~ x, data = d, regtype = "ll", bwmethod = "cv.ls",
              ckertype = "gaussian")
cat(sprintf("least-squares CV-optimal bandwidth = %.3f\n", bw$bw))

## ---- smoothing spline: the penalty lambda (effective df) is the same dial --
## smoothing spline with the penalty chosen by GCV vs deliberately over/under-smoothed
sp_cv  <- smooth.spline(d$x, d$y)                   # GCV picks df
fit_df <- function(df) predict(smooth.spline(d$x, d$y, df = df), grid)$y
mse_grid <- function(f) mean((f - truth$g_grid)^2)
cat(sprintf("\nsmoothing spline GCV effective df = %.1f\n", sp_cv$df))
cat(sprintf("MSE vs truth: df=3 (oversmooth)=%.5f  GCV df=%.1f=%.5f  df=30 (overfit)=%.5f\n",
            mse_grid(fit_df(3)), sp_cv$df,
            mse_grid(predict(sp_cv, grid)$y), mse_grid(fit_df(30))))

saveRDS(list(bv=bv, hs=hs, h_opt=h_opt, cv_bw=bw$bw, epts=epts,
             gcv_df=sp_cv$df, sp_grid=predict(sp_cv, grid)$y,
             mse_over=mse_grid(fit_df(3)), mse_gcv=mse_grid(predict(sp_cv,grid)$y),
             mse_under=mse_grid(fit_df(30))), "res_cv.rds")
