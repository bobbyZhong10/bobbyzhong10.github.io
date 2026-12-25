# ============================================================================
# 06_curse.R  --  the curse of dimensionality: local methods degrade fast as
# the number of regressors grows. (a) the edge-length a neighborhood must span
# to hold a fixed fraction of the data; (b) kernel regression of the same
# function in 1, 2, 3 and 5 dimensions at fixed n: the neighborhood empties, a
# wider one refills it only in part and adds bias, and the MSE grows.
# ============================================================================

## (a) edge length e_d(r) = r^(1/d) to capture fraction r of a unit hypercube
r <- 0.10
ds <- c(1, 2, 5, 10)
edge <- r^(1/ds)
cat("=== to capture 10% of the data, a cube must span this fraction per side ===\n")
for (i in seq_along(ds))
  cat(sprintf("  d = %2d :  edge = %.3f  (of the [0,1] range)\n", ds[i], edge[i]))
cat("  => in d=10 you must span 80% of every axis to grab 10% of the points:\n")
cat("     'local' is no longer local.\n")

## (b) Nadaraya-Watson at the origin vs dimension d, fixed n
## The outcome is cos(2 x_1) plus noise. Regressors 2 to d are irrelevant; the analyst does
## not know it and uses one bandwidth for all regressors (Gaussian product kernel). The
## function to be estimated is the same for every d; only the number of regressors changes.
## Given the regressors, mhat(0) = sum(w y)/sum(w). Over the noise, its mean error is
## e = sum(w (m(x) - m(0)))/sum(w) and its variance is sigma^2 / eff, where
## eff = sum(w)^2/sum(w^2) is the effective number of observations. Only the regressors are
## drawn, the same samples for every bandwidth of the grid. For each d the bandwidth is the one
## with the smallest MSE on the grid. About ten minutes of run time.
set.seed(72)
n <- 2000; sigma <- 0.3; R <- 400000
m    <- function(x1) cos(2 * x1)
dims <- c(1, 2, 3, 5)
hs   <- seq(4, 30) / 100
one_dim <- function(d) {
  s_e <- s_e2 <- s_v <- s_q2 <- s_eff <- numeric(length(hs))
  for (r in seq_len(R)) {
    X   <- matrix(runif(n * d, -1, 1), n, d)
    W   <- exp(-0.5 * tcrossprod(rowSums(X^2), 1 / hs^2))   # n x |hs|, kernel weights at the origin
    sw  <- colSums(W)
    e   <- drop(crossprod(W, m(X[, 1]) - m(0))) / sw
    eff <- sw^2 / colSums(W^2)
    q   <- e^2 + sigma^2 / eff                              # squared error, averaged over the noise
    s_e <- s_e + e; s_e2 <- s_e2 + e^2; s_v <- s_v + sigma^2 / eff
    s_q2 <- s_q2 + q^2; s_eff <- s_eff + eff
  }
  mse <- (s_e2 + s_v) / R; bias2 <- (s_e / R)^2
  cbind(mse = mse, bias2 = bias2, variance = mse - bias2, eff = s_eff / R,
        mse_se = sqrt((s_q2 / R - mse^2) / R))              # simulation standard error of the MSE
}
by_dim <- lapply(dims, one_dim)
best   <- sapply(by_dim, function(b) which.min(b[, "mse"]))
at     <- function(j, v) mapply(function(b, k) b[[k, v]], by_dim, j)
i1     <- rep(best[1], length(dims))                        # the best bandwidth of d = 1, kept for every d
curse  <- rbind(eff_h1 = at(i1, "eff"), h_best = hs[best], eff_best = at(best, "eff"),
                bias2 = at(best, "bias2"), variance = at(best, "variance"), mse = at(best, "mse"),
                mse_se = at(best, "mse_se"))
colnames(curse) <- dims
cat(sprintf("\n=== NW at x = 0 vs dimension d (n = %d fixed, %.0f draws) ===\n", n, R))
for (i in seq_along(dims))
  cat(sprintf(paste0("  d = %d :  eff. obs. at h = %.2f: %6.2f | best h = %.2f: eff. obs. %6.2f,",
                     " bias^2 %.5f, variance %.5f, MSE %.5f (sim. SE %.1e)\n"),
              dims[i], hs[best[1]], curse["eff_h1", i], curse["h_best", i], curse["eff_best", i],
              curse["bias2", i], curse["variance", i], curse["mse", i], curse["mse_se", i]))
cat(sprintf("  => the MSE grows %.1fx from d = 1 to d = 5: the same function, the same sample size.\n",
            curse["mse", 4] / curse["mse", 1]))

saveRDS(list(ds = ds, edge = edge, dims = dims, n = n, sigma = sigma, draws = R, hs = hs,
             by_dim = by_dim, curse = curse), "res_curse.rds")
