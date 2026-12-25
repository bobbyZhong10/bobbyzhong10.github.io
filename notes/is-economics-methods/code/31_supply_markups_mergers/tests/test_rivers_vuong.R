# tests/test_rivers_vuong.R -- the Rivers-Vuong statistic of 02_conduct_welfare_fig.R, recomputed by other routes.
# Run from the code directory:  Rscript tests/test_rivers_vuong.R
suppressPackageStartupMessages(library(data.table))
K <- readRDS("conduct.rds"); rv <- K$rv; dt <- copy(readRDS("../30_demand_blp/demand_dgp.rds")$dt); setkey(dt, t, j)
G <- uniqueN(dt$t); n <- nrow(dt); z <- dt[, sum(w) - w, by = t]$V1
X <- cbind(1, dt$w, dt$x1); yb <- as.vector(K$mc_bert); yc <- as.vector(K$mc_coll)
rel <- function(a, b) max(abs(a - b)) / max(abs(b))

# GMM objective with observation weights: cost regressors [1, w, x1], instruments [1, w, x1, z], weight (Z'Z/n)^{-1}
Z <- cbind(X, z)
gmm <- function(y, wt = rep(1, n)) {
  b <- solve(crossprod(X, wt * X), crossprod(X, wt * y)); g <- crossprod(Z, wt * (y - X %*% b)) / sum(wt)
  drop(crossprod(g, solve(crossprod(Z, wt * Z) / sum(wt), g)))
}
gap <- function(wt) gmm(yb, wt) - gmm(yc, wt)
stopifnot(rel(gmm(yb), K$Qb) < 1e-8, rel(gmm(yc), K$Qc) < 1e-10, rel(gap(rep(1, n)), rv$diff) < 1e-10)

# influence function: numerical derivative of the difference when the weight of one market moves; the sum of the
# influence values of a market is n times the derivative with respect to the common weight of its observations, at 1
h <- 1e-4
infl <- vapply(seq_len(G), function(m) { d <- h * (dt$t == m); (gap(1 + d) - gap(1 - d)) / (2 * h) }, numeric(1))
stopifnot(abs(sum(infl)) < 1e-8, rel(sqrt(G / (G - 1) * sum(infl^2)), rv$se_cluster) < 1e-6)
one <- vapply(seq_len(n), function(i) { d <- h * (seq_len(n) == i); (gap(1 + d) - gap(1 - d)) / (2 * h) }, numeric(1))
stopifnot(rel(sqrt(sum(one^2)), rv$se_indep) < 1e-6)
stopifnot(rel(rv$diff / rv$se_cluster, rv$stat_cluster) < 1e-12, rel(rv$diff / rv$se_indep, rv$stat_indep) < 1e-12)

# bootstrap of markets: its standard error agrees with the clustered one within 10%
set.seed(3101)
boot <- replicate(2000, gap(tabulate(sample.int(G, G, replace = TRUE), G)[dt$t]))
stopifnot(abs(sd(boot) / rv$se_cluster - 1) < 0.10)

# instrument coefficients and t statistics from the full regression with the clustered sandwich
reg <- function(y) {
  A <- solve(crossprod(Z)); b <- A %*% crossprod(Z, y); S <- rowsum(Z * drop(y - Z %*% b), dt$t)
  V <- A %*% crossprod(S) %*% A * G / (G - 1); c(b[4], b[4] / sqrt(V[4, 4]))
}
stopifnot(rel(reg(yb), unname(rv$iv_bert)) < 1e-8, rel(reg(yc), unname(rv$iv_coll)) < 1e-8)

# with the Bertrand objective near zero the statistic is about minus half the t statistic of the collusive cost
stopifnot(abs(rv$stat_cluster + rv$iv_coll[["t"]] / 2) < 0.05)
cat(sprintf("test_rivers_vuong: OK (clustered se %.4f, bootstrap of markets %.4f)\n", rv$se_cluster, sd(boot)))
