# ------------------------------------------------------------------
# tests/search_model.R -- helpers of the tests: the functions of 02_estimate.R
# that describe the search model, taken from the script itself, and an
# independent simulator of the same model.
# ------------------------------------------------------------------
truth <- readRDS("truth.rds"); res <- readRDS("res_estimate.rds"); lumen <- readRDS("lumen_log.rds")
prices <- lumen$prices; J <- length(prices); o0 <- truth$o0
p_hat <- c(res$g_hat, res$a_hat, log(res$c_hat)); p_true <- c(truth$gamma, truth$alpha, log(truth$c))

## Evaluate the definitions of the named functions in 02_estimate.R, nothing else.
wanted <- c("Emax", "solve_z", "avg_prod", "expected_moments")
for (e in parse("02_estimate.R"))
  if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]]) && as.character(e[[2]]) %in% wanted) eval(e)
stopifnot(all(wanted %in% ls()))

## n consumers: display orders, match values by position, outside options
draw_consumers <- function(n) {
  list(ord = matrix((order(rep(1:n, J), runif(n * J)) - 1) %/% n + 1, n, J, byrow = TRUE),
       eps = matrix(-log(-log(runif(n * J))), n, J), u0 = o0 - log(-log(runif(n))))
}
## per consumer: depth, bought (0 or 1), price paid (0 without a purchase), stop after one
simulate <- function(D, p) {
  mu <- p[1] - p[2] * prices; z <- solve_z(mu, exp(p[3])); n <- length(D$u0)
  best <- rep(-Inf, n); prod <- integer(n); depth <- integer(n); active <- seq_len(n)
  for (r in 1:J) {
    j <- D$ord[cbind(active, r)]; u <- mu[j] + D$eps[cbind(active, r)]; up <- u > best[active]
    best[active[up]] <- u[up]; prod[active[up]] <- j[up]; depth[active] <- r
    active <- active[pmax(D$u0[active], best[active]) < z]
    if (length(active) == 0) break
  }
  bought <- best > D$u0
  cbind(depth = depth, bought = bought, paid = ifelse(bought, prices[prod], 0), one = depth == 1)
}
moments <- function(M) c(mean(M[, 1]), mean(M[, 2]), sum(M[, 3]) / sum(M[, 2]), mean(M[, 4]))
influence <- function(M) {
  m <- moments(M)
  cbind(M[, 1] - m[1], M[, 2] - m[2], (M[, 3] - m[3] * M[, 2]) / m[2], M[, 4] - m[4])
}
