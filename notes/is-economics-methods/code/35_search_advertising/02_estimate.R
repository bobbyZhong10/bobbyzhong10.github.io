# ------------------------------------------------------------------
# 02_estimate.R -- recovering price sensitivity and the search cost
# in the Lumen log, three ways.
#
#   (1) naive full-information conditional logit: choice set = all J
#       shown products. Attenuated, because consumers never inspect
#       most of the cheap options further down the list.
#   (2) inspected-set conditional logit: choice set = the products the
#       consumer actually inspected. OVER-corrects: the inspected set
#       is itself selected by the optimal stopping rule (a consumer who
#       meets a cheap high-match option early stops early), exaggerating
#       the price-purchase link.
#   (3) structural sequential-search estimator by simulated method of
#       moments (SMM): simulate the full search-and-purchase model at
#       candidate (gamma, alpha, c) and match data moments (mean search
#       depth, buy rate, mean purchased price, share stopping after one
#       inspection). Brings the price coefficient close to the truth and also
#       estimates the search cost. The outside-option location o0 is fixed at its normalized
#       value. Common random numbers keep the draws fixed across
#       evaluations. The simulated choices are discrete, so the objective
#       is a step function; Nelder-Mead therefore runs from ten starting
#       points and is restarted from each point where it stops. The
#       standard errors come from the sandwich formula for simulated
#       moments.
#
# The two logits are also computed on a simulated population of ten
# million consumers, which separates their bias from the sampling error of
# the 8,000 consumers in the log.
# ------------------------------------------------------------------
library(data.table)
library(survival)

# Rscript writes spaces in --file= as "~+~"; decode them so paths with spaces work.
code_dir <- dirname(normalizePath(gsub("~+~", " ", sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE)))
d      <- readRDS(file.path(code_dir, "lumen_log.rds"))
truth  <- readRDS(file.path(code_dir, "truth.rds"))
log_dt <- d$log; setDT(log_dt)
prices <- d$prices; J <- length(prices); o0 <- truth$o0

buyers <- log_dt[, .(any = max(bought)), by = cons][any == 1, cons]

## ---- (1) naive full-information conditional logit ---------------
naive <- copy(log_dt[cons %in% buyers]); naive[, cs := cons]
m_naive <- clogit(bought ~ price + strata(cs), data = naive)
a_naive <- -coef(m_naive)["price"]; se_naive <- sqrt(vcov(m_naive)["price", "price"])

## ---- (2) inspected-set conditional logit ------------------------
insp <- copy(log_dt[cons %in% buyers & inspected == 1]); insp[, cs := cons]
m_insp <- clogit(bought ~ price + strata(cs), data = insp)
a_insp <- -coef(m_insp)["price"]; se_insp <- sqrt(vcov(m_insp)["price", "price"])

## ---- data moments -----------------------------------------------
n_insp   <- d$n_insp; buy <- as.integer(d$buy_prod > 0)
purch_pr <- prices[d$buy_prod[d$buy_prod > 0]]
m_data <- c(depth = mean(n_insp), buy = mean(buy),
            price = mean(purch_pr), p1 = mean(n_insp == 1))

## ---- structural SMM (common random numbers) ---------------------
set.seed(2100)
N <- 6000
ordL <- lapply(1:N, function(i) sample(J))
G    <- matrix(-log(-log(matrix(runif(N * J), N, J))), N, J)
U0   <- o0 - log(-log(runif(N)))

## Reservation value: solve cc = E[max(u - z, 0)]. The expectation is the
## integral of 1 - F(u) from z to infinity, as in 01_dgp.R; mu holds the
## mean utilities of the J products.
Emax <- function(z, mu) {
  integrate(function(u) sapply(u, function(v) mean(1 - exp(-exp(mu - v)))),
            z, Inf, rel.tol = 1e-10)$value
}
solve_z <- function(mu, cc) {
  uniroot(function(z) Emax(z, mu) - cc, c(-8, 25), tol = 1e-10)$root
}

sim_moments <- function(g, a, cc) {
  mu <- g - a * prices
  z <- tryCatch(solve_z(mu, cc), error = function(e) NA_real_)
  if (is.na(z)) return(rep(NA_real_, 4))
  dep <- integer(N); bj <- integer(N)
  for (i in 1:N) {
    ord <- ordL[[i]]; bp <- -Inf; jj <- 0L; k <- 0L
    for (r in 1:J) {
      j <- ord[r]; u <- mu[j] + G[i, r]; k <- k + 1L
      if (u > bp) { bp <- u; jj <- j }
      if (max(U0[i], bp) >= z) break
    }
    dep[i] <- k; bj[i] <- if (bp > U0[i]) jj else 0L
  }
  c(mean(dep), mean(bj > 0), mean(prices[bj[bj > 0]]), mean(dep == 1))
}

W <- diag(1 / m_data^2)
obj <- function(p) {
  ms <- sim_moments(p[1], p[2], exp(p[3]))
  if (any(is.na(ms))) return(1e6)
  dv <- ms - m_data; as.numeric(dv %*% W %*% dv)
}

## Ten starting points (gamma, alpha, c): two fixed ones and eight uniform
## draws from the box gamma in [1, 5], alpha in [0.01, 0.06], c in [0.1, 1].
set.seed(35)
starts <- rbind(c(2.5, 0.02, 0.30), c(3.2, 0.04, 0.50),
                cbind(runif(8, 1, 5), runif(8, 0.01, 0.06), runif(8, 0.1, 1)))
## parscale puts alpha on the scale of the other two parameters inside the
## optimizer. From each start, Nelder-Mead runs again from the point where
## it stopped until the objective no longer falls.
search_from <- function(st) {
  p <- c(st[1], st[2], log(st[3])); v <- obj(p); runs <- 0L
  repeat {
    f <- optim(p, obj, method = "Nelder-Mead",
               control = list(maxit = 500, reltol = 1e-9,
                              parscale = c(1, 0.01, 1)))
    runs <- runs + 1L
    if (f$value >= v) break
    p <- f$par; v <- f$value
  }
  c(gamma = p[1], alpha = p[2], c = exp(p[3]), obj = v, runs = runs)
}
ends <- t(apply(starts, 1, search_from))
smm_search <- data.frame(gamma0 = starts[, 1], alpha0 = starts[, 2],
                         c0 = starts[, 3], ends)
best  <- which.min(smm_search$obj)     # the estimate: lowest objective
g_hat <- smm_search$gamma[best]; a_hat <- smm_search$alpha[best]
c_hat <- smm_search$c[best]
sc_dollars <- c_hat / a_hat          # search cost per inspection in dollars

## ---- standard errors of the SMM estimates -----------------------
## Sandwich formula with the weight matrix W of the objective (four moments
## and three parameters, so the variance depends on W):
##   V = (D'WD)^(-1) D'W S W D (D'WD)^(-1) (1/n_log + 1/N).
## S is the covariance matrix of the moments of one consumer, estimated from
## the log. 1/n_log counts the sampling error of the consumers in the log and
## 1/N the simulation error of the N simulated consumers. D is the derivative
## of the expected moments with respect to (gamma, alpha, log c). The
## simulated moments are step functions of the parameters, so D comes from the
## expected moments, which are smooth and, with Gumbel shocks, have a closed
## form given the reservation value z.

## avg_prod(x)[r + 1] averages the product of r elements of x over all subsets
## of r elements. With x = P(u_j < z) and a random display order, it is the
## probability that the first r products in the order all fall short of z.
avg_prod <- function(x) {
  e <- 1
  for (v in x) e <- c(e, 0) + c(0, e * v)
  e / choose(length(x), 0:length(x))
}
expected_moments <- function(p) {
  mu <- p[1] - p[2] * prices; z <- solve_z(mu, exp(p[3]))
  F0 <- exp(-exp(o0 - z)); Fj <- exp(-exp(mu - z))   # P(u0 < z), P(u_j < z)
  w0 <- exp(o0); wj <- exp(mu)
  go <- F0 * avg_prod(Fj)[2:J]                       # P(depth > r), r = 1, ..., J - 1
  ## three ways to buy product j: the outside option is above z and j, the one
  ## product opened, beats it; the outside option is below z and j is the first
  ## product above z; nothing reaches z and j is the best option of all
  only  <- (1 - F0 - w0 / (w0 + wj) * (1 - F0 * Fj)) / J
  clear <- F0 * (1 - Fj) * sapply(1:J, function(j) sum(avg_prod(Fj[-j]))) / J
  none  <- F0 * prod(Fj) * wj / (w0 + sum(wj))
  pb <- only + clear + none                          # P(buy j)
  c(depth = 1 + sum(go), buy = sum(pb), price = sum(pb * prices) / sum(pb), p1 = 1 - go[1])
}

p_hat <- c(g_hat, a_hat, log(c_hat)); h <- c(1e-3, 1e-5, 1e-3)
D_smm <- sapply(1:3, function(k) {
  e <- replace(numeric(3), k, h[k])
  (expected_moments(p_hat + e) - expected_moments(p_hat - e)) / (2 * h[k])
})
## Contribution of each consumer in the log to the four moments. The mean price
## among buyers is a ratio of two means, hence the division by the buy rate.
n_log <- length(n_insp)
paid  <- numeric(n_log); paid[buy == 1] <- purch_pr
psi   <- cbind(n_insp - m_data["depth"], buy - m_data["buy"],
               buy * (paid - m_data["price"]) / m_data["buy"], (n_insp == 1) - m_data["p1"])
S_mom <- crossprod(psi) / n_log
B_smm <- solve(t(D_smm) %*% W %*% D_smm, t(D_smm) %*% W)
V_smm <- B_smm %*% S_mom %*% t(B_smm) * (1 / n_log + 1 / N)
## delta method for c (estimated in logs) and for c / alpha
grad   <- rbind(alpha = c(0, 1, 0), c = c(0, 0, c_hat), gamma = c(1, 0, 0),
                c_alpha = c(0, -c_hat / a_hat^2, c_hat / a_hat))
se_smm <- sqrt(diag(grad %*% V_smm %*% t(grad)))
m_sim  <- setNames(sim_moments(g_hat, a_hat, c_hat), names(m_data))

## ---- the two logits on a large simulated population --------------
## The true parameters generate ten million consumers in blocks of one
## million. A conditional logit depends on the data only through the counts
## of purchases by choice set and product, so only the counts are kept. An
## inspected set is coded as the sum of 2^(j - 1) over its products j.
set.seed(2101)
n_block <- 1e6; n_blocks <- 10; n_sets <- 2^J - 1
mu_true <- truth$gamma - truth$alpha * prices
count_block <- function(n, z) {
  ord  <- matrix((order(rep(1:n, J), runif(n * J)) - 1) %/% n + 1, n, J, byrow = TRUE)
  u0   <- o0 - log(-log(runif(n)))
  best <- rep(-Inf, n); bj <- integer(n); set <- integer(n); act <- 1:n
  for (r in 1:J) {
    j  <- ord[act, r]; u <- mu_true[j] - log(-log(runif(length(act))))
    up <- u > best[act]
    best[act[up]] <- u[up]; bj[act[up]] <- j[up]
    set[act] <- set[act] + 2^(j - 1)
    act <- act[pmax(u0[act], best[act]) < z]
    if (length(act) == 0) break
  }
  b <- best > u0
  matrix(tabulate((set[b] - 1) * J + bj[b], n_sets * J), J, n_sets)
}
counts <- matrix(0, J, n_sets)
for (b in 1:n_blocks) counts <- counts + count_block(n_block, truth$z_star)

## Conditional logit from the counts: member[j, s] says whether product j is
## in choice set s, n[j, s] counts purchases of j from s. The estimate equates
## the mean price paid with the mean price that the logit predicts.
clogit_counts <- function(n, member) {
  score <- function(a) {
    w <- member * exp(-a * (prices - mean(prices)))
    sum(colSums(n) * colSums(w * prices) / colSums(w)) - sum(n * prices)
  }
  uniroot(score, c(-0.1, 0.2), tol = 1e-12)$root
}
in_set <- outer(1:J, 1:n_sets, function(j, s) (s %/% 2^(j - 1)) %% 2)
a_naive_pop <- clogit_counts(matrix(rowSums(counts), J, 1), matrix(1, J, 1))
a_insp_pop  <- clogit_counts(counts, in_set)
gap <- function(a) 100 * (a / truth$alpha - 1)

cat("== Recovering price sensitivity (true alpha = 0.030) ==\n")
cat(sprintf("(1) naive full-info clogit alpha = %.4f (SE %.4f)  [attenuated]\n", a_naive, se_naive))
cat(sprintf("(2) inspected-set clogit  alpha = %.4f (SE %.4f)  [over-corrects]\n", a_insp, se_insp))
cat(sprintf("(3) structural SMM        alpha = %.4f (SE %.4f)\n", a_hat, se_smm["alpha"]))
cat(sprintf("    structural SMM gamma = %.3f (SE %.2f, true 2.90), c = %.3f (SE %.3f, true %.3f)\n",
            g_hat, se_smm["gamma"], c_hat, se_smm["c"], truth$c))
cat(sprintf("    search cost per inspection = c/alpha = $%.2f (SE %.2f)\n",
            sc_dollars, se_smm["c_alpha"]))
cat(sprintf("Gap from the truth in this log: naive %+.0f%%, inspected-set %+.0f%%, SMM %+.0f%%\n",
            gap(a_naive), gap(a_insp), gap(a_hat)))
cat(sprintf("Population of %.0f million: naive alpha = %.3f (%+.0f%%), inspected-set alpha = %.3f (%+.0f%%)\n",
            n_block * n_blocks / 1e6, a_naive_pop, gap(a_naive_pop), a_insp_pop, gap(a_insp_pop)))
cat("SMM search: starting point, end point, objective, Nelder-Mead runs\n")
print(smm_search, digits = 4)
cat(sprintf("Data moments : depth %.3f, buy %.3f, price %.2f, p1 %.3f\n",
            m_data[1], m_data[2], m_data[3], m_data[4]))
cat(sprintf("SMM  moments : %s\n", paste(round(m_sim, 3), collapse = ", ")))
cat(sprintf("Prominence (advertising) lift from randomized ranking = %.3f\n",
            truth$top_buy - truth$bot_buy))

saveRDS(list(a_naive = a_naive, se_naive = se_naive,
             a_insp = a_insp, se_insp = se_insp,
             g_hat = g_hat, a_hat = a_hat, c_hat = c_hat, sc_dollars = sc_dollars,
             se_smm = se_smm, V_smm = V_smm, D_smm = D_smm, S_mom = S_mom, n_sim = N,
             m_data = m_data, m_sim = m_sim, prom_lift = truth$top_buy - truth$bot_buy,
             smm_search = smm_search,
             n_pop = n_block * n_blocks,
             a_naive_pop = a_naive_pop, a_insp_pop = a_insp_pop),
        file.path(code_dir, "res_estimate.rds"))
cat("Saved res_estimate.rds\n")
