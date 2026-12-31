# =====================================================================
# 28_interference_marketplace_experiments / 10_surrogate_page.R
# The code printed in Section 6.8 (case 2, index on x and w1), run after 09. The two blocks below are the two code
# blocks of the page, line by line; tests/test_surrogate.R compares their results with res_surrogate.rds.
# Seeds: none.  Run from this directory:  Rscript 10_surrogate_page.R
# =====================================================================
## ---- block 1: the index and its standard error ----
source("surrogate_fns.R")
s <- surrogate_case(readRDS("vela_surrogate.rds"), 2)       # case 2: a second channel, satisfaction
E <- s$E; H <- s$H                                          # experiment (20,000 users) and history (5,000 users)
fit <- lm(y ~ x + w1, H)                                    # the index: fitted on the history only
psi <- coef(fit)[-1]; V_psi <- vcov(fit)[-1, -1]
W1 <- as.matrix(E[E$d == 1, names(psi)]); W0 <- as.matrix(E[E$d == 0, names(psi)])
eta <- colMeans(W1) - colMeans(W0)                          # effects on the covariate and the surrogate
V_eta <- var(W1) / nrow(W1) + var(W0) / nrow(W0)
est <- sum(eta * psi)
se_fixed <- sqrt(drop(psi %*% V_eta %*% psi))               # treats the index as known
se <- sqrt(se_fixed^2 + drop(eta %*% V_psi %*% eta))        # adds the sampling error of the history
round(c(est = est, se = se, se_fixed = se_fixed), 2)
## ---- block 2: the corrected estimate ----
f <- drop(as.matrix(E[, names(psi)]) %*% psi)               # prediction for every user of the experiment
arm <- function(a) {
  i <- E$d == a; L <- i & E$lab == 1; U <- i & E$lab == 0   # L: the random tenth followed to week 12
  q <- sum(L) / sum(i)
  c(mean(f[i]) + mean((E$y - f)[L]),
    var((E$y - (1 - q) * f)[L]) / sum(L) + (1 - q)^2 * var(f[U]) / sum(U))
}
a1 <- arm(1); a0 <- arm(0)
corrected <- c(est = a1[1] - a0[1], se = sqrt(a1[2] + a0[2]))
round(corrected, 2)
