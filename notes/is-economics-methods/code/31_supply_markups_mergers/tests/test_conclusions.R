# tests/test_conclusions.R -- the conclusions of chapter 31, checked on the stored results.
# Run from the code directory:  Rscript tests/test_conclusions.R
suppressPackageStartupMessages(library(data.table))
K <- readRDS("conduct.rds"); M <- readRDS("merger.rds"); r <- M$res; rv <- K$rv
D <- readRDS("../30_demand_blp/demand_dgp.rds"); B <- readRDS("../30_demand_blp/demand_blp.rds"); dt <- D$dt; setkey(dt, t, j)
J <- D$J; Tm <- D$Tm; P <- matrix(dt$p, J); X1 <- matrix(dt$x1, J); S <- matrix(dt$s, J)

## ---- backed-out costs (Sections 1, 3.1, 4.1, 6.1, 6.2) ----
# each set of costs solves its own first-order condition s = (H o Delta)(p - mc) in every market
ai <- B$alpha - B$sigma_p * D$nu_p
foc <- vapply(seq_len(Tm), function(t) {
  V <- sweep(outer(B$sigma_x1 * D$nu_x1, X1[, t]) + outer(B$sigma_p * D$nu_p, P[, t]), 2, B$delta_hat[, t], "+")
  q <- exp(V) / (1 + rowSums(exp(V))); Del <- diag(colMeans(ai * q)) - crossprod(q, ai * q) / nrow(q)
  c(max(abs(diag(Del) * (P[, t] - K$mc_bert[, t]) - S[, t])), max(abs(Del %*% (P[, t] - K$mc_coll[, t]) - S[, t])))
}, numeric(2))
stopifnot(max(foc) < 1e-8)
# Bertrand: every cost positive, median within 5% of the true median; collusion: nearly every cost negative
stopifnot(all(K$mc_bert > 0), abs(median(K$mc_bert) / median(dt$mc) - 1) < 0.05,
          median(K$mc_coll) < 0, mean(K$mc_coll <= 0) > 0.99)

## ---- conduct: the fit comparison favors Bertrand, the Rivers-Vuong test does not reject equal fit (Sections 4.5, 6.2) ----
crit <- qnorm(0.975)
stopifnot(K$Qb < K$Qc, round(log10(K$Qc / K$Qb)) == 4)
stopifnot(rv$stat_cluster < 0, abs(rv$stat_cluster) < crit, rv$stat_indep < -crit, rv$se_cluster > rv$se_indep)
# the collusive cost moves with the rivals' cost shifter, the Bertrand cost does not; the t statistic of the
# collusive cost is short of the 2 x 1.96 that a rejection of equal fit takes when the Bertrand objective is near zero
stopifnot(abs(rv$iv_bert[["t"]]) < crit, rv$iv_coll[["t"]] > crit, rv$iv_coll[["t"]] < 2 * crit)

## ---- merger (Sections 4.2 to 4.4, 6.3, 6.4) ----
rise2 <- vapply(r, `[[`, 0, "dP2"); loss <- -vapply(r, `[[`, 0, "dCS")
# IV-logit understates the price rise of brand 2 by a quarter and the loss of consumers by about 27%; BLP is close
stopifnot(rise2[["logit"]] < rise2[["blp"]], rise2[["blp"]] < rise2[["true"]],
          round(1 - rise2[["logit"]] / rise2[["true"]], 2) == 0.25, round(1 - loss[["logit"]] / loss[["true"]], 2) == 0.27,
          1 - rise2[["blp"]] / rise2[["true"]] < 0.10, 1 - loss[["blp"]] / loss[["true"]] < 0.10)
# brand 2 rises more than brand 1, and the rivals barely move (by less than half a percent)
for (m in r) stopifnot(m$dP2 > m$dP1, m$dP1 > 0, m$dPr > 0, m$dPr < 0.005, m$guppi2 > m$guppi1, m$dCS < 0)
# GUPPI of brand 2 against its price rise: close under the true and the BLP demand, clearly above it under IV-logit
stopifnot(abs(r$true$dP2 / r$true$guppi2 - 1) < 0.03, abs(r$blp$dP2 / r$blp$guppi2 - 1) < 0.03, r$logit$dP2 / r$logit$guppi2 < 0.90)

## ---- efficiency threshold: the median price change of brand 2 falls in the cost cut and crosses zero at e_star ----
hi <- which(K$dP2e < 0)[1]
stopifnot(all(diff(K$dP2e) < 0), K$effs[hi - 1] < K$e_star, K$e_star < K$effs[hi], abs(K$dP2e[1] - r$blp$dP2) < 1e-8)
cat("test_conclusions: OK\n")
