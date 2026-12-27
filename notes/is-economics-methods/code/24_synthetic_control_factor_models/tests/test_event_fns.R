# tests/test_event_fns.R
# Unit tests for event_fns.R (event studies with stock returns). Run from the code directory:
#   Rscript tests/test_event_fns.R      (a few seconds; needs no stored result)
# Part 1: the hand-written estimators against lm(), predict() and brute force.
# Part 2: the variance formula of Proposition 4 and the exact sd of the mean CAR against simulation-free
#         matrix algebra. Part 3: the seven statistics against their definitions, computed the long way.
# Part 4: the vectorised Monte Carlo batch gives the same statistics as ev_panel() + ev_tests().
source("event_fns.R")
near <- function(a, b, tol = 1e-9) all(abs(a - b) < tol)
set.seed(24051)
f <- rnorm(160, 0.04, 1); y <- 0.1 + 1.3 * f + rnorm(160, 0, 2); est <- 1:120; ev <- 131:133

## ---- Part 1: normal-return models ----------------------------------------------------
d <- data.frame(y = y, f = f); m <- lm(y ~ f, d[est, ]); fit <- ev_fit(y, f, est, ev, "market")
stopifnot(near(fit$b, coef(m)), near(fit$s2, summary(m)$sigma^2), fit$df == 118,
          near(fit$ar[ev], y[ev] - predict(m, d[ev, ])), near(fit$car, sum(y[ev] - predict(m, d[ev, ]))))
fm <- ev_fit(y, f, est, ev, "mean")
stopifnot(near(fm$car, sum(y[ev] - mean(y[est]))), near(fm$s2, var(y[est])), near(fm$c, 3 + 9 / 120))
fa <- ev_fit(y, f, est, ev, "adjusted")
stopifnot(near(fa$car, sum(y[ev] - f[ev])), near(fa$c, 3), near(fa$s2, var((y - f)[est])))
# one event day: the forecast standard error of predict.lm
f1 <- ev_fit(y, f, est, 131, "market"); pr <- predict(m, d[131, ], se.fit = TRUE)
stopifnot(near(sqrt(f1$s2 * f1$c), sqrt(pr$se.fit^2 + pr$residual.scale^2)))

## ---- Part 2: variance ------------------------------------------------------------------
w <- ev_weights(f, est, ev); fb <- mean(f[est]); ssf <- sum((f[est] - fb)^2)
stopifnot(near(sum(w$w * y), fit$car),                                        # CAR is linear in the returns
          near(w$c, 3 + 9 / 120 + sum(f[ev] - fb)^2 / ssf))                   # Proposition 4
# covariance of the abnormal returns of two event days: a'(X'X)^(-1)b = 1/T_E + (f - fb)(f' - fb)/ssf
X <- cbind(1, f); P <- X[ev, ] %*% solve(crossprod(X[est, ])) %*% t(X[ev, ])
stopifnot(near(P, 1 / 120 + outer(f[ev] - fb, f[ev] - fb) / ssf), near(sum(diag(3) + P), w$c))
# exact sd of the mean CAR against the full covariance matrix of the returns
G <- c(131L, 141L, 131L); sg <- c(1, 2, 3); rho <- 0.3; ew <- c(-130L, -11L); vw <- c(-1L, 1L)
W <- sapply(G, function(g) ev_weights(f, g + ew[1]:ew[2], g + vw[1]:vw[2])$w)
Om <- (rho * outer(sg, sg) + (1 - rho) * diag(sg^2)) %x% diag(160); wv <- c(W) / 3
stopifnot(near(ev_exact_sd(f, G, ew, vw, sg, rho), sqrt(drop(t(wv) %*% Om %*% wv))))

## ---- Part 3: the statistics, the long way -----------------------------------------------
dd <- s5_design(); dd$n_firms <- 6L; dd$n_days <- 200L; dd$shared_event <- 151L        # a small panel
S <- gen_S5(24052, dd); Y <- ev_add_effect(S$Y0, S$G_spread, c("0" = 1))
p <- ev_panel(Y, S$f, S$G_spread, dd$est_w, dd$ev_w); tt <- ev_tests(p); N <- 6
s <- p$car / sqrt(p$s2 * p$c)
stopifnot(near(tt$stat[["cs"]], t.test(p$car)$statistic), near(tt$p[["cs"]], t.test(p$car)$p.value),
          near(tt$stat[["bmp"]], t.test(s)$statistic), near(tt$p[["bmp"]], t.test(s)$p.value),
          near(tt$stat[["patell"]], sum(s) / sqrt(N * 118 / 116)))
Cr <- crossprod(sweep(p$AR_est, 2, sqrt(colSums(p$AR_est^2)), "/")); rb <- mean(Cr[upper.tri(Cr)])
stopifnot(near(colMeans(p$AR_est), 0), near(tt$rbar, rb), near(tt$rbar, mean(cor(p$AR_est)[upper.tri(Cr)])),
          near(tt$stat[["kp"]], tt$stat[["bmp"]] * sqrt((1 - rb) / (1 + (N - 1) * rb))))
K <- sapply(1:N, function(i) rank(c(p$AR_est[, i], p$AR_ev[, i])))
stopifnot(near(tt$stat[["rank"]], sqrt(N) * (mean(K[121:123, ]) - 62) / sqrt(124 * 120 / 36)),
          near(tt$stat[["rank_ts"]], (mean(K[121:123, ]) - 62) / sqrt(mean((rowMeans(K) - 62)^2) / 3)))
# variance of the mean of 3 ranks drawn without replacement from 1..7: brute force over all subsets
sub <- colMeans(combn(7, 3)); stopifnot(near(mean((sub - 4)^2), (7 + 1) * (7 - 3) / (12 * 3)))
# one shared event date: the portfolio t is the forecast t of one regression, that of the mean return
Gs <- rep(131L, N); Ys <- ev_add_effect(S$Y0, Gs, c("0" = 1)); ps <- ev_panel(Ys, S$f, Gs, dd$est_w, dd$ev_w)
fp <- ev_fit(rowMeans(Ys), S$f, 1:120, 130:132)
stopifnot(near(ev_tests(ps)$stat[["ts"]], fp$scar), near(ev_tests(ps)$est, fp$car), near(ps$c, fp$c))

# the conformal p-value agrees with conformal_p() of sc_fns.R over all permutations
source("sc_fns.R"); set.seed(24054)
for (r in 1:5) { u <- rnorm(24); stopifnot(near(ev_conformal(u, 3), conformal_p(u, rep(0, 24), T0 = 21, scheme = "iid", n_perm = Inf))) }

## ---- Part 4: the Monte Carlo batch ---------------------------------------------------------
# rebuild the draws of a batch of 4 and run the one-sample functions on each replication
B <- 4L; bt <- ev_mc_batch(24053, B, S); set.seed(24053); H <- matrix(rnorm(200 * B), 200, B)
eps <- lapply(1:N, function(i) matrix(rnorm(123 * B), 123, B)); ee <- c(-130:-11, -1:1)
for (b in 1:B) for (wd in c("spread", "variance", "shared")) {
  G <- if (wd == "shared") S$G_shared else S$G_spread
  U <- matrix(0, 200, N)
  for (i in 1:N) { U[G[i] + ee, i] <- S$sigma[i] * (sqrt(dd$rho) * H[G[i] + ee, b] + sqrt(1 - dd$rho) * eps[[i]][, b])
                   if (wd == "variance") U[G[i], i] <- 2 * U[G[i], i] }
  o <- ev_tests(ev_panel(U, S$f, G, dd$est_w, dd$ev_w))
  stopifnot(near(o$stat, bt[[wd]]$stat[b, names(o$stat)], 1e-8), near(o$p, bt[[wd]]$pval[b, names(o$p)], 1e-8),
            near(o$est, bt[[wd]]$mean_car[b], 1e-8), near(o$rbar, bt[[wd]]$rbar[b], 1e-8))
  q <- ev_panel(U, S$f, G, dd$est_w, dd$ev_w); stopifnot(near(bt[[wd]]$bmp0[b], t.test(q$car / (S$sigma * sqrt(q$c)))$statistic, 1e-8))
}
cat("test_event_fns: OK\n")
