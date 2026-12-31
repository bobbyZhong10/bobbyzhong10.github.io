# ------------------------------------------------------------------
# tests/test_counts.R -- block M5: count_fns.R against closed forms, brute force and (when installed) packages;
# Theorems 9 and 10 in the population; the conclusions of Sections 3.9, 4.4 and 6.7.
# Run from the chapter code directory after 08_counts.R and 09_counts_mc.R (tests/run_tests.R does this).
# ------------------------------------------------------------------
source("m_fns.R"); source("count_fns.R")
rc <- readRDS("res_counts.rds"); mc <- readRDS("res_counts_mc.rds"); M5 <- readRDS("larkspur_M5.rds"); P5 <- rc$params
rel <- function(a, b) max(abs(a - b)) / max(abs(b)); has <- function(p) requireNamespace(p, quietly = TRUE)

## ---- data: seeds are new, the generators reproduce the saved samples ----------------------------------
old <- unlist(readRDS("truth.rds")$params$seed); new <- unlist(lapply(P5, `[`, c("seed", "seed_mc")))
stopifnot(!anyDuplicated(new), !any(new %in% c(old, old[["M3_grid"]] + 1:20, old[["M4_grid"]] + 1:20)))
for (nm in c("M5a", "M5b", "M5c")) { set.seed(P5[[nm]]$seed); stopifnot(identical(gen_M5(P5[[nm]]), M5[[nm]])) }
set.seed(P5$M5d$seed); stopifnot(identical(gen_M5d(P5$M5d), M5$M5d), all(M5$M5d$y[M5$M5d$open_true == 0] == 0))

## ---- the NB2 density of the page: a Poisson-gamma mixture, sums to one, mean mu, variance mu + eta^2 mu^2 ----
f_nb2 <- function(y, mu, e2) exp(-count_parts(y, rep(log(mu), length(y)), log(e2))$q)
stopifnot(rel(f_nb2(0:40, 3, 0.5), dnbinom(0:40, size = 2, mu = 3)) < 1e-12)
mix <- vapply(0:6, function(j) integrate(function(v) dpois(j, 3 * v) * dgamma(v, shape = 2, scale = 0.5), 0, Inf, rel.tol = 1e-10)$value, 0)
stopifnot(rel(mix, f_nb2(0:6, 3, 0.5)) < 1e-7)
pr <- f_nb2(0:2000, 3, 0.5); stopifnot(abs(sum(pr) - 1) < 1e-10, abs(sum(pr * 0:2000) - 3) < 1e-9, abs(sum(pr * (0:2000 - 3)^2) - (3 + 0.5 * 9)) < 1e-8)
stopifnot(abs(rc$zero_nb2 - f_nb2(0, 1, 4)) < 1e-12)
stopifnot(rel(count_parts(0:9, rep(1, 10), -Inf)$q, -dpois(0:9, exp(1), log = TRUE)) < 1e-12)

## ---- the scores are the derivatives of the losses; densities of the two-process models sum to one --------
d <- M5$M5d[1:400, ]; X <- cbind(1, d$D, d$x); y <- d$y; p7 <- c(-0.3, 0.6, 0.4, 1.2, -0.1, 0.3, -0.8)
chk <- function(parts, p) max(abs(colMeans(parts(p)$S) - numDeriv::grad(function(q) mean(parts(q)$q), p)))
stopifnot(chk(function(p) nb2_parts(p, y, X), p7[4:7]) < 1e-8, chk(function(p) nb1_parts(p, y, X), p7[4:7]) < 1e-8,
          chk(function(p) zi_parts(p, y, X), p7) < 1e-8, chk(function(p) zi_parts(p, y, X, TRUE), p7[1:6]) < 1e-8, chk(function(p) hurdle_parts(p, y, X), p7) < 1e-8)
yy <- 0:1500; X1 <- matrix(c(1, 1, 0.7), length(yy), 3, byrow = TRUE); mu <- exp(sum(X1[1, ] * p7[4:6])); op <- plogis(sum(X1[1, ] * p7[1:3]))
fz <- exp(-zi_parts(p7, yy, X1)$q); fh <- exp(-hurdle_parts(p7, yy, X1)$q); f0 <- (1 + exp(p7[7]) * mu)^(-exp(-p7[7]))
stopifnot(abs(sum(fz) - 1) < 1e-10, abs(sum(fh) - 1) < 1e-10, abs(fz[1] - (1 - op + op * f0)) < 1e-12, abs(1 - fh[1] - op) < 1e-12,
          abs(sum(fz * yy) - op * mu) < 1e-8, abs(sum(fz * yy) - mean_two(p7, X1[1, , drop = FALSE], "zi")) < 1e-8,        # E[y | x], zero-inflated
          abs(sum(fh * yy) - op * mu / (1 - f0)) < 1e-8, abs(sum(fh * yy) - mean_two(p7, X1[1, , drop = FALSE], "hurdle")) < 1e-8)   # E[y | x], hurdle
# the semi-elasticities of the page, against numerical derivatives of log E[y | x] in x
lm2 <- function(model) numDeriv::grad(function(x) log(mean_two(p7, cbind(1, 1, x), model)), 0.7)
df0 <- -(1 + exp(p7[7]) * mu)^(-exp(-p7[7]) - 1)                                                                     # f0'(mu)
stopifnot(abs(lm2("zi") - (p7[6] + (1 - op) * p7[3])) < 1e-8, abs(lm2("hurdle") - ((1 - op) * p7[3] + p7[6] * (1 + mu * df0 / (1 - f0)))) < 1e-8)

## ---- NB1: the score of the page (a finite sum over j < y) --------------------------------------------------
dl <- 1.8; sum_j <- vapply(y, function(k) if (k == 0) 0 else sum(1 / (exp(0.9) / dl + 0:(k - 1))), 0)
stopifnot(max(abs(nb1_parts(c(0.9, log(dl)), y, matrix(1, length(y), 1))$S[, 1] - exp(0.9) / dl * (log(1 + dl) - sum_j))) < 1e-9)

## ---- fit_q: same solution with a fixed Hessian and from other starting values ----------------------------------
n <- 1500; d <- M5$M5d[1:n, ]; X <- cbind(1, d$D, d$x); y <- d$y; w <- rep(1 / n, n); st <- c(P5$M5d$kappa, P5$M5d$beta, log(P5$M5d$eta2))
fz <- fit_q(function(p) zi_parts(p, y, X), c(0, 0, 0, log(mean(y)), 0, 0, 0), w); fzH <- fit_q(function(p) zi_parts(p, y, X), st, w, rc$popd$zinb$A)
fh <- fit_q(function(p) hurdle_parts(p, y, X), c(0, 0, 0, log(mean(y)), 0, 0, 0), w); fhH <- fit_q(function(p) hurdle_parts(p, y, X), st, w, rc$popd$hurdle$A)
stopifnot(fz$converged, fh$converged, max(abs(fz$est - fzH$est)) < 1e-6, max(abs(fh$est - fhH$est)) < 1e-6, max(abs(colMeans(fz$S))) < 1e-8,
          rel(vcov_q(fz, n), m_vcov(fz$S, fz$A)) < 1e-10)
# the first part of the hurdle model is a logit of y > 0
stopifnot(max(abs(fh$est[1:3] - coef(glm.fit(X, as.numeric(y > 0), family = binomial(), control = list(epsilon = 1e-12))))) < 1e-6)
# fitted counts add up: PPML matches the mean of y in both arms of D
b <- glm.fit(X, y, family = poisson(), control = list(epsilon = 1e-12, maxit = 100))$coefficients
stopifnot(max(abs(tapply(exp_mean(X, b) - y, d$D, mean))) < 1e-8)

## ---- against packages, only when they are installed -------------------------------------------------------------
da <- M5$M5a; sa <- rc$sample$M5a$nb2
if (has("MASS")) {
  g <- MASS::glm.nb(y ~ x, data = da, control = glm.control(epsilon = 1e-12, maxit = 100))
  stopifnot(max(abs(coef(g) - sa$est[1:2])) < 1e-6, abs(g$theta * exp(sa$est[3]) - 1) < 1e-5, rel(sqrt(diag(vcov(g))), sa$se_default) < 1e-5,
            rel(sqrt(diag(sandwich::sandwich(g))), sa$se_robust) < 1e-5)
}
if (has("pscl")) {
  z <- pscl::zeroinfl(y ~ D + x, data = d, dist = "negbin", control = pscl::zeroinfl.control(reltol = 1e-14))
  h <- pscl::hurdle(y ~ D + x, data = d, dist = "negbin", control = pscl::hurdle.control(reltol = 1e-14))
  stopifnot(max(abs(c(-z$coefficients$zero, z$coefficients$count, -log(z$theta)) - fz$est)) < 1e-3,          # zeroinfl: logit of a structural zero
            max(abs(c(h$coefficients$zero, h$coefficients$count, -log(h$theta)) - fh$est)) < 1e-3)           # hurdle: logit of y > 0
}

## ---- log_ratio: the delta-method standard error against the sandwich of the stacked estimating equations -----------
stk <- function(q) { p <- q[1:7]; X1 <- X0 <- X; X1[, 2] <- 1; X0[, 2] <- 0
  cbind(zi_parts(p, y, X)$S, mean_two(p, X1, "zi") - exp(q[8] + q[9]), mean_two(p, X0, "zi") - exp(q[8])) }
lr <- log_ratio(fz, X, "zi", n); X0 <- X; X0[, 2] <- 0; q9 <- c(fz$est, log(mean(mean_two(fz$est, X0, "zi"))), lr$est)
stopifnot(max(abs(colMeans(stk(q9)))) < 1e-7, abs(sqrt(m_vcov(stk(q9), numDeriv::jacobian(function(q) colMeans(stk(q)), q9))[9, 9]) / lr$se - 1) < 1e-5)

## ---- Theorem 9 in the population -----------------------------------------------------------------------------------
for (nm in c("M5a", "M5b", "M5c")) {
  p <- rc$pop[[nm]]
  stopifnot(max(abs(p$pois$limit - P5[[nm]]$beta)) < 1e-8, max(abs(p$nb2$limit - P5[[nm]]$beta)) < 1e-6,                 # (i): consistent whatever the variance
            abs(p$avg_cond_var_to_mean - readRDS("truth.rds")$M4$avg_cond_var_to_mean) < 1e-8,
            all(p$bound <= p$pois$sd * (1 + 1e-8)), all(p$bound <= p$nb2$sd * (1 + 1e-8)))
}
cl <- m5_cells(P5$M5c); wc <- cl$w / sum(cl$w); Xc <- cbind(1, cl$x); m0 <- exp(1.4 + 0.45 * cl$x)
for (a2 in c(0.01, 1 / 3, 5)) stopifnot(max(abs(colSums(wc * (m0 - cl$y) / (1 + a2 * m0) * Xc))) < 1e-10,                 # the score has mean zero for any eta^2
                                       max(abs(colSums(wc * (m0 - cl$y) * m0 / (1 + a2 * m0)^2 * Xc))) < 1e-9)              # and Gamma_0 = 0
pa <- rc$pop$M5a; pb <- rc$pop$M5b; pc <- rc$pop$M5c
stopifnot(abs(pa$nb2$eta2 - 1 / 3) < 1e-6, rel(pa$nb2$sd, pa$bound) < 1e-6, rel(pa$nb2$default, pa$nb2$sd) < 1e-6,           # (iii): NB2 efficient in M5a
          rel(pb$pois$sd, pb$bound) < 1e-6)                                                                                 # Poisson PML efficient in M5b
stopifnot(pa$var_ratio[2] > 1.05, pb$var_ratio[2] < 0.95, abs(pb$nb1$limit[2] - 0.45) < 1e-6, abs(pa$nb1$limit[2] - 0.45) > 0.01, abs(pc$nb1$limit[2] - 0.45) > 0.01)
# M4's formula for the Poisson sandwich gives the same number as the cells
xg <- seq(-8, 8, by = 0.05); wx <- dnorm(xg) / sum(dnorm(xg)); Xg <- cbind(1, xg); mg <- exp(1.4 + 0.45 * xg)
A <- crossprod(Xg * (wx * mg), Xg); B <- A + crossprod(Xg * (wx * mg^2 / 3), Xg)
stopifnot(rel(sqrt(diag(solve(A) %*% B %*% solve(A)) / 2000), pa$pois$sd) < 1e-6)

## ---- Theorem 10 and the two-process design in the population -------------------------------------------------------------
pd <- rc$popd; tr <- rc$truth; q <- P5$M5d
stopifnot(abs(pd$ppml$est[2] - tr$effect) < 1e-8, abs(pd$ppml$est[3] - tr$ape_x_over_mean) < 1e-8,                              # (i) and (ii)
          abs(rc$skew$effect - rc$skew$effect_truth) < 1e-8, abs(rc$skew$slope - rc$skew$ape_over_mean) > 0.01,                    # (ii) needs a normal regressor
          max(abs(pd$zinb$est - c(q$kappa, q$beta, log(q$eta2)))) < 1e-5, max(abs(pd$hurdle$est[4:7] - c(q$beta, log(q$eta2)))) < 1e-5,
          abs(pd$zinb$effect$est - tr$effect) < 1e-6, abs(pd$nb2$est[2] - tr$effect) > 0.01,
          abs(pd$zip$est[2] - q$kappa[2]) > 0.03, abs(pd$hurdle$est[2] - q$kappa[2]) > 0.03, pd$zinb$effect$se < pd$ppml$se[2])
set.seed(1); big <- gen_M5d(q, 1e6); X <- cbind(1, big$D, big$x)
stopifnot(abs(log(mean(big$y[big$D == 1]) / mean(big$y[big$D == 0])) - tr$effect) < 4 * pd$ppml$se[2] * sqrt(5000 / 1e6),
          max(abs((glm.fit(X, big$y, family = poisson())$coefficients - pd$ppml$est) / (pd$ppml$se * sqrt(5000 / 1e6)))) < 4)

## ---- the conditional fixed effects NB: conditioning removes delta_i, not a factor c_i on the gamma shapes ------------------------
cnd <- function(y, lam, del) { num <- prod(dnbinom(y, size = lam, mu = del * lam)); num / dnbinom(sum(y), size = sum(lam), mu = del * sum(lam)) }
lam <- c(0.7, 1.9, 1.2); yt <- c(2, 0, 5)
frm <- function(l) gamma(sum(l)) * factorial(sum(yt)) / gamma(sum(l) + sum(yt)) * prod(gamma(l + yt) / (gamma(l) * factorial(yt)))
stopifnot(abs(cnd(yt, lam, 0.4) - cnd(yt, lam, 3)) < 1e-12, abs(cnd(yt, lam, 0.4) - frm(lam)) < 1e-12, abs(frm(2 * lam) / frm(lam) - 1) > 0.05)

## ---- Monte Carlo: rates within 0.01 of the target, standard deviations within 3% of the exact ones ----------------------------------
for (nm in c("M5a", "M5b", "M5c")) {
  m <- mc[[nm]]; p <- rc$pop[[nm]]
  stopifnot(m$R >= 20000, abs(m$pois_robust$cover - 0.95) < 0.01, abs(m$nb2_robust$cover - 0.95) < 0.01, m$pois_default$cover < 0.85,
            abs(m$pois_robust$sd / p$pois$sd[2] - 1) < 0.03, abs(m$nb2_robust$sd / p$nb2$sd[2] - 1) < 0.03,
            abs(m$pois_default$cover - p$pois$cover_default[2]) < 0.015, abs(m$nb2_default$cover - p$nb2$cover_default[2]) < 0.015)
}
e <- mc$M5d$effect
stopifnot(mc$M5d$R >= 20000, abs(e$ppml$cover - 0.95) < 0.01, abs(e$zinb$cover - 0.95) < 0.01, e$nb2$cover < 0.90,
          abs(e$ppml$sd / pd$ppml$se[2] - 1) < 0.03, abs(e$zinb$sd / pd$zinb$effect$se - 1) < 0.03, abs(e$nb2$sd / pd$nb2$se[2] - 1) < 0.03,
          abs(mc$M5d$zinb$k$cover - 0.95) < 0.01, abs(mc$M5d$zinb$b$cover - 0.95) < 0.01, mc$M5d$zip$b_default$cover < 0.85)
# exact coverage of the intervals for the effect (numbers_def.R) against the Monte Carlo
nb <- (pd$nb2$est[2] - tr$effect) / pd$nb2$se[2]
stopifnot(abs(e$nb2$cover - (pnorm(qnorm(0.975) - nb) - pnorm(-qnorm(0.975) - nb))) < 0.015, abs(e$zip$cover - 0.95) < 0.01, abs(e$hurdle$cover - 0.95) < 0.015)

## ---- the code printed in Section 6.7 (10_counts_page.R) prints the lines the page prints ----------------------------
page <- readLines("10_counts_page.R"); page <- page[-seq_len(grep("^## ---- printed in Section 6.7", page))]
bare <- function(x) sub(" +$", "", sub("^# ", "", x)); want <- bare(grep("^# ", page, value = TRUE))   # cat() prints its own "# "
got <- bare(system2(file.path(R.home("bin"), "Rscript"), "10_counts_page.R", stdout = TRUE))
stopifnot(length(want) == 15, identical(got, want))
# and it is the code of the page, when the sources are beside the code folder
src <- file.path("../../src", "07_m_estimation_nonlinear_regression.md")
if (file.exists(src)) {
  md <- readLines(src, encoding = "UTF-8"); md <- md[seq(grep("^### 6.7 ", md), grep("^## 7 ", md) - 1)]
  fence <- grep("^```", md); stopifnot(length(fence) == 6)
  blocks <- unlist(lapply(1:3, function(j) md[seq(fence[2 * j - 1] + 1, fence[2 * j] - 1)]))
  stopifnot(identical(blocks[nzchar(blocks)], page[nzchar(page)]))
}
