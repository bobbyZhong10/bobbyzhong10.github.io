# ------------------------------------------------------------------
# tests/test_panel_var.R -- the panel VAR (pvar_fns.R, block D6, scripts 11 and 12).
# Run from the chapter code directory (tests/run_tests.R does this). Own simulated data use seeds 9111 to 9115.
# First the functions: against plm and the chapter's own single-equation estimators, closed forms, population second
# moments and large panels. Then the theorems of Section 3.9 (9, 10, 11) and the statements on local projections and
# generalized responses. Last the stored results: one sample, exact values and Monte Carlo.
# ------------------------------------------------------------------
source("dyn_fns.R"); source("pvar_fns.R")
suppressPackageStartupMessages(library(plm))
near <- function(a, b, tol) all(dim(a) == dim(b)) && max(abs(a - b)) < tol
r6 <- readRDS("res_d6.rds"); mc <- readRDS("res_d6_mc.rds"); P <- r6$P; ex <- r6$exact; run <- r6$run; vars <- c("x", "y")
W <- P$worlds; Sig <- function(w) W[[w]]$B %*% t(W[[w]]$B)

## ---- pvar_gmm = plm::pgmm equation by equation (coefficients and robust SEs) ------------------------
set.seed(9111)
Ps <- modifyList(P, list(N = 250, T = 8)); d <- gen_D6(Ps); V <- pvar_array(d, vars)
dm <- d; for (v in vars) dm[[v]] <- d[[v]] - ave(d[[v]], d$t)
pdm <- pdata.frame(dm, index = c("id", "t"))
for (p in 1:2) for (L in c(4, 99)) for (coll in c(FALSE, TRUE)) {
  f <- pvar_gmm(V, p, L, coll)
  rhs <- paste(sprintf("lag(x, %d) + lag(y, %d)", seq_len(p), seq_len(p)), collapse = " + ")
  for (v in vars) {
    g <- pgmm(as.formula(sprintf("%s ~ %s | lag(x, 2:%d) + lag(y, 2:%d)", v, rhs, L, L)), pdm, effect = "individual",
              model = "onestep", transformation = "d", collapse = coll)
    stopifnot(f$r == ncol(g$W[[1]]), max(abs(coef(g) - f$coef[, v])) < 1e-8, max(abs(sqrt(diag(vcovHC(g))) - f$se[, v])) < 1e-8)
  }
}
# instrument count per equation when every lag is used: M (T - p)(T + p - 1)/2, T = T_obs - 1 regression periods
stopifnot(all(sapply(1:3, function(p) pvar_gmm(V, p)$r == 2 * (7 - p) * (7 + p - 1) / 2)))
# one variable: the Arellano-Bond estimator of the chapter; lag 2 alone, collapsed: its Anderson-Hsiao estimator
V1 <- V[, , "y", drop = FALSE]
g1 <- pgmm(y ~ lag(y, 1) | lag(y, 2:99), pdm, effect = "individual", model = "onestep", transformation = "d"); s1 <- gmm_summary(g1)
f1 <- pvar_gmm(V1); ah <- anderson_hsiao(dm$y, dm$id, dm$t); fa <- pvar_gmm(V1, max_lag = 2, collapse = TRUE)
stopifnot(abs(f1$coef - s1$est) < 1e-8, abs(f1$se - s1$se) < 1e-8, f1$r == s1$r, abs(fa$coef - ah$est) < 1e-10, abs(fa$se - ah$se) < 1e-10)
# month effects are removed: adding any month component to the data changes nothing
V2 <- sweep(V, 2:3, matrix(rnorm(16, 0, 50), 8, 2), "+")
stopifnot(near(pvar_gmm(V2)$coef, pvar_gmm(V)$coef, 1e-9), near(pvar_fe(V2)$coef, pvar_fe(V)$coef, 1e-9), near(pvar_gmm(V2)$se, pvar_gmm(V)$se, 1e-9))

## ---- Theorem 9 (ii): the stacked system with weight Omega^{-1} (x) W equals the equations one by one ------
Vd <- .month_demean(V); N <- 250; Tobs <- 8; tt <- 3:Tobs
Zi <- function(i) { Z <- matrix(0, length(tt), sum(2 * (tt - 2))); at <- 0
  for (k in seq_along(tt)) { z <- as.vector(Vd[i, 1:(tt[k] - 2), ]); Z[k, at + seq_along(z)] <- z; at <- at + length(z) }; Z }
Hm <- 2 * diag(length(tt)); Hm[abs(row(Hm) - col(Hm)) == 1] <- -1
Dd <- Vd[, -1, ] - Vd[, -Tobs, ]; ZR <- ZY <- ZHZ <- 0
for (i in 1:N) { Z <- Zi(i); ZHZ <- ZHZ + t(Z) %*% Hm %*% Z; ZR <- ZR + t(Z) %*% Dd[i, tt - 2, ]; ZY <- ZY + t(Z) %*% Dd[i, tt - 1, ] }
Om <- matrix(c(2, 0.7, 0.7, 0.5), 2); WW <- kronecker(solve(Om), solve(ZHZ)); RR <- kronecker(diag(2), ZR)
sys <- matrix(solve(t(RR) %*% WW %*% RR, t(RR) %*% WW %*% as.vector(ZY)), 2)
stopifnot(near(sys, unname(pvar_gmm(V)$coef), 1e-8))

# forward orthogonal deviations, weight (sum_i Z_i' Z_i)^{-1}: the same estimate when every lag is used, not when lags are cut
fod <- function(L) {
  k <- lapply(2:(Tobs - 1), function(s) {
    dev <- function(l) sqrt((Tobs - s) / (Tobs - s + 1)) * (Vd[, s - l, ] - apply(Vd[, (s + 1):Tobs - l, , drop = FALSE], c(1, 3), mean))
    z <- matrix(Vd[, max(1, s + 1 - L):(s - 1), ], N); q <- solve(crossprod(z), crossprod(z, dev(1)))
    list(xx = crossprod(crossprod(z, dev(1)), q), xy = crossprod(q, crossprod(z, dev(0))))
  })
  unname(solve(Reduce("+", lapply(k, `[[`, "xx")), Reduce("+", lapply(k, `[[`, "xy"))))
}
stopifnot(near(fod(99), unname(pvar_gmm(V)$coef), 1e-10), max(abs(fod(4) - pvar_gmm(V, max_lag = 4)$coef)) > 1e-4)

## ---- pvar_fe = plm within, two ways (coefficients, CR0 SEs); gmm_cov = pvar_gmm ---------------------------
f <- pvar_fe(V); pd <- pdata.frame(d, index = c("id", "t"))
for (v in vars) {
  g <- plm(as.formula(paste(v, "~ lag(x, 1) + lag(y, 1)")), pd, model = "within", effect = "twoways")
  stopifnot(max(abs(coef(g) - f$coef[, v])) < 1e-10,
            max(abs(sqrt(diag(vcovHC(g, method = "arellano", type = "HC0"))) - f$se[, v])) < 1e-10)
}
C <- crossprod(matrix(aperm(Vd, c(1, 3, 2)), N))
for (L in c(4, 99)) for (coll in c(FALSE, TRUE)) {
  a <- pvar_gmm(V, 1, L, coll); b <- gmm_cov(C, gmm_cov_setup(Tobs, 2, L, coll), N)
  stopifnot(near(unname(a$coef), b$coef, 1e-10), near(unname(a$Sigma), b$Sigma, 1e-10))
}

## ---- Theorem 9 (i): the limit of the within estimator ---------------------------------------------------
stopifnot(abs(fe_plim_var(matrix(0.7), matrix(3), 7) - (0.7 + nickell_bias(0.7, 7))) < 1e-12,             # M = 1: Theorem 2
          abs(fe_plim_var(matrix(0.9), matrix(1), 15) - (0.9 + nickell_bias(0.9, 15))) < 1e-12)
for (w in c("main", "null")) for (TT in c(3, 9, 20))
  stopifnot(near(fe_plim_var(W[[w]]$A, Sig(w), TT), fe_plim_obs(W[[w]]$A, W[[w]]$B, TT), 1e-10))
A <- W$main$A; S <- Sig("main"); G <- lyap(A, S)
stopifnot(near(G, A %*% G %*% t(A) + S, 1e-12),
          near(5000 * (fe_plim_var(A, S, 5000) - A), -S %*% t(solve(diag(2) - A)) %*% solve(G), 0.01),        # order 1/T
          near(fe_plim_var(diag(c(0.5, 0.6)), diag(c(1, 2)), 9) * (1 - diag(2)), matrix(0, 2, 2), 1e-15))    # both diagonal: no cross bias
set.seed(9112)
big <- pvar_array(gen_D6(modifyList(P, list(N = 2e5))), vars); bf <- pvar_fe(big); bg <- pvar_gmm(big, max_lag = run$max_lag)
stopifnot(near(unname(t(bf$coef)), unname(ex$main$fe_plim), 0.005), near(unname(t(bg$coef)), A, 0.01), near(unname(bg$Sigma), S, 0.02),
          max(abs(t(bg$se) * sqrt(200) / ex$main$gmm_asd - 1)) < 0.02)                                       # exact asymptotic SD
rm(big)

## ---- impulse responses: companion form, orderings (Theorem 11), generalized responses, variance shares -----
cf <- rbind(t(A), t(rbind(c(0.1, 0), c(0.05, -0.1)))); colnames(cf) <- vars; B2 <- rbind(c(1, 0.3), c(0.5, 1))
path <- function(b, H) { v <- list(c(0, 0), b); for (h in seq_len(H)) v[[h + 2]] <- drop(t(cf[1:2, ]) %*% v[[h + 1]] + t(cf[3:4, ]) %*% v[[h]]); do.call(rbind, v[-1]) }
stopifnot(near(unname(irf(cf, B2, 6)[, , 1]), path(B2[, 1], 6), 1e-12), near(unname(irf(cf, B2, 6)[, , 2]), path(B2[, 2], 6), 1e-12))
dimnames(S) <- list(vars, vars); c1 <- t(A); colnames(c1) <- vars; psi <- irf(c1, diag(2), 12)
sx <- sqrt(S[1, 1]); sy <- sqrt(S[2, 2]); sxy <- S[1, 2]
Bxy <- chol_B(S, c("x", "y")); Byx <- chol_B(S, c("y", "x")); ixy <- irf(c1, Bxy, 12); iyx <- irf(c1, Byx, 12)
stopifnot(near(Bxy %*% t(Bxy), S, 1e-12), near(Byx %*% t(Byx), S, 1e-12), Bxy["x", "y"] == 0, Byx["y", "x"] == 0,
          max(abs(ixy[, "y", "x"] - (psi[, 2, 1] * sx + psi[, 2, 2] * sxy / sx))) < 1e-12,                      # Theorem 11 (i)
          max(abs(iyx[, "y", "x"] - psi[, 2, 1] * sqrt(sx^2 - sxy^2 / sy^2))) < 1e-12,                          # Theorem 11 (ii)
          near(unname(Bxy), W$main$B, 1e-12))                                                                     # X first is the design
Q <- cbind(c(cos(1), sin(1)), c(-sin(1), cos(1))); stopifnot(near((Bxy %*% Q) %*% t(Bxy %*% Q), S, 1e-12))   # any rotation fits
gen <- sapply(vars, function(v) sapply(0:12, function(h) psi[h + 1, 2, ] %*% S[, v] / sqrt(S[v, v])))         # generalized responses
stopifnot(max(abs(gen[, "x"] - ixy[, "y", "x"])) < 1e-12, max(abs(gen[, "y"] - iyx[, "y", "y"])) < 1e-12)
fv <- fevd(ixy); num <- cumsum(ixy[, "y", "x"]^2); den <- cumsum(ixy[, "y", "x"]^2 + ixy[, "y", "y"]^2)
stopifnot(max(abs(apply(fv, 1:2, sum) - 1)) < 1e-12, max(abs(fv[, "y", "x"] - num / den)) < 1e-12)

## ---- local projections: the controls play the role of the ordering ------------------------------------------
set.seed(9113)
n <- 4e5; Z0 <- matrix(rnorm(2 * n), n) %*% chol(G); E <- function() matrix(rnorm(2 * n), n) %*% t(W$main$B)
v0 <- Z0; v1 <- v0 %*% t(A) + E(); v2 <- v1 %*% t(A) + E(); v3 <- v2 %*% t(A) + E()                              # v3: h = 2 after v1
lp <- function(X) qr.coef(qr(X), v3[, 2])[1]
stopifnot(abs(lp(cbind(v1[, 1], v0)) - ixy["2", "y", "x"] / sx) < 0.01,                      # lags as controls: promotion first
          abs(lp(cbind(v1[, 1], v1[, 2], v0)) - psi[3, 2, 1]) < 0.01,                         # and GMV of the month: GMV first
          abs(psi[3, 2, 1] - iyx["2", "y", "x"] / sqrt(sx^2 - sxy^2 / sy^2)) < 1e-12)

## ---- Theorem 10 --------------------------------------------------------------------------------------------
# (i) population regression of Y_t on two lags of (X, Y) in the driver world with own persistence a of X: coefficients
# (c_Y pi, rho, -a c_Y pi, 0), residual uncorrelated with every earlier value, errors uncorrelated across equations
a <- 0.5; cX <- 1.3; cY <- 0.8; rho <- 0.6; pf <- cX / (1 + cX^2)
A3 <- rbind(c(a, 0, 0), c(0, rho, cY), 0); B3 <- rbind(c(1, 0, cX), c(0, 1, 0), c(0, 0, 1)); G3 <- lyap(A3, B3 %*% t(B3))
Ck <- function(k) { M <- G3; for (i in seq_len(abs(k))) M <- A3 %*% M; (if (k >= 0) M else t(M))[1:2, 1:2] }         # E[V_t V_{t-k}']
R2 <- rbind(cbind(Ck(0), Ck(1)), cbind(t(Ck(1)), Ck(0))); b <- solve(R2, rbind(t(Ck(1)), t(Ck(2))))                    # regressors lag 1, lag 2
stopifnot(max(abs(b[, 2] - c(cY * pf, rho, -a * cY * pf, 0))) < 1e-12, max(abs(b[, 1] - c(a, 0, 0, 0))) < 1e-12)
for (k in 3:8) stopifnot(max(abs(Ck(k) - t(b) %*% rbind(Ck(k - 1), Ck(k - 2)))) < 1e-12)                              # exact VAR(2)
Se <- Ck(0) - t(b) %*% rbind(t(Ck(1)), t(Ck(2))); stopifnot(abs(Se[1, 2]) < 1e-12)
# the driver world of block D6 is the case a = 0: a VAR(1) with a_YX = 0.3, the same value as in the main world
stopifnot(near(fe_plim_obs(W$driver$A, W$driver$B, 9, 1:2), unname(ex$driver$fe_plim), 1e-10), abs(ex$driver$A["y", "x"] - 0.3) < 1e-15,
          ex$driver$Sigma["x", "y"] == 0, max(abs(ex$irf_driver$xy - ex$irf_driver$yx)) < 1e-15)                      # the ordering is irrelevant
# (ii) a_YX = beta a_XX + b_X: with B = [1 0; beta 1] and structural lag coefficients b
stopifnot(near(W$main$B %*% rbind(c(0.5, 0.2), c(0.05, 0.5)), A, 1e-15))

## ---- slopes that differ across merchants: the pooled limit ----------------------------------------------------
set.seed(9114)
n <- 1500; TT <- 400; ri <- rep(c(0.4, 0.8), each = n / 2); v <- array(0, c(n, TT, 2)); x <- y <- rnorm(n)
for (s in 1:(TT + 100)) { xn <- 0.5 * x + 0.2 * y + rnorm(n); y <- ri * y + rnorm(n); x <- xn; if (s > 100) { v[, s - 100, 1] <- x; v[, s - 100, 2] <- y } }
dimnames(v) <- list(NULL, NULL, vars)
stopifnot(near(unname(t(pvar_fe(v)$coef)), unname(ex$het), 0.01), ex$het["y", "x"] > 0.015, ex$het["y", "y"] > 0.65)
rm(v)

## ---- the stored sample: data from the seed, estimates from the data, bands reproducible in form ---------------
seeds <- unlist(run$seed); old <- unlist(readRDS("truth.rds")$params$seed)
stopifnot(!anyDuplicated(c(seeds, old)))
set.seed(run$seed$D6); d6 <- gen_D6(P)
stopifnot(identical(d6, readRDS("nimbus_D6.rds")), nrow(d6) == P$N * P$T)
V6 <- pvar_array(d6, vars)
stopifnot(near(pvar_gmm(V6, max_lag = 4)$coef, r6$fit$GMM42$coef, 1e-12), near(pvar_gmm(V6, max_lag = 4, collapse = TRUE)$vcov, r6$fit$GMM6$vcov, 1e-12),
          near(pvar_fe(V6)$se, r6$fit$FE$se, 1e-12), r6$fit$GMM42$r == 42, r6$fit$GMM6$r == 6, r6$diag_eq$GMM42$y$r == 42, r6$diag_eq$GMM6$x$r == 6)
set.seed(9115); b1 <- boot_irf(V6, list(xy = vars), 12, 300, max_lag = 4, collapse = TRUE)
stopifnot(max(abs(apply(b1, 1:4, sd)[2:7, "y", "x", 1] / r6$bsd[2:7, "y", "x", "xy"] - 1)) < 0.25)

## ---- conclusions of the text ---------------------------------------------------------------------------------
Atrue <- ex$main$A; est <- lapply(r6$fit, function(f) unname(t(f$coef))); se <- lapply(r6$fit, function(f) unname(t(f$se)))
stopifnot(all(abs(est$GMM42 - Atrue) < 3 * se$GMM42), all(abs(est$GMM6 - Atrue) < 3 * se$GMM6),                    # GMM within 3 SE
          all(est$FE < Atrue), all(abs(est$FE - ex$main$fe_plim) < 3 * se$FE), abs(ex$main$eigen[1] - 0.8) < 1e-12)
# the within limit is wrong in every coefficient, and not zero where the truth is zero
stopifnot(all(ex$main$fe_plim < Atrue), ex$null$A["y", "x"] == 0, ex$null$fe_plim["y", "x"] < -0.03)
irt <- ex$irf$xy[, "y", "x"]; eh <- r6$irf$xy[, "y", "x"]; sh <- r6$bsd[, "y", "x", "xy"]
stopifnot(all(abs(eh - irt) < 3 * sh), which.max(irt) == 2, abs(max(irt) - 0.6) < 1e-12,                             # hump after one month
          ex$irf$yx["0", "y", "x"] == 0, max(ex$irf$yx[, "y", "x"]) < 0.55 * max(irt),                                # the wrong ordering halves it
          r6$band[2, 2:4, "y", "x", "yx"] < irt[2:4],                                                                  # its bands miss the truth
          ex$irf_fe["6", "y", "x"] < 0.2 * irt["6"],                                                                   # within slopes: dies out too fast
          ex$fevd$xy["11", "y", "x"] > 3 * ex$fevd$yx["11", "y", "x"], abs(ex$irf_driver$xy["1", "y", "x"] - 0.3 * sqrt(2)) < 1e-12)
# Monte Carlo
rj <- function(w, k) mc[[w]][[k]]$reject; cm <- function(w, k, v) mc[[w]][[k]]$coef[[v]]
stopifnot(mc$R_mc >= 40000, mc$R_band >= 10000, identical(mc$seed, run$seed[names(mc$seed)]), length(mc$seed) == 4,
          rj("null", "FE") > 0.95, rj("null", "GMM42") > 0.03, rj("null", "GMM42") < 0.08, rj("null", "GMM6") > 0.03, rj("null", "GMM6") < 0.08,
          rj("driver", "GMM42") > 0.99, rj("driver", "GMM6") > 0.99, rj("main", "GMM42") > 0.99, rj("main", "GMM6") > 0.99)
for (w in c("main", "null", "driver")) {
  tr <- as.vector(ex[[w]]$A); fl <- as.vector(ex[[w]]$fe_plim)
  stopifnot(max(abs(cm(w, "FE", "mean") - fl)) < 0.005, max(abs(cm(w, "GMM42", "mean") - tr)) < 0.02, max(abs(cm(w, "GMM6", "mean") - tr)) < 0.02,
            max(abs(cm(w, "GMM6", "mean") - tr)) < max(abs(cm(w, "GMM42", "mean") - tr)),                              # fewer instruments, less bias
            all(cm(w, "GMM6", "cover") > 0.92), all(cm(w, "GMM6", "cover") < 0.98),
            max(abs(cm(w, "GMM42", "sd") / as.vector(ex[[w]]$gmm_asd) - 1)) < 0.05)
}
b <- mc$band
stopifnot(max(abs(b$truth - irt)) < 1e-15, all(b$cover_6 > 0.92), all(b$cover_6 < 0.98), all(b$cover_42 < b$cover_6), min(b$cover_42) < 0.88,
          all(b$mean_42 < b$truth), all(b$sd_42 < b$sd_6))                                                              # 42 instruments: biased, more precise
