# ------------------------------------------------------------------
# tests/test_selection.R -- block C5 (sample selection): selection_fns.R against closed forms, numerical integration,
# numerical derivatives and stats::glm / stats::lm; the exact population quantities against a large simulated sample; and the
# conclusions the chapter draws in Sections 3.10, 4.3, 6.7 and 7. Bands around nominal rates are +/- 0.01.
# Run from the chapter code directory after 08 and 09 (tests/run_tests.R does this). Toy data use seeds 21 to 23.
# ------------------------------------------------------------------
source("ml_fns.R"); source("selection_fns.R")
rel <- function(a, b) max(abs(a - b)) / max(abs(b))
rs <- readRDS("res_selection.rds"); mc <- readRDS("res_selection_mc.rds"); C5 <- readRDS("sorrel_C5.rds")
P <- rs$params; j <- 2L

## ---- lambda(a) = E[v | v > -a] and lambda'(a) = Var(v | v > -a) - 1, between -1 and 0 -----------------------
for (a in c(-2.5, -1, 0, 0.7, 2)) {
  m <- function(f) integrate(function(v) f(v) * dnorm(v), -a, 12, rel.tol = 1e-12)$value / pnorm(a)
  stopifnot(abs(mills(a) - m(identity)) < 1e-9, abs(dmills(a) - (m(function(v) v^2) - m(identity)^2 - 1)) < 1e-8)
}
aa <- seq(-6, 6, 0.01)
stopifnot(all(dmills(aa) < 0), all(dmills(aa) > -1), max(abs(dmills(aa) - (mills(aa + 1e-5) - mills(aa - 1e-5)) / 2e-5)) < 1e-8)

## ---- toy data --------------------------------------------------------------------------------------------
Pt <- modifyList(P, list(n = 1500)); set.seed(21); d <- gen_C5(Pt); m <- c5_xz(d); X <- m$X; Z <- m$Z; s <- d$linked == 1; n <- nrow(d)
stopifnot(identical(is.na(d$log_spend), d$linked == 0), identical(d$log_spend[s], d$log_spend_true[s]), ncol(Z) == 4L)

## ---- probit_mle = glm; cell probabilities give the same fit as individual rows --------------------------------
p1 <- probit_mle(d$linked, Z)
g1 <- glm(linked ~ hh_size + fee_usd + reward_usd, family = binomial("probit"), data = d, control = glm.control(epsilon = 1e-14, maxit = 100))
stopifnot(p1$converged, max(abs(p1$gamma - coef(g1))) < 1e-7, rel(solve(p1$info) / n, vcov(g1)) < 1e-4, max(abs(colMeans(p1$psi))) < 1e-9)
ag <- aggregate(cbind(k = linked, one = 1) ~ hh_size + fee_usd + reward_usd, data = d, FUN = sum)
pc <- probit_mle(ag$k / ag$one, cbind(1, ag$hh_size, ag$fee_usd, ag$reward_usd), w = ag$one)
stopifnot(max(abs(pc$gamma - p1$gamma)) < 1e-8, rel(pc$info, p1$info) < 1e-8)

## ---- heckit: OLS on (x, lambda), the naive variance, and the corrected variance = the stacked M-estimator ------------
h <- heckit(d$log_spend, d$linked, X, Z)
l2 <- lm(log_spend ~ hh_size + fee_usd + mills(p1$index), data = d)
stopifnot(max(abs(h$par - coef(l2))) < 1e-8, rel(h$V_naive, vcov(l2)) < 1e-8)
y0 <- ifelse(s, d$log_spend, 0)
psi <- function(q) {
  a <- drop(Z %*% q[1:4]); M <- cbind(X, mills(a))
  cbind(-Z * (d$linked * mills(a) - (1 - d$linked) * mills(-a)), -M * (d$linked * (y0 - drop(M %*% q[5:8]))))
}
q0 <- c(h$gamma, h$par)
stopifnot(max(abs(colMeans(psi(q0)))) < 1e-8)
# expected Jacobian: the terms with the second-step residual have mean zero, as in Gamma_0 of Theorem 12
G <- numDeriv::jacobian(function(q) colMeans(psi(q)), q0)
G[1:4, 1:4] <- h$info1
xi <- ifelse(s, y0 - drop(cbind(X, mills(h$index)) %*% h$par), 0)
G[8, 1:4] <- G[8, 1:4] + colMeans(Z * (xi * dmills(h$index)))            # remove the sample mean of the zero-mean term
Gi <- solve(G); V <- Gi %*% (crossprod(psi(q0)) / n) %*% t(Gi) / n
stopifnot(rel(h$F2, G[5:8, 1:4]) < 1e-6, rel(h$V_corrected, V[5:8, 5:8]) < 1e-5)

## ---- the likelihood: page formula, derivatives, total probability one, rho = 0 ------------------------------------
par0 <- c(4.9, 0.2, -0.003, -1.9, 0.28, 0.004, 0.05, log(0.55), atanh(0.4))
sp <- selection_parts(par0, y0, d$linked, X, Z, by_obs = TRUE)
nl <- function(p) nll_selection(p, d$log_spend, d$linked, X, Z)
stopifnot(max(abs(sp$q - nll_selection(par0, d$log_spend, d$linked, X, Z, by_obs = TRUE))) < 1e-10,
          abs(sp$value - nl(par0)) < 1e-8, rel(sp$grad, colSums(sp$S)) < 1e-10,
          rel(sp$S, numDeriv::jacobian(function(p) nll_selection(p, d$log_spend, d$linked, X, Z, by_obs = TRUE), par0)) < 1e-6,
          rel(sp$H, numDeriv::jacobian(function(p) selection_parts(p, y0, d$linked, X, Z)$grad, par0)) < 1e-6)
x1 <- X[1, , drop = FALSE]; z1 <- Z[1, , drop = FALSE]
dens <- function(y) vapply(y, function(v) exp(-nll_selection(par0, v, 1, x1, z1)), numeric(1))
stopifnot(abs(integrate(dens, 0, 11, rel.tol = 1e-10)$value + exp(-nll_selection(par0, NA, 0, x1, z1)) - 1) < 1e-8)
par00 <- replace(par0, 9, 0); g0 <- drop(Z %*% par00[4:7])
sep <- -sum(ifelse(s, pnorm(g0, log.p = TRUE), pnorm(-g0, log.p = TRUE))) - sum(dnorm(y0[s], drop(X[s, ] %*% par00[1:3]), 0.55, log = TRUE))
stopifnot(abs(nl(par00) - sep) < 1e-8)                                   # rho = 0: a probit and a regression, separately

## ---- fit_selection: a zero gradient and no better point from other starts ------------------------------------------
f <- fit_selection(d$log_spend, d$linked, X, Z)
stopifnot(f$converged, f$grad_max < 1e-4, abs(f$corr) < 1, abs(f$rho - f$sigma * f$corr) < 1e-12, abs(f$loglik + nl(f$par)) < 1e-7)
set.seed(22); df <- gen_C5(modifyList(rs$design$flat, list(n = 1500))); mf <- c5_xz(df)
stopifnot(ncol(mf$Z) == 3L)                                              # nothing excluded: Z = X
ff <- fit_selection(df$log_spend, df$linked, mf$X, mf$Z)
for (co in c(-0.95, -0.5, 0.3, 0.6, 0.95)) {
  st <- .start_selection(co, ifelse(df$linked == 1, df$log_spend, 0), df$linked, mf$X, mf$Z, probit_mle(df$linked, mf$Z)$gamma)
  stopifnot(fit_selection(df$log_spend, df$linked, mf$X, mf$Z, start = st)$loglik <= ff$loglik + 1e-6)
}

## ---- exact population quantities ---------------------------------------------------------------------------------
stopifnot(identical(names(rs$pop), c("C5", "flat", "skew", "skew_flat")))
for (nm in names(rs$pop)) {
  p <- rs$pop[[nm]]; g <- c5_cells(rs$design[[nm]])
  stopifnot(abs(sum(g$w) - 1) < 1e-12, abs(p$weight_total - 1) < 1e-9, p$mle_converged, abs(p$share - sum(g$w * g$P)) < 1e-12,
            max(abs(p$ols - (P$beta + P$rho * unname(drop(solve(crossprod(cbind(1, g$hh_size, g$fee_usd) * (g$w * g$P), cbind(1, g$hh_size, g$fee_usd)),
              crossprod(cbind(1, g$hh_size, g$fee_usd) * (g$w * g$P), g$m1))))))) < 1e-9)        # beta + rho pi_lambda, Theorem 11 (ii)
}
for (nm in c("C5", "flat")) {                                            # normal errors: two-step and MLE are consistent
  p <- rs$pop[[nm]]
  stopifnot(max(abs(p$two - c(P$beta, P$rho))) < 1e-8, max(abs(p$mle - P$beta)) < 1e-6, abs(p$mle_rho - P$rho) < 1e-6,
            max(abs(p$sd_mle / p$sd_mle_hess - 1)) < 1e-6,                 # information matrix equality
            max(abs(p$sd_two / p$sd_two_thm12 - 1)) < 1e-8)                # Theorem 12 = sandwich of the stacked equations
}
p20 <- c5_nodes(P, n_v = 40, n_e = 40); m20 <- c5_xz(p20)                  # the quadrature is stable
f20 <- fit_selection(p20$log_spend, p20$linked, m20$X, m20$Z, w = p20$w)
stopifnot(max(abs(sqrt(diag(f20$V_sand)[1:3] / P$n) / rs$pop$C5$sd_mle - 1)) < 1e-6)
# rho = 0: the naive variance is exact, for beta and for the coefficient of lambda (last sentence of Theorem 12)
p00 <- c5_population(modifyList(P, list(rho = 0)), mle = FALSE)
stopifnot(max(abs(p00$se_two_naive / p00$sd_two - 1)) < 1e-10, max(abs(p00$ols - P$beta)) < 1e-10)
# a large sample agrees with the exact limits: skewed errors, reward varying
set.seed(23); nb <- 1e6; db <- gen_C5(rs$design$skew, n = nb); mb <- c5_xz(db)
hb <- heckit(db$log_spend, db$linked, mb$X, mb$Z); fb <- fit_selection(db$log_spend, db$linked, mb$X, mb$Z)
stopifnot(all(abs(hb$par - rs$pop$skew$two) < 4 * sqrt(diag(hb$V_corrected))),
          all(abs(fb$beta - rs$pop$skew$mle) < 4 * sqrt(diag(fb$V_sand)[1:3])),
          abs(mean(db$linked) - rs$pop$skew$share) < 4 * sqrt(0.25 / nb))

## ---- the data regenerate from the seed --------------------------------------------------------------------------
sd <- unlist(rs$seed); stopifnot(!anyDuplicated(sd), !any(sd %in% unlist(readRDS("truth.rds")$params$seed)))
set.seed(rs$seed$C5); stopifnot(isTRUE(all.equal(gen_C5(rs$design$C5), C5, tolerance = 0)))
b <- P$beta[j]; stopifnot(b == 0.25)
cov1 <- function(e, se) abs(e - b) <= qnorm(0.975) * se
a <- rs$sample$C5; fl <- rs$sample$flat; po <- rs$pop
stopifnot(a$n_sel == sum(C5$linked), rel(a$two_se, a$two_se_model) < 0.05)

## ---- conclusions: C5 -------------------------------------------------------------------------------------------
stopifnot(!cov1(a$ols[j], a$ols_se[j]), a$ols[j] < b, cov1(a$two[j], a$two_se[j]), cov1(a$mle[j], a$mle_se[j]),
          cov1(a$latent[j], a$latent_se[j]))                              # OLS on the linked misses; two-step and MLE cover
stopifnot(po$C5$lambda_slope[j] < 0, P$rho > 0, po$C5$ols[j] < 0.7 * b)       # larger households link more: bias against the sign of rho
stopifnot(a$two_se[j] > a$two_se_naive[j], po$C5$sd_two[j] > po$C5$se_two_naive[j],
          abs(po$C5$se_two_naive[j] / po$C5$sd_two_known_gamma[j] - 1) < 0.03)  # the gap comes from the first step
stopifnot(po$C5$sd_mle[j] < po$C5$sd_two[j])                                 # Theorem 4
## no excluded variable
stopifnot(po$flat$r2_lambda_x > 0.99, po$C5$r2_lambda_x < 0.6, po$flat$sd_two[j] > 10 * po$C5$sd_two[j],
          cov1(fl$two[j], fl$two_se[j]), abs(fl$two[j]) < qnorm(0.975) * fl$two_se[j],       # the interval holds the truth and zero
          fl$two[4] < 0, abs(fl$two[4]) < qnorm(0.975) * fl$two_se[4], !cov1(fl$ols[j], fl$ols_se[j]),
          po$flat$sd_mle[j] < 0.1 * po$flat$sd_two[j], rs$lin_r2 > 0.98)
## skewed errors: with the reward the two-step slope stays close, the MLE does not; without it both are off
stopifnot(abs(po$skew$two[j] - b) < 0.005, po$skew$mle[j] - b > 0.02, po$skew$mean_two < po$skew$mean_pop - 0.1,
          po$skew_flat$two[j] < b - 0.05, po$skew_flat$mle[j] > b + 0.02)
stopifnot(abs(rs$voucher$two[j] - b) > 0.01, max(abs(rs$voucher$two[1:3] - P$beta)) > 0)
## Monte Carlo
near <- function(x, v, tol = 0.01) abs(x - v) <= tol
stopifnot(all(vapply(mc, function(m) m$n_converged == m$R && m$R == P$R_mc, logical(1))))
stopifnot(near(mc$C5$cover_corr, 0.95), near(mc$C5$cover_mle, 0.95), near(mc$flat$cover_corr, 0.95), near(mc$flat$cover_mle, 0.95),
          near(mc$C5$cover_naive, po$C5$cover_two_naive[j]), mc$C5$cover_naive < 0.93, mc$C5$cover_ols < 0.01, mc$flat$cover_ols < 0.01)
for (nm in names(mc))                                                    # finite samples follow the exact limits
  stopifnot(abs(mc[[nm]]$sd_two / po[[nm]]$sd_two[j] - 1) < 0.03, abs(mc[[nm]]$sd_mle / po[[nm]]$sd_mle[j] - 1) < 0.03,
            abs(mc[[nm]]$sd_ols / po[[nm]]$sd_ols[j] - 1) < 0.03, abs(mc[[nm]]$mean_two - po[[nm]]$two[j]) < 0.1 * mc[[nm]]$sd_two,
            abs(mc[[nm]]$mean_mle - po[[nm]]$mle[j]) < 0.1 * mc[[nm]]$sd_mle)
stopifnot(mc$flat$reject_rho0 < 0.15, mc$C5$reject_rho0 > 0.99, mc$flat$share_two_covers_zero > 0.5,
          mc$skew$cover_mle < 0.75, mc$skew_flat$cover_mle < 0.75, near(mc$skew$cover_corr, 0.95))
