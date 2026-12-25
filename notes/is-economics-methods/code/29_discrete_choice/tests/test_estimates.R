# ------------------------------------------------------------------
# tests/test_estimates.R -- the stored results of chapter 29 against computations that do not use the code that
# produced them. Run from the chapter code directory (tests/run_tests.R does this).
# ------------------------------------------------------------------
D <- readRDS("choice_data.rds"); E <- readRDS("choice_estimates.rds"); N <- readRDS("choice_naive.rds")
long <- as.data.frame(D$long); long <- long[order(long$oid, long$alt), ]
wide <- function(v) matrix(v, ncol = D$J + 1L, byrow = TRUE)          # one row per order, options in columns

## ---- the logit estimates solve the first-order condition of section 4.1: X'(d - P) = 0 ----
X <- as.matrix(long[, c("d1", "d2", "d3", "d4", "rating", "price", "cf")])
step_in_se <- function(X, b, se) {                                    # one Newton step from b, in standard errors
  V <- wide(X %*% b); P <- exp(V - apply(V, 1, max)); P <- P / rowSums(P); p <- as.vector(t(P))
  score <- crossprod(X, long$chosen - p)
  Xc <- X - rowsum(X * p, long$oid)[match(long$oid, sort(unique(long$oid))), ]
  H <- crossprod(Xc * sqrt(p))
  list(step = max(abs(solve(H, score)) / se), se = sqrt(diag(solve(H))))
}
naive <- step_in_se(X[, 1:6], D$est$logit, D$est$se_logit)
cf <- step_in_se(X, D$est$cf, D$est$se_cf)
stopifnot(naive$step < 0.01, cf$step < 0.01,                          # far below the printed digits
          max(abs(naive$se / D$est$se_logit - 1)) < 0.01, max(abs(cf$se / D$est$se_cf - 1)) < 0.01)

## ---- the first stage: stored residual and partial F ----
g <- as.data.frame(D$grid)
fs <- lm(price ~ w + rating + factor(j), data = g)
inside <- long[long$alt > 0, ]
stopifnot(abs(summary(fs)$coefficients["w", "t value"]^2 - D$est$Fw) < 1e-6,
          max(abs(inside$cf - residuals(fs)[match(paste(inside$m, inside$alt), paste(g$m, g$j))])) < 1e-10)

## ---- elasticities and diversion ratios: exact logit and nested logit, numerical integration for the other two ----
diversion <- function(shares) {
  p1 <- E$pbar; p1[1] <- p1[1] + 1
  s0 <- shares(E$pbar); ds <- shares(p1) - s0
  list(elas = unname(ds[2] / s0[2]) * E$pbar[1], div = -ds[-2] / ds[2])
}
logit <- function(b) function(p) { e <- exp(c(0, b[1:4] + b[5] * E$rbar + b[6] * p)); e / sum(e) }
nested <- function(b, lambda) function(p) {                           # section 3.5: nest first, product second
  V <- b[1:4] + b[5] * E$rbar + b[6] * p; nest <- D$nest
  IV <- tapply(exp(V / lambda), nest, sum)
  s_nest <- IV^lambda / (1 + sum(IV^lambda))
  c(1 - sum(s_nest), s_nest[nest] * exp(V / lambda) / IV[nest])
}
z <- seq(-8, 8, by = 0.05); node <- expand.grid(nu = z, eta = z)      # grid for the two normal tastes
wt <- dnorm(node$nu) * dnorm(node$eta); wt <- wt / sum(wt)
mixed <- function(delta, br, a, sa, sb) function(p) {
  eV <- sapply(1:4, function(j) exp(delta[j] + br * E$rbar[j] - (a + sa * node$nu) * p[j] + (D$nest[j] == 1L) * sb * node$eta))
  P <- cbind(1, eV) / (1 + rowSums(eV)); colSums(wt * P)
}
close_to <- function(a, stored, elas = stored$own_elas, tol) {
  stopifnot(abs(a$elas - elas) < tol[1], max(abs(a$div - stored$div)) < tol[2])
}
m <- E$est_m; tr <- D$truth
q_truth <- diversion(mixed(tr$delta, tr$beta_r, tr$alpha_bar, tr$sigma_a, tr$sigma_l))
q_mixed <- diversion(mixed(m[1:4], m[["rating"]], m[["alpha_bar"]], m[["sigma_a"]], m[["sigma_l"]]))
close_to(diversion(logit(D$est$logit)), N$naive, N$naive$own, tol = c(1e-9, 1e-9))
close_to(diversion(logit(D$est$cf)), E$div$plain, tol = c(1e-9, 1e-9))
close_to(diversion(nested(E$pnl, E$lam_hat)), E$div$nested, tol = c(1e-9, 1e-9))
close_to(q_truth, E$div$truth, tol = c(0.005, 0.0005))                # stored values: simulated, two million draws
close_to(q_mixed, E$div$mixed, tol = c(0.005, 0.0005))

## ---- the derivative formula of section 4.5 ----
derivative <- function(shares, h = 1e-4) {
  up <- E$pbar; dn <- E$pbar; up[1] <- up[1] + h; dn[1] <- dn[1] - h
  unname((shares(up)[2] - shares(dn)[2]) / (2 * h) * E$pbar[1] / shares(E$pbar)[2])
}
d <- c(naive = derivative(logit(D$est$logit)), cf = derivative(logit(D$est$cf)),
       nested = derivative(nested(E$pnl, E$lam_hat)),
       mixed = derivative(mixed(m[1:4], m[["rating"]], m[["alpha_bar"]], m[["sigma_a"]], m[["sigma_l"]])),
       truth = derivative(mixed(tr$delta, tr$beta_r, tr$alpha_bar, tr$sigma_a, tr$sigma_l)))
arc <- c(naive = N$naive$own, cf = E$div$plain$own_elas, nested = E$div$nested$own_elas, mixed = E$div$mixed$own_elas,
         truth = E$div$truth$own_elas)
names(arc) <- names(d)            # c() appends the names of the stored values
stopifnot(abs(d[["naive"]] - N$own_elas_derivative[["naive"]]) < 1e-5,
          abs(d[["truth"]] - N$own_elas_derivative[["truth"]]) < 0.005,
          all(abs(d) > abs(arc)),                                     # larger in absolute value,
          identical(order(d[1:4]), order(arc[1:4])))                  # with the same ranking of the four estimators
