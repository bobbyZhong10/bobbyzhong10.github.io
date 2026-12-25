# tests/test_fns.R -- chapter 5: the theory functions of firm_fns.R.
# The first block checks known values and directions; the second checks the functions against numerical computations.
source("firm_fns.R")

stopifnot(abs(ces_share(k = 2, l = 3, a = 0.3, sigma = 1) - 0.3) < 1e-12)                  # sigma = 1 is Cobb-Douglas
stopifnot(ces_share(4, 3, 0.3, 2) > ces_share(2, 3, 0.3, 2), ces_share(4, 3, 0.3, 0.5) < ces_share(2, 3, 0.3, 0.5))
stopifnot(abs(solow_residual(dy = 0.05, dx = c(0.04, 0.01), share = c(0.3, 0.7)) - 0.031) < 1e-12)
M <- 1.25; s <- c(0.1, 0.6); dx <- c(0.20, 0.02); a <- 0.01
dy <- a + sum(M * s * dx)                                # true elasticity = markup ratio x revenue share (chapter 1 Theorem 14)
stopifnot(abs(solow_residual(dy, dx, s) - (a + (M - 1) * sum(s * dx))) < 1e-12)   # the residual computed with revenue shares is too large by (M - 1) * sum(s * dx)
e0 <- task_eq(I = 0.4, N = 1, K = 1, L = 1)
stopifnot(abs(e0$labor_share - 0.6) < 1e-12)                                              # labour share = N - I
stopifnot(task_eq(0.5, 1, 1, 1)$labor_share < e0$labor_share, task_eq(0.4, 1.1, 1, 1)$labor_share > e0$labor_share)
stopifnot(abs(multitask_rates(b = 1, C = matrix(2), Sigma = matrix(0.5), r = 3) - 0.25) < 1e-12)   # one task: back to chapter 3 Theorem 5
Cs <- matrix(c(1, 0.8, 0.8, 1), 2); r1 <- function(C, s2) multitask_rates(c(1, 1), C, diag(c(0.2, s2)), 2)[1]
stopifnot(r1(Cs, 5) < r1(Cs, 0.2), abs(r1(diag(2), 5) - r1(diag(2), 0.2)) < 1e-12)       # substitute tasks: the harder the other task is to measure, the weaker the incentive on this one; no effect with separable costs
stopifnot(abs(rc_delta_min(temptation = 3, gain = 1) - 0.75) < 1e-12)

## ==== closed forms against numerical derivatives, integrals and optimisation ====================================
## CES share = numerical output elasticity d ln f / d ln k (constant returns, price taking)
ces_f <- function(k, l, a, sigma) { rho <- (sigma - 1) / sigma; (a * k^rho + (1 - a) * l^rho)^(1 / rho) }
for (sg in c(0.5, 1.5, 3)) for (kk in c(1, 2, 5)) {
  el <- numDeriv::grad(function(lk) log(ces_f(exp(lk), 3, 0.3, sg)), log(kk))
  stopifnot(abs(ces_share(kk, 3, 0.3, sg) - el) < 1e-8)
}
## Solow residual with an omitted input: absorbs its elasticity times its growth
stopifnot(abs(solow_residual(0.01 + 0.3 * 0.02 + 0.7 * 0.01 + 0.05 * 0.06, c(0.02, 0.01), c(0.3, 0.7)) - (0.01 + 0.05 * 0.06)) < 1e-15)

## task model: closed form of Y against numerical integration of ln y(i); labour share N - I for increasing gamma;
## d ln Y / dI equals the cost-saving gap (Acemoglu and Restrepo 2018, Proposition 3 with sigma = 1)
te <- task_eq(0.42, 1, 100, 100, A_K = 30, g = 5)
lny <- function(i) ifelse(i <= 0.42, log(30 * 100 / 0.42), log(exp(5 * i) * 100 / 0.58))
stopifnot(te$constrained == 1, abs(log(te$Y) - integrate(lny, 0, 1, rel.tol = 1e-12, subdivisions = 1000)$value) < 1e-8)
stopifnot(abs(te$labor_share - 0.58) < 1e-12, abs(te$w * 100 + te$R * 100 - te$Y) < 1e-9)
dlnY <- numDeriv::grad(function(x) log(task_eq(x, 1, 100, 100, A_K = 30, g = 5)$Y), 0.42)
dlnw <- numDeriv::grad(function(x) log(task_eq(x, 1, 100, 100, A_K = 30, g = 5)$w), 0.42)
stopifnot(abs(dlnY - te$gap) < 1e-6, abs(dlnw - te$dlnw_dI) < 1e-6)
## unconstrained case: I* = I~ and the cost of capital equals the effective wage at I~ (eq. (6))
tu <- task_eq(0.9, 1, 100, 100, A_K = 30, g = 5)
stopifnot(tu$constrained == 0, abs(tu$I_star - tu$I_tilde) < 1e-12, abs(tu$R / 30 - tu$w / exp(5 * tu$I_tilde)) < 1e-8 * tu$R)

## multitask: closed form (Holmstrom and Milgrom 1991, eq. (5)) against numerical maximisation of the total
## certainty equivalent B't - t'Ct/2 - (r/2) a'Sigma a, t = C^(-1) a (the agent's first-order condition)
mt_num <- function(b, C, Sigma, r) {
  f <- function(a) -multitask_surplus(a, b, C, Sigma, r)
  o <- optim(rep(0.1, length(b)), f, method = "BFGS", control = list(reltol = 1e-16, maxit = 1000))
  if (length(b) > 1) o <- optim(o$par, f, method = "Nelder-Mead", control = list(reltol = 1e-16, maxit = 50000))
  optim(o$par, f, method = "BFGS", control = list(reltol = 1e-16, maxit = 1000))$par
}
cases <- list(list(1, matrix(2), matrix(0.5), 3),
              list(c(1, 1), Cs, diag(c(0.2, 5)), 2),
              list(c(1, 1), Cs, diag(c(0.2, 0.2)), 2),
              list(c(1.5, 0.8), matrix(c(2, 0.6, 0.6, 1), 2), matrix(c(0.4, 0.1, 0.1, 0.9), 2), 1.5),
              list(c(1, 2, 0.5), matrix(c(1, 0.3, 0.1, 0.3, 1.5, 0.2, 0.1, 0.2, 0.8), 3), diag(c(0.3, 1, 2)), 2.5))
for (cs in cases) {
  cf <- do.call(multitask_rates, setNames(cs, c("b", "C", "Sigma", "r")))
  nm <- do.call(mt_num, setNames(cs, c("b", "C", "Sigma", "r")))
  stopifnot(max(abs(cf - nm)) < 1e-6)
}
## HM91 eq. (7): task 2 unmeasurable (sigma_2 -> infinity, zero covariance) gives a_1 = (B1 - B2 C12/C22)/(1 + r s1 (C11 - C12^2/C22))
a7 <- multitask_rates(c(1, 1), Cs, diag(c(0.2, 1e9)), 2)[1]
stopifnot(abs(a7 - (1 - 0.8) / (1 + 2 * 0.2 * (1 - 0.64))) < 1e-6)

## relational contracts: the cutoff makes Levin's (DE) / BGM's (10) and (16) hold with equality
d <- rc_delta_min(3, 1); stopifnot(abs(d / (1 - d) * 1 - 3) < 1e-12)
rb <- relational_bgm(QL = 1200, dQ = 200, PL = 100, dP = 1000, kappa = 1 / 250, bonus = 200)
stopifnot(abs(rb$T_int - 200) < 1e-12, abs(rb$T_mkt - (abs(200 - 100) + 500)) < 1e-12)   # |b - dQ/2| + dP/2

## hold-up: closed-form investments equal the numerical maximisers of each party's Nash payoff
mu <- c(none = 0.2, own = 0.5, both = 0.8); hb <- holdup_ownership(40, 20, mu)
pay <- function(e, x, m) 0.5 * (x * e + m * x * e) - e^2 / 2
stopifnot(abs(optimize(function(e) -pay(e, 40, mu[["both"]]), c(0, 100), tol = 1e-12)$minimum - hb$e_B[["B"]]) < 1e-6)
stopifnot(abs(optimize(function(e) -pay(e, 20, mu[["none"]]), c(0, 100), tol = 1e-12)$minimum - hb$e_S[["B"]]) < 1e-6)
## the B-versus-none comparison switches exactly at the ratio threshold
th <- holdup_ratio_threshold(mu)
stopifnot(holdup_ownership(th * 1.001 * 20, 20, mu)$best_owner == "B", holdup_ownership(th * 0.999 * 20, 20, mu)$best_owner == "none")

## delegation: Crawford-Sobel loss formula against the partition; Dessein (2002) Proposition 2 and Corollary 1
for (b in c(0.03, 0.07, 0.1, 0.2)) {
  N <- cs_max_intervals(b); a <- cs_partition(b, N)
  stopifnot(all(diff(a) > 0), abs(a[N + 1] - 1) < 1e-12, all(abs(diff(diff(a)) - 4 * b) < 1e-12))   # Lemma 1
  stopifnot(abs(sum(diff(a)^3) / 12 - cs_loss(b, N)) < 1e-12)
  stopifnot(N >= 2, delegation_choice(b)$delegate == 1)                                             # Proposition 2
}
for (b in seq(0.01, 0.6, by = 0.01)) stopifnot(delegation_choice(b)$delegate == as.integer(b <= 1 / sqrt(12)))  # Corollary 1

## knowledge hierarchy: with many layers the numerical optimum reproduces Garicano (2000) eqs. (11)-(14)
for (pr in list(c(0.1, 0.2), c(0.05, 0.2), c(0.1, 0.1), c(0.2, 0.3))) {
  num <- kh_optimum(pr[1], pr[2], layers = 40); cl <- kh_garicano_closed(pr[1], pr[2])
  stopifnot(abs(num$z_worker - cl$z_worker) < 1e-4, abs(num$z_solver - cl$z_solver) < 1e-4,
            abs(num$span - cl$span) < 1e-3, abs(num$net_output - cl$net_output) < 1e-8)
}

## training: competitive market -> the worker pays all (Acemoglu and Pischke 1999, Proposition 2; Becker 1962);
## the training level satisfies Proposition 5's first-order condition
t1 <- training_fc(12, 1, 2, 0.2, 0.5); t2 <- training_fc(12, 0.7, 2, 0.2, 0.5)
stopifnot(t1$firm_share == 0, abs(t1$q - t1$q_first_best) < 1e-12, t2$firm_share > 0, t2$firm_share < 1)
stopifnot(abs(2 * t2$q - (0.8 * 12 + 0.2 * 0.7 * 12)) < 1e-12)

## model cards: closed forms satisfy their first-order conditions
gp <- gpt_invest(1, 0.5, 0.4, 0.4)
stopifnot(abs(gp$q_G_dec - 0.4 * (1 + 0.5 * gp$q_A_dec)) < 1e-12, abs(gp$q_G_joint - (1 + 0.5 * gp$q_A_joint)) < 1e-12)
ks <- make_or_buy_kstar(20, 200, 80, 40); stopifnot(abs((20 + 200 * ks) - (80 + 40 * ks)) < 1e-12)
## two-layer hierarchy: the solvers' range has the closed form z_s = -ln(c h)/rate (the numerator's only z_s terms
## are F(z_w + z_s) - c h (1 - F(z_w)) z_s), so the numerical optimiser must find it
for (pr in list(c(0.1, 0.2), c(0.05, 0.2), c(0.1, 0.1))) {
  o <- kh_optimum(pr[1], pr[2]); stopifnot(o$convergence == 0, abs(o$z_solver + log(pr[1] * pr[2])) < 1e-5)
}
