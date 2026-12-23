# ------------------------------------------------------------------
# firm_fns.R -- theory functions of chapter 5 ("production, technology and the
# organisation of the firm"; staged under the number 36 until the joint integration).
#
# Every function is deterministic (no random numbers). Code names follow the Task 11 brief; the text
# uses the registered symbols of notation_additions.md 5.10 (row E17 of 5.15 maps the two):
#   ces_share(k, l, a, sigma)        K, L, a_K, sigma
#   task_eq(I, N, K, L, ...)         Y -> y, w -> w, R -> r_K, labor_share -> s_L; I, N, gamma(i) as in the text
#   multitask_rates(b, C, Sigma, r)  b -> grad B, C -> bold C, Sigma -> Sigma, r -> A (CARA); returns beta*
#   rc_delta_min(temptation, gain)   temptation -> T - R, gain -> R - P; returns underline delta
#   kh_optimum(c_learn, h_comm, ...) c, h; z_worker -> z_w, z_solver -> z_s, span -> s
#   holdup_*                         e_B, e_S under ownership none/B/S/first_best = non/B/S/fb; surplus -> W
#   delegation_*                     omega, b, b_del (the state and bias of chapter 3 Theorem 10)
#   training_fc                      q (training), y(q), v(q), Delta(q), c(q)
#
# Sources (paper, equation or proposition, page) and simplifications; all read in the local PDFs
# (partI_papers/, file names in partI_lit_verification.tsv, column local_pdf):
#
#  ces_share     Weighted CES (a k^rho + (1 - a) l^rho)^(1/rho), rho = (sigma - 1)/sigma; the cost share of k
#                under cost minimisation is a k^rho / (a k^rho + (1 - a) l^rho) (one line from the first-order
#                conditions; sigma = 1 gives the Cobb-Douglas exponent a). Arrow, Chenery, Minhas and Solow
#                (1961, p.230, eq. (13)) write the same family with the opposite sign of rho. Generic algebra,
#                checked in tests against a numerical derivative of ln f.
#  solow_residual  dy - sum(share * dx) (Solow 1957, p.312, eq. (1a) family; Hall 1988 for the markup case;
#                both from the verified entries, the identity itself is algebra).
#  task_eq       Acemoglu and Restrepo (2018), static model, Section I: tasks on [N - 1, N] (eq. (1), p.1494);
#                tasks i <= I can be produced by capital, perfect substitutes with labour (eq. (3), p.1495);
#                gamma(i) strictly increasing (Assumption 1, p.1495); unit costs (5) and the threshold
#                W/R = gamma(I~) (eq. (6), p.1496); I* = min(I, I~) (p.1496); Assumption 3 (R > W/gamma(N),
#                p.1497). Simplifications: sigma = 1 across tasks and eta -> 0 (Assumption 2(i), p.1495: no
#                intermediates), so ln Y = ln B + int ln y(i) di and every task gets the expenditure share di;
#                capital and labour supplies fixed (the paper has an upward-sloping labour supply (11), p.1498;
#                fixed L is its limit with zero supply elasticity). Capital productivity is a constant A_K in
#                every automated task (the paper normalises it to 1, footnote 11 p.1495); because Y depends on
#                A_K K only, a change in A_K acts exactly like the change in K of Proposition 3 (p.1501 to
#                1502: an increase in I raises the wage iff K > K~). Functional form gamma(i) = exp(g i).
#                With sigma = 1 the labour share is N - I* for ANY gamma (equal expenditure shares across
#                tasks): this is Corollary 1 (p.1500, sigma = zeta = 1, gamma = 1) extended to increasing
#                gamma, and it is why the brief's test value 0.6 does not depend on the productivity form.
#                Closed forms used: R = (I* - N + 1) Y / K, w = (N - I*) Y / L, and
#                d ln Y / dI = ln(A_K K / (I - N + 1)) - ln(gamma(I) L / (N - I)) = ln(w / gamma(I)) - ln(R / A_K)
#                (the cost saving of Proposition 3, p.1502); d ln w / dI = d ln Y / dI - 1 / (N - I).
#  multitask_rates  Holmstrom and Milgrom (1991, p.32, eq. (5)): alpha = (I + r [C_ij] Sigma)^(-1) B', for a
#                risk-neutral principal, an agent with CARA coefficient r and normal noise (certainty
#                equivalent with risk premium (r/2) alpha' Sigma alpha), x = t + eps (eq. (6) form, p.32) and a
#                quadratic effort cost with Hessian C. Derivation: the agent sets C t = alpha (eq. (3)-(4),
#                p.31); the principal maximises B' t - t'C t/2 - (r/2) alpha' Sigma alpha with t = C^(-1) alpha;
#                the first-order condition C^(-1) B' - C^(-1) alpha - r Sigma alpha = 0 gives (5). Checked in
#                tests/test_fns.R by numerical optimisation (to 1e-6) and against the single-task formula
#                b/(1 + r C sigma^2) (chapter 3 Theorem 5). Efforts are not constrained to be >= 0 (the paper
#                states (5) for t > 0); multitask_effort() returns t so callers can check interiority.
#  rc_delta_min  temptation / (temptation + gain). Levin (2003, Theorem 3, p.842, (DE)):
#                delta/(1 - delta) (s - s_bar) >= sup W - inf W; Baker, Gibbons and Murphy (2002, eqs. (10) and
#                (16), pp.52 and 55): maximum total reneging temptation <= (1/r)(S_rel - max(S_SE, S_SO)), with
#                1/r = delta/(1 - delta). Solving for delta gives the cutoff. In BGM's Proposition (p.56) the
#                gain is the same under both ownership structures for a given contract and only the temptation
#                differs: max b_ij - min b_ij (integration) versus max(b_ij - (Q_i + P_j)/2) - min(...)
#                (non-integration). relational_bgm() computes both for a bonus contract.
#  holdup_*      Hart and Moore (1990): two agents, selfish investments (Assumption 3, p.1127), marginal return
#                increasing in the assets and agents in the coalition (Assumption 6, p.1127), Shapley value
#                (= equal Nash split with two agents); Proposition 1 (p.1130): underinvestment under every
#                control structure. Grossman and Hart (1986, p.708): firm i control is desirable when firm i's
#                investment is much more important; nonintegration when both are important. Parametric
#                two-agent, two-asset example: inside value x_B e_B + x_S e_S; an agent's outside option has
#                marginal value mu * x_j per unit of his investment, mu0 < mu1 < mu2 < 1 when he owns no asset,
#                his own asset, both assets; investment cost e^2/2. Then e_j = (1 + mu)/2 x_j, first best e_j =
#                x_j. Simplification: linear values (HM's v is concave; linear is the boundary case) and
#                outside options that depend only on the agent's own investment. Note: in GH86 (p.708) the
#                owner may OVERinvest; the brief's "every structure underinvests" is HM90's Proposition 1,
#                which needs HM's Assumption 6 (here mu < 1).
#  delegation_*  Dessein (2002), uniform state, quadratic losses: Proposition 2 (p.821, delegation beats
#                communication whenever informative communication is feasible) and Corollary 1 (p.821: the
#                principal delegates iff b <= b', b'^2 = (1/L) int_0^L m^2 dm, i.e. b' = sd of the state). The
#                chapter writes the state as omega uniform on [0, 1] (chapter 3 Theorem 10), so Dessein's
#                [-L, L] has L = 1/2 and b_del = 1/sqrt(12). The principal's loss when she keeps control is the
#                Crawford-Sobel loss of the most informative partition, 1/(12 N^2) + b^2 (N^2 - 1)/3 for N
#                intervals (partition a_i = i/N + 2 b i (i - N), Dessein Lemma 1 p.820: each interval is 4b
#                longer), N(b) = the largest N with 2 b N (N - 1) < 1.
#  kh_*          Garicano (2000): exponential problem density with rate `rate` (the text prints the number,
#                not the symbol); output per capita, eq. (8) p.887, truncated to `layers` layers of problem
#                solvers; span s = b_i / b_(i+1) = 1/(h (1 - F(z_w))) (time constraint (7), p.887). The
#                infinite-layer optimum is eqs. (11)-(13) p.888 (kh_garicano_closed); tests check that the
#                many-layer numerical optimum converges to it. The brief's two-layer hierarchy is layers = 1
#                (workers + one layer of solvers). Comparative statics: Propositions 5 and 6 (p.889 to 890).
#  training_fc   Acemoglu and Pischke (1999, JPE), full-competition regime, Proposition 5 (p.553):
#                c'(q) = (1 - p_sep) y'(q) + p_sep v'(q), W = (1 - p_sep)(1 - beta)(y(q) - v(q)) - c(q)
#                (their tau, f, q, beta; here q is training as in the notation, p_sep the separation
#                probability). The firm's net contribution to the training cost is c + W = (1 - p_sep)(1 -
#                beta) Delta(q) (its expected rent), the worker's is -W; competitive market v = y gives the
#                worker paying everything (their Proposition 2, p.546; Becker 1962). Functional forms: y(q) =
#                y1 q, v(q) = phi y1 q (phi < 1 is compression, phi = 1 competition), c(q) = c2 q^2 / 2.
#  gpt_invest, make_or_buy, spillover  Model cards (Bresnahan and Trajtenberg 1995; Williamson 1979 and
#                Malone, Yates and Benjamin 1987; Tambe and Hitt 2014): stylised forms of a well-known idea,
#                cited from the verified entries only; parameters are illustrative, not estimates.
# ------------------------------------------------------------------

## ---- 3.1 factor shares ------------------------------------------------------------------
# cost share of k (= its output elasticity under constant returns and price taking) for the weighted CES
ces_share <- function(k, l, a, sigma) {
  stopifnot(k > 0, l > 0, a > 0, a < 1, sigma > 0)
  if (abs(sigma - 1) < 1e-12) return(a)
  rho <- (sigma - 1) / sigma
  num <- a * k^rho
  num / (num + (1 - a) * l^rho)
}

## ---- 3.2 growth accounting ----------------------------------------------------------------
solow_residual <- function(dy, dx, share) {
  stopifnot(length(dx) == length(share))
  dy - sum(share * dx)
}

## ---- 3.3 the task model (Acemoglu and Restrepo 2018, static, sigma = 1, eta -> 0) --------------
# gamma(i) = exp(g i): labour productivity in task i; A_K: capital productivity in automated tasks.
task_gamma <- function(i, g) exp(g * i)

# cost-saving gap at threshold x (positive: capital is cheaper in task x), = d ln Y / dI at I* = x
task_gap <- function(x, N, K, L, A_K, g) log(A_K * K / (x - N + 1)) - log(task_gamma(x, g) * L / (N - x))

task_eq <- function(I, N, K, L, A_K = 40, g = 5, B = 1) {
  stopifnot(I > N - 1, I < N, K > 0, L > 0, A_K > 0, g > 0, B > 0)
  # I~: capital and labour equally costly (eq. (6)); the gap is strictly decreasing in x on (N - 1, N)
  f <- function(x) task_gap(x, N, K, L, A_K, g)
  I_tilde <- stats::uniroot(f, c(N - 1 + 1e-12, N - 1e-12), tol = 1e-14)$root
  I_star <- min(I, I_tilde)
  cap <- I_star - N + 1; lab <- N - I_star
  # ln Y = ln B + cap ln(A_K K / cap) + int_{I*}^{N} g i di + lab ln(L / lab)
  lnY <- log(B) + cap * log(A_K * K / cap) + g * (N^2 - I_star^2) / 2 + lab * log(L / lab)
  Y <- exp(lnY)
  w <- lab * Y / L
  R <- cap * Y / K
  list(Y = Y, w = w, R = R, labor_share = lab,
       I_star = I_star, I_tilde = I_tilde, constrained = as.integer(I <= I_tilde),
       gap = task_gap(I_star, N, K, L, A_K, g),              # d ln Y / dI (cost saving), >= 0 when I* = I
       dlnw_dI = task_gap(I_star, N, K, L, A_K, g) - 1 / lab, # productivity effect minus displacement
       assumption3 = as.integer(R / A_K > w / task_gamma(N, g)))
}

## ---- 4.3 multitask (Holmstrom and Milgrom 1991, eq. (5)) ----------------------------------
# Interiority note (fix round 1). Under the cost (1/2) e'Ce used here, effort is e = C^(-1) beta, so with
# cost-substitute tasks (C12 > 0) a weakly rewarded second task gets NEGATIVE effort: this happens in the
# unmeasurable-task case (Sigma22 -> infinity, beta_2 = 0; HM eq. (7)) and in the brief's own test case
# (C12 = 0.8, Sigma22 = 5: e = (0.462, -0.286)). Holmstrom and Milgrom (1991, footnote 9, p.32) avoid this by
# letting the agent supply some effort even without incentives, i.e. a cost (1/2)(e - e_bar)'C(e - e_bar);
# that shifts effort to e_bar + C^(-1) beta and leaves the formula for beta* (their eq. (5)) unchanged. The F0
# case of 01_theory.R is interior without e_bar (efforts 0.506/0.506 and 0.537/0.149); its noise threshold
# at which e_2 would reach zero is registered as f0_thr_multitask_Sigma22_e2_zero.
multitask_rates <- function(b, C, Sigma, r) {
  C <- as.matrix(C); Sigma <- as.matrix(Sigma); n <- length(b)
  stopifnot(all(dim(C) == n), all(dim(Sigma) == n), r >= 0)
  drop(solve(diag(n) + r * C %*% Sigma, b))
}
multitask_effort <- function(rates, C) drop(solve(as.matrix(C), rates))     # agent: C t = alpha
# total certainty equivalent (principal's objective once the fixed wage leaves the agent at his reservation)
multitask_surplus <- function(rates, b, C, Sigma, r) {
  e <- multitask_effort(rates, C)
  sum(b * e) - 0.5 * drop(t(e) %*% as.matrix(C) %*% e) - 0.5 * r * drop(t(rates) %*% as.matrix(Sigma) %*% rates)
}

## ---- 4.2 relational contracts ----------------------------------------------------------------
rc_delta_min <- function(temptation, gain) {
  stopifnot(temptation >= 0, gain > 0)
  temptation / (temptation + gain)
}

# Baker, Gibbons and Murphy (2002) with a bonus contract: upstream action a sets Pr(Q = Q_H) = a at cost
# a^2 / (2 kappa); P (the good's value in its alternative use) is independent of a (simplification);
# the contract pays bonus `bonus` when Q = Q_H. Fallback after reneging: spot outsourcing (S_SO > S_SE here,
# since spot employment gives no incentive), with upstream action kappa dQ / 2.
relational_bgm <- function(QL, dQ, PL, dP, kappa, bonus) {
  stopifnot(QL > PL + dP, bonus * kappa <= 1, dQ * kappa / 2 <= 1)
  a_rel <- kappa * bonus
  S_rel <- QL + a_rel * dQ - a_rel^2 / (2 * kappa)
  a_so <- kappa * dQ / 2
  S_SO <- QL + a_so * dQ - a_so^2 / (2 * kappa)
  S_SE <- QL
  gain <- S_rel - max(S_SO, S_SE)
  Q <- c(QL, QL + dQ); P <- c(PL, PL + dP)
  b <- matrix(c(0, bonus), 2, 2)                       # rows Q_L, Q_H; columns P_L, P_H
  T_int <- max(b) - min(b)                             # BGM (10)
  net <- b - 0.5 * outer(Q, P, "+")
  T_mkt <- max(net) - min(net)                         # BGM (16)
  list(a_rel = a_rel, S_rel = S_rel, S_SO = S_SO, S_SE = S_SE, gain = gain,
       T_int = T_int, T_mkt = T_mkt,
       delta_min_integrated = rc_delta_min(T_int, gain), delta_min_market = rc_delta_min(T_mkt, gain))
}

## ---- 4.1 hold-up and property rights (Hart and Moore 1990; Grossman and Hart 1986) ------------
# mu = c(none = mu0, own = mu1, both = mu2): marginal outside value as a share of the inside value
holdup_ownership <- function(xB, xS, mu = c(none = 0.2, own = 0.5, both = 0.8)) {
  stopifnot(mu[["none"]] < mu[["own"]], mu[["own"]] < mu[["both"]], mu[["both"]] < 1, mu[["none"]] >= 0)
  # outside-option class of (buyer, seller) under each ownership structure
  cls <- list(none = c("own", "own"), B = c("both", "none"), S = c("none", "both"))
  inv <- function(x, m) (1 + m) / 2 * x                # argmax (x e + m x e)/2 - e^2/2
  W <- function(eB, eS) xB * eB + xS * eS - eB^2 / 2 - eS^2 / 2
  e_B <- e_S <- surplus <- setNames(numeric(4), c("none", "B", "S", "first_best"))
  for (o in names(cls)) {
    e_B[[o]] <- inv(xB, mu[[cls[[o]][1]]]); e_S[[o]] <- inv(xS, mu[[cls[[o]][2]]])
    surplus[[o]] <- W(e_B[[o]], e_S[[o]])
  }
  e_B[["first_best"]] <- xB; e_S[["first_best"]] <- xS; surplus[["first_best"]] <- W(xB, xS)
  list(e_B = e_B, e_S = e_S, surplus = surplus,
       best_owner = names(which.max(surplus[c("none", "B", "S")])))
}
# B-ownership beats non-integration iff (xB/xS)^2 > [g(k1) - g(k0)] / [g(k2) - g(k1)], g(k) = k - k^2/2
holdup_ratio_threshold <- function(mu = c(none = 0.2, own = 0.5, both = 0.8)) {
  g <- function(m) { k <- (1 + m) / 2; k - k^2 / 2 }
  sqrt((g(mu[["own"]]) - g(mu[["none"]])) / (g(mu[["both"]]) - g(mu[["own"]])))
}

## ---- 4.3 delegation (Dessein 2002; state uniform on [0, 1] as in chapter 3 Theorem 10) --------
cs_max_intervals <- function(b) {
  stopifnot(b > 0)
  N <- 1L
  while (2 * b * (N + 1) * N < 1) N <- N + 1L
  N
}
cs_partition <- function(b, N) { i <- 0:N; i / N + 2 * b * i * (i - N) }
cs_loss <- function(b, N) 1 / (12 * N^2) + b^2 * (N^2 - 1) / 3   # principal's E[(y - omega)^2]
delegation_choice <- function(b) {
  N <- cs_max_intervals(b)
  loss_control <- min(vapply(seq_len(N), function(n) cs_loss(b, n), numeric(1)))   # best equilibrium
  loss_delegate <- b^2
  list(b = b, N = N, loss_control = loss_control, loss_delegate = loss_delegate,
       delegate = as.integer(loss_delegate <= loss_control), b_del = 1 / sqrt(12))
}

## ---- 4.4 knowledge hierarchies (Garicano 2000) ------------------------------------------------
# output per capita with `layers` layers of solvers; z = (z_w, z_1, ..., z_layers); F(z) = 1 - exp(-rate z)
kh_output <- function(z, c_learn, h_comm, rate = 1) {
  cz <- cumsum(z)                                       # knowledge frontier after each layer
  Ftot <- 1 - exp(-rate * cz[length(z)])
  ask <- exp(-rate * cz[-length(z)])                    # share of problems passed beyond layers 0..L-1
  num <- Ftot - c_learn * z[1] - sum(c_learn * h_comm * z[-1] * ask)
  num / (1 + h_comm * sum(ask))
}
kh_optimum <- function(c_learn, h_comm, rate = 1, layers = 1L, start = NULL) {
  stopifnot(c_learn > 0, h_comm > 0, h_comm < 1, rate > 0)
  n <- layers + 1L
  if (is.null(start)) start <- rep(log(1 + rate / c_learn) / rate, n)
  obj <- function(u) -kh_output(exp(u), c_learn, h_comm, rate)     # z = exp(u) > 0
  o <- stats::optim(log(start), obj, method = "BFGS", control = list(reltol = 1e-15, maxit = 10000))
  o <- stats::optim(o$par, obj, method = "Nelder-Mead", control = list(reltol = 1e-15, maxit = 20000))
  o <- stats::optim(o$par, obj, method = "BFGS", control = list(reltol = 1e-15, maxit = 10000))
  z <- exp(o$par)
  list(z_worker = z[1], z_solver = z[2], z_all = z,
       span = 1 / (h_comm * exp(-rate * z[1])),         # workers per solver of the first layer
       net_output = -o$value, convergence = o$convergence,
       F_worker = 1 - exp(-rate * z[1]))
}
kh_garicano_closed <- function(c_learn, h_comm, rate = 1) {   # Garicano (2000) eqs. (11)-(14), infinite layers
  zs <- log(rate / c_learn - log(h_comm)) / rate
  zw <- zs + log(h_comm) / rate
  list(z_solver = zs, z_worker = zw, span = rate / c_learn - log(h_comm),
       net_output = 1 - c_learn / rate * (1 + log(h_comm * rate / c_learn - h_comm * log(h_comm))))
}

## ---- 4.5 human capital (Acemoglu and Pischke 1999, Proposition 5) ------------------------------
training_fc <- function(y1, phi, c2, p_sep, beta) {
  stopifnot(y1 > 0, phi > 0, phi <= 1, c2 > 0, p_sep >= 0, p_sep < 1, beta >= 0, beta <= 1)
  q <- ((1 - p_sep) * y1 + p_sep * phi * y1) / c2       # c'(q) = (1 - p) y'(q) + p v'(q)
  cost <- c2 * q^2 / 2
  rent <- (1 - p_sep) * (1 - beta) * (1 - phi) * y1 * q # firm's expected rent (1 - p)(1 - beta) Delta(q)
  W <- rent - cost                                      # first-period wage
  firm_pay <- min(cost, rent)                           # if W > 0 the firm pays all of c and more
  list(q = q, q_first_best = y1 / c2, cost = cost, firm_rent = rent, wage_training_period = W,
       firm_pays = firm_pay, worker_pays = cost - firm_pay, firm_share = firm_pay / cost)
}

## ---- model cards -------------------------------------------------------------------------------
# GPT (vertical externality): gross value G(q) = a (q_G + q_A) + kappa q_G q_A; the GPT sector keeps a
# share theta_G of G and the application sector theta_A (theta_G + theta_A <= 1, the rest goes to buyers
# and other applications); each sector pays its own cost q_j^2 / 2.
gpt_invest <- function(a, kappa, theta_G, theta_A) {
  stopifnot(kappa > 0, kappa < 1, theta_G > 0, theta_A > 0, theta_G + theta_A <= 1)
  M <- matrix(c(1, -theta_A * kappa, -theta_G * kappa, 1), 2)          # q_G = th_G (a + k q_A), q_A = th_A (a + k q_G)
  dec <- solve(M, c(theta_G * a, theta_A * a))
  joint <- rep(a / (1 - kappa), 2)                                      # q = a + kappa q_other
  V <- function(q) a * sum(q) + kappa * prod(q) - sum(q^2) / 2          # joint surplus G(q) - costs
  list(q_G_dec = dec[1], q_A_dec = dec[2], q_G_joint = joint[1], q_A_joint = joint[2],
       V_dec = V(dec), V_joint = V(joint))
}
# make or buy: C_M(k) = coord (m0 + m1 k), C_H(k) = h0 + h1 k; k* where they cross
make_or_buy_kstar <- function(m0, m1, h0, h1, coord = 1) {
  stopifnot(h0 > coord * m0, coord * m1 > h1)
  (h0 - coord * m0) / (coord * m1 - h1)
}
# spillover: d ln y = e_ext d ln K_IT^ext
spillover_gain <- function(y0, e_ext, ext0, ext1) {
  dln <- e_ext * log(ext1 / ext0)
  list(dlny = dln, gain = y0 * (exp(dln) - 1))
}

# ==================================================================================================
# Task 12 (appended; nothing above this line changed): generators for blocks F1, F1c, F2, F3 and the
# estimators the chapter's worked examples run on them. Random numbers are drawn only inside the
# sim_heron_* generators; the caller sets the seed (02_dgp.R for the registered data, 03 to 05 for the
# Monte Carlo replications). Every estimator is in Part I's method set (H10): OLS with conventional
# standard errors, simulation, and a one-parameter numerical minimisation with optimize().
# Code names and the text's symbols (notation_additions.md 5.10 (a) to (c)):
#   elas_it, elas_it_longrun, elas_org   E_yIT, E_yIT^tot, the elasticity of organisation capital
#   y, k, l, kit, m (panel columns, logs) ln y_it, ln K_it, ln L_it, ln K_IT,it, ln M_it
#   long_diff_ols(dat, len)$b_it         beta-hat_IT(l) with l = len; levels_ols()$b_it is beta-hat_IT^lev
#   cf_estimate()$elas_it                beta-hat_IT^CF; cf_estimate()$objective is Q at the minimum
#   hedonic_index(): gamma, lambda_t     gamma (characteristic coefficients), lambda_t (year effects)
#   value regression b_it, oracle_b_it   beta-hat_IT^mv, beta-hat_IT^mv+org
# ==================================================================================================

## ---- F1 and F1c: the Heron production panel ---------------------------------------------------
# One draw of shocks gives two panels (a paired variant, design 5.1, H9): F1 with organisation capital and
# F1c with organisation capital switched off (its output elasticity set to 0); every other column is identical.
# Timing and equations (firm i, year t; logs; years 1 - burn to 0 are burn-in and are dropped):
#   productivity      omega_t = omega_{t-1} + xi_t              (first-order Markov: a random walk; the firm sees
#                                                                omega_t, the researcher never does)
#   IT capital        kit_t = mu_kit + z_i + s_t + kappa omega_{t-1},  s_t = s_{t-1} + g_it + u_t
#                     (chosen a year ahead: it responds to the productivity the firm knew at t - 1, and to its own
#                     adoption shocks u_t, which are independent of everything else)
#   organisation      korg_t = (1 - adj_org) korg_{t-1} + adj_org (kit_t + c_i) + e_t
#   capital           (partial adjustment towards a level that moves one for one with IT capital: complementarity;
#                     only the share adj_org of the gap closes each year)
#   ordinary capital  k_t = mu_k + z_i + a_t,  a_t = a_{t-1} + g_k + N(0, sd_k^2)   (exogenous: independent of omega)
#   and labour        l_t = mu_l + z_i + b_t,  b_t = b_{t-1} + g_l + N(0, sd_l^2)   (exogenous: independent of omega)
#   output (F1)       y_t = y0 + omega_t + beta_k k_t + beta_l l_t + elas_it kit_t + elas_org korg_t + eps_t
#   output (F1c)      the same with elas_org = 0
#   proxy             m_t = m0 + m_kit kit_t + m_omega omega_t + m_omega2 omega_t^2, strictly increasing in omega_t
#                     wherever m_omega + 2 m_omega2 omega_t > 0 (the scalar-unobservable and monotonicity conditions
#                     of the proxy approach are imposed on the proxy's demand directly; it is not derived from a
#                     gross-output technology)
# Long-run total elasticity: after a permanent change in kit, korg moves one for one once adjusted, so
# d y / d kit = elas_it + elas_org (truth36$elas_it_longrun). Cost columns (thousand USD): labour and ordinary
# capital are paid their output elasticity times expected value added (Theorem 2 with a markup ratio of 1);
# IT capital costs its user cost user_cost_it per USD of stock at the year's quality-adjusted IT price
# exp(dlambda (t - 1)) (the price path of block F2). Organisation capital is paid nothing and is not recorded.
heron_y0 <- function(p) {           # intercept that puts mean value added near va_mean in year 1
  gap <- p$g_it * (1 - p$adj_org) / p$adj_org                            # steady-state lag of korg behind kit + c
  ekit <- p$mu_kit + p$g_it
  log(p$va_mean) - p$beta_k * p$mu_k - p$beta_l * p$mu_l - p$elas_it * ekit - p$elas_org * (ekit - gap)
}
sim_heron_panel <- function(p) {
  n <- p$n_firm; Tt <- p$burn + p$n_year
  z <- rnorm(n, 0, p$sd_size); cfirm <- rnorm(n, 0, p$sd_c)
  omega <- rnorm(n, 0, p$sd_omega0)
  s <- -p$g_it * p$burn + rnorm(n, 0, p$sd_s0)
  a <- -p$g_k * p$burn + rnorm(n, 0, p$sd_a0); b <- -p$g_l * p$burn + rnorm(n, 0, p$sd_b0)
  gap <- p$g_it * (1 - p$adj_org) / p$adj_org
  korg <- p$mu_kit + z + s + p$kappa * omega + cfirm - gap             # start at the steady-state lag
  y0 <- heron_y0(p)
  keep <- vector("list", p$n_year)
  for (t in seq_len(Tt)) {
    xi <- rnorm(n, 0, p$sd_xi); u <- rnorm(n, p$g_it, p$sd_u)
    ea <- rnorm(n, p$g_k, p$sd_k); eb <- rnorm(n, p$g_l, p$sd_l)
    eo <- rnorm(n, 0, p$sd_eorg); eps <- rnorm(n, 0, p$sd_eps)
    s <- s + u
    kit <- p$mu_kit + z + s + p$kappa * omega                          # omega is still omega_{t-1} here
    omega <- omega + xi
    korg <- (1 - p$adj_org) * korg + p$adj_org * (kit + cfirm) + eo
    a <- a + ea; b <- b + eb
    if (t > p$burn) {
      yr <- t - p$burn
      k <- p$mu_k + z + a; l <- p$mu_l + z + b
      core <- y0 + omega + p$beta_k * k + p$beta_l * l + p$elas_it * kit
      m <- p$m0 + p$m_kit * kit + p$m_omega * omega + p$m_omega2 * omega^2
      keep[[yr]] <- list(year = yr, k = k, l = l, kit = kit, m = m, omega = omega, korg = korg,
                         y = core + p$elas_org * korg + eps, y_c = core + eps, eps = eps)
    }
  }
  make <- function(cf) {
    out <- do.call(rbind, lapply(keep, function(r) {
      y <- if (cf) r$y_c else r$y
      va_hat <- exp(y - r$eps + p$sd_eps^2 / 2)                       # expected value added
      data.frame(firm = seq_len(n), year = r$year, y = y, k = r$k, l = r$l, kit = r$kit, m = r$m,
                 va = exp(y), wage_bill = p$beta_l * va_hat, k_cost = p$beta_k * va_hat,
                 it_cost = p$user_cost_it * exp(p$dlambda * (r$year - 1)) * exp(r$kit))
    }))
    out <- out[order(out$firm, out$year), ]
    rownames(out) <- NULL
    out
  }
  hid <- do.call(rbind, lapply(keep, function(r) data.frame(firm = seq_len(n), year = r$year, omega = r$omega,
                                                            korg = r$korg)))
  hid <- hid[order(hid$firm, hid$year), ]; rownames(hid) <- NULL
  list(panel = make(FALSE), panel_cf = make(TRUE), hidden = hid)
}

## ---- F1 estimators ------------------------------------------------------------------------------
# conventional OLS standard errors: sqrt of the diagonal of s^2 (X'X)^{-1}
ols_fit <- function(Y, X) {
  fit <- lm.fit(X, Y)
  if (fit$rank < ncol(X)) stop("ols_fit: regressors are collinear")
  df <- length(Y) - ncol(X)
  s2 <- sum(fit$residuals^2) / df
  R <- qr.R(fit$qr)[seq_len(ncol(X)), seq_len(ncol(X))]
  Rinv <- backsolve(R, diag(ncol(X)))
  V <- s2 * tcrossprod(Rinv)
  piv <- fit$qr$pivot
  b <- numeric(ncol(X)); b[piv] <- fit$coefficients[seq_len(ncol(X))]
  se <- numeric(ncol(X)); se[piv] <- sqrt(diag(V))
  names(b) <- names(se) <- colnames(X)
  list(b = b, se = se, n = length(Y), s2 = s2, residuals = fit$residuals)
}
year_dummies <- function(year) {
  yrs <- sort(unique(year))[-1]
  D <- outer(year, yrs, "==") * 1
  colnames(D) <- paste0("yr", yrs)
  D
}
# levels OLS: y on k, l, kit and year dummies (beta-hat_IT^lev)
levels_ols <- function(dat) {
  X <- cbind(const = 1, k = dat$k, l = dat$l, kit = dat$kit, year_dummies(dat$year))
  f <- ols_fit(dat$y, X)
  list(b_it = f$b[["kit"]], se_it = f$se[["kit"]], b_k = f$b[["k"]], se_k = f$se[["k"]],
       b_l = f$b[["l"]], se_l = f$se[["l"]], n = f$n)
}
# len-year differences: (y_it - y_i,t-len) on the same differences of k, l, kit and dummies for the end year t,
# every t with t - len >= first year (overlapping differences); conventional OLS standard errors. Needs a
# balanced panel sorted by firm and year.
long_diff_ols <- function(dat, len) {
  yrs <- sort(unique(dat$year)); nT <- length(yrs); nF <- length(unique(dat$firm))
  stopifnot(nrow(dat) == nF * nT, !is.unsorted(dat$firm), len >= 1, len < nT,
            all(dat$year == rep(yrs, nF)))
  later <- which(dat$year >= yrs[1] + len); earlier <- later - len
  d <- function(v) dat[[v]][later] - dat[[v]][earlier]
  X <- cbind(const = 1, dk = d("k"), dl = d("l"), dkit = d("kit"), year_dummies(dat$year[later]))
  f <- ols_fit(d("y"), X)
  list(b_it = f$b[["dkit"]], se_it = f$se[["dkit"]], b_k = f$b[["dk"]], se_k = f$se[["dk"]],
       b_l = f$b[["dl"]], se_l = f$se[["dl"]], n = f$n)
}

# Control function, a minimal version of the proxy approach (Olley and Pakes 1996; Levinsohn and Petrin 2003;
# Ackerberg, Caves and Frazer 2015), for a panel in which IT capital is the only input chosen with knowledge
# of past productivity:
#   Step 1 (polynomial OLS). Regress y_it on a constant, k_it, l_it and every monomial kit^a m^b with
#     1 <= a + b <= degree (kit and m centred and scaled first). This gives beta-hat_K and beta-hat_L, and
#     m-hat_it = the fitted value minus beta-hat_K k_it - beta-hat_L l_it, the estimate of
#     elas_it kit_it + omega_it (+ constant): omega_it is a function of (kit_it, m_it) because the proxy is
#     strictly increasing in omega_it.
#   Step 2 (one-parameter minimisation). For a candidate b, omega-hat_it(b) = m-hat_it - b kit_it. Regress
#     omega-hat_it(b) on a polynomial of degree `degree` in omega-hat_i,t-1(b) (with a constant; the Markov law
#     m_omega(.)); the residual is the estimated innovation. The objective is
#     Q(b) = ( mean over firm-years of innovation_it(b) * kit_it )^2,
#     the sample version of E[innovation_it kit_it] = 0 (kit_it was chosen at t - 1, before the innovation).
#     optimize() minimises Q over b in `interval`; the minimiser is beta-hat_IT^CF.
# What is held fixed: beta-hat_K and beta-hat_L stay at their step-1 values in step 2 (in this DGP labour and
# ordinary capital are independent of productivity, so step 1 identifies them; with inputs that respond to
# omega, step 1 fails to separate them, the functional-dependence problem of Ackerberg, Caves and Frazer 2015,
# and those coefficients would join step 2). Simplifications relative to the published estimators: one state
# input (IT capital) and one moment instead of a moment per input; the proxy's demand is assumed, not derived;
# no selection (exit) correction; no year effects (the DGP has no aggregate shocks); no analytic standard
# error -- inference is the simulation range over replications (H10).
cf_poly <- function(x1, x2, degree) {
  x1 <- (x1 - mean(x1)) / sd(x1); x2 <- (x2 - mean(x2)) / sd(x2)
  out <- list()
  for (tot in seq_len(degree)) for (a in tot:0) out[[paste0("kit", a, "_m", tot - a)]] <- x1^a * x2^(tot - a)
  do.call(cbind, out)
}
cf_estimate <- function(dat, degree = 3L, interval = c(-0.5, 0.5)) {
  stopifnot(!is.unsorted(dat$firm))
  X1 <- cbind(const = 1, k = dat$k, l = dat$l, cf_poly(dat$kit, dat$m, degree))
  s1 <- ols_fit(dat$y, X1)
  mhat <- dat$y - s1$residuals - s1$b[["k"]] * dat$k - s1$b[["l"]] * dat$l
  firstyr <- min(dat$year)
  cur <- which(dat$year > firstyr); lag <- cur - 1L
  stopifnot(all(dat$firm[cur] == dat$firm[lag]), all(dat$year[cur] == dat$year[lag] + 1))
  kit_cur <- dat$kit[cur]
  innov <- function(b) {
    w <- mhat - b * dat$kit
    wl <- w[lag]
    Z <- cbind(1, outer(wl, seq_len(degree), "^"))
    lm.fit(Z, w[cur])$residuals
  }
  Q <- function(b) mean(innov(b) * kit_cur)^2
  opt <- optimize(Q, interval = interval, tol = 1e-10)
  list(elas_it = opt$minimum, objective = opt$objective, beta_k = s1$b[["k"]], beta_l = s1$b[["l"]],
       n_step1 = s1$n, n_step2 = length(cur), Q = Q)
}

## ---- F2: computer prices, hedonic index, matched-model index, growth accounting ------------------------
# (Fix rounds 1 and 2, controller rulings: the gap between the indexes arises from entry, not from selection on pricing
# noise; cohorts improve; the chapter's hedonic index is estimated on entrants.) Computer models j enter n_new a year
# from year 1 - burn_m on (burn_m >= max_age, so the age mix of the models on sale is stationary from year 1). Entry
# cohort t draws its log characteristics x_j = (log speed, log memory, log storage) from N(x0 + g_x (t - 1), sd_x^2):
# with g_x > 0 each cohort is better than the last. Each year a live model's log price is
#   ln p_jt = lambda_t + x_j' gamma + age_premium (t - entry_j) + eps_jt,   eps iid N(0, sd_eps^2),
# with lambda_t - lambda_{t-1} = dlambda. Entry prices: a new model is priced at the frontier, lambda_t + x_j' gamma
# (+ noise). Incumbent price paths: a model's quality-adjusted price falls by dlambda + age_premium a year, i.e.
# age_premium log points a year more slowly than the frontier. Exit: after each year with probability p_exit,
# independent of prices and characteristics, and at age max_age.
# True quality-adjusted decline (truth36$price_decline): exp(dlambda) - 1, the fall of the frontier (entry) price per
# unit of quality. What each index records, by construction:
#   hedonic on entrants   the brief's regression (hedonic_index) on the models in their year of entry: all on the frontier,
#                         age 0, so the omitted age term vanishes: unbiased for exp(dlambda) - 1
#   hedonic on all models the same regression on every model-year: within a year age is negatively correlated with x
#                         (older cohorts are worse), so the characteristic coefficients absorb part of the age premium
#                         and the year effects are pulled towards the matched-model index; adding age
#                         (hedonic_index(prices, with_age = TRUE), report only) removes the bias
#   matched model         continuing models only: exp(dlambda + age_premium) - 1 (truth36$matched_expected); it misses
#                         the price cuts that arrive with new models
#   unit value            the mean log price of all models on sale, no adjustment: dlambda + gamma' g_x a year, because
#                         the models on sale improve; it understates the fall most
# Prices in USD, speed in GHz, memory and storage in GB.
sim_heron_prices <- function(p) {
  cohorts <- (1 - p$burn_m):p$n_year
  rows <- list(); live <- NULL; next_id <- 1L
  for (t in cohorts) {
    nx <- matrix(rnorm(3 * p$n_new, 0, p$sd_x), ncol = 3) +
      matrix(p$x0 + p$g_x * (t - 1), nrow = p$n_new, ncol = 3, byrow = TRUE)
    new <- data.frame(model = next_id:(next_id + p$n_new - 1L), entry = t, x1 = nx[, 1], x2 = nx[, 2], x3 = nx[, 3])
    next_id <- next_id + p$n_new
    live <- rbind(live, new)
    eps <- rnorm(nrow(live), 0, p$sd_eps)
    lnp <- p$lambda1 + p$dlambda * (t - 1) + drop(as.matrix(live[, c("x1", "x2", "x3")]) %*% p$gamma) +
      p$age_premium * (t - live$entry) + eps
    if (t >= 1) rows[[length(rows) + 1L]] <- data.frame(model = live$model, year = t, entry = live$entry,
                                                        speed = exp(live$x1), memory = exp(live$x2),
                                                        storage = exp(live$x3), price = exp(lnp))
    exit <- runif(nrow(live)) < p$p_exit | (t - live$entry + 1) >= p$max_age
    live <- live[!exit, ]
  }
  out <- do.call(rbind, rows)
  out <- out[order(out$year, out$model), ]; rownames(out) <- NULL
  out
}
# Hedonic index: OLS of log price on log speed, log memory, log storage and year dummies (year 1 the base).
# The rows used are the caller's choice: the chapter's hedonic index passes the entry-year rows (fix round 2), the
# all-model version passes every row. with_age = TRUE adds the model's age (year - entry) as a regressor (report only;
# the default keeps the brief's functional form and call hedonic_index(prices)).
# index[t] = exp(lambda-hat_t - lambda-hat_1); adj_decline = exp((lambda-hat_T - lambda-hat_1)/(T - 1)) - 1, the
# average annual quality-adjusted price change; ci = the same transform of lambda-hat_T -/+ 1.96 conventional
# standard errors (a 95% interval).
hedonic_index <- function(prices, with_age = FALSE) {
  yrs <- sort(unique(prices$year)); nT <- length(yrs)
  X <- cbind(const = 1, log_speed = log(prices$speed), log_memory = log(prices$memory),
             log_storage = log(prices$storage), year_dummies(prices$year))
  if (with_age) X <- cbind(X, age = prices$year - prices$entry)
  f <- ols_fit(log(prices$price), X)
  lam <- c(0, f$b[paste0("yr", yrs[-1])]); names(lam) <- yrs
  last <- paste0("yr", yrs[nT]); se_last <- f$se[[last]]
  tr <- function(v) exp(v / (nT - 1)) - 1
  list(index = exp(lam), adj_decline = tr(lam[[nT]]),
       ci = c(tr(lam[[nT]] - qnorm(0.975) * se_last), tr(lam[[nT]] + qnorm(0.975) * se_last)),
       lambda_T = lam[[nT]], se_lambda_T = se_last,
       gamma = f$b[c("log_speed", "log_memory", "log_storage")], se_gamma = f$se[c("log_speed", "log_memory", "log_storage")],
       annual = exp(diff(lam)) - 1, n = f$n, resid = f$residuals)   # resid in the row order of `prices`
}
# Matched-model index: for each pair of adjacent years, the mean change in log price over the models observed
# in both years (a chained geometric index, no quality adjustment beyond holding the model fixed).
# Unit-value index: the change in the mean log price of all models on sale (no quality adjustment at all).
matched_model_index <- function(prices) {
  yrs <- sort(unique(prices$year)); nT <- length(yrs)
  key <- paste(prices$model, prices$year)
  step <- n_matched <- numeric(nT - 1)
  for (i in seq_len(nT - 1)) {
    now <- prices[prices$year == yrs[i + 1], ]
    prev <- match(paste(now$model, yrs[i]), key)
    ok <- !is.na(prev)
    step[i] <- mean(log(now$price[ok]) - log(prices$price[prev[ok]])); n_matched[i] <- sum(ok)
  }
  mlp <- tapply(log(prices$price), prices$year, mean)
  list(index = exp(c(0, cumsum(step))), matched_decline = exp(mean(step)) - 1, annual = exp(step) - 1,
       n_matched = n_matched, unit_value_change = exp((mlp[[nT]] - mlp[[1]]) / (nT - 1)) - 1,
       unit_index = exp(unname(mlp) - mlp[[1]]))          # fix round 2: the unit-value index series (year 1 = 1)
}
# growth accounting: contributions share_j * dx_j and the residual dy - sum of contributions (Theorem 3)
growth_accounting <- function(dy, dx, share) {
  stopifnot(length(dx) == length(share), identical(names(dx), names(share)))
  contrib <- share * dx
  list(contrib = contrib, residual = dy - sum(contrib))
}
# Industry growth accounting on the Heron panel (the industry = the 1,500 firms summed), years 1 to T:
# average annual log growth of real value added, ordinary capital, employment and real IT capital, with
# nominal IT capital (quality units times the true price exp(dlambda (t - 1))) deflated by the index `deflator`
# (year 1 = 1). Shares are the average over years of the aggregate cost shares in value added.
industry_growth <- function(panel, deflator, dlambda) {
  yrs <- sort(unique(panel$year)); nT <- length(yrs)
  agg <- function(v) tapply(v, panel$year, sum)
  va <- agg(panel$va); K <- agg(exp(panel$k)); L <- agg(exp(panel$l))
  it_nom <- agg(exp(panel$kit) * exp(dlambda * (panel$year - 1)))
  g <- function(v) (log(v[[nT]]) - log(v[[1]])) / (nT - 1)
  share <- c(K = mean(agg(panel$k_cost) / va), L = mean(agg(panel$wage_bill) / va), IT = mean(agg(panel$it_cost) / va))
  dx <- c(K = g(K), L = g(L), IT = g(it_nom / deflator))
  list(dy = g(va), dx = dx, share = share, it_nominal_growth = g(it_nom))
}

## ---- F3: market value of the Heron firms in the last year ------------------------------------------
# Built on the F1 panel's last year (data frame `last`: firm, k, kit, korg, in logs, and the year's IT price
# p_it). Stocks in thousand USD: ordinary capital exp(k); IT capital at current prices p_it exp(kit);
# organisation capital org_per_it exp(gap) p_it exp(korg), i.e. org_per_it USD per USD of IT capital once
# adjusted (gap = the steady-state lag of korg, so the average firm holds about org_per_it USD per IT USD);
# other assets exp(k) times a lognormal draw. The market values every asset at one USD per USD:
#   V_i = (K_i + K_IT,i + K_org,i + other_i) exp(nu_i - sd_nu^2 / 2),  nu_i iid N(0, sd_nu^2).
# Mechanism by construction: K_org is about org_per_it times K_IT and is missing from the regression, so the
# coefficient on K_IT picks up about 1 + org_per_it; adding K_org (the oracle regression) returns it near 1.
sim_heron_value <- function(p, last) {
  n <- nrow(last)
  k_usd <- exp(last$k); it_usd <- last$p_it * exp(last$kit)
  org_usd <- p$org_per_it * exp(p$gap) * last$p_it * exp(last$korg)
  other_usd <- k_usd * exp(rnorm(n, log(p$other_ratio), p$sd_other))
  nu <- rnorm(n, 0, p$sd_nu)
  value <- (k_usd + it_usd + org_usd + other_usd) * exp(nu - p$sd_nu^2 / 2)
  list(value = data.frame(firm = last$firm, value = value, k_usd = k_usd, it_usd = it_usd, other_usd = other_usd),
       org_usd = org_usd)
}
# market-value OLS: value on ordinary capital, IT capital and other assets (and organisation capital when given)
value_ols <- function(v, org_usd = NULL) {
  X <- cbind(const = 1, k_usd = v$k_usd, it_usd = v$it_usd, other_usd = v$other_usd)
  if (!is.null(org_usd)) X <- cbind(X, org_usd = org_usd)
  f <- ols_fit(v$value, X)
  out <- list(b_it = f$b[["it_usd"]], se_it = f$se[["it_usd"]], b_k = f$b[["k_usd"]], se_k = f$se[["k_usd"]],
              b_other = f$b[["other_usd"]], se_other = f$se[["other_usd"]], n = f$n)
  if (!is.null(org_usd)) { out$b_org <- f$b[["org_usd"]]; out$se_org <- f$se[["org_usd"]] }
  out
}

# ==================================================================================================
# Fix round 1 (appended): decompositions, the measurement-error variant, the implied market-value coefficient.
# ==================================================================================================
# Exact Frisch-Waugh split of the IT coefficient (levels when len = 0, len-year differences otherwise) on a panel
# whose hidden productivity and organisation capital are known (truth36$hidden, same firm-year order). With r the
# residual of (the difference of) kit on the other regressors, b_IT = sum(r y) / sum(r^2); substituting the DGP's
# y = y0 + omega + beta_k k + beta_l l + elas_it kit + elas_org korg + eps gives
#   b_IT = elas_it + elas_org sum(r korg)/sum(r^2) + sum(r omega)/sum(r^2) + sum(r eps)/sum(r^2)
# (the parts org, prod, noise); the other regressors drop out because r is orthogonal to them.
fw_decompose <- function(dat, hid, p, len = 0L) {
  stopifnot(identical(dat$firm, hid$firm), identical(dat$year, hid$year))
  eps <- dat$y - (heron_y0(p) + hid$omega + p$beta_k * dat$k + p$beta_l * dat$l + p$elas_it * dat$kit + p$elas_org * hid$korg)
  if (len == 0L) {
    pick <- function(v) v
    Xo <- cbind(const = 1, k = dat$k, l = dat$l, year_dummies(dat$year))
  } else {
    later <- which(dat$year >= min(dat$year) + len); earlier <- later - len
    pick <- function(v) v[later] - v[earlier]
    Xo <- cbind(const = 1, dk = pick(dat$k), dl = pick(dat$l), year_dummies(dat$year[later]))
  }
  r <- lm.fit(Xo, pick(dat$kit))$residuals
  part <- function(v) sum(r * pick(v)) / sum(r^2)
  list(b = part(dat$y), direct = p$elas_it, org = p$elas_org * part(hid$korg), prod = part(hid$omega), noise = part(eps))
}
# Measurement-error variant F1me: F1 with organisation capital off (elas_org = 0) and the productivity channel off
# (kappa = 0), and classical error added to measured IT capital: kit_obs = kit + sd_me e, e iid N(0, 1), one draw of e
# scaled by each sd_me (a paired variant). Returns one panel per error size.
sim_heron_me <- function(p, sd_me) {
  q <- p; q$elas_org <- 0; q$kappa <- 0
  d <- sim_heron_panel(q)$panel
  e <- rnorm(nrow(d))
  lapply(sd_me, function(s) { o <- d; o$kit <- d$kit + s * e; o })
}
# Market-value coefficient implied by the DGP on given stocks: V is (up to valuation noise) the sum of the assets,
# so OLS of V on (1, K, K_IT, other) has expectation 1 + (partial slope of K_org on K_IT given 1, K, other).
value_implied <- function(v, org_usd) {
  X <- cbind(const = 1, k_usd = v$k_usd, it_usd = v$it_usd, other_usd = v$other_usd)
  1 + ols_fit(org_usd, X)$b[["it_usd"]]
}
