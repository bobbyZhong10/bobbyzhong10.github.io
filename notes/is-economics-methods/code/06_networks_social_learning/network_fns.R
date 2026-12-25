# ------------------------------------------------------------------
# network_fns.R -- functions of chapter 6 ("networks, social learning and collective action"). First the theory
# functions (the closed forms of Sections 3 and 4), then the functions of the Linnet case (blocks N1 and N2).
#
# Every theory function is deterministic; cascade_play() takes the coin flips as an argument. The closed forms are
# checked against independent numerical solutions or enumerations in tests/test_fns.R. The sources named below are the
# works the chapter cites for each model; the forms are the standard textbook versions and the chapter's own
# derivations, not transcriptions.
#
# Signatures. G is a square, symmetric, nonnegative adjacency matrix with zero diagonal (g_ij = 1 for a tie, or a
# positive weight); "decay" is the Bonacich attenuation parameter (zeta in the chapter's text).
#   bonacich_c(G, decay, w = NULL)                    -> numeric n: (I - decay G)^(-1) w, w = 1 by default
#   eigen_c(G)                                        -> numeric n: leading eigenvector, scaled to max 1
#   spectral_radius(G)                                -> scalar
#   lq_equilibrium(G, a = 1, cost = 1, comp)          -> list(x, total, decay, rho)
#   intercentrality(G, decay)                         -> numeric n: b_i^2 / m_ii
#   bass_F(t, p_inn, q_imi), bass_f(t, p_inn, q_imi)  -> cumulative share adopted, adoption density
#   bass_peak(p_inn, q_imi)                           -> list(interior, t_peak, F_peak, f_peak)
#   threshold_spread(G, q, seeds)                     -> list(adopted (logical n), rounds)
#   cohesion(G, S)                                    -> scalar: min over i in S of i's share of ties inside S
#   cascade_probs(prec, n = Inf, tie = "coin")        -> named numeric: correct, wrong, none, pair_up,
#                                                        pair_down, pair_none
#   cascade_play(signals, prec, tie = "coin", coins = NULL) -> character: "correct" / "wrong" / "none" per row
#   career_effort(delta, var_ability, var_noise, cost = 1, T = 2) -> numeric T: effort in periods 1..T
#   reputation_premium(delta, c_high, c_low, q = 1, punish = 0) -> list(p_min, premium, rent, temptation)
#   commons_eq(n, a, b, c, tax = 0)                   -> list(x_nash, X_nash, X_opt, tax_pigou, overuse,
#                                                        welfare_nash, welfare_opt)
#   pg_nash(w, a)                                     -> list(g, G, contributor (0/1), x)
#   pg_samuelson(w, a)                                -> scalar: the Samuelson total (1 - a) sum(w)
#   warm_glow_eq(n, w, a, glow)                       -> list(g, G)
#   tullock_eq(n, V, r = 1)                           -> list(exists, x, total, dissipation, payoff)
#   tournament_effort(dW, sigma, cost = 1)            -> list(e, g0, soc_sufficient, dW_first_best)
#   contest_entry(n, V, s, cost = 1)                  -> data.frame(n, effort, total, best, win_prob, payoff,
#                                                        kappa, soc_sufficient), one row per element of n
#   contest_kappa_bar(n_max = 200)                    -> list(kappa_bar, n_at, thresholds)
#   review_selection(Q, sigma, cutoff)                -> list(z, mills, post_prob, posted_mean, posted_var, bias,
#                                                        var_ratio)
#   review_needed(h, sigma, Q, cutoff)                -> list(k_nosel, k_sel, inflate, buyers_sel)
#
# Models, assumptions and the parameter region where each formula holds:
#
#  bonacich_c    Bonacich (1987) centrality with attenuation decay: b = sum_k decay^k G^k w = (I - decay G)^(-1) w,
#                counting walks of every length from i, the walk of length 0 included (the form used by Ballester,
#                Calvo-Armengol and Zenou 2006). Holds iff decay * rho(G) < 1 (rho = spectral radius); otherwise
#                the series diverges and the function stops. igraph::alpha_centrality computes the same vector for
#                a symmetric G (checked in tests).
#  eigen_c       Leading eigenvector of G (Perron vector, nonnegative for a connected G), scaled to max 1, the
#                normalisation of igraph::eigen_centrality.
#  lq_equilibrium  Linear-quadratic game on a network (Ballester, Calvo-Armengol and Zenou 2006, the case without
#                global substitution): u_i = a x_i - (cost/2) x_i^2 + comp x_i sum_j g_ij x_j, x_i >= 0, a > 0,
#                cost > 0, comp >= 0 (local complements). First-order conditions cost x = a 1 + comp G x give
#                x* = (a/cost) b(G, comp/cost). Existence and uniqueness: when (comp/cost) rho(G) < 1 the system has
#                the unique solution above, it is positive, and each u_i is strictly concave in x_i, so it is the
#                unique Nash equilibrium (the game is a potential game with a strictly concave potential iff
#                I - (comp/cost) G is positive definite, which for G >= 0 symmetric is the same condition). When
#                (comp/cost) rho(G) >= 1 best responses explode and no equilibrium exists: the function stops.
#                Strategic substitutes (comp < 0) are not implemented (the chapter only states that case).
#  intercentrality  Key-player index b_i^2 / m_ii, M = (I - decay G)^(-1) (Ballester, Calvo-Armengol and Zenou 2006).
#                Removing player i lowers sum(b) by exactly b_i^2 / m_ii (Sherman-Morrison), so in the game above
#                the drop in total equilibrium effort is (a/cost) b_i^2 / m_ii and the key player is its argmax.
#                Same region: decay * rho(G) < 1.
#  bass_*        Bass (1969) model, dF/dt = (p_inn + q_imi F)(1 - F), F(0) = 0, p_inn > 0, q_imi >= 0 (innovation
#                and imitation coefficients; the literature writes p and q). Closed form
#                F(t) = (1 - e^(-(p+q)t)) / (1 + (q/p) e^(-(p+q)t)). The density peaks at an interior time
#                t* = ln(q/p)/(p + q) iff q > p, with F(t*) = 1/2 - p/(2q) and f(t*) = (p + q)^2 / (4q); if q <= p
#                the density is largest at t = 0 (bass_peak returns interior = 0, t_peak = 0). Per unit of market
#                size m (adopters = m F).
#  threshold_spread, cohesion  Threshold (coordination) contagion in the spirit of Morris (2000) on a finite
#                graph: a node adopts once the share of its neighbours (weighted by g_ij) that have adopted is at
#                least q, 0 < q <= 1; seeds adopt at the start; nobody un-adopts (progressive dynamics; synchronous
#                rounds). The final adopted set is the complement of the largest set T of non-seeds with
#                cohesion(G, T) > 1 - q, where cohesion(G, T) = min over i in T of sum_{j in T} g_ij / sum_j g_ij
#                (the chapter's finite-graph statement; Morris's cohesion concept; checked by enumeration of
#                subsets in tests). A node without ties never adopts unless seeded (its cohesion is set to 1).
#                Ties at exactly q are resolved with a tolerance of 1e-12 (shares are ratios of small integers).
#  cascade_*     Bikhchandani, Hirshleifer and Welch (1992) binary model: state V in {0, 1} with prior 1/2;
#                agents act once in a fixed order, adopt (worth V - 1/2) or reject (0); each has a private
#                signal equal to the state with probability prec in (1/2, 1); each sees all earlier actions, not
#                signals. Tie rule "coin" (indifferent agents adopt with probability 1/2; the rule of BHW's
#                specific model, p.996) or "own" (indifferent
#                agents follow their own signal; the textbook variant). Without loss of generality V = 1, so an
#                "up" cascade is correct. A cascade has started after n agents if the next agent's action no
#                longer depends on his signal. Cascades can start only after an even number of agents; per pair,
#                coin rule: up p(1 + p)/2, down (1 - p)(2 - p)/2, none p(1 - p); own rule: p^2, (1 - p)^2,
#                2p(1 - p). After n agents (m = floor(n/2) pairs): correct = up (1 - r^m)/(1 - r),
#                wrong = down (1 - r^m)/(1 - r), none = r^m, r = pair_none; n = Inf gives up/(1 - r), down/(1 - r).
#                cascade_play() runs the agents by Bayesian updating of the public log-likelihood ratio (not by
#                the pair formulas): signals is a 0/1 matrix (rows = sequences, columns = agents, 1 = the signal
#                that matches V = 1); coins is a 0/1 matrix of the same shape (1 = adopt if indifferent).
#  career_effort Holmstrom (1999) career concerns, fixed ability: ability eta ~ N(m, var_ability), output
#                y_t = eta + e_t + eps_t, eps_t ~ N(0, var_noise) iid, wage w_t = E[y_t | y_1..y_(t-1)] (competitive
#                market, risk-neutral agent, no contracts on output), cost cost * e^2 / 2 per period, discount
#                delta, T periods. In the equilibrium the market conjectures e* correctly; effort in t is
#                e_t = (1/cost) sum_{s = t+1}^{T} delta^(s-t) h_eps / (h_eta + (s - 1) h_eps), h = 1/variance (the
#                weight of y_t in the posterior mean at s). T = 2: e_1 = delta var_ability / (var_ability +
#                var_noise) / cost, e_2 = 0. Holds for every delta >= 0 and positive variances (the agent's
#                problem is strictly concave); effort falls over time as the market's belief sharpens.
#  reputation_premium  Klein and Leffler (1981) quality-assuring price as an application of chapter 2's
#                Theorem 16: a seller sells q units per period at price p; high quality costs c_high per unit, low
#                quality c_low < c_high; low quality sold as high is discovered after one period and buyers then
#                give the seller the punishment payoff `punish` per period for ever. Honest is self-enforcing iff
#                R/(1 - delta) >= T + delta P/(1 - delta) with R = (p - c_high) q, T = (p - c_low) q, P = punish,
#                i.e. delta >= (T - R)/(T - P), i.e. p >= p_min = (c_high - (1 - delta) c_low)/delta + punish/q.
#                premium = p_min - c_high = (1 - delta)(c_high - c_low)/delta + punish/q, strictly decreasing in
#                delta. Holds for 0 < delta < 1 and buyers who stop buying after one cheat (grim trigger).
#  commons_eq    Common-pool resource (the tragedy of the commons; Hardin 1968; the Pigou correction): n users
#                choose use x_i >= 0, the return per unit of use is a - b X (X = total use), private cost c per
#                unit, a > c >= 0, b > 0. Symmetric Nash: x_i = (a - c - tax)/(b (n + 1)); optimum X* = (a - c)/(2b);
#                Pigou tax tax* = (a - c)(n - 1)/(2n) = the marginal external cost b X* (n - 1)/n at the optimum.
#                The Nash equilibrium is unique (each payoff strictly concave, linear best responses with slope
#                -1/2) and interior when a > c + tax. X_nash > X* iff n >= 2.
#  pg_nash, pg_samuelson  Private provision of a public good (Bergstrom, Blume and Varian 1986), identical
#                Cobb-Douglas u_i = a ln x_i + (1 - a) ln G, 0 < a < 1, budget x_i + g_i = w_i, g_i >= 0,
#                G = sum g_i. Nash: contributors C give g_i = w_i - rho_a G with rho_a = a/(1 - a) and
#                G = sum_{C} w_i / (1 + |C| rho_a); C is found by adding agents in decreasing order of w while
#                w_i > rho_a G (the equilibrium is unique: both goods normal). Neutrality (Warr 1983; Bergstrom,
#                Blume and Varian 1986): a transfer among contributors that keeps every one of them contributing
#                leaves G and every x_i unchanged. Samuelson: every interior Pareto optimum satisfies
#                sum_i MRS_i = 1, which with this utility gives (1 - a) sum x_i = a G, so G_S = (1 - a) sum w,
#                the same for every distribution (Samuelson 1954 condition). G_nash < G_S whenever n >= 2.
#  warm_glow_eq  Impure altruism (Andreoni 1990): u_i = a ln x_i + (1 - a) ln G + glow ln g_i, glow >= 0, equal
#                wealth w, n players. Symmetric Nash g = w ((1 - a) + n glow) / (n (a + glow) + (1 - a)); with
#                glow = 0 it is pg_nash with equal wealth. Per-capita giving falls in n and tends to 0 if glow = 0,
#                to glow w/(a + glow) > 0 if glow > 0. With glow > 0 each payoff is strictly concave in g_i and
#                the symmetric equilibrium is the one computed (asymmetric equilibria are not considered).
#  tullock_eq    Tullock (1980) contest, n risk-neutral players, prize V, effort cost 1 per unit, win probability
#                x_i^r / sum_j x_j^r (Tullock 1980 is not available locally: the form is the standard one, cited
#                from the entry). Symmetric equilibrium x* = r (n - 1) V / n^2, total r (n - 1) V / n, dissipation
#                share r (n - 1)/n, payoff V/n - x*. Region: for r <= 1 each payoff is concave in own effort and x*
#                is the unique equilibrium; for 1 < r <= n/(n - 1) the symmetric point is still a pure-strategy
#                equilibrium (checked on a grid in tests); for r > n/(n - 1) the payoff at x* is negative, the
#                symmetric pure equilibrium does not exist and the function returns exists = 0 with NA values.
#  tournament_effort  Lazear and Rosen (1981) two-player rank-order tournament: output q_j = e_j + eps_j, eps_j
#                ~ N(0, sigma^2) iid, the higher output wins W_1, the other W_2, spread dW = W_1 - W_2, effort cost
#                cost * e^2 / 2. Symmetric equilibrium: dW g0 = cost e, g0 = density of eps_j - eps_i at 0 =
#                1/(2 sigma sqrt(pi)). Second-order condition: own payoff dW G(e_i - e*) - cost e_i^2/2 is
#                strictly concave if dW max|g'| < cost, max|g'| = 1/(2 sigma^2 sqrt(2 pi e)) (soc_sufficient = 1);
#                outside that region the symmetric point may fail to be a pure equilibrium. With the value of
#                output 1 per unit, first-best effort is 1/cost, reached at dW_first_best = 1/g0. Participation
#                (W_2 + dW/2 - cost e*^2/2 >= outside option) is a level condition on W_2, not computed here.
#  contest_entry, contest_kappa_bar  Contest with n entrants (crowdsourcing; the trade-off of Terwiesch and Xu
#                2008 and Boudreau, Lacetera and Lakhani 2011, here in the chapter's own stylised form): entry
#                quality y_i = e_i + eps_i, eps_i Gumbel with scale s iid, the best entry wins V, cost cost*e^2/2.
#                Win probabilities are logit, exp(e_i/s)/sum exp(e_j/s). Symmetric equilibrium
#                e*(n) = V (n - 1)/(n^2 s cost) (0 at n = 1), expected best quality
#                E[max y] = e*(n) + s (ln n + Euler's gamma). With kappa = V/(s^2 cost):
#                per-capita effort falls in n for n >= 2 (incentive effect); E[max y] rises from n to n + 1 iff
#                kappa < ln(1 + 1/n) / (f(n) - f(n + 1)), f(n) = (n - 1)/n^2 (parallel-path effect against the
#                incentive effect); it rises at every n iff kappa < kappa_bar = the minimum of these thresholds
#                (contest_kappa_bar). Second-order condition: the own payoff is strictly concave if
#                kappa < 6 sqrt(3) (max |p(1 - p)(1 - 2p)| = 1/(6 sqrt 3)); soc_sufficient flags it.
#                Participation: payoff V/n - cost e*^2/2 (returned).
#  review_selection, review_needed  Ratings with self-selected posting (the chapter's model card in 3.5): a
#                buyer's experience is r ~ N(Q, sigma^2), she posts it iff r > cutoff. z = (cutoff - Q)/sigma,
#                mills = phi(z)/(1 - Phi(z)); post probability 1 - Phi(z); posted mean Q + sigma mills (bias
#                sigma mills > 0, falling in Q: ratings are inflated and compressed); posted variance
#                sigma^2 (1 + z mills - mills^2); var_ratio = posted variance / sigma^2 = d(posted mean)/dQ. A reader
#                who knows the rule and inverts the posted-mean function needs k_sel = (sigma/h)^2 / var_ratio
#                posted ratings for standard error h (delta method), against k_nosel = (sigma/h)^2 without
#                selection; buyers_sel = k_sel / post_prob. A naive reader's average converges to Q + bias, so it
#                never reaches precision h < bias.
# ------------------------------------------------------------------

## ---- 3.1 network structure ---------------------------------------------------------------------------
.check_G <- function(G) {
  if (!is.matrix(G) || nrow(G) != ncol(G)) stop("G must be a square matrix")
  if (any(G < 0) || any(diag(G) != 0) || max(abs(G - t(G))) > 0) stop("G must be symmetric, nonnegative, zero diagonal")
  invisible(TRUE)
}
spectral_radius <- function(G) max(abs(eigen(G, symmetric = TRUE, only.values = TRUE)$values))

bonacich_c <- function(G, decay, w = NULL) {
  .check_G(G)
  n <- nrow(G); if (is.null(w)) w <- rep(1, n)
  rho <- spectral_radius(G)
  if (decay < 0 || decay * rho >= 1) stop(sprintf("bonacich_c: decay * rho(G) = %.6g must be in [0, 1)", decay * rho))
  drop(solve(diag(n) - decay * G, w))
}

eigen_c <- function(G) {
  .check_G(G)
  v <- eigen(G, symmetric = TRUE)$vectors[, 1]
  v <- v * sign(sum(v))
  v / max(v)
}

## ---- 3.2 games on networks -------------------------------------------------------------------------------
lq_equilibrium <- function(G, a = 1, cost = 1, comp) {
  stopifnot(a > 0, cost > 0, comp >= 0)
  decay <- comp / cost
  rho <- spectral_radius(G)
  if (decay * rho >= 1) stop(sprintf("lq_equilibrium: (comp/cost) * rho(G) = %.6g >= 1, no equilibrium", decay * rho))
  x <- a / cost * bonacich_c(G, decay)
  list(x = x, total = sum(x), decay = decay, rho = rho)
}

intercentrality <- function(G, decay) {
  .check_G(G)
  n <- nrow(G); rho <- spectral_radius(G)
  if (decay < 0 || decay * rho >= 1) stop("intercentrality: decay * rho(G) must be in [0, 1)")
  M <- solve(diag(n) - decay * G)
  b <- rowSums(M)
  b^2 / diag(M)
}

## ---- 3.3 diffusion and contagion ------------------------------------------------------------------------
bass_F <- function(t, p_inn, q_imi) {
  stopifnot(p_inn > 0, q_imi >= 0)
  e <- exp(-(p_inn + q_imi) * t)
  (1 - e) / (1 + (q_imi / p_inn) * e)
}
bass_f <- function(t, p_inn, q_imi) { F <- bass_F(t, p_inn, q_imi); (p_inn + q_imi * F) * (1 - F) }

bass_peak <- function(p_inn, q_imi) {
  stopifnot(p_inn > 0, q_imi >= 0)
  if (q_imi <= p_inn) return(list(interior = 0, t_peak = 0, F_peak = 0, f_peak = p_inn))
  t <- log(q_imi / p_inn) / (p_inn + q_imi)
  list(interior = 1, t_peak = t, F_peak = 1 / 2 - p_inn / (2 * q_imi), f_peak = (p_inn + q_imi)^2 / (4 * q_imi))
}

cohesion <- function(G, S) {
  if (length(S) == 0) return(1)
  deg <- rowSums(G)
  sh <- vapply(S, function(i) if (deg[i] == 0) 1 else sum(G[i, S]) / deg[i], 0)
  min(sh)
}

threshold_spread <- function(G, q, seeds) {
  stopifnot(q > 0, q <= 1)
  n <- nrow(G); deg <- rowSums(G)
  ad <- rep(FALSE, n); ad[seeds] <- TRUE
  rounds <- 0
  repeat {
    sh <- ifelse(deg > 0, drop(G %*% ad) / pmax(deg, 1e-300), 0)
    new <- !ad & deg > 0 & sh >= q - 1e-12
    if (!any(new)) break
    ad <- ad | new; rounds <- rounds + 1
  }
  list(adopted = ad, rounds = rounds)
}

## ---- 3.4 cascades ------------------------------------------------------------------------------------
cascade_probs <- function(prec, n = Inf, tie = c("coin", "own")) {
  tie <- match.arg(tie)
  stopifnot(prec > 1 / 2, prec < 1, n >= 0)
  p <- prec
  if (tie == "coin") { up <- p * (1 + p) / 2; dn <- (1 - p) * (2 - p) / 2 } else { up <- p^2; dn <- (1 - p)^2 }
  r <- 1 - up - dn
  m <- if (is.finite(n)) floor(n / 2) else Inf
  geo <- if (is.finite(m)) (1 - r^m) / (1 - r) else 1 / (1 - r)
  none <- if (is.finite(m)) r^m else 0
  c(correct = up * geo, wrong = dn * geo, none = none, pair_up = up, pair_down = dn, pair_none = r)
}

cascade_play <- function(signals, prec, tie = c("coin", "own"), coins = NULL) {
  tie <- match.arg(tie)
  signals <- as.matrix(signals); R <- nrow(signals); n <- ncol(signals)
  if (tie == "coin" && (is.null(coins) || !all(dim(coins) == dim(signals)))) stop("cascade_play: coin rule needs coins")
  L <- log(prec / (1 - prec)); eps <- 1e-9
  # action probability (adopt) given public log LR l, signal value llr_s, and the tie rule
  act <- function(z, own_high) ifelse(z > eps, 1, ifelse(z < -eps, 0, if (tie == "coin") 0.5 else as.numeric(own_high)))
  pA <- function(l, V) {                      # P(adopt | V, public l), vectorised over l
    ph <- if (V == 1) prec else 1 - prec
    ph * act(l + L, TRUE) + (1 - ph) * act(l - L, FALSE)
  }
  l <- rep(0, R)
  for (t in seq_len(n)) {
    z <- l + ifelse(signals[, t] == 1, L, -L)
    a <- ifelse(z > eps, 1, ifelse(z < -eps, 0, if (tie == "coin") coins[, t] else signals[, t]))
    a1 <- pA(l, 1); a0 <- pA(l, 0)
    l <- l + ifelse(a == 1, log(a1 / a0), log((1 - a1) / (1 - a0)))
  }
  ifelse(l - L > eps, "correct", ifelse(l + L < -eps, "wrong", "none"))
}

## ---- 4.1 reputation and career concerns ---------------------------------------------------------------
career_effort <- function(delta, var_ability, var_noise, cost = 1, T = 2) {
  stopifnot(delta >= 0, var_ability > 0, var_noise > 0, cost > 0, T >= 1)
  h_eta <- 1 / var_ability; h_eps <- 1 / var_noise
  vapply(seq_len(T), function(t) {
    if (t == T) return(0)
    s <- (t + 1):T
    sum(delta^(s - t) * h_eps / (h_eta + (s - 1) * h_eps)) / cost
  }, 0)
}

reputation_premium <- function(delta, c_high, c_low, q = 1, punish = 0) {
  stopifnot(delta > 0, delta < 1, c_high > c_low, q > 0)
  p_min <- (c_high - (1 - delta) * c_low) / delta + punish / q
  list(p_min = p_min, premium = p_min - c_high, rent = (p_min - c_high) * q, temptation = (c_high - c_low) * q)
}

## ---- 4.2 externalities: the commons and the Pigou tax --------------------------------------------------
commons_eq <- function(n, a, b, c, tax = 0) {
  stopifnot(n >= 1, b > 0, a > c + tax, c >= 0)
  x <- (a - c - tax) / (b * (n + 1)); X <- n * x
  Xo <- (a - c) / (2 * b)
  W <- function(X) X * (a - b * X) - c * X
  list(x_nash = x, X_nash = X, X_opt = Xo, tax_pigou = (a - c) * (n - 1) / (2 * n), overuse = X / Xo,
       welfare_nash = W(X), welfare_opt = W(Xo))
}

## ---- 4.3 public goods and voluntary contribution -------------------------------------------------------
pg_nash <- function(w, a) {
  stopifnot(all(w > 0), a > 0, a < 1)
  n <- length(w); ra <- a / (1 - a); o <- order(w, decreasing = TRUE)
  C <- integer(0); G <- 0
  for (k in seq_len(n)) {
    Ck <- o[seq_len(k)]; Gk <- sum(w[Ck]) / (1 + k * ra)
    if (all(w[Ck] > ra * Gk)) { C <- Ck; G <- Gk } else break
  }
  g <- rep(0, n); g[C] <- w[C] - ra * G
  G <- sum(g)
  contributor <- rep(0, n); contributor[C] <- 1
  if (any(w[-C] > ra * G)) stop("pg_nash: a non-contributor would give (should not happen)")
  list(g = g, G = G, contributor = contributor, x = w - g)
}
pg_samuelson <- function(w, a) { stopifnot(all(w > 0), a > 0, a < 1); (1 - a) * sum(w) }

warm_glow_eq <- function(n, w, a, glow) {
  stopifnot(n >= 1, w > 0, a > 0, a < 1, glow >= 0)
  g <- w * ((1 - a) + n * glow) / (n * (a + glow) + (1 - a))
  list(g = g, G = n * g)
}

## ---- 4.4 contests and tournaments ------------------------------------------------------------------------
tullock_eq <- function(n, V, r = 1) {
  stopifnot(n >= 2, V > 0, r > 0)
  if (r > n / (n - 1) + 1e-12) return(list(exists = 0, x = NA_real_, total = NA_real_, dissipation = NA_real_, payoff = NA_real_))
  x <- r * (n - 1) * V / n^2
  list(exists = 1, x = x, total = n * x, dissipation = n * x / V, payoff = V / n - x)
}

tournament_effort <- function(dW, sigma, cost = 1) {
  stopifnot(dW > 0, sigma > 0, cost > 0)
  g0 <- 1 / (2 * sigma * sqrt(pi))
  gmax <- 1 / (2 * sigma^2 * sqrt(2 * pi * exp(1)))
  list(e = dW * g0 / cost, g0 = g0, soc_sufficient = as.numeric(dW * gmax < cost), dW_first_best = 1 / g0)
}

contest_entry <- function(n, V, s, cost = 1) {
  stopifnot(all(n >= 1), V > 0, s > 0, cost > 0)
  e <- V * (n - 1) / (n^2 * s * cost)
  kappa <- V / (s^2 * cost)
  data.frame(n = n, effort = e, total = n * e, best = e + s * (log(n) - digamma(1)), win_prob = 1 / n,
             payoff = V / n - cost * e^2 / 2, kappa = kappa, soc_sufficient = as.numeric(kappa < 6 * sqrt(3)))
}
contest_kappa_bar <- function(n_max = 200) {
  f <- function(n) (n - 1) / n^2
  nn <- 2:n_max
  th <- log(1 + 1 / nn) / (f(nn) - f(nn + 1))
  list(kappa_bar = min(th), n_at = nn[which.min(th)], thresholds = setNames(th, nn))
}

## ---- 3.5 learning from reviews ------------------------------------------------------------------------------
review_selection <- function(Q, sigma, cutoff) {
  stopifnot(sigma > 0)
  z <- (cutoff - Q) / sigma
  mills <- exp(dnorm(z, log = TRUE) - pnorm(z, lower.tail = FALSE, log.p = TRUE))
  vr <- 1 + z * mills - mills^2
  list(z = z, mills = mills, post_prob = pnorm(z, lower.tail = FALSE), posted_mean = Q + sigma * mills,
       posted_var = sigma^2 * vr, bias = sigma * mills, var_ratio = vr)
}
review_needed <- function(h, sigma, Q, cutoff) {
  rv <- review_selection(Q, sigma, cutoff)
  k0 <- (sigma / h)^2
  list(k_nosel = k0, k_sel = k0 / rv$var_ratio, inflate = 1 / rv$var_ratio, buyers_sel = k0 / rv$var_ratio / rv$post_prob)
}

## ==== functions of the Linnet case ========================================================================

# ------------------------------------------------------------------
# The Linnet case (blocks N1 and N2). Signatures:
#   edge_index(edges, n)                          -> list(n, src, tgt, deg): both orientations of an undirected tie list
#   nbr_count(ix, ad)                             -> integer n: number of neighbours j with ad[j] TRUE
#   nbr_sum(ix, w)                                -> numeric n: sum of w_j over neighbours j (exact per user)
#   linnet_trait(n, half_window, lambda)          -> numeric n in (0, 1) (random: rnorm)
#   assortativity_trait(edges, trait)             -> scalar: correlation of the trait at the two ends of a tie
#   adopt_sim(ix, trait, h0, b_trait, influence, U) -> list(week (NA = not adopted within ncol(U) weeks), share_prev)
#   adopt_rows(sim)                               -> list(user, week, y, s): the at-risk user-weeks
#   adopt_panel(sim)                              -> data.frame(user, week, adopt, adopted, at_risk, share_prev)
#   linnet_generate(P)                            -> list(edges, trait, panel_h, panel_main, week_h, week_main) (random)
#   lpm_within(y, group, X)                       -> list(b, se_conv, n, df, rss): OLS with group (week) dummies
#   naive_decomp(rows, x, h0, b_trait, influence) -> list(b, trait, influence, noise, delta, oracle_noise)
#   naive_predict(ix, trait, h0, b_trait, weeks)  -> scalar: the model's value of the naive coefficient (no influence)
#   bass_sim_discrete(m, p_inn, q_imi, weeks)     -> integer weeks: new adopters a week (random: rbinom)
#   bass_mean_path(m, p_inn, q_imi, weeks)        -> numeric weeks: new adopters a week of the deterministic map
#   bass_ols(new)                                 -> list(coef = c(a, b, c), m, p_inn, q_imi, other_root, valid)
#   contagion_count(ix, k_min, seeds, max_rounds = 10000) -> list(adopted, rounds, share, final, half, stopped)
#   wom_spread(ix, seeds, beta, U)                -> numeric ncol(U): share adopted at the end of each week
#   seed_dispersed(n, B)                          -> integer B: one user drawn in each of B equal stretches (random)
#   seeding_draw(ix, B, beta, weeks, S_degree)    -> list(final, curves): one replication of the three strategies
#   bonacich_sparse(ix, decay, tol = 1e-13)       -> numeric n: (I - decay G)^(-1) 1 by fixed-point iteration
#
# Models and the region where each result holds:
#  Linnet       n users on igraph's small world (Watts and Strogatz 1998): a ring where each user is tied to the nei
#               nearest users on each side, each end of each tie rewired with probability p (igraph's variant);
#               ties are mutual follows. Users are numbered by ring position. Trait x_i in (0, 1) (an interest in
#               the new feature): z = sqrt(lambda) *
#               (moving average of iid N(0, 1) over 2 half_window + 1 consecutive ring positions, standardised) +
#               sqrt(1 - lambda) * iid N(0, 1), x = Phi(standardised z). Neighbours on the ring have similar traits
#               (homophily); a rewired tie joins unrelated traits.
#  adopt_sim    Weekly adoption, weeks 1..T = ncol(U): a user not yet adopted adopts in week t iff U[i, t] < h_it,
#               h_it = h0 + b_trait x_i + influence s_{i,t-1}, s_{i,t-1} = share of i's followees adopted by the end of
#               week t - 1 (own adoption never counts; week 1 sees no adopters). Nobody un-adopts. Requires h in
#               [0, 1] for every x in (0, 1) and s in [0, 1] (h0 >= 0, h0 + b_trait + influence <= 1): then
#               E[adoption in t | history to t - 1] = h_it exactly, and a linear probability model with week dummies,
#               s and x is correctly specified on the at-risk user-weeks: its OLS is consistent for influence and
#               b_trait (regressors predetermined; the mean over replications is within about 1% of the truth). A hazard
#               that is not additive and linear in trait and share makes the coefficient depend on who is still at
#               risk.
#  naive_decomp Exact OLS identity on the at-risk rows (within-week deviations, ~): b_naive = influence +
#               b_trait * delta + noise, delta = sum(s~ x)/sum(s~^2), noise = sum(s~ eps)/sum(s~^2), eps = y - h. The
#               oracle (week dummies, s and x) has b_oracle = influence + oracle_noise, oracle_noise = sum(s^ eps) /
#               sum(s^^2), s^ = s~ net of x~. noise and oracle_noise have mean zero (eps is a martingale difference).
#  naive_predict With influence = 0 users adopt independently given traits: F_t(x) = 1 - (1 - h0 - b_trait x)^t.
#               For an at-risk user i in week t, E[s | traits] = mean over followees of F_{t-1}(x_j), Var[s | traits]
#               = sum_j F(1 - F) / K_i^2, P(at risk) = 1 - F_{t-1}(x_i), independent of s. The ratio of expected
#               within-week cross-products gives b_trait * delta to O(1/N) (N at-risk rows).
#  bass_*       Discrete mixed-influence process (the Bass 1969 discrete analogue): of the m - N_{t-1} members of
#               the market not yet adopted, each adopts in week t with probability p_inn + q_imi N_{t-1}/m (needs
#               p_inn + q_imi <= 1). E[n_t | N_{t-1}] = a + b N_{t-1} + c N_{t-1}^2 with a = p_inn m, b = q_imi -
#               p_inn, c = -q_imi/m exactly, so OLS of n_t on (1, N_{t-1}, N_{t-1}^2) estimates the simulated
#               process's parameters. m is the positive root of c m^2 + b m + a = 0, (-b - sqrt(b^2 - 4ac))/(2c),
#               which exists when a > 0 and c < 0 (the roots then have opposite signs; valid = 0 otherwise);
#               p_inn = a/m, q_imi = -c m (= b + p_inn). The continuous-time model (bass_F) with the same p, q is a
#               different process: the map is its forward Euler step with a step of one week.
#  contagion_count  Count-threshold contagion (simple: k_min = 1; complex: k_min = 2; Centola and Macy 2007's
#               distinction): a user adopts in a round once at least k_min neighbours have adopted; synchronous
#               rounds; nobody un-adopts. share[r + 1] = share adopted after r rounds; half = first r with share >=
#               1/2 (NA if never). On a regular graph of degree K it equals threshold_spread with q = k_min / K.
#  wom_spread   Word of mouth: each week every adopted neighbour persuades a non-adopter independently with
#               probability beta, so a user with k adopted neighbours adopts iff U[i, t] < 1 - (1 - beta)^k. Given
#               U the process is monotone in the seed set. Coverage includes the seeds.
#  bonacich_sparse  Same vector as bonacich_c; the iteration b <- 1 + decay G b converges iff decay rho(G) < 1
#               (stops with an error after max_iter otherwise).
# ------------------------------------------------------------------

## ---- graph helpers ----------------------------------------------------------------------------------------
edge_index <- function(edges, n) {
  edges <- as.matrix(edges)
  if (ncol(edges) != 2 || any(edges < 1) || any(edges > n) || any(edges[, 1] == edges[, 2]))
    stop("edge_index: edges must be a two-column matrix of distinct users in 1..n")
  tgt <- as.integer(c(edges[, 1], edges[, 2])); src <- as.integer(c(edges[, 2], edges[, 1]))
  list(n = as.integer(n), src = src, tgt = tgt, deg = tabulate(tgt, n))
}
nbr_count <- function(ix, ad) tabulate(ix$tgt[ad[ix$src]], ix$n)
nbr_sum <- function(ix, w) unname(rowsum(c(w[ix$src], numeric(ix$n)), c(ix$tgt, seq_len(ix$n)), reorder = TRUE)[, 1])

linnet_trait <- function(n, half_window, lambda) {
  stopifnot(half_window >= 1, 2 * half_window + 1 < n, lambda >= 0, lambda <= 1)
  e <- rnorm(n)
  idx <- (outer(seq_len(n), -half_window:half_window, "+") - 1L) %% n + 1L
  sm <- rowMeans(matrix(e[idx], n)); sm <- (sm - mean(sm)) / sd(sm)
  z <- sqrt(lambda) * sm + sqrt(1 - lambda) * rnorm(n)
  pnorm((z - mean(z)) / sd(z))
}
assortativity_trait <- function(edges, trait) {
  a <- trait[edges[, 1]]; b <- trait[edges[, 2]]
  cor(c(a, b), c(b, a))
}

## ---- weekly adoption on the network ----------------------------------------------------------------------
adopt_sim <- function(ix, trait, h0, b_trait, influence, U) {
  stopifnot(length(trait) == ix$n, nrow(U) == ix$n, all(trait >= 0 & trait <= 1), h0 >= 0, b_trait >= 0, influence >= 0,
            h0 + b_trait + influence <= 1, all(ix$deg > 0))
  Tw <- ncol(U); ad <- logical(ix$n); week <- rep(NA_integer_, ix$n); sp <- matrix(0, ix$n, Tw)
  base <- h0 + b_trait * trait
  for (t in seq_len(Tw)) {
    s <- nbr_count(ix, ad) / ix$deg
    sp[, t] <- s
    new <- !ad & (U[, t] < base + influence * s)
    week[new] <- t; ad <- ad | new
  }
  list(week = week, share_prev = sp)
}
adopt_rows <- function(sim) {
  n <- length(sim$week); Tw <- ncol(sim$share_prev)
  W <- ifelse(is.na(sim$week), Tw + 1L, sim$week)
  user <- rep(seq_len(n), Tw); week <- rep(seq_len(Tw), each = n)
  r <- W[user] >= week
  list(user = user[r], week = week[r], y = as.numeric(W[user[r]] == week[r]), s = as.vector(sim$share_prev)[r])
}
adopt_panel <- function(sim) {
  n <- length(sim$week); Tw <- ncol(sim$share_prev)
  W <- ifelse(is.na(sim$week), Tw + 1L, sim$week)
  user <- rep(seq_len(n), Tw); week <- rep(seq_len(Tw), each = n)
  data.frame(user = user, week = week, adopt = as.integer(W[user] == week), adopted = as.integer(W[user] <= week),
             at_risk = as.integer(W[user] >= week), share_prev = as.vector(sim$share_prev))
}
# The registered draw: graph, trait, one matrix of weekly uniforms, then the two panels from it (paired variant)
linnet_generate <- function(P) {
  g <- igraph::sample_smallworld(1, P$n, P$nei, P$p_rewire)
  e <- igraph::as_edgelist(g, names = FALSE)
  edges <- cbind(pmin(e[, 1], e[, 2]), pmax(e[, 1], e[, 2])); storage.mode(edges) <- "integer"
  trait <- linnet_trait(P$n, P$half_window, P$lambda)
  U <- matrix(runif(P$n * P$weeks), P$n, P$weeks)
  ix <- edge_index(edges, P$n)
  sh <- adopt_sim(ix, trait, P$h0, P$b_trait, P$influence_h, U)
  sm <- adopt_sim(ix, trait, P$h0, P$b_trait, P$influence_main, U)
  list(edges = edges, trait = trait, panel_h = adopt_panel(sh), panel_main = adopt_panel(sm), week_h = sh$week, week_main = sm$week)
}

## ---- regressions on the at-risk user-weeks --------------------------------------------------------------
.within <- function(v, gi, ng) v - (rowsum(v, gi, reorder = TRUE)[, 1] / tabulate(gi, ng))[gi]
lpm_within <- function(y, group, X) {
  X <- as.matrix(X); gi <- match(group, sort(unique(group))); ng <- max(gi)
  yd <- .within(y, gi, ng); Xd <- apply(X, 2, .within, gi = gi, ng = ng)
  if (!is.matrix(Xd)) Xd <- matrix(Xd, ncol = ncol(X), dimnames = list(NULL, colnames(X)))
  fit <- lm.fit(Xd, yd)
  if (fit$rank < ncol(X)) stop("lpm_within: regressors are collinear with the group dummies")
  df <- length(y) - ng - ncol(X); rss <- sum(fit$residuals^2)
  V <- rss / df * solve(crossprod(Xd))
  b <- fit$coefficients; names(b) <- colnames(X)
  se <- sqrt(diag(V)); names(se) <- colnames(X)
  list(b = b, se_conv = se, n = length(y), df = df, rss = rss)
}
naive_decomp <- function(rows, x, h0, b_trait, influence) {
  gi <- match(rows$week, sort(unique(rows$week))); ng <- max(gi)
  st <- .within(rows$s, gi, ng); xt <- .within(x, gi, ng)
  eps <- rows$y - (h0 + b_trait * x + influence * rows$s)
  ss <- sum(st^2); delta <- sum(st * x) / ss
  sh <- st - sum(st * xt) / sum(xt^2) * xt
  list(b = sum(st * rows$y) / ss, trait = b_trait * delta, influence = influence, noise = sum(st * eps) / ss,
       delta = delta, oracle_noise = sum(sh * eps) / sum(sh^2))
}
naive_predict <- function(ix, trait, h0, b_trait, weeks) {
  h <- h0 + b_trait * trait; num <- 0; den <- 0
  for (t in seq_len(weeks)) {
    Fp <- 1 - (1 - h)^(t - 1); S <- 1 - Fp
    m <- nbr_sum(ix, Fp) / ix$deg; v <- nbr_sum(ix, Fp * (1 - Fp)) / ix$deg^2
    W <- sum(S); xb <- sum(S * trait) / W; mb <- sum(S * m) / W
    num <- num + sum(S * (trait - xb) * (m - mb)); den <- den + sum(S * ((m - mb)^2 + v))
  }
  b_trait * num / den
}

## ---- Bass: discrete process and OLS ----------------------------------------------------------------------
bass_sim_discrete <- function(m, p_inn, q_imi, weeks) {
  stopifnot(m >= 1, p_inn > 0, q_imi >= 0, p_inn + q_imi <= 1)
  N <- 0L; k <- integer(weeks)
  for (t in seq_len(weeks)) { k[t] <- rbinom(1, m - N, p_inn + q_imi * N / m); N <- N + k[t] }
  k
}
bass_mean_path <- function(m, p_inn, q_imi, weeks) {
  N <- 0; k <- numeric(weeks)
  for (t in seq_len(weeks)) { k[t] <- (m - N) * (p_inn + q_imi * N / m); N <- N + k[t] }
  k
}
bass_ols <- function(new) {
  Tw <- length(new); Nl <- c(0, cumsum(new)[-Tw])
  f <- lm.fit(cbind(1, Nl, Nl^2), as.numeric(new))
  a <- unname(f$coefficients[1]); b <- unname(f$coefficients[2]); c2 <- unname(f$coefficients[3])
  valid <- all(is.finite(c(a, b, c2))) && a > 0 && c2 < 0
  if (!valid) return(list(coef = c(a = a, b = b, c = c2), m = NA_real_, p_inn = NA_real_, q_imi = NA_real_,
                          other_root = NA_real_, valid = FALSE))
  disc <- b^2 - 4 * a * c2
  m <- (-b - sqrt(disc)) / (2 * c2)
  list(coef = c(a = a, b = b, c = c2), m = m, p_inn = a / m, q_imi = -c2 * m, other_root = (-b + sqrt(disc)) / (2 * c2),
       valid = TRUE)
}

## ---- contagion and seeding ---------------------------------------------------------------------------------
contagion_count <- function(ix, k_min, seeds, max_rounds = 10000L) {
  ad <- logical(ix$n); ad[seeds] <- TRUE; share <- mean(ad); r <- 0L; stopped <- FALSE
  repeat {
    new <- !ad & nbr_count(ix, ad) >= k_min
    if (!any(new)) break
    if (r >= max_rounds) { stopped <- TRUE; break }
    ad <- ad | new; r <- r + 1L; share <- c(share, mean(ad))
  }
  half <- if (any(share >= 0.5)) which(share >= 0.5)[1] - 1L else NA_integer_
  list(adopted = ad, rounds = r, share = share, final = mean(ad), half = half, stopped = stopped)
}
wom_spread <- function(ix, seeds, beta, U) {
  stopifnot(beta >= 0, beta <= 1, nrow(U) == ix$n)
  ad <- logical(ix$n); ad[seeds] <- TRUE; out <- numeric(ncol(U))
  for (t in seq_len(ncol(U))) {
    k <- nbr_count(ix, ad)
    ad <- ad | (!ad & U[, t] < 1 - (1 - beta)^k)
    out[t] <- mean(ad)
  }
  out
}
seed_dispersed <- function(n, B) {
  cuts <- floor(seq(0, n, length.out = B + 1))
  as.integer(vapply(seq_len(B), function(k) cuts[k] + sample.int(cuts[k + 1] - cuts[k], 1), 0))
}
# one replication of N2c: ONE matrix of weekly uniforms for all three strategies, then a random seed set and a
# dispersed seed set; S_degree is fixed. final = coverage after `weeks` weeks; curves = coverage by week 0..weeks
seeding_draw <- function(ix, B, beta, weeks, S_degree) {
  U <- matrix(runif(ix$n * weeks), ix$n, weeks)
  S <- list(random = sample.int(ix$n, B), degree = S_degree, dispersed = seed_dispersed(ix$n, B))
  stopifnot(all(lengths(S) == B), all(vapply(S, function(s) !anyDuplicated(s), TRUE)))
  cv <- lapply(S, function(s) c(B / ix$n, wom_spread(ix, s, beta, U)))
  list(final = vapply(cv, function(v) v[weeks + 1], 0), curves = cv, seeds = S)
}

## ---- Bonacich centrality on a sparse tie list --------------------------------------------------------------
bonacich_sparse <- function(ix, decay, tol = 1e-13, max_iter = 100000L) {
  b <- rep(1, ix$n)
  for (it in seq_len(max_iter)) {
    bn <- 1 + decay * nbr_sum(ix, b)
    if (max(abs(bn - b)) <= tol * max(bn)) return(bn)
    b <- bn
  }
  stop("bonacich_sparse: no convergence (decay * rho(G) must be below 1)")
}

# ------------------------------------------------------------------
# Where the naive coefficient comes from: its exact split by source, the relabelling placebo, the long-range share.
#   lattice_rewired(edges, n, nei)               -> logical m: TRUE for a tie between users at most nei ring positions apart
#   naive_split(panel, trait, edges, n, nei, h0, b_trait, influence)
#                                                -> list(b, trait_lattice, trait_rewired, chance_followees, chance_own,
#                                                   influence, delta, n_lattice, n_rewired)
#   naive_predict_split(edges, n, nei, trait, h0, b_trait, weeks, at_risk = TRUE)
#                                                -> c(total, lattice, rewired): naive_predict's value and its split
#   pooled_split(panel)                          -> list(pooled, within, between, w): pooled = w within + (1 - w) between
#   relabel_naive(panel, edges, n, perm)         -> scalar: the naive coefficient when user perm[j], with her own adoption
#                                                   record, is moved to node j of the graph
#   part_share(ix_part, deg, week, weeks)        -> numeric n x weeks: a user's followees over the ties in ix_part who had
#                                                   adopted by the end of week t - 1, divided by all her followees (deg)
#
#  naive_split  Exact identity on the at-risk rows (within-week deviations ~, as in naive_decomp). With
#               m_it = sum over i's followees j of F_{t-1}(x_j) / K_i, F_t(x) = 1 - (1 - h0 - b_trait x)^t (each
#               followee's probability of having adopted by the end of week t - 1 given her trait, with no influence),
#               split into lattice and rewired followees, m = m_lat + m_rew:
#                 b_naive = influence + b_trait [sum(m_lat~ x) + sum(m_rew~ x) + sum((s - m)~ x)] / sum(s~^2)
#                           + sum(s~ eps) / sum(s~^2),   eps = y - (h0 + b_trait x + influence s).
#               trait_lattice and trait_rewired: the shared trait through each kind of tie (the followees' expected
#               adoption given their traits); chance_followees: the followees' adoption luck (s - m) with own trait;
#               chance_own: own adoption luck (eps) with the share. With influence 0 the two chance terms have mean
#               zero across draws; with influence > 0, m is not the followees' expected adoption and the split is an
#               identity only.
#  pooled_split Without week dummies the slope of y on (1, s) is pooled = w within + (1 - w) between, with within the
#               week-dummy coefficient, between the slope of week means of y on week means of s (weighted by rows),
#               w = sum(s~^2) / sum((s - mean s)^2). Exact.
#  relabel_naive The graph and every user's adoption record (the weeks she is at risk, her outcomes, the history her
#               followers see) are kept; only the node at which each user sits changes, so a user's ties carry no
#               information about her trait. The at-risk user-weeks, their outcomes and the weekly adoption rates are
#               those of the stored panel, whatever perm is; only the shares change. perm = identity gives the
#               registered coefficient.
#  part_share   With the rewired ties in ix_part, the regressor of the long-range check: a rewired tie joins unrelated
#               traits, so without influence the within-week coefficient on this share has expected value about zero;
#               with influence it is positive.
# ------------------------------------------------------------------
lattice_rewired <- function(edges, n, nei) { rd <- abs(edges[, 1] - edges[, 2]); pmin(rd, n - rd) <= nei }
.at_risk_rows <- function(panel) {
  r <- panel$at_risk == 1
  list(user = panel$user[r], week = panel$week[r], y = as.numeric(panel$adopt[r]), s = panel$share_prev[r])
}
naive_split <- function(panel, trait, edges, n, nei, h0, b_trait, influence) {
  rw <- .at_risk_rows(panel); gi <- match(rw$week, sort(unique(rw$week))); ng <- max(gi)
  lat <- lattice_rewired(edges, n, nei)
  il <- edge_index(edges[lat, , drop = FALSE], n); ir <- edge_index(edges[!lat, , drop = FALSE], n); K <- il$deg + ir$deg
  Tw <- max(rw$week); ml <- mr <- matrix(0, n, Tw)
  for (t in seq_len(Tw)) {
    Fp <- 1 - (1 - h0 - b_trait * trait)^(t - 1)
    ml[, t] <- nbr_sum(il, Fp) / K; mr[, t] <- nbr_sum(ir, Fp) / K
  }
  ij <- cbind(rw$user, rw$week); x <- trait[rw$user]
  mlat <- ml[ij]; mrew <- mr[ij]
  st <- .within(rw$s, gi, ng); ss <- sum(st^2)
  eps <- rw$y - (h0 + b_trait * x + influence * rw$s)
  list(b = sum(st * rw$y) / ss,
       trait_lattice = b_trait * sum(.within(mlat, gi, ng) * x) / ss,
       trait_rewired = b_trait * sum(.within(mrew, gi, ng) * x) / ss,
       chance_followees = b_trait * sum(.within(rw$s - mlat - mrew, gi, ng) * x) / ss,
       chance_own = sum(st * eps) / ss, influence = influence, delta = sum(st * x) / ss,
       n_lattice = sum(lat), n_rewired = sum(!lat))
}
naive_predict_split <- function(edges, n, nei, trait, h0, b_trait, weeks, at_risk = TRUE) {
  lat <- lattice_rewired(edges, n, nei)
  il <- edge_index(edges[lat, , drop = FALSE], n); ir <- edge_index(edges[!lat, , drop = FALSE], n); K <- il$deg + ir$deg
  ia <- edge_index(edges, n)
  h <- h0 + b_trait * trait; num <- c(lattice = 0, rewired = 0); den <- 0
  for (t in seq_len(weeks)) {
    Fp <- 1 - (1 - h)^(t - 1); S <- if (at_risk) 1 - Fp else rep(1, n); W <- sum(S); xb <- sum(S * trait) / W
    ml <- nbr_sum(il, Fp) / K; mr <- nbr_sum(ir, Fp) / K; m <- ml + mr
    num <- num + c(sum(S * (trait - xb) * (ml - sum(S * ml) / W)), sum(S * (trait - xb) * (mr - sum(S * mr) / W)))
    den <- den + sum(S * ((m - sum(S * m) / W)^2 + nbr_sum(ia, Fp * (1 - Fp)) / K^2))
  }
  c(total = b_trait * sum(num) / den, b_trait * num / den)
}
pooled_split <- function(panel) {
  rw <- .at_risk_rows(panel); gi <- match(rw$week, sort(unique(rw$week))); ng <- max(gi)
  st <- .within(rw$s, gi, ng); sc <- rw$s - mean(rw$s); yc <- rw$y - mean(rw$y)
  sb <- (rowsum(rw$s, gi)[, 1] / tabulate(gi, ng))[gi] - mean(rw$s); yb <- (rowsum(rw$y, gi)[, 1] / tabulate(gi, ng))[gi] - mean(rw$y)
  list(pooled = sum(sc * yc) / sum(sc^2), within = sum(st * rw$y) / sum(st^2), between = sum(sb * yb) / sum(sb^2),
       w = sum(st^2) / sum(sc^2))
}
relabel_naive <- function(panel, edges, n, perm) {
  Tw <- max(panel$week); ix <- edge_index(edges, n)
  AD <- matrix(0, n, Tw); AD[cbind(panel$user, panel$week)] <- panel$adopted
  lagAD <- cbind(0, AD[, -Tw, drop = FALSE])[perm, , drop = FALSE]
  SP <- vapply(seq_len(Tw), function(t) nbr_sum(ix, lagAD[, t]) / ix$deg, numeric(n))
  rw <- .at_risk_rows(panel); gi <- match(rw$week, sort(unique(rw$week))); ng <- max(gi)
  node <- order(perm)                                        # node[u]: where user u sits, since perm[node[u]] = u
  st <- .within(SP[cbind(node[rw$user], rw$week)], gi, ng)
  sum(st * rw$y) / sum(st^2)
}
part_share <- function(ix_part, deg, week, weeks) {
  W <- ifelse(is.na(week), weeks + 1L, week)
  vapply(seq_len(weeks), function(t) nbr_count(ix_part, W < t) / deg, numeric(length(deg)))
}
