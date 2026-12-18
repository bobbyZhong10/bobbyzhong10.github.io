# ------------------------------------------------------------------
# behavioral_fns.R -- functions of block W4 (chapter 1, section 4.5: behavioural foundations).
# Sourced by 07_behavioral.R and tests/test_behavioral_fns.R, tests/test_w4.R. Base R only.
#
# Code names and the registered notation (notation_additions.md 5.12; table E17 of 5.15):
#   act_period(cost, beta, delta, type)   cost[t] = c_t, beta = beta, delta = delta; returns t^exp / t^naive / t^soph
#   ri_logit(v, p0, info_cost)            v = v_j, p0 = P^0_j (unconditional choice probabilities), info_cost = lambda_info
#   ri_solve(V, prior, info_cost)         the P^0_j that solve Matejka and McKay's problem (14)-(16), and the P_j(v)
#   ref_value(x, ref, loss_weight)        nu(x - x^ref), ref = x^ref, loss_weight = lambda_loss
#
# Sources (read for what each function implements):
#   act_period  O'Donoghue and Rabin (1999), section II "Doing It Once", pp.106-109: a task done exactly once in
#               T periods; immediate costs, reward independent of the completion date and received in period T + 1
#               (p.107), so the reward cancels from every comparison; U^t(tau) = beta*v - c_t if tau = t and
#               beta*v - beta*c_tau if tau > t (p.108); naifs (Definition 3, p.108) do it at t iff U^t(t) >= U^t(tau)
#               for all tau > t; sophisticates (Definition 4, p.109) iff U^t(t) >= U^t(tau*), tau* the first later
#               period in which their own strategy says Y; s_T = Y; indifference means doing it (p.109). Example 1
#               (p.109): T = 4, beta = 1/2, c = (3, 5, 8, 13) gives t^tc = 1, t^n = 4, t^s = 2 (sophisticates'
#               strategy (N, Y, N, Y)) -- the brief's three test values are exactly this example. delta < 1 follows
#               footnote 11 (p.107): with the reward in T + 1, self t weighs a cost at tau > t by beta*delta^(tau - t).
#               The exponential agent (O'Donoghue and Rabin's "TC", Definition 2) is the naif with beta = 1.
#   ri_logit    Matejka and McKay (2015), Theorem 1, equation (13), p.282: P_i(v) = P^0_i e^(v_i/lambda) /
#               sum_j P^0_j e^(v_j/lambda); lambda is the unit cost of information (equation (5), p.278); with
#               uniform P^0 it is the multinomial logit (p.282).
#   ri_solve    the unconditional probabilities are part of the strategy (p.283): they maximise
#               sum_s g(s) lambda log(sum_i P^0_i e^(v_i(s)/lambda)) over the simplex (Lemma 2, equations (14)-(16),
#               pp.283-284); at the optimum the normalisation condition (Corollary 2, equation (17), p.284) holds:
#               sum_s g(s) e^(v_i(s)/lambda) / sum_j P^0_j e^(v_j(s)/lambda) = 1 for every i with P^0_i > 0.
#               Solved by the fixed-point iteration P^0_i <- sum_s g(s) P_i(v(s)) (the conditional probabilities
#               integrate to the unconditional ones, p.284; the Blahut-Arimoto iteration of information theory),
#               deterministic, from uniform P^0.
#   ref_value   piecewise-linear gain-loss value with constant loss aversion: gains at weight 1, losses at weight
#               lambda_loss. Tversky and Kahneman (1992) eq. (5), p.309, v(x) = x^alpha for x >= 0 and
#               -lambda(-x)^beta for x < 0, here with both exponents 1; their median lambda = 2.25 is on p.311
#               (checked on the page image). Tversky and Kahneman (1991, section "Constant Loss Aversion",
#               pp.1050-1051) call lambda_i "the coefficients of loss aversion".
# ------------------------------------------------------------------

#' The period (1..length(cost)) in which a person does a task that must be done exactly once within
#' length(cost) periods; doing it in period t costs cost[t] at once, the reward comes after the last period and does
#' not depend on t (O'Donoghue and Rabin 1999, immediate costs). beta in (0, 1] is the present bias, delta in (0, 1]
#' the per-period discount factor. type "naive" believes its future selves have no present bias; "sophisticated"
#' predicts its own future behaviour correctly (backward induction). With beta = 1 the two types coincide (the
#' exponential agent). Ties: the task is done (O'Donoghue and Rabin, p.109). Returns an integer.
act_period <- function(cost, beta, delta, type = c("naive", "sophisticated")) {
  type <- match.arg(type)
  stopifnot(is.numeric(cost), length(cost) >= 1L, all(is.finite(cost)), all(cost >= 0),
            is.numeric(beta), length(beta) == 1L, beta > 0, beta <= 1,
            is.numeric(delta), length(delta) == 1L, delta > 0, delta <= 1)
  TT <- length(cost)
  do <- logical(TT)                 # the strategy s_t: TRUE = Y (do it in t if not yet done)
  do[TT] <- TRUE
  if (TT > 1L) {
    if (type == "naive") {
      for (t in seq_len(TT - 1L)) {
        later <- (t + 1L):TT
        do[t] <- cost[t] <= beta * min(delta^(later - t) * cost[later])
      }
    } else {
      for (t in (TT - 1L):1L) {
        tau <- t + which(do[(t + 1L):TT])[1L]          # first later period in which the own strategy says Y
        do[t] <- cost[t] <= beta * delta^(tau - t) * cost[tau]
      }
    }
  }
  as.integer(which(do)[1L])
}

#' Conditional choice probabilities under rational inattention (Matejka and McKay 2015, equation (13)):
#' p0[j] * exp(v[j] / info_cost), normalised. p0 are the unconditional choice probabilities, info_cost > 0 the unit
#' cost of information (lambda_info). Computed on the log scale with the largest term subtracted, so that a tiny
#' info_cost does not overflow; an option with p0 = 0 gets probability 0.
ri_logit <- function(v, p0, info_cost) {
  stopifnot(is.numeric(v), is.numeric(p0), length(v) == length(p0), length(v) >= 1L, all(is.finite(v)),
            all(is.finite(p0)), all(p0 >= 0), sum(p0) > 0,
            is.numeric(info_cost), length(info_cost) == 1L, is.finite(info_cost), info_cost > 0)
  pos <- p0 > 0
  z <- rep(-Inf, length(v))
  z[pos] <- log(p0[pos]) + v[pos] / info_cost
  w <- exp(z - max(z[pos]))
  w / sum(w)
}

#' Rational inattention with a discrete prior over states (Matejka and McKay 2015, Lemma 2 and Corollary 2):
#' V is a states x options matrix of payoffs v_j(s), prior the probabilities g(s) of the states. Returns a list:
#' p0 (unconditional choice probabilities P^0_j), cond (states x options matrix of P_j(v(s))), objective (the value
#' of (14)), norm (the left side of (17) for each option: 1 where p0 > 0, at most 1 where p0 = 0 at the optimum),
#' iterations, converged. Deterministic fixed-point iteration from uniform p0; stops when no element of p0 moves by
#' more than tol, or after maxit steps (converged = FALSE).
ri_solve <- function(V, prior, info_cost, tol = 1e-15, maxit = 1e6) {
  stopifnot(is.matrix(V), is.numeric(V), all(is.finite(V)), length(prior) == nrow(V), all(prior >= 0),
            abs(sum(prior) - 1) < 1e-12, is.numeric(info_cost), length(info_cost) == 1L, info_cost > 0)
  J <- ncol(V)
  p0 <- rep(1 / J, J)
  cond_of <- function(p0) t(apply(V, 1L, ri_logit, p0 = p0, info_cost = info_cost))
  it <- 0L
  converged <- FALSE
  while (it < maxit) {
    it <- it + 1L
    p_new <- colSums(prior * cond_of(p0))
    p_new <- p_new / sum(p_new)
    step <- max(abs(p_new - p0))
    p0 <- p_new
    if (step <= tol) { converged <- TRUE; break }
  }
  cond <- cond_of(p0)
  dimnames(cond) <- dimnames(V)
  names(p0) <- colnames(V)
  # (14) and (17), computed with the largest exponent subtracted in each state
  m <- apply(V, 1L, max) / info_cost
  E <- exp(V / info_cost - m)                       # states x options, e^(v_j(s)/lambda - m_s)
  denom <- as.vector(E %*% p0)                      # sum_j P^0_j e^(v_j(s)/lambda - m_s)
  objective <- sum(prior * info_cost * (log(denom) + m))
  norm <- colSums(prior * E / denom)
  names(norm) <- colnames(V)
  list(p0 = p0, cond = cond, objective = objective, norm = norm, iterations = it, converged = converged)
}

#' Reference-dependent value nu(x - ref): gains (x >= ref) count at weight 1, losses at weight loss_weight
#' (lambda_loss; piecewise-linear value with constant loss aversion). Vectorised over x.
ref_value <- function(x, ref, loss_weight) {
  stopifnot(is.numeric(x), is.numeric(ref), is.numeric(loss_weight), length(loss_weight) == 1L, loss_weight > 0)
  d <- x - ref
  ifelse(d >= 0, d, loss_weight * d)
}
