# ------------------------------------------------------------------
# added_fns.R -- functions of the two hand examples and the synchronous-update control of chapter 36 (sourced by
# 05_hand_examples.R, 06_algo_sync.R and the tests). Base R only (stats). Scripts 01 to 04 do not use this file.
#
# Real option of technology adoption (section 2.3 card; 05_hand_examples.R)
#   The present value V of the benefits of an AI system follows a geometric Brownian motion,
#   dV = g V dt + sigma V dz; investing once costs I; the interest rate is r > g.
#   ro_root(r, g, sigma)                  b, the root above 1 of (1/2) sigma^2 b (b - 1) + g b - r = 0
#   ro_threshold(I, r, g, sigma)          V* = b / (b - 1) * I, the value at which to invest
#   ro_trigger_value(V0, VT, I, r, g, sigma)   value of "invest when V first reaches VT":
#                                         (VT - I) (V0 / VT)^b for VT > V0; V0 - I (invest now) otherwise
#   ro_option_value(V0, I, r, g, sigma)   F(V0) = ro_trigger_value at VT = V*
#   ro_case(V0, I, r, g, sigma)           everything the card prints for one volatility, plus b and V* found
#                                         numerically (uniroot on the quadratic, optimize on the trigger value)
#   ro_lattice(V0, I, r, g, sigma, horizon, n)  binomial-lattice value of the same option over a long finite
#                                         horizon (an independent check used by the tests only)
#   Textbook source of the closed form: Dixit and Pindyck (1994); McDonald and Siegel (1986).
#
# Prediction and judgment (section 2.7 card; 05_hand_examples.R)
#   State H (prior `prior`) or L. Acting pays `gain` in H and costs `loss` in L; passing pays 0.
#   Prediction: a binary signal that matches the state with probability q.
#   Judgment: how the decision maker values acting.
#     rule = "payoffs"    she knows the state-contingent payoffs (judgment)
#     rule = "average"    she knows only the average payoff of acting under the prior (no judgment): the signal
#                         does not change what she thinks acting is worth
#     rule = "perceived"  she knows the gain but believes the loss is `perceived_loss` (a contrast case)
#   pj_posterior(q, prior)                P(H | high signal), P(H | low signal)
#   pj_value(q, prior, gain, loss, rule, perceived_loss)   expected true payoff of the rule she follows
#   pj_table(q_human, q_ai, prior, gain, loss, rule_without, perceived_loss)
#                                         2 x 2 values (rows: human / AI prediction; columns: without / with
#                                         judgment), the cross difference and the acting cutoff loss/(gain+loss)
#
# Q-learning pricing (section 6.2 control; 06_algo_sync.R)
#   ql_env()                              the environment of 02_algo_collusion.R, built with its own lines
#   ql_session(env, seed, update, Tmax, keep_q)
#       one session of two Q-learners, written as 02's run_session loop. update = "async" is 02's rule
#       (only the price charged is updated); update = "sync" updates every own price p' in the current state
#       with its counterfactual profit against the rival's actual price and the value of the counterfactual
#       next state (p', rival's price). Same random draws in both (exploration uses runif and sample only),
#       so a seed gives the same exploration moves under both rules. Returns pbar (the mean of the average
#       price over the last 5% of steps, accumulated as in 02), tail_cnt (an m x m table of the price pairs
#       charged in those steps), tail_sd and mode_share (standard deviation of the average price, and share of
#       the most frequent pair, in those steps), and the final Q tables when keep_q = TRUE.
# ------------------------------------------------------------------

## ---- real option ------------------------------------------------------------------------------------------------
ro_root <- function(r, g, sigma) {
  stopifnot(r > g, sigma > 0)
  k <- g / sigma^2
  0.5 - k + sqrt((k - 0.5)^2 + 2 * r / sigma^2)
}

ro_threshold <- function(I, r, g, sigma) {
  b <- ro_root(r, g, sigma)
  b / (b - 1) * I
}

ro_trigger_value <- function(V0, VT, I, r, g, sigma) {
  if (VT <= V0) return(V0 - I)
  b <- ro_root(r, g, sigma)
  (VT - I) * (V0 / VT)^b
}

ro_option_value <- function(V0, I, r, g, sigma) ro_trigger_value(V0, ro_threshold(I, r, g, sigma), I, r, g, sigma)

ro_case <- function(V0, I, r, g, sigma) {
  b <- ro_root(r, g, sigma)
  threshold <- b / (b - 1) * I
  # independent numerical route: b from the quadratic by uniroot, V* by maximising the trigger value
  b_num <- uniroot(function(x) 0.5 * sigma^2 * x * (x - 1) + g * x - r, c(1, 200), tol = 1e-14)$root
  trig <- function(VT) (VT - I) * (V0 / VT)^b_num
  threshold_num <- optimize(trig, c(max(V0, I), 50 * I), maximum = TRUE, tol = 1e-10)$maximum
  option_value <- ro_option_value(V0, I, r, g, sigma)
  npv <- V0 - I
  list(sigma = sigma, b = b, mult = b / (b - 1), threshold = threshold, b_num = b_num,
       threshold_num = threshold_num, option_value = option_value, npv = npv,
       wait_value = option_value - max(npv, 0))
}

ro_lattice <- function(V0, I, r, g, sigma, horizon, n) {
  dt <- horizon / n
  u <- exp(sigma * sqrt(dt)); d <- 1 / u
  p <- (exp(g * dt) - d) / (u - d)                  # matches the drift g of V
  disc <- exp(-r * dt)
  F <- pmax(V0 * u^(n:0) * d^(0:n) - I, 0)
  for (k in (n - 1):0) {
    V <- V0 * u^(k:0) * d^(0:k)
    F <- pmax(disc * (p * F[1:(k + 1)] + (1 - p) * F[2:(k + 2)]), V - I)   # early exercise
  }
  F
}

## ---- prediction and judgment ------------------------------------------------------------------------------------
pj_posterior <- function(q, prior) {
  c(hi = q * prior / (q * prior + (1 - q) * (1 - prior)),
    lo = (1 - q) * prior / ((1 - q) * prior + q * (1 - prior)))
}

pj_value <- function(q, prior, gain, loss, rule = c("payoffs", "average", "perceived"), perceived_loss = NA) {
  rule <- match.arg(rule)
  post <- pj_posterior(q, prior)
  p_sig <- c(hi = q * prior + (1 - q) * (1 - prior), lo = (1 - q) * prior + q * (1 - prior))
  true_act <- post * gain - (1 - post) * loss       # true expected payoff of acting after each signal
  believed <- switch(rule,
    payoffs   = true_act,
    average   = rep(prior * gain - (1 - prior) * loss, 2),
    perceived = post * gain - (1 - post) * perceived_loss)
  act <- believed > 0
  sum(p_sig * act * true_act)
}

pj_table <- function(q_human, q_ai, prior, gain, loss, rule_without = c("average", "perceived"), perceived_loss = NA) {
  rule_without <- match.arg(rule_without)
  qs <- c(human = q_human, ai = q_ai)
  value <- matrix(NA_real_, 2, 2, dimnames = list(prediction = names(qs), judgment = c("without", "with")))
  for (i in 1:2) {
    value[i, "without"] <- pj_value(qs[[i]], prior, gain, loss, rule_without, perceived_loss)
    value[i, "with"] <- pj_value(qs[[i]], prior, gain, loss, "payoffs")
  }
  list(value = value,
       cross = value["ai", "with"] - value["ai", "without"] - value["human", "with"] + value["human", "without"],
       cutoff = loss / (gain + loss))
}

## ---- Q-learning pricing: the environment of 02_algo_collusion.R (same lines) -------------------------------------
ql_env <- function() {
  a <- 2; a0 <- 0; mu <- 0.25; cost <- 1
  dem <- function(p) {                      # p = c(p1, p2)
    e <- exp((a - p) / mu); e0 <- exp(a0 / mu)
    e / (sum(e) + e0)
  }
  prof <- function(p) (p - cost) * dem(p)
  br <- function(pj) optimize(function(pi) -prof(c(pi, pj))[1], c(cost, 3))$minimum
  pN <- 1.5
  for (it in 1:200) pN <- br(pN)
  pNash <- pN
  pMon <- optimize(function(p) -sum(prof(c(p, p))), c(cost, 3))$minimum
  m  <- 11
  xi <- 0.1
  p_lo <- pNash - xi * (pMon - pNash)
  p_hi <- pMon  + xi * (pMon - pNash)
  grid <- seq(p_lo, p_hi, length.out = m)
  PI <- matrix(0, m, m)
  for (i in 1:m) for (j in 1:m) PI[i, j] <- prof(c(grid[i], grid[j]))[1]
  lr    <- 0.125     # learning rate
  delta <- 0.95      # discount
  beta  <- 6e-6      # exploration decay
  Tmax  <- 1000000
  list(pNash = pNash, pMon = pMon, grid = grid, PI = PI, m = m, xi = xi, lr = lr, delta = delta, beta = beta,
       Tmax = Tmax, prof = prof,
       params = list(a=a,a0=a0,mu=mu,cost=cost,lr=lr,delta=delta,beta=beta))
}

ql_session <- function(env, seed, update = c("async", "sync"), Tmax = env$Tmax, keep_q = FALSE) {
  update <- match.arg(update)
  sync <- update == "sync"
  m <- env$m; PI <- env$PI; grid <- env$grid; lr <- env$lr; delta <- env$delta; beta <- env$beta
  set.seed(seed)
  Q1 <- array(mean(PI) / (1 - delta), dim = c(m, m, m))  # Q1[p1prev,p2prev,a1]
  Q2 <- array(mean(PI) / (1 - delta), dim = c(m, m, m))
  V1 <- matrix(mean(PI) / (1 - delta), m, m)             # V1[i, j] = max(Q1[i, j, ]), kept current (sync only)
  V2 <- matrix(mean(PI) / (1 - delta), m, m)
  s1 <- sample(m, 1); s2 <- sample(m, 1)
  tail_sum <- 0; tail_n <- 0; t0 <- 0.95 * Tmax
  tail_cnt <- matrix(0, m, m)
  for (t in 1:Tmax) {
    eps <- exp(-beta * t)
    a1 <- if (runif(1) < eps) sample(m, 1) else which.max(Q1[s1, s2, ])
    a2 <- if (runif(1) < eps) sample(m, 1) else which.max(Q2[s1, s2, ])
    if (sync) {
      # firm 1, own price k: profit PI[k, a2], next state (k, a2); firm 2, own price k: PI[k, a1], next state (a1, k)
      Q1[s1, s2, ] <- (1 - lr) * Q1[s1, s2, ] + lr * (PI[, a2] + delta * V1[, a2])
      V1[s1, s2] <- max(Q1[s1, s2, ])
      Q2[s1, s2, ] <- (1 - lr) * Q2[s1, s2, ] + lr * (PI[, a1] + delta * V2[a1, ])
      V2[s1, s2] <- max(Q2[s1, s2, ])
    } else {
      r1 <- PI[a1, a2]; r2 <- PI[a2, a1]
      Q1[s1, s2, a1] <- (1 - lr) * Q1[s1, s2, a1] + lr * (r1 + delta * max(Q1[a1, a2, ]))
      Q2[s1, s2, a2] <- (1 - lr) * Q2[s1, s2, a2] + lr * (r2 + delta * max(Q2[a1, a2, ]))
    }
    s1 <- a1; s2 <- a2
    pm <- (grid[a1] + grid[a2]) / 2
    if (t > t0) {
      tail_sum <- tail_sum + pm; tail_n <- tail_n + 1
      tail_cnt[a1, a2] <- tail_cnt[a1, a2] + 1
    }
  }
  pmid <- outer(grid, grid, "+") / 2
  w <- tail_cnt / sum(tail_cnt)
  mu_tail <- sum(w * pmid)
  out <- list(pbar = tail_sum / tail_n, tail_cnt = tail_cnt,
              tail_sd = sqrt(sum(tail_cnt * (pmid - mu_tail)^2) / (sum(tail_cnt) - 1)),
              mode_share = max(tail_cnt) / sum(tail_cnt))
  if (keep_q) { out$Q1 <- Q1; out$Q2 <- Q2 }
  out
}
