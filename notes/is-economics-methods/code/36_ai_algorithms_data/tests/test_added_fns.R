# ------------------------------------------------------------------
# tests/test_added_fns.R -- the functions of added_fns.R against independent computations.
# Run from the chapter code directory (tests/run_tests.R does this). No registered number comes from this file.
#   real option   ro_root against the characteristic quadratic and uniroot; ro_threshold against value matching,
#                 smooth pasting and a numerical maximisation; ro_option_value against a binomial lattice
#   judgment      pj_value against a brute-force enumeration of the four signal-contingent rules
#   Q-learning    ql_env against the stored environment of 02_algo_collusion.R (res26_collusion.rds);
#                 ql_session(update = "async") against a verbatim copy of 02's run_session loop and
#                 ql_session(update = "sync") against a naive element-by-element implementation, on short runs
#                 (seeds 1 and 2, at most 5,000 steps; these short runs give no registered number)
# ------------------------------------------------------------------
source("added_fns.R")

## ---- real option: b is the root above 1 of (1/2) sigma^2 b (b - 1) + g b - r = 0 ----------------------------------
quad <- function(b, r, g, s) 0.5 * s^2 * b * (b - 1) + g * b - r
for (r in c(0.03, 0.04, 0.08)) for (g in c(-0.02, 0, 0.01)) for (s in c(0.1, 0.2, 0.3, 0.5)) {
  b <- ro_root(r, g, s)
  b_num <- uniroot(quad, c(1, 200), r = r, g = g, s = s, tol = 1e-14)$root
  stopifnot(b > 1, abs(quad(b, r, g, s)) < 1e-12, abs(b - b_num) < 1e-9)
}
stopifnot(abs(ro_root(0.04, 0, 0.2) - 2) < 1e-12)                       # hand check: b = 1/2 + sqrt(1/4 + 2) = 2

## ---- threshold: value matching, smooth pasting, numerical maximisation, V* > I, rising in sigma --------------------
I <- 1; r <- 0.04; g <- 0
for (s in c(0.15, 0.2, 0.3)) {
  b <- ro_root(r, g, s); Vs <- ro_threshold(I, r, g, s)
  stopifnot(abs(Vs - b / (b - 1) * I) < 1e-12, Vs > I)
  stopifnot(abs(ro_option_value(Vs, I, r, g, s) - (Vs - I)) < 1e-12)     # value matching
  A <- (Vs - I) / Vs^b; h <- 1e-6
  stopifnot(abs((A * (Vs + h)^b - A * (Vs - h)^b) / (2 * h) - 1) < 1e-6)  # smooth pasting: F'(V*) = 1
  opt <- optimize(function(VT) ro_trigger_value(1, VT, I, r, g, s), c(1, 20), maximum = TRUE, tol = 1e-10)
  stopifnot(abs(opt$maximum - Vs) < 1e-6)
  stopifnot(abs(ro_option_value(3 * Vs, I, r, g, s) - (3 * Vs - I)) < 1e-12)  # above V*: invest now
}
stopifnot(all(diff(sapply(c(0.1, 0.2, 0.3, 0.4), function(s) ro_threshold(I, r, g, s))) > 0))

## ---- option value against a binomial lattice (independent of the closed form; 200 years, 8,000 steps) ------------
for (s in c(0.2, 0.3)) {
  lat <- ro_lattice(1.5, I, r, g, s, horizon = 200, n = 8000)
  stopifnot(abs(lat / ro_option_value(1.5, I, r, g, s) - 1) < 0.005)
}

## ---- ro_case: the fields agree with the functions ------------------------------------------------------------------
rc <- ro_case(1.5, I, r, g, 0.2)
stopifnot(abs(rc$threshold - ro_threshold(I, r, g, 0.2)) < 1e-15, abs(rc$threshold_num - rc$threshold) < 1e-6,
          abs(rc$b_num - rc$b) < 1e-9, abs(rc$npv - 0.5) < 1e-15,
          abs(rc$wait_value - (rc$option_value - max(rc$npv, 0))) < 1e-15)

## ---- prediction and judgment: brute force over the four rules (act after a high signal?, after a low signal?) -----
bf_value <- function(q, prior, gain, loss, rule, perceived_loss = NA) {
  joint <- c(H_hi = prior * q, H_lo = prior * (1 - q), L_hi = (1 - prior) * (1 - q), L_lo = (1 - prior) * q)
  true_act <- c(hi = joint[["H_hi"]] * gain - joint[["L_hi"]] * loss, lo = joint[["H_lo"]] * gain - joint[["L_lo"]] * loss)
  bel_loss <- if (rule == "perceived") perceived_loss else loss
  bel_act <- switch(rule,
    average = c(hi = (joint[["H_hi"]] + joint[["L_hi"]]), lo = (joint[["H_lo"]] + joint[["L_lo"]])) *
              (prior * gain - (1 - prior) * loss),
    c(hi = joint[["H_hi"]] * gain - joint[["L_hi"]] * bel_loss, lo = joint[["H_lo"]] * gain - joint[["L_lo"]] * bel_loss))
  rules <- expand.grid(hi = 0:1, lo = 0:1)
  believed <- rules$hi * bel_act[["hi"]] + rules$lo * bel_act[["lo"]]
  stopifnot(sum(abs(believed - max(believed)) < 1e-12) == 1)            # no ties in the tested cases
  k <- which.max(believed)
  rules$hi[k] * true_act[["hi"]] + rules$lo[k] * true_act[["lo"]]
}
for (q in c(0.55, 0.6, 0.75, 0.9)) for (prior in c(0.3, 0.5, 0.65)) for (rule in c("payoffs", "average", "perceived")) {
  v <- pj_value(q, prior, gain = 100, loss = 80, rule = rule, perceived_loss = 20)
  stopifnot(abs(v - bf_value(q, prior, 100, 80, rule, perceived_loss = 20)) < 1e-9)
}
pt <- pj_table(0.6, 0.9, prior = 0.5, gain = 100, loss = 80, rule_without = "average")
stopifnot(identical(dim(pt$value), c(2L, 2L)),
          abs(pt$cross - (pt$value[2, 2] - pt$value[2, 1] - pt$value[1, 2] + pt$value[1, 1])) < 1e-12,
          abs(pt$cutoff - 80 / 180) < 1e-15)

## ---- Q-learning: the environment is that of 02_algo_collusion.R ----------------------------------------------------
env <- ql_env(); old <- readRDS("res26_collusion.rds")
stopifnot(identical(env$pNash, old$pNash), identical(env$pMon, old$pMon), identical(env$grid, old$grid),
          identical(env$m, old$m), identical(env$Tmax, old$Tmax), identical(env$params, old$params))
stopifnot(identical(dim(env$PI), c(11L, 11L)), abs(env$PI[3, 5] - env$prof(c(env$grid[3], env$grid[5]))[1]) < 1e-15)

## ---- async: a verbatim copy of run_session of 02_algo_collusion.R (the Q tables are also returned) ----------------
old_run_session <- function(seed, m, PI, lr, delta, beta, Tmax, grid) {
  set.seed(seed)
  Q1 <- array(mean(PI) / (1 - delta), dim = c(m, m, m))  # Q1[p1prev,p2prev,a1]
  Q2 <- array(mean(PI) / (1 - delta), dim = c(m, m, m))
  s1 <- sample(m, 1); s2 <- sample(m, 1)
  tail_sum <- 0; tail_n <- 0; t0 <- 0.95 * Tmax
  for (t in 1:Tmax) {
    eps <- exp(-beta * t)
    a1 <- if (runif(1) < eps) sample(m, 1) else which.max(Q1[s1, s2, ])
    a2 <- if (runif(1) < eps) sample(m, 1) else which.max(Q2[s1, s2, ])
    r1 <- PI[a1, a2]; r2 <- PI[a2, a1]
    Q1[s1, s2, a1] <- (1 - lr) * Q1[s1, s2, a1] + lr * (r1 + delta * max(Q1[a1, a2, ]))
    Q2[s1, s2, a2] <- (1 - lr) * Q2[s1, s2, a2] + lr * (r2 + delta * max(Q2[a1, a2, ]))
    s1 <- a1; s2 <- a2
    pm <- (grid[a1] + grid[a2]) / 2
    if (t > t0) { tail_sum <- tail_sum + pm; tail_n <- tail_n + 1 }
  }
  list(pbar = tail_sum / tail_n, Q1 = Q1, Q2 = Q2)
}
ref <- old_run_session(1, env$m, env$PI, env$lr, env$delta, env$beta, 5000, env$grid)
new <- ql_session(env, 1, update = "async", Tmax = 5000, keep_q = TRUE)
stopifnot(identical(new$pbar, ref$pbar), identical(new$Q1, ref$Q1), identical(new$Q2, ref$Q2))

## ---- sync: every own price is updated with its counterfactual profit, next state (own alternative, rival's price) --
naive_sync <- function(env, seed, Tmax) {
  m <- env$m; PI <- env$PI; lr <- env$lr; delta <- env$delta; beta <- env$beta
  set.seed(seed)
  Q1 <- array(mean(PI) / (1 - delta), dim = c(m, m, m)); Q2 <- Q1
  s1 <- sample(m, 1); s2 <- sample(m, 1)
  for (t in 1:Tmax) {
    eps <- exp(-beta * t)
    a1 <- if (runif(1) < eps) sample(m, 1) else which.max(Q1[s1, s2, ])
    a2 <- if (runif(1) < eps) sample(m, 1) else which.max(Q2[s1, s2, ])
    new1 <- numeric(m); new2 <- numeric(m)
    for (k in 1:m) {
      new1[k] <- (1 - lr) * Q1[s1, s2, k] + lr * (PI[k, a2] + delta * max(Q1[k, a2, ]))   # firm 1 at price k
      new2[k] <- (1 - lr) * Q2[s1, s2, k] + lr * (PI[k, a1] + delta * max(Q2[a1, k, ]))   # firm 2 at price k
    }
    Q1[s1, s2, ] <- new1; Q2[s1, s2, ] <- new2
    s1 <- a1; s2 <- a2
  }
  list(Q1 = Q1, Q2 = Q2)
}
ref <- naive_sync(env, 2, 3000)
new <- ql_session(env, 2, update = "sync", Tmax = 3000, keep_q = TRUE)
stopifnot(max(abs(new$Q1 - ref$Q1)) < 1e-12, max(abs(new$Q2 - ref$Q2)) < 1e-12)

## ---- pairing: with the same seed the two update rules draw the same random numbers --------------------------------
ql_session(env, 1, update = "async", Tmax = 4000); rs_async <- get(".Random.seed", envir = globalenv())
ql_session(env, 1, update = "sync", Tmax = 4000);  rs_sync  <- get(".Random.seed", envir = globalenv())
stopifnot(identical(rs_async, rs_sync))

## ---- tail summaries: counts over the last 5% of steps reproduce pbar ------------------------------------------------
x <- ql_session(env, 2, update = "sync", Tmax = 4000)
stopifnot(sum(x$tail_cnt) == 200, abs(sum(x$tail_cnt * outer(env$grid, env$grid, "+") / 2) / 200 - x$pbar) < 1e-12,
          x$mode_share > 0, x$mode_share <= 1, x$tail_sd >= 0)
