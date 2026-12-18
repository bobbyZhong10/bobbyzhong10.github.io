# =====================================================================
# 28_interference_marketplace_experiments / 05_exposure_ht.R
# Block "exposure" (seed 263011; redraws 263100 + r): Horvitz-Thompson estimation under an exposure
# mapping with design probabilities, against the naive comparison of exposure groups.
#
# Vela features restaurants at random, each with probability 0.25 (Bernoulli design). Restaurants
# compete inside a market-cuisine cell (40 markets x 8 cuisines = 320 cells; cell size
# 1 + Poisson(lambda_k m_c), lambda = (5, 4, 3, 2.5, 2, 1.5, 1, 0.5), m_c ~ U(0.5, 1.5)). Exposure
# mapping, rule "any": E_i = (d_i, g_i), g_i = 1 when at least one OTHER restaurant of the cell is
# featured. Potential outcomes (weekly GMV, USD):
#   Y_i(d, g) = b_i w_i (1 + 0.30 d)(1 - 0.20 g),  b_i = 2,200 n_i^0.4 exp(a_i), a_i ~ N(0, 0.4^2),
# n_i the cell size: a featured restaurant gains 30%; a featured competitor in the cell pushes the
# restaurant off the first screen and costs 20%, the same whether one or several competitors are
# featured, so the binary mapping is correct by construction. Restaurants of popular (large) cells
# sell more. Pre-period week x_i = b_i w'_i; w, w' mean-one lognormal, sdlog 0.12.
# Exposure probabilities (analytic, from the design; n the cell size, q = 0.75):
#   pi(d1g1) = 0.25 (1 - q^(n-1)), pi(d1g0) = 0.25 q^(n-1), pi(d0g1) = q (1 - q^(n-1)), pi(d0g0) = q^n.
# A restaurant alone in its cell (n = 1) has pi(d1g1) = pi(d0g1) = 0: it can never be exposed.
# The same probabilities are re-estimated as shares over the 1,000 redraws (check, not used).
#
# Estimands (finite population: restaurants and potential outcomes fixed):
#   spill  = mean over restaurants in cells of 2 or more of Y_i(d0g1) - Y_i(d0g0)
#            (spillover on non-featured restaurants; restaurants alone in their cell have zero
#            probability of exposure and are dropped: the estimand is defined without them)
#   direct = mean over all restaurants of Y_i(d1g0) - Y_i(d0g0)  (all probabilities positive)
# Estimators on the same units:
#   ht            ht_exposure on the level Y, design probabilities, conservative SE (int_fns.R)
#   ht_change     ht_exposure on Y - x (x fixed before assignment, so still unbiased for the same contrast)
#   naive         difference in means of Y between the two exposure groups, Welch SE
#   naive_change  the same on Y - x
# Conservative variance: unbiased terms for pairs with positive joint probability, Young's-
# inequality bound for pairs with zero joint probability (see int_fns.R); joint probabilities from
# exposure_pairs (same-cell pairs; different cells are independent under the Bernoulli design).
# Exact design SD of each HT estimator and the exact expectation of its conservative variance are
# computed from the potential outcomes (ht_design_var).
# Monte Carlo: 1,000 redraws, redraw r with set.seed(263100 + r) (the brief's seeds).
#
# Writes:
#   vela_exposure.rds  $units (restaurant_id, market, cuisine, cell, cell_size, x_usd, y_d1g1, y_d1g0,
#                      y_d0g1, y_d0g0, d, exposure, y_usd for the registered assignment), $par, $design
#   res_exposure.rds   $contrast$spill and $contrast$direct (e1, e0, n_units, truth, ht, ht_change,
#                      naive, naive_change as list(est, se, lo, hi), design = exact SDs and expected
#                      conservative SEs, n_pairs = same-cell pairs, n_pair_terms_zero = how many of the
#                      4 n_pairs (pair, condition-combination) terms have zero joint probability and
#                      enter the variance through the Young's-inequality bound), $prob (n_zero, share_zero, min_pi_used, max_z, ranges),
#                      $n, $mc (R, seed_base, draws)
#   truth26.rds        adds $exposure (spill, direct, n_units, n_used_spill, share_zero, par)
# Seeds: set.seed(263011) for the population and the registered assignment; set.seed(263100 + r) for
# redraw r = 1..1,000.
# Run from this directory after 04:  Rscript 05_exposure_ht.R   (a few seconds)
# =====================================================================
source("int_fns.R")

EXP_PAR <- list(n_markets = 40L, n_cuisines = 8L, cuisine_rate = c(5, 4, 3, 2.5, 2, 1.5, 1, 0.5), market_mult = c(0.5, 1.5),
                base_usd = 2200, size_elasticity = 0.4, sdlog_rest = 0.4, week_sdlog = 0.12, p = 0.25,
                boost = 0.30, displace = 0.20, R_mc = 1000L, redraw_seed_base = 263100L)
LV <- c("d1g1", "d1g0", "d0g1", "d0g0")

sim_exposure_pop <- function(P) {
  mult <- runif(P$n_markets, P$market_mult[1], P$market_mult[2])
  size <- 1L + rpois(P$n_markets * P$n_cuisines, rep(mult, each = P$n_cuisines) * rep(P$cuisine_rate, P$n_markets))
  cell <- rep(seq_along(size), size); N <- length(cell)
  n <- size[cell]
  b <- P$base_usd * n^P$size_elasticity * exp(rnorm(N, 0, P$sdlog_rest))
  lnorm1 <- function(k, sdlog) exp(rnorm(k, 0, sdlog) - sdlog^2 / 2)
  w_post <- lnorm1(N, P$week_sdlog); w_pre <- lnorm1(N, P$week_sdlog)
  bw <- b * w_post
  data.frame(restaurant_id = sprintf("E%04d", seq_len(N)), market = (cell - 1L) %/% P$n_cuisines + 1L,
             cuisine = (cell - 1L) %% P$n_cuisines + 1L, cell = cell, cell_size = n, x_usd = b * w_pre,
             y_d1g1 = bw * (1 + P$boost) * (1 - P$displace), y_d1g0 = bw * (1 + P$boost),
             y_d0g1 = bw * (1 - P$displace), y_d0g0 = bw)
}

observe <- function(V, e) as.matrix(V[, paste0("y_", LV)])[cbind(seq_len(nrow(V)), match(as.character(e), LV))]
ci <- function(est, se) list(est = est, se = se, lo = est - qnorm(0.975) * se, hi = est + qnorm(0.975) * se)
naive <- function(y, e, e1, e0) {
  a <- y[e == e1]; b <- y[e == e0]
  ci(mean(a) - mean(b), sqrt(var(a) / length(a) + var(b) / length(b)))
}

## ---- population, design, probabilities, registered assignment -----------------------------
set.seed(263011)   # block exposure: population, then the registered assignment
P <- EXP_PAR
V <- sim_exposure_pop(P); N <- nrow(V)
design <- list(type = "bernoulli", p = P$p, market = V$cell)
d <- draw_assignment(design)
e <- exposure_map(d, V$cell, "any")
V$d <- d; V$exposure <- as.character(e); V$y_usd <- observe(V, e)
pi <- exposure_prob(design, "any")
stopifnot(identical(colnames(pi), LV), all(abs(rowSums(pi) - 1) < 1e-12))

# contrasts and the units each one uses (positivity: both probabilities > 0 for every unit used)
CON <- list(spill = list(e1 = "d0g1", e0 = "d0g0", use = V$cell_size >= 2),
            direct = list(e1 = "d1g0", e0 = "d0g0", use = rep(TRUE, N)))
for (k in names(CON)) {
  u <- CON[[k]]$use
  stopifnot(all(pi[u, CON[[k]]$e1] > 0), all(pi[u, CON[[k]]$e0] > 0))
  CON[[k]]$design <- list(type = "bernoulli", p = P$p, market = V$cell[u])
  CON[[k]]$pij <- exposure_pairs(CON[[k]]$design, "any", CON[[k]]$e1, CON[[k]]$e0)
  CON[[k]]$truth <- mean(V[[paste0("y_", CON[[k]]$e1)]][u] - V[[paste0("y_", CON[[k]]$e0)]][u])
}

analyse <- function(y, e) {
  out <- list()
  for (k in names(CON)) {
    C <- CON[[k]]; u <- C$use; yu <- y[u]; cu <- yu - V$x_usd[u]; eu <- e[u]; pu <- pi[u, , drop = FALSE]
    h <- ht_exposure(yu, eu, pu, C$e1, C$e0, C$pij); hc <- ht_exposure(cu, eu, pu, C$e1, C$e0, C$pij)
    out[[k]] <- list(ht = ci(h$est, h$se_cons), ht_change = ci(hc$est, hc$se_cons),
                     naive = naive(yu, eu, C$e1, C$e0), naive_change = naive(cu, eu, C$e1, C$e0),
                     n1 = h$n1, n0 = h$n0)
  }
  out
}

## ---- registered assignment, exact design variances ------------------------------------------
reg <- analyse(V$y_usd, e)
contrast <- list()
for (k in names(CON)) {
  C <- CON[[k]]; u <- C$use
  y1 <- V[[paste0("y_", C$e1)]][u]; y0 <- V[[paste0("y_", C$e0)]][u]
  dv <- ht_design_var(y1, y0, pi[u, C$e1], pi[u, C$e0], C$pij)
  dvc <- ht_design_var(y1 - V$x_usd[u], y0 - V$x_usd[u], pi[u, C$e1], pi[u, C$e0], C$pij)
  contrast[[k]] <- c(list(e1 = C$e1, e0 = C$e0, n_units = sum(u), truth = C$truth), reg[[k]][c("ht", "ht_change", "naive", "naive_change")],
                     list(n1 = reg[[k]]$n1, n0 = reg[[k]]$n0,
                          design = c(ht_sd = sqrt(dv$var), ht_se_expected = sqrt(dv$var_cons_expected),
                                     ht_change_sd = sqrt(dvc$var), ht_change_se_expected = sqrt(dvc$var_cons_expected)),
                          n_pairs = nrow(C$pij), n_pair_terms = 4L * nrow(C$pij),
                          n_pair_terms_zero = sum(C$pij[, c("p11", "p10", "p01", "p00")] == 0)))
}

## ---- Monte Carlo: 1,000 redraws (seeds 263100 + r) -------------------------------------------
cols <- c(outer(c("ht", "ht_se", "htc", "htc_se", "nv", "nv_se", "nvc", "nvc_se"), c("sp_", "di_"), function(a, b) paste0(b, a)))
draws <- matrix(NA_real_, P$R_mc, length(cols), dimnames = list(NULL, cols))
cnt <- matrix(0, N, 4, dimnames = list(NULL, LV))
for (r in seq_len(P$R_mc)) {
  set.seed(P$redraw_seed_base + r)
  er <- exposure_map(draw_assignment(design), V$cell, "any")
  cnt[cbind(seq_len(N), as.integer(er))] <- cnt[cbind(seq_len(N), as.integer(er))] + 1
  a <- analyse(observe(V, er), er)
  for (k in c("spill", "direct")) {
    pre <- if (k == "spill") "sp_" else "di_"; ak <- a[[k]]
    draws[r, paste0(pre, c("ht", "ht_se", "htc", "htc_se", "nv", "nv_se", "nvc", "nvc_se"))] <-
      c(ak$ht$est, ak$ht$se, ak$ht_change$est, ak$ht_change$se, ak$naive$est, ak$naive$se, ak$naive_change$est, ak$naive_change$se)
  }
}
# the interface: the same redraws through exposure_prob (redraw r = set.seed(263100 + r))
pi_rd <- exposure_prob(design, "any", R = P$R_mc, seed = P$redraw_seed_base)
stopifnot(max(abs(pi_rd - cnt / P$R_mc)) < 1e-12)
pos <- pi > 0
zmat <- abs(pi_rd - pi) / sqrt(pi * (1 - pi) / P$R_mc)

## ---- probabilities, positivity ---------------------------------------------------------------
used <- CON$spill$use
prob <- list(n_zero = sum(rowSums(!pos) > 0), share_zero = mean(rowSums(!pos) > 0),
             zero_conditions = colSums(!pos), max_z = max(zmat[pos]),
             min_pi_used = c(spill_e1 = min(pi[used, "d0g1"]), spill_e0 = min(pi[used, "d0g0"]),
                             direct_e1 = min(pi[, "d1g0"]), direct_e0 = min(pi[, "d0g0"])),
             max_pi_used = c(spill_e1 = max(pi[used, "d0g1"]), spill_e0 = max(pi[used, "d0g0"]),
                             direct_e1 = max(pi[, "d1g0"]), direct_e0 = max(pi[, "d0g0"])),
             max_weight_d0g0 = max(1 / pi[, "d0g0"]), max_cell_size = max(V$cell_size),
             share_spill_pi00_below_05 = mean(pi[used, "d0g0"] < 0.05),
             mean_y_d0g0_w_exposed = sum(pi[used, "d0g1"] * V$y_d0g0[used]) / sum(pi[used, "d0g1"]),
             mean_y_d0g0_w_unexposed = sum(pi[used, "d0g0"] * V$y_d0g0[used]) / sum(pi[used, "d0g0"]))

## ---- save ------------------------------------------------------------------------------------
des_save <- design; des_save$market <- NULL
saveRDS(list(units = V, par = P, design = des_save), "vela_exposure.rds")
saveRDS(list(contrast = contrast, prob = prob,
             n = list(restaurants = N, cells = length(unique(V$cell)), markets = P$n_markets, featured = sum(d),
                      cells_single = sum(table(V$cell) == 1)),
             mc = list(R = P$R_mc, seed_base = P$redraw_seed_base, draws = draws)), "res_exposure.rds")
tr <- readRDS("truth26.rds")
tr$exposure <- list(spill = CON$spill$truth, direct = CON$direct$truth, n_units = N, n_used_spill = sum(used),
                    share_zero = prob$share_zero, mean_y_d0g0 = mean(V$y_d0g0), mean_y_d0g0_used = mean(V$y_d0g0[used]), par = P)
saveRDS(tr, "truth26.rds")

f0 <- function(v) sprintf("%.1f", v)
cat(sprintf("block exposure: %d restaurants in %d cells, %d featured | alone in cell %d (share %.3f) | truth spill %s direct %s\n",
            N, length(unique(V$cell)), sum(d), prob$n_zero, prob$share_zero, f0(CON$spill$truth), f0(CON$direct$truth)))
for (k in c("spill", "direct")) {
  pre <- if (k == "spill") "sp_" else "di_"; t0 <- CON[[k]]$truth
  for (m in c("ht", "htc", "nv", "nvc")) {
    x <- draws[, paste0(pre, m)]; s <- draws[, paste0(pre, m, "_se")]
    cat(sprintf("  %s %-4s MC mean %8s bias %7s (mcse %5s) sd %7s mean se %7s cover %.3f\n", k, m, f0(mean(x)), f0(mean(x) - t0),
                f0(sd(x) / sqrt(length(x))), f0(sd(x)), f0(mean(s)), mean(abs(x - t0) <= qnorm(0.975) * s)))
  }
}
cat(sprintf("  redraw check: max z %.2f | exact sd ht %s htc %s (spill)\n", prob$max_z, f0(contrast$spill$design[["ht_sd"]]), f0(contrast$spill$design[["ht_change_sd"]])))
