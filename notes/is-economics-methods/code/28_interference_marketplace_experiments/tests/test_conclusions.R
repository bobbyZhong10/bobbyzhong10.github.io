# tests/test_conclusions.R
# The teaching conclusions of chapter 28 that rest on the three Vela blocks of 04 to 06 (analysis level,
# exposure mapping, switchback carryover), checked against the files the three scripts write.
# Run from the code directory:  Rscript tests/test_conclusions.R
#
# Every threshold below was fixed before the first run on the registered seeds; its derivation is
# stated where the threshold is used. Directions never change with the results.
#
# Part 1 tests the main conclusions. That ONE interval covers a truth (firm level, market level,
# switchback with washout) is not guaranteed by the design (a 95% interval misses in one sample in
# twenty), so the assertion is placed on the Monte Carlo coverage over 1,000 redrawn assignments of
# the same population; whether the registered interval covers is registered (lvl_firm_covers,
# lvl_mkt_covers, sw_washout_covers) and not asserted. The assertion that an interval does NOT cover
# stays on the registered sample, where the design makes a cover practically impossible
# (switchback without washout: bias about 9 standard errors).
# Part 2 adds guards: identities, truths recomputed from the potential outcomes, the structural
# source of business stealing, positivity, and the unbiasedness and conservativeness checks.
source("../../tools/R/chapter_kit.R")    # covers()

# D_MIN, USD per restaurant-week: smallest gap tau_firm - tau_mkt that counts, 4 standard errors of the
# estimated gap (about 70 in pilot runs on other seeds); the design value of the gap is 461.5
D_MIN <- 280
# COVER_MIN: Monte Carlo coverage floor of a nominal 95% interval, 0.95 minus 4 Monte Carlo standard
# errors at R = 1,000 minus 0.01 for the normal critical value with 50 market means per arm
COVER_MIN <- 0.91
z <- qnorm(0.975)
mcse <- function(x) sd(x) / sqrt(length(x))
mc_cov <- function(est, se, truth) mean(abs(est - truth) <= z * se)

tr <- readRDS("truth.rds"); lv <- readRDS("res_level.rds"); ex <- readRDS("res_exposure.rds"); sw <- readRDS("res_switchback.rds")

## ---- Part 1: main conclusions -----------------------------------------------------
# analysis level: the firm-level estimator covers truth$firm and the market-level estimator covers
# truth$mkt (Monte Carlo coverage over 1,000 redrawn two-stage assignments), and the two truths
# differ by more than d_min (business stealing built into the DGP)
L <- lv$mc$draws
stopifnot(nrow(L) == 1000L, mc_cov(L[, "firm"], L[, "firm_se"], tr$firm) >= COVER_MIN,
          mc_cov(L[, "mkt"], L[, "mkt_se"], tr$mkt) >= COVER_MIN)
stopifnot(tr$firm - tr$mkt > D_MIN)
# exposure mapping: over 1,000 redrawn Bernoulli assignments (seeds 263100 + r) the mean of the HT
# estimator of the spillover on untreated restaurants is within 3 mcse of the truth, and the naive
# comparison of the same exposure groups on the same draws is off by more than 5 mcse
X <- ex$mc$draws; t_sp <- ex$contrast$spill$truth
stopifnot(nrow(X) == 1000L, abs(mean(X[, "sp_ht"]) - t_sp) < 3 * mcse(X[, "sp_ht"]))
stopifnot(abs(mean(X[, "sp_nv"]) - t_sp) > 5 * mcse(X[, "sp_nv"]))
# switchback with a one-period carryover: the regression on the current assignment without washout
# does not cover the truth on the registered panel; dropping the first period after each switch
# gives intervals that cover (Monte Carlo coverage over 1,000 redrawn schedules)
S <- sw$mc$draws; t_sw <- tr$switchback$tau
stopifnot(tr$switchback$kappa == 1L, !covers(sw$est$naive, t_sw))
stopifnot(nrow(S) == 1000L, mc_cov(S[, "washout"], S[, "washout_se"], t_sw) >= COVER_MIN)

## ---- Part 2: guards -----------------------------------------------------------------
num1 <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v)
ci_ok <- function(ci) all(vapply(ci[c("est", "se", "lo", "hi")], num1, logical(1))) && ci$se > 0 && ci$lo < ci$hi
rel <- function(a, b) abs(a - b) / max(1, abs(b))

# (a) analysis level ---------------------------------------------------------------------------------
vl <- readRDS("vela_level.rds"); U <- vl$units; sbar <- vl$par$sbar
stopifnot(all(vapply(lv$est, ci_ok, logical(1))), num1(tr$firm), num1(tr$mkt))
# truths from the potential outcomes of every restaurant
stopifnot(rel(tr$firm, mean(U$y_d1s - U$y_d0s)) < 1e-12,
          rel(tr$mkt, mean(sbar * U$y_d1s + (1 - sbar) * U$y_d0s - U$y_d00) / sbar) < 1e-12,
          rel(tr$level$spill, mean(U$y_d0s - U$y_d00)) < 1e-12, rel(tr$level$total, mean(U$y_d1s - U$y_d00)) < 1e-12)
# identities: tau_mkt = tau_firm + spill / sbar (truths and estimates); gap = firm - mkt = -spill / sbar
stopifnot(rel(tr$mkt, tr$firm + tr$level$spill / sbar) < 1e-10, tr$firm > tr$mkt, tr$mkt > 0, tr$level$spill < 0)
e <- lv$est
stopifnot(rel(e$gap$est, e$firm$est - e$mkt$est) < 1e-10, rel(e$gap$est, -e$spill$est / sbar) < 1e-10,
          rel(e$gap$se, e$spill$se / sbar) < 1e-10, rel(e$total$est - e$spill$est, e$firm$est) < 1e-10)
# the firm, total and spillover estimators are differences of two-stage Horvitz-Thompson means
stopifnot(rel(lv$ht$firm, e$firm$est) < 1e-10, rel(lv$ht$total, e$total$est) < 1e-10, rel(lv$ht$spill, e$spill$est) < 1e-10)
# the registered estimates recomputed from the observed data (gain = y - x)
g <- U$y_usd - U$x_usd; ms <- unique(U$market[U$sat > 0]); m0 <- unique(U$market[U$sat == 0])
Tc <- tapply(g[U$d == 1], U$market[U$d == 1], mean); Uc <- tapply(g[U$d == 0 & U$sat > 0], U$market[U$d == 0 & U$sat > 0], mean)
Ac <- tapply(g, U$market, mean)
stopifnot(length(ms) == vl$par$n_markets_sat, rel(e$firm$est, mean(Tc[as.character(ms)] - Uc[as.character(ms)])) < 1e-10,
          rel(e$mkt$est, (mean(Ac[as.character(ms)]) - mean(Ac[as.character(m0)])) / sbar) < 1e-10,
          all(U$y_usd == ifelse(U$sat > 0, ifelse(U$d == 1, U$y_d1s, U$y_d0s), U$y_d00)))
# business stealing is structural: a market's total weekly GMV at saturation sbar does not depend on
# which restaurants are featured (registered assignment against its complement inside each market)
stopifnot(lv$market_total_check < 1e-10)
# exposure probabilities of the two-stage design are the same for every restaurant
stopifnot(isTRUE(lv$pi_rows_equal), abs(sum(lv$pi) - 1) < 1e-12)
# Monte Carlo: both estimators unbiased for their own truths (3.5 mcse: false alarm 4.7e-4 per check)
stopifnot(abs(mean(L[, "firm"]) - tr$firm) < 3.5 * mcse(L[, "firm"]), abs(mean(L[, "mkt"]) - tr$mkt) < 3.5 * mcse(L[, "mkt"]))

# (b) exposure mapping -------------------------------------------------------------------------------
ve <- readRDS("vela_exposure.rds"); V <- ve$units; sp <- ex$contrast$spill; di <- ex$contrast$direct
for (k in c("ht", "ht_change", "naive", "naive_change")) stopifnot(ci_ok(sp[[k]]), ci_ok(di[[k]]))
# units with zero probability of exposure: exactly the restaurants alone in their cell; dropped from
# the spillover contrast, kept in the direct contrast; every unit used has positive probabilities
stopifnot(ex$prob$n_zero == sum(V$cell_size == 1), abs(ex$prob$share_zero - mean(V$cell_size == 1)) < 1e-12,
          sp$n_units == sum(V$cell_size >= 2), di$n_units == nrow(V), all(ex$prob$min_pi_used > 0))
# truths from the potential outcomes
stopifnot(rel(t_sp, mean(V$y_d0g1[V$cell_size >= 2] - V$y_d0g0[V$cell_size >= 2])) < 1e-12,
          rel(di$truth, mean(V$y_d1g0 - V$y_d0g0)) < 1e-12, rel(tr$exposure$spill, t_sp) < 1e-12)
# the naive bias has the sign the DGP builds in: exposed untreated restaurants sit in larger cells,
# whose restaurants sell more (sales rise with cell size, elasticity 0.4)
stopifnot(mean(X[, "sp_nv"]) - t_sp > 0)
# HT on the change from the pre-period week is also unbiased (same design argument), and so are the
# direct-effect HT estimators (3.5 mcse each)
stopifnot(abs(mean(X[, "sp_htc"]) - t_sp) < 3.5 * mcse(X[, "sp_htc"]),
          abs(mean(X[, "di_ht"]) - di$truth) < 3.5 * mcse(X[, "di_ht"]), abs(mean(X[, "di_htc"]) - di$truth) < 3.5 * mcse(X[, "di_htc"]))
# the conservative variance is conservative for this population (exact expectations from the
# potential outcomes and the joint exposure probabilities), and the Monte Carlo SD of the HT
# estimator on the change matches the exact design SD (4 mcse of the SD, delta method)
for (k in c("ht", "ht_change")) stopifnot(sp$design[[paste0(k, "_se_expected")]] >= sp$design[[paste0(k, "_sd")]] - 1e-9,
                                          di$design[[paste0(k, "_se_expected")]] >= di$design[[paste0(k, "_sd")]] - 1e-9)
xs <- X[, "sp_htc"]; sd_mc <- sd(xs); sd_mcse <- sd((xs - mean(xs))^2) / sqrt(length(xs)) / (2 * sd_mc)
stopifnot(abs(sd_mc - sp$design[["ht_change_sd"]]) < 4 * sd_mcse)
# analytic exposure probabilities agree with the shares over the 1,000 redraws: the largest of about
# 4,500 standardized differences stays below 6
stopifnot(num1(ex$prob$max_z), ex$prob$max_z < 6)

# (c) switchback ------------------------------------------------------------------------------------
vs <- readRDS("vela_switchback.rds"); C <- vs$cells
for (k in c("naive", "washout", "lag", "ht")) stopifnot(ci_ok(sw$est[[k]]))
C2 <- C[C$period >= 2, ]
stopifnot(rel(t_sw, mean(C2$y_l1d1 - C2$y_l0d0)) < 1e-12, all(C$y_min == C[cbind(seq_len(nrow(C)), match(paste0("y_l", C$d_lag, "d", C$d), names(C)))]),
          all(C$d_lag[C$period == 1] == 0))
# carryover of exactly one period: Y depends on (d_{t-1}, d_t) only, and the carryover term is the
# same whatever the current assignment (additive), as the header of 06 states
stopifnot(max(abs((C$y_l1d1 - C$y_l0d1) - (C$y_l1d0 - C$y_l0d0))) < 1e-12, all(abs(C$y_l1d0 - C$y_l0d0 - vs$par$carryover) < 1e-12))
# the naive bias is large in Monte Carlo units and the naive interval almost never covers (by design the
# bias is about 1.2 x 9/19 = 0.57 minutes, 8 to 9 standard errors)
stopifnot(abs(mean(S[, "naive"]) - t_sw) > 5 * mcse(S[, "naive"]), mc_cov(S[, "naive"], S[, "naive_se"], t_sw) < 0.05)
# washout, lag regression and HT unbiased (3.5 mcse)
for (k in c("washout", "lag", "ht")) stopifnot(abs(mean(S[, k]) - t_sw) < 3.5 * mcse(S[, k]))
# the washout drops the first period after each switch: about 9/38 of the cells (band: 0.05 each side),
# and it costs precision (larger Monte Carlo SD than the biased regression on all cells)
stopifnot(sw$drop$share > 0.187, sw$drop$share < 0.287, sw$drop$n_dropped == sum(C2$d != C2$d_lag), sd(S[, "washout"]) > sd(S[, "naive"]))

cat("test_conclusions: OK\n")
