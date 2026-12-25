# tests/test_int_fns.R
# Unit tests for the hand-coded helpers in int_fns.R. Run from the code directory:
#   Rscript tests/test_int_fns.R
# Part 1 checks ht_exposure and design_effect on toys worked by hand. Part 2 checks the
# exposure probabilities, the HT estimator and its conservative variance against exact enumeration of every assignment of small designs,
# and the regression and switchback helpers against independent computations.
# Seeds: 263901 (redraw r sets 263901 + r) and 263902, for test-only toys. They overlap the redraw
# seeds of 05_exposure_ht.R (263101 to 264100); the toys are different designs, so nothing depends
# on it.
source("int_fns.R")

## ---- Part 1: toys worked by hand --------------------------------------------------
# two units on a toy: ht_exposure equals the hand computation. pij = NULL: the two units' exposures
# are independent, so the conservative variance has only the own-unit part
# (1/n^2) sum_i [1{E_i = e1} y_i^2 / pi_i(e1)^2 + 1{E_i = e0} y_i^2 / pi_i(e0)^2]
pi2 <- matrix(c(0.4, 0.3, 0.5, 0.5), 2, 2, dimnames = list(NULL, c("d1g0", "d0g0")))
h2 <- ht_exposure(c(10, 4), c("d1g0", "d0g0"), pi2, "d1g0", "d0g0")
stopifnot(abs(h2$est - (10 / 0.4 - 4 / 0.5) / 2) < 1e-12, abs(h2$est - 8.5) < 1e-12)
stopifnot(abs(h2$se_cons - sqrt((10^2 / 0.4^2 + 4^2 / 0.5^2) / 4)) < 1e-12)
for (icc in c(0, 0.066, 0.5, 1)) stopifnot(design_effect(1, icc) == 1)

## ---- Part 2: exact enumeration -------------------------------------------------------
num1 <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v)
# design effect: the formula, and the ICC of the order-subsidy experiment (0.12^2 / (0.12^2 + 0.45^2), 80 orders per cell)
icc_l <- 0.12^2 / (0.12^2 + 0.45^2)
stopifnot(abs(design_effect(80, icc_l) - (1 + 79 * icc_l)) < 1e-12, design_effect(40, 0) == 1,
          inherits(try(design_effect(0.5, 0.1), silent = TRUE), "try-error"))

# exposure_map
stopifnot(identical(as.character(exposure_map(c(1, 0, 0, 1, 0, 0), c(1, 1, 1, 2, 3, 3), "any")),
                    c("d1g0", "d0g1", "d0g1", "d1g0", "d0g0", "d0g0")),
          identical(levels(exposure_map(c(0, 0), c(1, 1), "any")), c("d1g1", "d1g0", "d0g1", "d0g0")),
          identical(as.character(exposure_map(c(1, 1, 0, 0), c(1, 1, 1, 2), "any")), c("d1g1", "d1g1", "d0g1", "d0g0")),
          identical(as.character(exposure_map(c(1, 0, 0, 0), c(1, 1, 2, 2), "saturation")), c("d1s0.5", "d0s0.5", "d0s0", "d0s0")),
          inherits(try(exposure_map(c(1, 2), c(1, 1)), silent = TRUE), "try-error"))

# A Bernoulli design on groups of sizes 3, 2 and 1 (p = 0.4): enumerate all 2^6 assignments
mk <- c(1, 1, 1, 2, 2, 3); p <- 0.4; N <- length(mk)
des <- list(type = "bernoulli", p = p, market = mk)
A <- as.matrix(expand.grid(rep(list(0:1), N))); w <- p^rowSums(A) * (1 - p)^(N - rowSums(A))
stopifnot(abs(sum(w) - 1) < 1e-12)
E <- t(apply(A, 1, function(d) as.character(exposure_map(d, mk, "any"))))
lv <- c("d1g1", "d1g0", "d0g1", "d0g0")
pi_enum <- sapply(lv, function(l) colSums(w * (E == l)))
pi_an <- exposure_prob(des, "any")
stopifnot(identical(colnames(pi_an), lv), max(abs(pi_an - pi_enum)) < 1e-12, all(abs(rowSums(pi_an) - 1) < 1e-12),
          pi_an[6, "d0g1"] == 0, pi_an[6, "d1g1"] == 0)          # the unit alone in its group can never be exposed

# potential outcomes of the toy, one per unit and exposure condition (the mapping is correct by construction)
b <- c(5, 7, 3, 6, 2, 4)
Y <- cbind(d1g1 = b * 1.5 * 0.7 + c(0.3, -0.2, 0.1, 0, 0.4, -0.1), d1g0 = b * 1.5, d0g1 = b * 0.7 - c(0.1, 0.2, 0, 0.3, 0.1, 0), d0g0 = b)
check_contrast <- function(e1, e0, units) {
  sub <- list(type = "bernoulli", p = p, market = mk[units])
  pij <- exposure_pairs(sub, "any", e1, e0)
  pin <- pi_an[units, , drop = FALSE]
  # joint probabilities against enumeration
  for (k in seq_len(nrow(pij))) {
    i <- units[pij$i[k]]; j <- units[pij$j[k]]
    jt <- c(p11 = sum(w * (E[, i] == e1 & E[, j] == e1)), p10 = sum(w * (E[, i] == e1 & E[, j] == e0)),
            p01 = sum(w * (E[, i] == e0 & E[, j] == e1)), p00 = sum(w * (E[, i] == e0 & E[, j] == e0)))
    stopifnot(max(abs(unlist(pij[k, c("p11", "p10", "p01", "p00")]) - jt)) < 1e-12)
  }
  ests <- vars <- numeric(nrow(A))
  for (a in seq_len(nrow(A))) {
    e <- E[a, units]; y <- Y[cbind(units, match(e, lv))]
    h <- ht_exposure(y, e, pin, e1, e0, pij)
    ests[a] <- h$est; vars[a] <- h$var_cons
  }
  truth <- mean(Y[units, e1] - Y[units, e0])
  ev <- sum(w * ests); vv <- sum(w * (ests - ev)^2); evc <- sum(w * vars)
  dv <- ht_design_var(Y[units, e1], Y[units, e0], pin[, e1], pin[, e0], pij)
  stopifnot(abs(ev - truth) < 1e-10,                       # HT unbiased over the design
            abs(dv$var - vv) < 1e-10,                      # exact design variance from the potential outcomes
            abs(dv$var_cons_expected - evc) < 1e-10,       # exact expectation of the conservative estimator
            evc >= vv - 1e-12)                             # conservative
  c(truth = truth, var = vv, evc = evc)
}
r_sp <- check_contrast("d0g1", "d0g0", 1:5)                # spillover on untreated units; unit 6 excluded (zero probability)
r_di <- check_contrast("d1g0", "d0g0", 1:6)                # direct effect without exposure; all units
stopifnot(r_sp[["evc"]] > r_sp[["var"]], r_di[["evc"]] > r_di[["var"]])
# positivity is enforced
stopifnot(inherits(try(ht_exposure(1:6 + 0, E[1, ], pi_an, "d0g1", "d0g0"), silent = TRUE), "try-error"))

# redrawing the assignment estimates the same probabilities (seed 263901, R = 4000)
pi_rd <- exposure_prob(des, "any", R = 4000, seed = 263901)
stopifnot(identical(colnames(pi_rd), lv), all(abs(pi_rd - pi_an) <= 5 * sqrt(pi_an * (1 - pi_an) / 4000) + 1e-12))

# two-stage design: markets of 2 units, one market at saturation 0.5 and one at 0 (4 equally likely assignments)
des2 <- list(type = "two_stage", market = c(1, 1, 2, 2), sat = c(0.5, 0), n_markets = c(1, 1))
A2 <- rbind(c(1, 0, 0, 0), c(0, 1, 0, 0), c(0, 0, 1, 0), c(0, 0, 0, 1))
E2 <- t(apply(A2, 1, function(d) as.character(exposure_map(d, des2$market, "saturation"))))
pi2_an <- exposure_prob(des2, "saturation")
pi2_en <- sapply(colnames(pi2_an), function(l) colMeans(E2 == l))
stopifnot(identical(colnames(pi2_an), c("d1s0.5", "d0s0.5", "d0s0")), max(abs(pi2_an - pi2_en)) < 1e-12)
set.seed(263902); dd <- draw_assignment(des2)
stopifnot(sum(dd) == 1, length(dd) == 4)

# switchback: regular design with blocks of 2 (and a last block of 1), one-period carryover, period 0 control.
# Enumerate the 2^3 coin outcomes of each of 2 markets (64 schedules): the HT estimator of
# Bojinov et al. (2023, eq. 4) with p = 1 is unbiased for the average of Y_t(1,1) - Y_t(0,0), t = 2..5
stopifnot(identical(sw_pi_same(2:6, 2), c(0.5, 0.25, 0.5, 0.25, 0.5)), inherits(try(sw_pi_same(1, 2), silent = TRUE), "try-error"))
Tn <- 5; blk <- c(1, 1, 2, 2, 3)
po <- array(c(10, 11, 9, 12, 8, 13, 7, 14,  6, 7, 5, 9, 4, 8, 6, 10), dim = c(2, 4, 2))   # [market, t - 1, (0,0) or (1,1)]
po_mixed <- 3                                                                             # outcome after a switch (any value)
coins <- as.matrix(expand.grid(rep(list(0:1), 6)))
est_sw <- apply(coins, 1, function(cn) {
  Dm <- rbind(cn[1:3][blk], cn[4:6][blk]); Dl <- cbind(0, Dm[, -Tn])
  y <- d <- dl <- mkt <- tt <- c()
  for (m in 1:2) for (t in 2:Tn) {
    s <- if (Dm[m, t] == 1 && Dl[m, t] == 1) po[m, t - 1, 2] else if (Dm[m, t] == 0 && Dl[m, t] == 0) po[m, t - 1, 1] else po_mixed
    y <- c(y, s); d <- c(d, Dm[m, t]); dl <- c(dl, Dl[m, t]); mkt <- c(mkt, m); tt <- c(tt, t)
  }
  # the design here has blocks {1,2}, {3,4}, {5}: period 5 starts a block, as sw_pi_same(5, 2) says
  ht_switchback(y, d, dl, sw_pi_same(tt, 2), mkt)$est
})
stopifnot(abs(mean(est_sw) - mean(po[, , 2] - po[, , 1])) < 1e-12)
S <- draw_schedule(3, 6, 2)
stopifnot(all(dim(S) == c(3, 6)), all(S[, 1] == S[, 2]), all(S[, 3] == S[, 4]), all(S[, 5] == S[, 6]))

# fe_switchback against lm and sandwich::vcovCL(type = "HC1") (CR1), and the lag version
set.seed(263902)
dat <- data.frame(market = rep(1:12, each = 6), period = rep(1:6, 12))
dat$d <- rbinom(72, 1, 0.5); dat$lag <- rbinom(72, 1, 0.5); dat$y <- rnorm(72) + 0.5 * dat$d + 0.2 * dat$lag + dat$market / 10
f1 <- fe_switchback(dat$y, dat$d, dat$market, dat$period)
fit1 <- lm(y ~ d + factor(market) + factor(period), dat)
v1 <- sandwich::vcovCL(fit1, cluster = ~market, type = "HC1")
stopifnot(abs(f1$est - coef(fit1)[["d"]]) < 1e-10, abs(f1$se - sqrt(v1["d", "d"])) < 1e-10,
          abs(f1$hi - f1$lo - 2 * qnorm(0.975) * f1$se) < 1e-10)
f2 <- fe_switchback(dat$y, dat$d, dat$market, dat$period, lag = dat$lag)
fit2 <- lm(y ~ d + lag + factor(market) + factor(period), dat)
v2 <- sandwich::vcovCL(fit2, cluster = ~market, type = "HC1")
stopifnot(abs(f2$est - sum(coef(fit2)[c("d", "lag")])) < 1e-10,
          abs(f2$se - sqrt(v2["d", "d"] + v2["lag", "lag"] + 2 * v2["d", "lag"])) < 1e-10)

# icc_anova against the one-way ANOVA formula on balanced clusters
yi <- c(1, 2, 3, 4, 10, 11, 5, 9); cl <- rep(1:4, each = 2)
av <- anova(lm(yi ~ factor(cl))); msb <- av[1, "Mean Sq"]; msw <- av[2, "Mean Sq"]
stopifnot(abs(icc_anova(yi, cl) - (msb - msw) / (msb + (2 - 1) * msw)) < 1e-12)

# Monte Carlo summaries
stopifnot(abs(mc_mean(c(1, 2, 3))[["mcse"]] - 1 / sqrt(3)) < 1e-12, mc_cover(c(TRUE, FALSE, TRUE, TRUE))[["rate"]] == 0.75,
          num1(mc_sd(rnorm(50))[["mcse"]]))

cat("test_int_fns: OK\n")
