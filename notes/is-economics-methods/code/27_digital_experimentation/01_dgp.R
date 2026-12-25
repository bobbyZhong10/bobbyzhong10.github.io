# ------------------------------------------------------------------
# 01_dgp.R -- Lumen A/B platform DGP for chapter 27 (digital experiments).
#
# Setting: Lumen is a delivery marketplace running online controlled
# experiments (A/B tests). The flagship metric is 14-day revenue per
# user, Y. It is noisy: normal, with a mean of 5 currency units and an SD
# of 6 (the Lewis-Reiley problem: the signal you want is tiny next to
# user-level noise).
#
# Each user carries a PRE-experiment covariate X (their revenue in the
# 14 days before the test), strongly correlated with Y. This is the raw
# material for CUPED variance reduction.
#
# The feature under test lifts revenue by a true 2% (delta = 0.10 on a
# base of 5). Everything downstream (power/MDE, CUPED, peeking) is
# calibrated to these primitives. Writes lumen_params.rds.
# ------------------------------------------------------------------
set.seed(1414)

## ---- population primitives ---------------------------------------
mu0      <- 5.00     # mean control revenue per user
beta_v   <- 5.00     # loading on persistent user value v ~ N(0,1)
sd_idio  <- 3.317    # idiosyncratic SD so that Var(Y0) = 25 + 11 = 36
sd_Y0    <- sqrt(beta_v^2 + sd_idio^2)                 # = 6
delta    <- 0.10     # true additive treatment effect (2% of mu0)
rel_lift <- delta / mu0

# exact pre/post correlation (used by CUPED): X and Y0 share beta_v * v and
# have the same variance, so corr(X, Y0) = Cov(X, Y0) / Var(Y0)
rho_corr <- beta_v^2 / (beta_v^2 + sd_idio^2)          # = 0.6944

## a generator we reuse everywhere -----------------------------------
# returns data.frame with X (pre), Y0 (control potential), Y1 (treated
# potential). Treatment is a simple additive lift; X and Y0 are correlated
# through the persistent value v. Every draw is normal: no heavy tail.
gen_users <- function(n, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  mu0 <- 5.00; beta_v <- 5.00; sd_idio <- 3.317; delta <- 0.10
  v   <- rnorm(n)                                  # persistent user value
  X   <- mu0 + beta_v * v + rnorm(n, 0, sd_idio)   # pre-period revenue
  Y0  <- mu0 + beta_v * v + rnorm(n, 0, sd_idio)   # control potential
  Y1  <- Y0 + delta                                # treated potential
  data.frame(X = X, Y0 = Y0, Y1 = Y1)
}

## verify the moments on a large sample ------------------------------
chk <- gen_users(2e5, seed = 1)
emp_sd   <- sd(chk$Y0)
emp_rho  <- cor(chk$X, chk$Y0)
emp_mean <- mean(chk$Y0)

params <- list(mu0 = mu0, beta_v = beta_v, sd_idio = sd_idio,
               sd_Y0 = sd_Y0, delta = delta, rel_lift = rel_lift,
               rho_corr = rho_corr, gen = gen_users,
               emp_sd = emp_sd, emp_mean = emp_mean)
saveRDS(params, "lumen_params.rds")

cat(sprintf("Control revenue: mean %.3f, SD %.3f (target 5, 6)\n",
            emp_mean, emp_sd))
cat(sprintf("Pre/post correlation rho = %.4f exact, %.4f in the large sample (CUPED reduction 1-rho^2 = %.3f)\n",
            rho_corr, emp_rho, 1 - rho_corr^2))
cat(sprintf("True effect delta = %.2f  (relative lift %.1f%%)\n",
            delta, 100 * rel_lift))
