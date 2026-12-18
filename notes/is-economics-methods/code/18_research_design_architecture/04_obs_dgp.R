# =====================================================================
# 18_research_design_architecture / 04_obs_dgp.R
# Block O, the observational arm of the Aurora case: account managers, not a coin, choose
# which of 5,000 pilot merchants join a hands-on onboarding programme for the recommendation
# tool. The DGP (OBS_PAR, sim_obs_arm()) is defined in this script and nowhere else. Writes
# three files and keeps them apart, so that the design stage can be run without the outcomes
# ever being on disk next to it:
#   aurora_obs_design.rds    data.frame: merchant_id, the five pre-treatment covariates the
#                            managers looked at, treated (0/1). No outcome, no potential outcome,
#                            no true propensity.
#   aurora_obs_outcomes.rds  data.frame: merchant_id, sales_post_usd (sales in the month after
#                            onboarding, USD). Read only by 06_obs_analysis.R, after the plan.
#   truth16.rds              list: $obs (att and ate from the individual potential outcomes of
#                            this draw, n, n_treated, par = OBS_PAR). 07_lord_magnitude.R adds
#                            $lord and $magnitude (their parameters live in 07, fix round 1).
# Seed: set.seed(161101) for block O (new; the chapter's inherited seed is 1010).
# Run from this directory:  Rscript 04_obs_dgp.R
# =====================================================================

## ---- block O: the observational arm -------------------------------------------------------
# Aurora's pilot merchants. Instead of the randomized early access of 01_dgp.R, account managers
# choose which merchants join a hands-on onboarding programme for the recommendation tool. They
# pick merchants who already sell more, are growing, are rated well and already buy ads, and
# who are newer to the platform. Everything they look at is recorded before the programme
# starts, so selection is on observables by construction (what the design stage can balance).
# Outcome: sales in the month after onboarding, USD. The effect is heterogeneous and larger for
# the merchants the managers prefer, so the effect on the treated (ATT) exceeds the average.
OBS_PAR <- list(
  N = 5000L,
  sales_median = 20000, sales_logsd = 0.35,        # monthly sales before, lognormal (USD)
  growth_mean = 2, growth_sd = 4,                  # three-month sales growth before, percent
  tenure_median = 24, tenure_logsd = 0.5,          # months on the platform, lognormal
  rating_mean = 4.2, rating_sd = 0.2,              # store rating, stars
  p_ads = 0.35,                                    # bought platform ads before
  # selection: logit P(D = 1) = a + b' (standardized drivers); the PS model with log sales,
  # growth, log tenure, rating and ads is correctly specified
  sel = c(a = -0.3, sales = 0.50, growth = 0.35, tenure = -0.15, rating = 0.20, ads = 0.30),
  # untreated outcome, USD
  y0 = c(const = 3000, sales = 0.9, growth = 150, tenure = 25, ads = 600, rating = 4000, sd = 2500),
  # individual effect of the programme, USD: 1000 + 0.04 (sales - 20000) + 50 growth + noise
  tau = c(const = 1000, sales = 0.04, growth = 50, sd = 400)
)

sim_obs_arm <- function(N = OBS_PAR$N, par = OBS_PAR) {
  z_sales <- rnorm(N); z_growth <- rnorm(N); z_tenure <- rnorm(N); z_rating <- rnorm(N)
  has_ads <- rbinom(N, 1, par$p_ads)
  sales_pre_usd <- exp(log(par$sales_median) + par$sales_logsd * z_sales)
  growth_pre <- par$growth_mean + par$growth_sd * z_growth
  tenure_months <- exp(log(par$tenure_median) + par$tenure_logsd * z_tenure)
  rating <- par$rating_mean + par$rating_sd * z_rating
  s <- par$sel
  index <- s[["a"]] + s[["sales"]] * z_sales + s[["growth"]] * z_growth + s[["tenure"]] * z_tenure +
    s[["rating"]] * z_rating + s[["ads"]] * (has_ads - par$p_ads)
  ps_true <- plogis(index)
  treated <- rbinom(N, 1, ps_true)
  b <- par$y0
  y0 <- b[["const"]] + b[["sales"]] * sales_pre_usd + b[["growth"]] * growth_pre + b[["tenure"]] * tenure_months +
    b[["ads"]] * has_ads + b[["rating"]] * (rating - par$rating_mean) + rnorm(N, sd = b[["sd"]])
  g <- par$tau
  tau <- g[["const"]] + g[["sales"]] * (sales_pre_usd - par$sales_median) + g[["growth"]] * growth_pre +
    rnorm(N, sd = g[["sd"]])
  y1 <- y0 + tau
  data.frame(merchant_id = sprintf("M%05d", seq_len(N)), sales_pre_usd, growth_pre, tenure_months, rating,
             has_ads, treated, ps_true, y0, y1, sales_post_usd = ifelse(treated == 1, y1, y0))
}

## ---- draw and split -------------------------------------------------------------------
set.seed(161101)   # block O
O <- sim_obs_arm()

covs <- c("sales_pre_usd", "growth_pre", "tenure_months", "rating", "has_ads")
design <- O[, c("merchant_id", covs, "treated")]
outcomes <- O[, c("merchant_id", "sales_post_usd")]
stopifnot(!any(c("y0", "y1", "ps_true", "sales_post_usd") %in% names(design)))

truth <- list(obs = list(att = mean(O$y1[O$treated == 1] - O$y0[O$treated == 1]), ate = mean(O$y1 - O$y0),
                         n = nrow(O), n_treated = sum(O$treated), par = OBS_PAR))

saveRDS(design, "aurora_obs_design.rds")
saveRDS(outcomes, "aurora_obs_outcomes.rds")
saveRDS(truth, "truth16.rds")

cat(sprintf("block O: N = %d | treated %d (share %.3f) | true ATT %.1f USD | true ATE %.1f USD\n",
            nrow(O), sum(O$treated), mean(O$treated), truth$obs$att, truth$obs$ate))
