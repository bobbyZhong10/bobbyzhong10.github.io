# =====================================================================
# 18_research_design_architecture / 05_obs_design.R
# Design stage of block O. Reads ONLY aurora_obs_design.rds (identifiers, pre-treatment
# covariates, treatment); the outcome file is neither read nor named here. Steps:
#   1. fix the estimand (ATT: the effect of the programme on the merchants the managers chose)
#      and the covariates (what the managers saw before choosing);
#   2. estimate the propensity score with a logit (WeightIt::weightit, method "glm", estimand
#      "ATT": treated weight 1, control weight ps / (1 - ps)) and check overlap;
#   3. trim units with an estimated score outside [0.02, 0.98] (fixed before looking: none is
#      expected; if any were, the score is re-estimated on the rest);
#   4. check balance with smd() of design_fns.R (unweighted pooled SD as denominator, held
#      fixed after weighting), cross-checked against cobalt::bal.tab(s.d.denom = "pooled");
#   5. write the analysis plan, which 06_obs_analysis.R must follow.
# Writes:
#   design_plan.rds      list(estimand, estimator, covariates, trimming), the brief's four
#                        elements. The machine-readable fields that 06 uses for every call are
#                        nested inside them (fix round 1):
#                          estimand$code (WeightIt estimand), $outcome, $treatment
#                          estimator$ps_method, $ps_model, $outcome_model, $vcov, $level
#                          covariates (character), trimming c(lo, hi)
#                        estimand$description and estimator$description are prose only.
#   res_obs_design.rds   $smd_raw, $smd_adj (named by covariate), $ps_range (estimated scores of
#                        the full sample, before trimming), $n, $n_treated, $n_trimmed,
#                        $ess_control, $ess_treated, $mean_raw (covariate means by group),
#                        $cobalt_max_gap
# Seeds: none (nothing random).  Run from this directory:  Rscript 05_obs_design.R
# =====================================================================
source("design_fns.R")
suppressPackageStartupMessages({ library(WeightIt); library(cobalt) })

des <- readRDS("aurora_obs_design.rds")

covs <- c("sales_pre_usd", "growth_pre", "tenure_months", "rating", "has_ads")
plan <- list(
  estimand = list(
    code = "ATT", outcome = "sales_post_usd", treatment = "treated",
    description = "ATT: mean over the merchants the account managers chose of sales_post_usd(1) - sales_post_usd(0), USD"),
  estimator = list(
    ps_method = "glm",
    ps_model = "treated ~ log(sales_pre_usd) + growth_pre + log(tenure_months) + rating + has_ads",
    outcome_model = "sales_post_usd ~ treated + sales_pre_usd + growth_pre + tenure_months + rating + has_ads",
    vcov = "asympt",
    level = 0.95,
    description = c(
      weights = "WeightIt::weightit(method = ps_method, estimand = estimand$code): for ATT, treated 1, control ps / (1 - ps)",
      fit = "WeightIt::lm_weightit(outcome_model) with those weights; the estimate is the coefficient on the treatment",
      se = "vcov = 'asympt': M-estimation, which accounts for estimating the propensity score",
      interval = "Wald: estimate +/- qnorm(1 - (1 - level) / 2) * se")),
  covariates = covs,
  trimming = c(lo = 0.02, hi = 0.98)
)

fit_w <- function(d) weightit(as.formula(plan$estimator$ps_model), data = d, method = plan$estimator$ps_method,
                              estimand = plan$estimand$code)
W0 <- fit_w(des)
ps_range <- range(W0$ps)
keep <- W0$ps >= plan$trimming[["lo"]] & W0$ps <= plan$trimming[["hi"]]
dk <- des[keep, ]
W <- if (all(keep)) W0 else fit_w(dk)

smd_raw <- vapply(covs, function(v) smd(des[[v]], des$treated), numeric(1))
smd_adj <- vapply(covs, function(v) smd(dk[[v]], dk$treated, W$weights), numeric(1))

# cross-check with cobalt: same denominator (pooled, unweighted). cobalt's variance of a binary
# covariate is p(1 - p) without the n - 1 correction, so has_ads agrees only to a few 1e-6
# (the check allows 1e-3).
bt <- bal.tab(W, data = dk, s.d.denom = "pooled", binary = "std", un = TRUE, disp.v.ratio = FALSE)$Balance
cb <- bt[covs, "Diff.Adj"]
gap <- abs(cb - smd_adj)
stopifnot(all(gap[covs != "has_ads"] < 1e-8), gap[covs == "has_ads"] < 1e-3)

ess <- function(w) sum(w)^2 / sum(w^2)
res <- list(
  smd_raw = smd_raw, smd_adj = smd_adj, ps_range = ps_range,
  n = nrow(des), n_treated = sum(des$treated), n_trimmed = sum(!keep),
  ess_control = ess(W$weights[dk$treated == 0]), ess_treated = ess(W$weights[dk$treated == 1]),
  mean_raw = rbind(treated = colMeans(des[des$treated == 1, covs]), control = colMeans(des[des$treated == 0, covs])),
  ps = W0$ps, treated = des$treated,
  cobalt_max_gap = max(gap)
)
saveRDS(plan, "design_plan.rds")
saveRDS(res, "res_obs_design.rds")

cat(sprintf("design stage: N %d, treated %d, trimmed %d | ps range [%.4f, %.4f] | control ESS %.0f\n",
            res$n, res$n_treated, res$n_trimmed, ps_range[1], ps_range[2], res$ess_control))
print(round(rbind(smd_raw = smd_raw, smd_adj = smd_adj), 4))
