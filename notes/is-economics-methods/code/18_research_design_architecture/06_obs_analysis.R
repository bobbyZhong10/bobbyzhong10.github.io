# =====================================================================
# 18_research_design_architecture / 06_obs_analysis.R
# Analysis stage of block O. Order is the point: (1) read the plan design_plan.rds written by
# 05_obs_design.R and record its sha256; (2) check, before any outcome is opened, that the
# variables of the plan's two formulas are exactly the plan's covariates plus the treatment
# (plus the outcome in the outcome model); (3) rebuild the weights exactly as the plan says,
# from the design file; (4) only then read the outcomes file and merge it by merchant_id;
# (5) run the planned estimator and, for contrast, two comparisons outside the plan.
# Every choice comes from the plan (fix round 1): the weighting method (estimator$ps_method),
# the estimand (estimand$code), the treatment and outcome names (estimand$treatment,
# estimand$outcome), both formulas, the variance (estimator$vcov), the interval level
# (estimator$level) and the trimming rule. Nothing about the estimator is typed in here.
# Writes res_obs_analysis.rds:
#   $spec          the plan as read (identical to design_plan.rds)
#   $plan_sha256   sha256 of the design_plan.rds file that was read
#   $naive         list(est, se, lo, hi): difference in means on all merchants, HC2 se, Wald
#                  interval at the plan's level (a contrast outside the plan)
#   $planned       list(est, se, lo, hi): the planned weighted regression
#   $contrast_weighting_only  list(est, se, lo, hi): computed AFTER the planned estimate and
#                  outside the plan: the same weights, normalized within each group, and no
#                  regression (outcome on treatment only, same vcov), to show what the
#                  regression adjustment adds
#   $n_used        merchants in the analysis (after the planned trimming)
# Seeds: none (nothing random).  Run from this directory:  Rscript 06_obs_analysis.R
# =====================================================================
suppressPackageStartupMessages({ library(WeightIt); library(sandwich) })

plan_file <- "design_plan.rds"
spec <- readRDS(plan_file)                                # (1) the plan, fixed before outcomes
plan_sha256 <- digest::digest(file = plan_file, algo = "sha256")
est <- spec$estimator; trt <- spec$estimand$treatment; yname <- spec$estimand$outcome
f_ps <- as.formula(est$ps_model); f_out <- as.formula(est$outcome_model)

# (2) the formulas use exactly the planned variables
same <- function(a, b) setequal(a, b) && !anyDuplicated(a)
if (!same(all.vars(f_ps), c(trt, spec$covariates)))
  stop("06_obs_analysis.R: the propensity model's variables (", paste(all.vars(f_ps), collapse = ", "),
       ") are not the plan's treatment and covariates", call. = FALSE)
if (!same(all.vars(f_out), c(yname, trt, spec$covariates)))
  stop("06_obs_analysis.R: the outcome model's variables (", paste(all.vars(f_out), collapse = ", "),
       ") are not the plan's outcome, treatment and covariates", call. = FALSE)
stopifnot(is.numeric(est$level), length(est$level) == 1L, est$level > 0, est$level < 1)

des <- readRDS("aurora_obs_design.rds")                   # (3) weights as planned
wfit <- function(d) weightit(f_ps, data = d, method = est$ps_method, estimand = spec$estimand$code)
W0 <- wfit(des)
keep <- W0$ps >= spec$trimming[["lo"]] & W0$ps <= spec$trimming[["hi"]]
dk <- des[keep, ]
W <- if (all(keep)) W0 else wfit(dk)

outc <- readRDS("aurora_obs_outcomes.rds")                # (4) outcomes enter only now
stopifnot(!anyDuplicated(outc$merchant_id), all(des$merchant_id %in% outc$merchant_id))
des[[yname]] <- outc[[yname]][match(des$merchant_id, outc$merchant_id)]
dk[[yname]] <- outc[[yname]][match(dk$merchant_id, outc$merchant_id)]

z <- qnorm(1 - (1 - est$level) / 2)
wald <- function(e, se) list(est = unname(e), se = unname(se), lo = unname(e - z * se), hi = unname(e + z * se))

# (5) the planned estimator
f_plan <- lm_weightit(f_out, data = dk, weightit = W, vcov = est$vcov)
planned <- wald(coef(f_plan)[[trt]], sqrt(vcov(f_plan)[trt, trt]))

# contrasts outside the plan
f_naive <- lm(reformulate(trt, yname), data = des)
naive <- wald(coef(f_naive)[[trt]], sqrt(vcovHC(f_naive, type = "HC2")[trt, trt]))
# weighting only: the coefficient of the outcome on the treatment with the planned weights is
# the difference of the two groups' weighted means, each with weights normalized to sum to one
f_w <- lm_weightit(reformulate(trt, yname), data = dk, weightit = W, vcov = est$vcov)
wonly <- wald(coef(f_w)[[trt]], sqrt(vcov(f_w)[trt, trt]))
w <- W$weights; t1 <- dk[[trt]] == 1
stopifnot(abs(wonly$est - (sum(w[t1] * dk[[yname]][t1]) / sum(w[t1]) - sum(w[!t1] * dk[[yname]][!t1]) / sum(w[!t1]))) < 1e-6)

saveRDS(list(spec = spec, plan_sha256 = plan_sha256, naive = naive, planned = planned,
             contrast_weighting_only = wonly, n_used = nrow(dk)), "res_obs_analysis.rds")
cat(sprintf("planned %.1f USD (se %.1f) [%.1f, %.1f]  n = %d  (level %.2f)\n", planned$est, planned$se, planned$lo,
            planned$hi, nrow(dk), est$level))
cat(sprintf("outside the plan: naive %.1f (se %.1f) | weighting only %.1f (se %.1f)\n", naive$est, naive$se, wonly$est, wonly$se))
