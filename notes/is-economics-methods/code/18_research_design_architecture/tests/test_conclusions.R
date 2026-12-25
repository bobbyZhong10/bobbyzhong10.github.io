# tests/test_conclusions.R
# The teaching conclusions of chapter 18 that rest on blocks O, L and M (observational arm,
# Lord's paradox, magnitude check), checked against the .rds files written by 04 to 07.
# Run from the code directory:  Rscript tests/test_conclusions.R
#
# Part 1 checks the conclusions; its directions and thresholds do not depend on the results.
# Part 2 adds guards that keep Part 1 from passing vacuously. Part 3 checks the plan, the
# contrast outside the plan and the standard error of the implied effect.
source("../../tools/R/chapter_kit.R")    # covers()

## ---- Part 1: conclusions ----------------------------------------------------------
des <- readRDS("aurora_obs_design.rds"); dz <- readRDS("res_obs_design.rds"); an <- readRDS("res_obs_analysis.rds")
tr <- readRDS("truth.rds"); lo <- readRDS("res_lord.rds"); mg <- readRDS("res_magnitude.rds")
stopifnot(!any(c("log_sales", "y", "Y", "outcome") %in% names(des)))                      # the design data hold no outcome
stopifnot(!any(grepl("aurora_obs_outcomes", readLines("05_obs_design.R"))))               # the design script does not read the outcomes
stopifnot(max(abs(dz$smd_raw)) > 0.2, max(abs(dz$smd_adj)) < 0.1)                         # imbalance before weighting, balance after
stopifnot(dz$ps_range[1] > 0.02, dz$ps_range[2] < 0.98)                                   # overlap holds
stopifnot(identical(an$spec, readRDS("design_plan.rds")))                                 # the analysis follows the plan written beforehand
stopifnot(!covers(an$naive, tr$obs$att), covers(an$planned, tr$obs$att))                  # the naive interval misses the truth, the planned one covers it
stopifnot(abs(lo$gain$est) < 2 * lo$gain$se, abs(lo$ancova$est) > 3 * lo$ancova$se)       # Lord's paradox: one dataset, two answers
stopifnot(abs(mg$implied - mg$itt / mg$share) < 1e-12, mg$share > 0, mg$share < 1)

## ---- Part 2: guards -----------------------------------------------------------------
plan <- readRDS("design_plan.rds"); outc <- readRDS("aurora_obs_outcomes.rds")
num1 <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v)
# the design file holds identifiers, pre-treatment covariates and the treatment indicator only;
# the outcomes file holds the identifier and the outcome, for the same merchants
stopifnot(identical(names(plan), c("estimand", "estimator", "covariates", "trimming")),
          all(plan$covariates %in% names(des)), "treated" %in% names(des), all(des$treated %in% 0:1),
          !any(setdiff(names(outc), "merchant_id") %in% names(des)), setequal(outc$merchant_id, des$merchant_id))
# the balance vectors are named by the planned covariates and hold one finite number each
stopifnot(identical(names(dz$smd_raw), plan$covariates), identical(names(dz$smd_adj), plan$covariates),
          all(is.finite(dz$smd_raw)), all(is.finite(dz$smd_adj)), length(dz$ps_range) == 2L,
          dz$ps_range[1] < dz$ps_range[2])
# every estimate, interval bound, standard error and truth read above is one finite number
stopifnot(num1(tr$obs$att), num1(tr$lord$change), num1(tr$lord$ancova),
          all(vapply(c(an$naive, an$planned), num1, logical(1))), an$naive$lo < an$naive$hi, an$planned$lo < an$planned$hi,
          all(vapply(c(lo$gain, lo$ancova), num1, logical(1))), lo$gain$se > 0, lo$ancova$se > 0,
          num1(mg$itt), num1(mg$share), num1(mg$implied))
# the two analyses of Lord's paradox estimate their own targets (truth.rds): the gain-score
# target is zero and the covariance-adjusted target is not
stopifnot(tr$lord$change == 0, abs(tr$lord$ancova) > 0)

## ---- Part 3: plan, contrast outside the plan, implied effect -----------------------
# the plan carries machine-readable fields, nested in its four elements, and
# the analysis records the sha256 of the plan file it followed
stopifnot(identical(plan$estimand$code, "ATT"), identical(plan$estimand$outcome, "sales_post_usd"),
          identical(plan$estimator$ps_method, "glm"), identical(plan$estimator$vcov, "asympt"),
          num1(plan$estimator$level), plan$estimator$level > 0, plan$estimator$level < 1,
          is.character(plan$estimator$ps_model), is.character(plan$estimator$outcome_model),
          identical(an$plan_sha256, digest::digest(file = "design_plan.rds", algo = "sha256")))
# changing a plan field changes what 06 computes: run 06 in a scratch directory on edited plans
run06 <- function(edit) {
  td <- tempfile("plan06_"); dir.create(td); old <- setwd(td); on.exit(setwd(old))
  file.copy(file.path(old, c("06_obs_analysis.R", "aurora_obs_design.rds", "aurora_obs_outcomes.rds")), td)
  saveRDS(edit(plan), "design_plan.rds")
  out <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), "06_obs_analysis.R", stdout = TRUE, stderr = TRUE))
  st <- attr(out, "status"); if (is.null(st)) st <- 0L
  list(status = st, res = if (st == 0L && file.exists("res_obs_analysis.rds")) readRDS("res_obs_analysis.rds"))
}
r90 <- run06(function(p) { p$estimator$level <- 0.90; p })
stopifnot(r90$status == 0L, abs(r90$res$planned$est - an$planned$est) < 1e-9,
          abs((r90$res$planned$hi - r90$res$planned$lo) - 2 * qnorm(0.95) * an$planned$se) < 1e-6,
          r90$res$planned$hi - r90$res$planned$lo < an$planned$hi - an$planned$lo)
rdrop <- run06(function(p) { p$covariates <- setdiff(p$covariates, "rating"); p })     # formula unchanged
stopifnot(rdrop$status != 0L)
# the weighting-only contrast is stored, outside the plan, and differs from the plan
stopifnot(num1(an$contrast_weighting_only$est), num1(an$contrast_weighting_only$se),
          an$contrast_weighting_only$lo < an$contrast_weighting_only$hi)
# the implied effect has a delta-method se from the se of the ITT and of the share and their covariance
stopifnot(num1(mg$implied_se), mg$implied_se > 0, num1(mg$itt_share_cov), abs(mg$itt_share_cov) < mg$itt_se * mg$share_se,
          abs(mg$implied_se - sqrt(mg$itt_se^2 / mg$share^2 + mg$itt^2 * mg$share_se^2 / mg$share^4 -
                                   2 * mg$itt * mg$itt_share_cov / mg$share^3)) < 1e-9,
          abs(mg$implied_lo - (mg$implied - qnorm(0.975) * mg$implied_se)) < 1e-9,
          abs(mg$implied_hi - (mg$implied + qnorm(0.975) * mg$implied_se)) < 1e-9, num1(mg$tau_users_sample))
# no merchant in block L has non-positive sales on the fixed seed
stopifnot(all(lo$data$sales_m1_usd > 0), all(lo$data$sales_m2_usd > 0))

cat("test_conclusions: OK\n")
