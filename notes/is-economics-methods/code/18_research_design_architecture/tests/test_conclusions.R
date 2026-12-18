# tests/test_conclusions.R
# The teaching conclusions of chapter 18 that rest on the new blocks (observational arm,
# Lord's paradox, magnitude check), checked against the .rds files written by 04 to 07.
# Run from the code directory:  Rscript tests/test_conclusions.R
#
# Part 1 is the Task 11 brief's test, code verbatim (its comments translated to English
# would change nothing; they are kept as written). Part 2 adds guards that keep Part 1 from
# passing vacuously. Directions and thresholds of Part 1 never change with the results.
source("../../tools/R/chapter_kit.R")    # covers()

## ---- Part 1: the brief ------------------------------------------------------------
des <- readRDS("aurora_obs_design.rds"); dz <- readRDS("res_obs_design.rds"); an <- readRDS("res_obs_analysis.rds")
tr <- readRDS("truth16.rds"); lo <- readRDS("res_lord.rds"); mg <- readRDS("res_magnitude.rds")
stopifnot(!any(c("log_sales", "y", "Y", "outcome") %in% names(des)))                      # 设计阶段的数据没有结果
stopifnot(!any(grepl("aurora_obs_outcomes", readLines("05_obs_design.R"))))               # 设计脚本不读结果
stopifnot(max(abs(dz$smd_raw)) > 0.2, max(abs(dz$smd_adj)) < 0.1)                         # 不平衡看得见，调整后平衡
stopifnot(dz$ps_range[1] > 0.02, dz$ps_range[2] < 0.98)                                   # overlap 保住
stopifnot(identical(an$spec, readRDS("design_plan.rds")))                                 # 分析照事先写定的方案
stopifnot(!covers(an$naive, tr$obs$att), covers(an$planned, tr$obs$att))                  # 朴素比较不覆盖真值，方案内估计覆盖
stopifnot(abs(lo$gain$est) < 2 * lo$gain$se, abs(lo$ancova$est) > 3 * lo$ancova$se)       # Lord's paradox：同一份数据两个答案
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
# the two analyses of Lord's paradox estimate their own targets (truth16.rds): the gain-score
# target is zero and the covariance-adjusted target is not
stopifnot(tr$lord$change == 0, abs(tr$lord$ancova) > 0)

## ---- Part 3: fix round 1 ------------------------------------------------------------
# (finding 1) the plan carries machine-readable fields, nested in the brief's four elements, and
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
# (finding 5) the weighting-only contrast is stored, outside the plan, and differs from the plan
stopifnot(num1(an$contrast_weighting_only$est), num1(an$contrast_weighting_only$se),
          an$contrast_weighting_only$lo < an$contrast_weighting_only$hi)
# (finding 2) the implied effect has a delta-method se from the se of the ITT and of the share
stopifnot(num1(mg$implied_se), mg$implied_se > 0,
          abs(mg$implied_se - sqrt(mg$itt_se^2 / mg$share^2 + mg$itt^2 * mg$share_se^2 / mg$share^4)) < 1e-9,
          abs(mg$implied_lo - (mg$implied - qnorm(0.975) * mg$implied_se)) < 1e-9,
          abs(mg$implied_hi - (mg$implied + qnorm(0.975) * mg$implied_se)) < 1e-9, num1(mg$tau_users_sample))
# (finding 3) no merchant in block L has non-positive sales on the fixed seed
stopifnot(all(lo$data$sales_m1_usd > 0), all(lo$data$sales_m2_usd > 0))

cat("test_conclusions: OK\n")
