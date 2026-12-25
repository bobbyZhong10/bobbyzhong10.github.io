# tests/test_added.R
# The conclusions of Section 6.6 of chapter 27, checked against the result files written by 07_rerand.R
# (res_rerand.rds), 08_strat_adjust.R (res_strat_adjust.rds), 09_noncompliance.R (res_noncompliance.rds) and
# 10_ri_strat.R (res_ri_strat.rds). Every threshold below and the Monte Carlo sizes were fixed before the first
# registered run:
#   tol_lc = 0.01  bound on |var(Lin) - var(CUPED)| / var(unadjusted); the gap expected at n = 4,000 is of order 1/n,
#                  about 2.5e-4
#   r_min = 0.5    floor for the size of the across-strata permutation test on the placebo outcome; the design puts
#                  this rejection rate at about 0.99
#   b_min = 5      the per-protocol and as-treated means exceed the true complier effect by at least 5 mcse
#   3 mcse         simulation against theory or nominal level; 5 mcse for Monte Carlo means against analytic limits
# Run from the code directory:  Rscript tests/test_added.R
source("../../tools/R/chapter_kit.R"); source("added_fns.R")
r <- readRDS("res_rerand.rds"); sa <- readRDS("res_strat_adjust.rds"); s <- sa$strat; a <- sa$adjust
n <- readRDS("res_noncompliance.rds"); i <- readRDS("res_ri_strat.rds")
tol_lc <- 0.01; r_min <- 0.5; b_min <- 5
k <- r$params$k; aa <- r$params$a

## ==== main conclusions ===================================================================================================
# rerandomization (Morgan and Rubin 2012, Theorems 3.1 and 3.2): equal groups, additive effect, normal covariate means
stopifnot(abs(r$var_ratio_x - v_a(k, aa)) < 3 * r$var_ratio_x_mcse)
stopifnot(abs(r$var_ratio_y - (1 - (1 - v_a(k, aa)) * r$R2)) < 3 * r$var_ratio_y_mcse)
# stratified randomization against complete randomization
stopifnot(s$var_strat < s$var_cr - 3 * s$var_diff_mcse)
# Lin's interacted estimator is not worse than no adjustment; with one pre-period covariate it is close to CUPED
stopifnot(a$var_lin <= a$var_unadj + 3 * a$var_diff_mcse, abs(a$var_lin - a$var_cuped) / a$var_unadj < tol_lc)
# non-compliance: ITT / first stage is the 2SLS estimate; the Wald interval covers the true complier effect
stopifnot(abs(n$itt$est / n$fs$est - n$tsls$est) < 1e-10, covers(n$cace, n$truth))
# randomization inference within strata keeps its size on a placebo outcome (seeds 253300 + r, r = 1..200)
stopifnot(i$size$R == 200L, i$size$within_rate <= 0.05 + 2 * i$size$within_mcse)

## ==== block 07: rerandomization ===================================================================================
p <- r$params
stopifnot(p$n == 2L * p$n1, p$R == 2000L, p$B == 2000L, abs(p$a - qchisq(p$pa, k)) < 1e-12, abs(r$va - v_a(k, aa)) < 1e-15)
stopifnot(abs(r$acc_rate - p$pa) < 3 * r$acc_rate_mcse)                       # M ~ chi2_k under complete randomization
stopifnot(abs(r$cr_check$var_ratio_x - 1) < 3 * r$cr_check$var_ratio_x_mcse,  # complete-randomization draws reproduce
          abs(r$cr_check$var_ratio_y - 1) < 3 * r$cr_check$var_ratio_y_mcse)  # the exact Neyman variance
cv <- r$cover
stopifnot(cv$neyman_rate > 0.95 + 3 * cv$neyman_mcse,          # the usual Neyman interval after rerandomization: conservative
          abs(cv$ri_rate - 0.95) < 3 * cv$ri_mcse,             # randomization-based, same acceptance rule: nominal
          cv$ri_cr_rate > 0.95 + 3 * cv$ri_cr_mcse,            # randomization-based, complete-randomization reference: conservative
          abs(cv$neyman_cr_rate - 0.95) < 3 * cv$neyman_cr_mcse)  # Neyman under complete randomization: nominal
stopifnot(r$width$ri_mean < r$width$neyman_mean)               # the interval that uses the acceptance rule is narrower
# constructed failure case (one very large account, n = 100): the normal-means condition fails
f <- r$fail
stopifnot(f$n == 100L, f$n1 == 50L, f$R == 2000L,
          f$acc_rate < f$pa - 3 * f$acc_rate_mcse,                # acceptance far below the chi-square value
          f$var_ratio_x1 > f$va + 3 * f$var_ratio_x1_mcse,        # less variance removed from the skewed covariate than v_a says
          abs(f$cover_ri_rate - 0.95) < 3 * f$cover_ri_mcse)      # randomization inference with the rule stays nominal
# the design stage of 07 reads no outcome, and run alone it reproduces the registered assignments
src <- readLines("07_rerand.R")
b <- grep("^## ==== DESIGN STAGE", src); e <- grep("^## ==== ANALYSIS STAGE", src)
stopifnot(length(b) == 1L, length(e) == 1L, b < e)
des <- src[(b + 1):(e - 1)]
stopifnot(grepl("^rm\\(list = ls\\(\\)\\)", des[1]), !any(grepl("lumen_outcomes_added|\\by0\\b|\\by1\\b|outcome", des)))
td <- tempfile("design_only_"); dir.create(td); stopifnot(all(file.copy(c("added_fns.R", "lumen_design.rds"), td)))
old <- setwd(td); env <- new.env(); eval(parse(text = des), envir = env); setwd(old)
stopifnot(identical(env$d_obs, r$design$d_obs), identical(env$design_checksum, r$design$checksum),
          !file.exists(file.path(td, "lumen_outcomes_added.rds")))
dz <- readRDS("lumen_design.rds")
stopifnot(!any(c("y0", "y1", "y", "outcome", "v") %in% names(dz)), nrow(dz) == p$n)

## ==== block 08: stratification and adjustment =====================================================================
stopifnot(s$R == 2000L, a$R == 2000L)
cvr <- a$cover
for (est in c("unadj", "lin", "cuped", "lin_all")) stopifnot(cvr[[paste0(est, "_rate")]] > 0.95 - 3 * cvr[[paste0(est, "_mcse")]])
stopifnot(s$cover_strat_rate > 0.95 - 3 * s$cover_strat_mcse, s$cover_poststrat_rate > 0.95 - 3 * s$cover_poststrat_mcse)

## ==== block 09: non-compliance ====================================================================================
m <- n$mc
stopifnot(m$R == 1000L, abs(m$wald_mean - n$truth) < 3 * m$wald_mcse,
          abs(m$wald_cover_rate - 0.95) < 3 * m$wald_cover_mcse)
stopifnot(m$pp_mean - n$truth > b_min * m$pp_mcse, m$at_mean - n$truth > b_min * m$at_mcse)    # both biased upward
stopifnot(n$truths$pp > n$truth, n$truths$at > n$truth,                                     # the DGP's limits, same direction
          abs(m$pp_mean - n$truths$pp) < 5 * m$pp_mcse, abs(m$at_mean - n$truths$at) < 5 * m$at_mcse,
          abs(m$itt_mean - n$truths$itt) < 5 * m$itt_mcse, abs(m$fs_mean - n$truths$fs) < 5 * m$fs_mcse)

## ==== block 10: randomization inference within strata =============================================================
z <- i$size
stopifnot(length(unique(i$params$shares)) > 1L)                                  # strata differ in treated share
stopifnot(z$within_dim_rate <= 0.05 + 2 * z$within_dim_mcse, z$across_dim_rate >= r_min)
stopifnot(i$run$p_within > 0, i$run$p_within <= 1, i$params$B_main >= 1000L,
          abs(i$run$p_within_mcse - sqrt(i$run$p_within * (1 - i$run$p_within) / i$params$B_main)) < 1e-12,
          abs(z$within_mcse - sqrt(z$within_rate * (1 - z$within_rate) / z$R)) < 1e-12)
cat("test_added: OK\n")
