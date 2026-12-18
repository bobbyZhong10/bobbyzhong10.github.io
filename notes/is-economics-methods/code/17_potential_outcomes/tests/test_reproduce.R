# tests/test_reproduce.R
# The inherited chapter 17 numbers (section 6.7 table), checked against the .rds files that
# the frozen scripts 01 to 04 wrote. Field names follow 06_summary.R. Run from the code
# directory:  Rscript tests/test_reproduce.R
# Task 14 brief, verbatim. Comparisons at printed precision, never identical() on doubles.
d <- readRDS("northwind.rds"); re <- readRDS("res_experiment.rds"); rn <- readRDS("res_naive_reg.rds"); rm4 <- readRDS("res_matching_ipw_aipw.rds")
near <- function(x, v) abs(x - v) < 5e-4
stopifnot(near(d$truths$true_ATT_cia, 0.254), near(d$truths$true_ATT_fail, 0.311), near(re$dim_est, 0.206), near(re$se, 0.034))
stopifnot(near(rn$naive, 0.575), near(rn$ols_att, 0.239), near(rm4$match_ai_pt, 0.249), near(rm4$match_ai_se, 0.021))
stopifnot(near(rm4$ipw_ht, 0.217), near(rm4$ipw_hajek, 0.230))
cat("test_reproduce: OK\n")
