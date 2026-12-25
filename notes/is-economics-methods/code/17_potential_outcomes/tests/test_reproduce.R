# tests/test_reproduce.R
# The numbers that chapter 17 prints from scripts 01 to 06 (sections 4.1, 6.1 to 6.7), checked
# against the .rds files that scripts 01 to 04 wrote and, for the CIA-fails arm, against the
# registry. Field names follow 06_summary.R. Run from the code directory:
#   Rscript tests/test_reproduce.R
# Comparisons at printed precision, never identical() on doubles.
d <- readRDS("northwind.rds"); re <- readRDS("res_experiment.rds"); rn <- readRDS("res_naive_reg.rds"); rm4 <- readRDS("res_matching_ipw_aipw.rds")
near <- function(x, v) abs(x - v) < 5e-4
stopifnot(near(d$truths$true_ATT_cia, 0.254), near(d$truths$true_ATT_fail, 0.311), near(re$dim_est, 0.206), near(re$se, 0.034))
stopifnot(near(rn$naive, 0.575), near(rn$ols_att, 0.239), near(rm4$match_ai_pt, 0.249), near(rm4$match_ai_se, 0.021))
stopifnot(near(rm4$ipw_ht, 0.217), near(rm4$ipw_hajek, 0.230))
stopifnot(near(re$ci[1], 0.139), near(re$ci[2], 0.274), re$n1 == 1019, re$n0 == 981, re$p_perm == 0)
stopifnot(near(d$truths$true_ATE_pop, 0.200), near(d$truths$true_ATE_rct, 0.205),
          near(d$truths$adopt_rate_cia, 0.467), near(d$truths$adopt_rate_fail, 0.478))
stopifnot(near(rn$se_naive, 0.019), near(rn$naive - d$truths$true_ATT_cia, 0.322), near(rn$ols_add, 0.184), near(rn$se_ols_att, 0.016))
stopifnot(near(rm4$match_ai_se_homo, 0.023), near(rm4$se_ht, 0.036), near(rm4$se_hajek, 0.024), near(rm4$aipw, 0.235),
          near(rm4$se_aipw, 0.019), near(rm4$e_range[1], 0.018), near(rm4$e_range[2], 0.977))
j <- jsonlite::read_json("numbers_added.json")
stopifnot(near(j$legacy_naive_fail, 0.835), near(j$legacy_naive_fail_bias, 0.524),
          near(j$legacy_ols_att_fail, 0.611), near(j$legacy_ols_att_fail_bias, 0.300),
          near(j$legacy_aipw_fail, 0.613), near(j$legacy_aipw_fail_bias, 0.302))
stopifnot(j$legacy_rct_perm_draws == 5000, j$legacy_rct_perm_p_bound < j$legacy_rct_perm_p_level)
stopifnot(j$legacy_ss_n_lift10 == 80679, j$legacy_ss_n_lift50 == 3823)
cat("test_reproduce: OK\n")
