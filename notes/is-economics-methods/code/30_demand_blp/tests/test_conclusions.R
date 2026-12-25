# ------------------------------------------------------------------
# tests/test_conclusions.R -- the statements Chapter 30 draws from its numbers hold in numbers.json, and the
# numbers print as the chapter prints them. Run from the chapter code directory (tests/run_tests.R does this).
# ------------------------------------------------------------------
n <- jsonlite::read_json("numbers.json")
gap <- function(key, truth) abs(n[[key]] - n[[truth]])

## ---- OLS logit: the sign of the demand slope is wrong (Sections 1, 3.2, 6.2) ----
stopifnot(n$logit_alpha_ols < 0, n$logit_elast_ols_median > 0,
          n$dgp_ols_bias > n$dgp_alpha,                              # the bias exceeds alpha, so the slope flips
          n$logit_mc_ols_median > n$dgp_price_median,
          n$logit_mc_ols_minus_price_min > 5,                        # every order loses more than five dollars
          n$ch29_alpha_shortfall > 0, n$ch29_alpha_shortfall < n$ch29_alpha_true)

## ---- IV logit: right sign, but alpha, the elasticity and marginal cost are too small (4.1, 6.3) ----
stopifnot(n$logit_alpha_iv > 0, n$logit_alpha_iv < n$dgp_alpha,
          n$logit_elast_iv_median < 0, abs(n$logit_elast_iv_median) < abs(n$blp_elast_true_median),
          abs(n$logit_elast_formula_true_alpha_median) > abs(n$blp_elast_true_median),
          n$logit_mc_iv_median < n$dgp_mc_median, n$logit_first_stage_F > 100)

## ---- full BLP: close to the truth on every row of the table in Section 6.6 ----
stopifnot(gap("blp_alpha", "dgp_alpha") < n$blp_alpha_se,
          gap("blp_alpha", "dgp_alpha") < gap("logit_alpha_iv", "dgp_alpha"),
          gap("blp_elast_median", "blp_elast_true_median") < gap("logit_elast_iv_median", "blp_elast_true_median"),
          gap("blp_mc_median", "dgp_mc_median") < gap("logit_mc_iv_median", "dgp_mc_median"),
          n$blp_mc_share_negative == 0)

## ---- random coefficients: sigma_x1 is identified, sigma_p is not told apart from 0 or from 0.15 (3.5, 6.4, 7) ----
stopifnot(n$blp_sigma_x1_t > 4, n$blp_sigma_p_se > 10 * n$blp_sigma_p,
          n$blp_sigma_p < 1.96 * n$blp_sigma_p_se, gap("blp_sigma_p", "dgp_sigma_p") < 1.96 * n$blp_sigma_p_se)

## ---- the search ends at the same minimum from every starting point (6.4) ----
ends <- function(v) unlist(n[paste0("search_", v, "_", seq_len(n$search_starts))])
stopifnot(n$search_starts == 5, n$search_objective_spread < 1e-6,
          max(abs(ends("end_sigma_x1") - n$blp_sigma_x1)) < 5e-4, max(abs(ends("end_sigma_p") - n$blp_sigma_p)) < 5e-4)

## ---- diversion from brand 1: BLP recovers the near neighbor, logit is too low for every brand (6.5) ----
div <- sapply(c("true", "blp", "logit"), function(m) unlist(n[paste0("div_", m, "_", 2:6)]))
stopifnot(which.max(div[, "true"]) == 1, all(abs(div[, "blp"] - div[, "true"]) < 0.01),
          all(div[, "logit"] < div[, "true"]), which.max(div[, "true"] - div[, "logit"]) == 1)

## ---- printed form ----
printed <- read.table(text = "
key                                   digits text    section
dgp_price_median                      1      7.6     1,6.1,6.2
dgp_mc_median                         1      5.8     6.1
dgp_mc_median                         2      5.81    4.3,6.4,6.6
dgp_markup_median                     2      1.65    6.1
dgp_lerner_median                     2      0.23    6.1
dgp_inside_share_median               3      0.099   6.1
dgp_outside_share_median              2      0.18    6.1
dgp_cor_price_xi                      2      0.23    3.2,6.1
dgp_cor_price_w                       2      0.61    6.1
dgp_ols_bias                          2      0.74    3.2
ch29_alpha_shortfall                  2      0.16    3.2
logit_alpha_ols                       2      -0.18   1,3.2,4.1,6.2,6.6
logit_elast_ols_median                1      1.2     1,6.2,6.6
logit_mc_ols_median                   1      13.6    1,6.2,6.6
logit_alpha_iv                        2      0.51    1,4.1,6.3,6.6
logit_elast_iv_median                 1      -3.3    1,4.1,6.3,6.6
logit_elast_formula_true_alpha_median 1      -4.6    4.1
logit_mc_iv_median                    1      5.3     6.3
logit_mc_iv_median                    2      5.28    6.6
logit_first_stage_w                   3      0.696   4.1,6.3
logit_first_stage_F                   0      538     4.1,6.3
blp_alpha                             3      0.751   4.3,6.4,6.6
blp_alpha                             2      0.75    1,6.4
blp_alpha_se                          3      0.075   4.3,6.4,6.6
blp_beta_x1                           3      1.661   4.3,6.4
blp_beta_x1_se                        3      0.115   6.4
blp_beta_x2                           3      0.711   6.4
blp_beta_x2_se                        3      0.075   6.4
blp_sigma_x1                          2      1.21    6.4
blp_sigma_x1_se                       3      0.281   6.4
blp_sigma_p                           3      0.033   6.4
blp_sigma_p_se                        3      0.601   6.4
blp_elast_median                      1      -4.7    4.3,6.4,6.6
blp_elast_true_median                 1      -4.3    1,4.1,4.3,6.4,6.6
blp_mc_median                         2      5.94    4.3,6.4,6.6
div_true_2                            3      0.271   6.5
div_true_3                            3      0.197   6.5
div_true_4                            3      0.190   6.5
div_true_5                            3      0.149   6.5
div_true_6                            3      0.100   6.5
div_blp_2                             3      0.278   6.5
div_blp_3                             3      0.200   6.5
div_blp_4                             3      0.194   6.5
div_blp_5                             3      0.150   6.5
div_blp_6                             3      0.100   6.5
div_logit_2                           3      0.192   6.5
div_logit_3                           3      0.166   6.5
div_logit_4                           3      0.145   6.5
div_logit_5                           3      0.139   6.5
div_logit_6                           3      0.097   6.5
", header = TRUE, colClasses = c("character", "integer", "character", "character"))
for (i in seq_len(nrow(printed)))
  if (sprintf(paste0("%.", printed$digits[i], "f"), n[[printed$key[i]]]) != printed$text[i])
    stop(printed$key[i], " prints as ", sprintf(paste0("%.", printed$digits[i], "f"), n[[printed$key[i]]]),
         ", the chapter has ", printed$text[i])
