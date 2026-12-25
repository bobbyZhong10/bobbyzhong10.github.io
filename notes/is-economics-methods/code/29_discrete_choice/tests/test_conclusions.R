# ------------------------------------------------------------------
# tests/test_conclusions.R -- what chapter 29 concludes from its results, checked on the registered numbers.
# Run from the chapter code directory (tests/run_tests.R does this).
# ------------------------------------------------------------------
n <- jsonlite::read_json("numbers.json")
v <- function(model, field) n[[paste0(model, "_", field)]]
models <- c("naive", "cf", "nl", "mxl"); others <- c("outside", "B", "C", "D")
get <- function(field) vapply(models, v, numeric(1), field = field)
miss <- function(field) abs(get(field) - v("truth", field))            # distance of each model from the truth

## ---- endogeneity: the naive price coefficient and elasticity (sections 1, 3.4, 6.6) ----
stopifnot(n$dgp_corr_price_xi > 0, abs(n$naive_elas_A) < 2,
          n$naive_alpha < n$truth_alpha / 2,                           # price coefficient off by more than half
          abs(n$naive_elas_A) < abs(n$truth_elas_A) * 2 / 3,           # elasticity off by more than a third
          n$naive_wtp > n$truth_wtp)

## ---- the control function removes most of the bias and leaves the coefficient below the truth (section 4.2) ----
stopifnot(n$fs_partial_F > 1000, n$cf_rho > 1.96 * n$cf_rho_se,
          n$cf_alpha > n$naive_alpha + 1.96 * n$naive_alpha_se, n$cf_alpha < n$truth_alpha - 1.96 * n$cf_alpha_se,
          miss("alpha")[["cf"]] < miss("alpha")[["naive"]], miss("elas_A")[["cf"]] < miss("elas_A")[["naive"]])

## ---- IIA: both logits send the lost orders to the other options almost identically (sections 4.2, 6.6) ----
stopifnot(all(abs(vapply(others, function(k) v("naive", paste0("div_", k)) - v("cf", paste0("div_", k)), 0)) < 0.01),
          get("div_B")[c("naive", "cf")] < 0.8 * n$truth_div_B,        # too little to B, too much to the outside
          get("div_outside")[c("naive", "cf")] > 1.2 * n$truth_div_outside)
# in the truth B takes more than any other option, and more than its share among the options other than A
s <- readRDS("choice_estimates.rds")$div$truth$s0
stopifnot(n$truth_div_B > max(n$truth_div_outside, n$truth_div_C, n$truth_div_D), n$truth_div_B > 1.2 * s[3] / (1 - s[2]))

## ---- nested logit moves the diversion to B toward the truth (sections 4.3, 6.4) ----
stopifnot(1 - n$nl_lambda > 1.96 * n$nl_lambda_se,
          n$nl_div_B > n$cf_div_B, n$nl_div_B < n$truth_div_B, miss("div_outside")[["nl"]] < miss("div_outside")[["cf"]])

## ---- mixed logit is the closest of the four to the truth (sections 4.4, 6.5, 6.6) ----
for (f in c("alpha", "elas_A", "div_B", "div_outside")) stopifnot(names(which.min(miss(f))) == "mxl")
stopifnot(miss("alpha")[["mxl"]] < n$mxl_alpha_se, abs(n$mxl_sigma_alpha / n$truth_sigma_alpha - 1) < 0.1,
          round(100 * (1 - n$mxl_sigma_b / n$truth_sigma_b)) == 10,    # about 10% too low
          abs(n$mxl_elas_A / n$truth_elas_A - 1) < 0.01)

## ---- every row of diversion ratios adds up to one ----
for (k in c("truth", models)) stopifnot(abs(sum(vapply(others, function(o) v(k, paste0("div_", o)), 0)) - 1) < 1e-9)
