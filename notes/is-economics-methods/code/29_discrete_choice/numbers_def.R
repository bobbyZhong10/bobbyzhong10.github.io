# ------------------------------------------------------------------
# numbers_def.R -- collect_numbers29(dir = "."): the registered numbers of chapter 29 as a flat named list of
# finite numeric scalars. 04_summary.R writes it to numbers.json; tests/test_numbers_fresh.R recomputes it.
#
# Reads, in `dir`: choice_data.rds (01_dgp_logit_cf.R), choice_estimates.rds (02_nested_mixed.R), choice_naive.rds
# (03_summary_figures.R), and the numbers of draws and the seeds from the lines of 01 and 02 that set them.
# No model is estimated here and no random numbers are drawn. The first-stage regression, whose partial F is
# stored and whose coefficient is not, is computed again from the stored product data.
#
# Name scheme
#   dgp_*         design and generated data: numbers of markets, users, orders per user and choices, the seed,
#                 share_<option>, correlations of price with xi and with the rating, price range, brand means
#                 mean_price_<brand>, and price_increase_pct_A (one dollar in percent of the mean price of A)
#   truth_*       parameters of the true model, and its elasticity and diversion ratios
#   fs_*          first stage of the control function: coefficient of the instrument w, partial F
#   naive_*       plain logit without the control function
#   cf_*          logit with the control function; rho is the coefficient of the residual
#   nl_*          nested logit with the control function; lambda, and corr = 1 - lambda^2
#   mxl_*         mixed logit with the control function; sigma_b is the sd of the taste for nest 1, draws and
#                 seed belong to the simulated likelihood
#   eval_*        draws and seed that evaluate the elasticities and diversion ratios of truth_ and mxl_
#   math_*        two constants of section 3.1
#   Fields shared by the models: alpha (price coefficient, a mean for truth and mxl) and alpha_se, beta_r (rating
#   coefficient) and beta_r_se, wtp = beta_r / alpha, elas_A (own-price elasticity of A for a price increase of
#   one dollar), elas_A_derivative (the same from the derivative formula), div_<option> (diversion from A).
# Prices and willingness to pay in dollars; shares, correlations and diversion ratios as fractions.
# ------------------------------------------------------------------
collect_numbers29 <- function(dir = ".") {
  rd <- function(f) {
    p <- file.path(dir, f)
    if (!file.exists(p)) stop("collect_numbers29: ", f, " is missing: run the script that writes it first")
    readRDS(p)
  }
  code <- function(file, pattern) {   # the number in the one line of a script that matches the pattern
    src <- readLines(file.path(dir, file), warn = FALSE)
    hit <- Filter(length, regmatches(src, regexec(pattern, src)))
    if (length(hit) != 1L) stop("collect_numbers29: ", file, " has ", length(hit), " lines matching ", pattern)
    as.numeric(hit[[1]][2])
  }
  D <- rd("choice_data.rds"); E <- rd("choice_estimates.rds"); N <- rd("choice_naive.rds")
  g <- as.data.frame(D$grid); est <- D$est; tr <- D$truth

  nums <- list()
  put <- function(name, value) {
    if (name %in% names(nums)) stop("collect_numbers29: duplicate key ", name)
    value <- as.numeric(value)
    if (length(value) != 1L) stop("collect_numbers29: ", name, " is not a scalar")
    if (!is.finite(value)) stop("collect_numbers29: ", name, " is not finite (", value, ")")
    nums[[name]] <<- value
    invisible(NULL)
  }
  put_div <- function(model, elas, div) {
    put(paste0(model, "_elas_A"), elas)
    for (k in c("outside", "B", "C", "D")) put(paste0(model, "_div_", k), div[[k]])
  }

  ## ---- design and data (sections 1 and 6.1) ----
  put("dgp_markets", length(unique(g$m))); put("dgp_users", D$Nusr); put("dgp_orders_per_user", D$Tocc)
  put("dgp_choices", nrow(D$occ)); put("dgp_seed", code("01_dgp_logit_cf.R", "^set\\.seed\\((\\d+)\\)"))
  share <- tabulate(D$occ$choice + 1L, D$J + 1L) / nrow(D$occ)
  for (k in 1:5) put(paste0("dgp_share_", c("outside", "A", "B", "C", "D")[k]), share[k])
  put("dgp_corr_price_xi", cor(g$price, g$xi)); put("dgp_corr_price_rating", cor(g$price, g$rating))
  put("dgp_price_min", min(g$price)); put("dgp_price_max", max(g$price))
  for (k in 1:4) put(paste0("dgp_mean_price_", LETTERS[k]), E$pbar[k])
  put("dgp_price_increase_pct_A", 100 / E$pbar[1])

  ## ---- truth ----
  for (k in 1:4) put(paste0("truth_delta_", LETTERS[k]), tr$delta[k])
  put("truth_alpha", tr$alpha_bar); put("truth_beta_r", tr$beta_r); put("truth_wtp", tr$beta_r / tr$alpha_bar)
  put("truth_sigma_alpha", tr$sigma_a); put("truth_sigma_b", tr$sigma_l); put("truth_sigma_xi", tr$sigma_xi)
  put_div("truth", E$div$truth$own_elas, E$div$truth$div)
  put("truth_elas_A_derivative", N$own_elas_derivative[["truth"]])

  ## ---- plain logit (sections 4.1 and 6.2) ----
  put("naive_alpha", est$alpha_naive); put("naive_alpha_se", est$se_logit[6])
  put("naive_beta_r", est$logit[["rating"]]); put("naive_beta_r_se", est$se_logit[5]); put("naive_wtp", est$wtp_naive)
  put_div("naive", N$naive$own, N$naive$div)
  put("naive_elas_A_derivative", N$own_elas_derivative[["naive"]])
  put("naive_order_loss_A", -N$naive$own / E$pbar[1])     # share of the orders of A lost after one dollar more

  ## ---- control function (sections 4.2 and 6.3) ----
  fs <- summary(lm(price ~ w + rating + factor(j), data = g))$coefficients
  put("fs_coef_w", fs["w", "Estimate"]); put("fs_partial_F", est$Fw)
  put("cf_alpha", est$alpha_cf); put("cf_alpha_se", est$se_cf[6])
  put("cf_beta_r", est$cf[["rating"]]); put("cf_beta_r_se", est$se_cf[5]); put("cf_wtp", est$wtp_cf)
  put("cf_rho", est$cf[["cf"]]); put("cf_rho_se", est$se_cf[7])
  put_div("cf", E$div$plain$own_elas, E$div$plain$div)

  ## ---- nested logit (sections 4.3 and 6.4); order of pnl: four brands, rating, price, residual, logit(lambda) ----
  put("nl_lambda", E$lam_hat); put("nl_lambda_se", E$se_lam); put("nl_corr", 1 - E$lam_hat^2)
  put("nl_alpha", -E$pnl[6]); put("nl_alpha_se", E$se_nl[6])
  put("nl_beta_r", E$pnl[5]); put("nl_beta_r_se", E$se_nl[5]); put("nl_wtp", -E$pnl[5] / E$pnl[6])
  put_div("nl", E$div$nested$own_elas, E$div$nested$div)

  ## ---- mixed logit (sections 4.4 and 6.5) ----
  m <- E$est_m; se <- setNames(E$se_m, names(m))
  put("mxl_draws", code("02_nested_mixed.R", "^R <- (\\d+)L"))
  put("mxl_seed", code("02_nested_mixed.R", "^set\\.seed\\((\\d+)\\)"))
  put("mxl_alpha", m[["alpha_bar"]]); put("mxl_alpha_se", se[["alpha_bar"]])
  put("mxl_sigma_alpha", m[["sigma_a"]]); put("mxl_sigma_alpha_se", se[["sigma_a"]])
  put("mxl_sigma_b", m[["sigma_l"]]); put("mxl_sigma_b_se", se[["sigma_l"]])
  put("mxl_beta_r", m[["rating"]]); put("mxl_beta_r_se", se[["rating"]]); put("mxl_wtp", m[["rating"]] / m[["alpha_bar"]])
  put_div("mxl", E$div$mixed$own_elas, E$div$mixed$div)
  put("eval_draws", code("02_nested_mixed.R", "^Rb<-(\\d+)L"))
  put("eval_seed", code("03_summary_figures.R", "set\\.seed\\((\\d+)\\); nu"))

  ## ---- constants (section 3.1) ----
  put("math_euler_mascheroni", -digamma(1))
  put("math_logsum_10_20", log(exp(10) + exp(20)))

  nums
}
