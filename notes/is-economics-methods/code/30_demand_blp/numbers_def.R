# ------------------------------------------------------------------
# numbers_def.R -- collect_numbers30(dir = "."): the numbers Chapter 30 prints from its own results, as a flat
# named list of finite numeric scalars. 05_summary.R writes it to numbers.json with chapter_kit.R's
# write_numbers_json; tests/test_numbers_fresh.R checks the file against it. Numbers read in papers are in
# numbers_cited.json.
#
# Reads, in `dir`: demand_dgp.rds (01_dgp.R), demand_logit.rds (02_logit_iv.R), demand_blp.rds (03_blp_gmm.R),
# demand_elast.rds (04_elast_se_fig.R); and ../29_discrete_choice/choice_data.rds for the comparison with
# Chapter 29 in Section 3.2.
#
# Name scheme
#   dgp_*      design (Section 6.1): markets, brands, draws (taste draws), true parameters, cost parameters,
#              medians over the brand-market observations (price, mc, markup, lerner, inside_share,
#              outside_share), cor_price_xi, cor_price_w; ols_bias = Cov(p~, xi) / Var(p~), p~ the residual of
#              price on x1 and x2 (Section 3.2)
#   logit_*    plain logit (Sections 6.2, 6.3): alpha_<ols|iv>; elast_<ols|iv>_median, the median of
#              -alpha p (1 - s); elast_formula_true_alpha_median, the same formula at the true alpha;
#              mc_<ols|iv>_median (implied marginal cost); mc_ols_minus_price_min, the smallest implied loss per
#              order; first_stage_w (coefficient of the cost shifter), first_stage_F (joint F of the three
#              excluded instruments)
#   blp_*      full BLP (Section 6.4): estimates and standard errors <par>_se; sigma_x1_t = estimate / standard
#              error; elast_median, elast_true_median (median own-price elasticity at the estimates and at the
#              truth); mc_median, mc_share_negative
#   search_*   starting points of the GMM search (Section 6.4): starts, per point k start_sigma_x1_k,
#              start_sigma_p_k, end_sigma_x1_k, end_sigma_p_k, objective_k; objective_spread = largest minus
#              smallest final objective
#   div_*      diversion ratios from brand 1 to brand k = 2..6 (Section 6.5): div_<true|blp|logit>_k
#   ch29_*     Chapter 29: true and naive price coefficient, and the shortfall of the naive one
# ------------------------------------------------------------------
collect_numbers30 <- function(dir = ".") {
  rd <- function(f) {
    p <- file.path(dir, f)
    if (!file.exists(p)) stop(f, " is missing: run the script that writes it first")
    readRDS(p)
  }
  D <- rd("demand_dgp.rds"); L <- rd("demand_logit.rds"); B <- rd("demand_blp.rds"); E <- rd("demand_elast.rds")
  C29 <- rd("../29_discrete_choice/choice_data.rds")
  dt <- as.data.frame(D$dt); tr <- D$truth

  nums <- list()
  put <- function(name, value) {
    if (name %in% names(nums)) stop("collect_numbers30: duplicate key ", name)
    value <- as.numeric(value)
    if (length(value) != 1L) stop("collect_numbers30: ", name, " is not a scalar")
    if (!is.finite(value)) stop("collect_numbers30: ", name, " is not finite (", value, ")")
    nums[[name]] <<- value
    invisible(NULL)
  }

  ## ---- design and generated data ----
  put("dgp_markets", D$Tm); put("dgp_brands", D$J); put("dgp_draws", D$R)
  for (k in names(tr)) put(paste0("dgp_", k), tr[[k]])
  put("dgp_price_median", median(dt$p)); put("dgp_mc_median", median(dt$mc))
  put("dgp_markup_median", median(dt$markup)); put("dgp_lerner_median", median(dt$markup / dt$p))
  put("dgp_inside_share_median", median(dt$s)); put("dgp_outside_share_median", median(dt$s0))
  put("dgp_cor_price_xi", cor(dt$p, dt$xi)); put("dgp_cor_price_w", cor(dt$p, dt$w))
  p_res <- resid(lm(p ~ x1 + x2, data = dt))
  put("dgp_ols_bias", cov(p_res, dt$xi) / var(p_res))

  ## ---- plain logit ----
  put("logit_alpha_ols", L$a_ols); put("logit_alpha_iv", L$a_iv)
  elast <- function(alpha) median(-alpha * dt$p * (1 - dt$s))
  put("logit_elast_ols_median", elast(L$a_ols)); put("logit_elast_iv_median", elast(L$a_iv))
  put("logit_elast_formula_true_alpha_median", elast(tr$alpha))
  put("logit_mc_ols_median", median(L$mc_ols)); put("logit_mc_iv_median", median(L$mc_iv))
  put("logit_mc_ols_minus_price_min", min(L$mc_ols - dt$p))
  dt$sumx1_riv <- ave(dt$x1, dt$t, FUN = sum) - dt$x1
  dt$sumx2_riv <- ave(dt$x2, dt$t, FUN = sum) - dt$x2
  put("logit_first_stage_w", coef(lm(p ~ x1 + x2 + w + sumx1_riv + sumx2_riv, data = dt))[["w"]])
  put("logit_first_stage_F", L$Fw)

  ## ---- full BLP ----
  put("blp_alpha", B$alpha); put("blp_alpha_se", E$se[["alpha_negp"]])
  for (k in c("beta0", "beta_x1", "beta_x2")) {
    put(paste0("blp_", k), B$beta[[k]]); put(paste0("blp_", k, "_se"), E$se[[k]])
  }
  for (k in c("sigma_x1", "sigma_p")) {
    put(paste0("blp_", k), B[[k]]); put(paste0("blp_", k, "_se"), E$se[[k]])
  }
  put("blp_sigma_x1_t", B$sigma_x1 / E$se[["sigma_x1"]])
  put("blp_elast_median", median(B$e_blp)); put("blp_elast_true_median", median(B$e_true))
  put("blp_mc_median", median(B$mc_blp)); put("blp_mc_share_negative", mean(B$mc_blp < 0))

  ## ---- starting points of the GMM search ----
  s <- B$search
  put("search_starts", nrow(s))
  for (k in seq_len(nrow(s)))
    for (v in c("start_sigma_x1", "start_sigma_p", "end_sigma_x1", "end_sigma_p", "objective"))
      put(paste0("search_", v, "_", k), s[[v]][k])
  put("search_objective_spread", max(s$objective) - min(s$objective))

  ## ---- diversion from brand 1 ----
  for (k in 2:D$J) {
    put(paste0("div_true_", k), E$div_true[[paste0("to_", k)]])
    put(paste0("div_blp_", k), E$div_blp[[paste0("to_", k)]])
    put(paste0("div_logit_", k), E$div_log[[paste0("to_", k)]])
  }

  ## ---- comparison with the individual-level data of Chapter 29 ----
  put("ch29_alpha_true", C29$truth$alpha_bar); put("ch29_alpha_naive", C29$est$alpha_naive)
  put("ch29_alpha_shortfall", C29$truth$alpha_bar - C29$est$alpha_naive)

  nums
}
