# ------------------------------------------------------------------
# numbers_def.R -- collect_numbers31(dir = ".", demand = "../30_demand_blp"): every computed number that chapter 31
# prints, as a flat named list of finite numeric scalars. 03_summary.R writes the list to numbers.json;
# tests/test_numbers_fresh.R recomputes it. Numbers read in papers are in numbers_cited.json.
#
# Reads merger.rds (01_merger.R) and conduct.rds (02_conduct_welfare_fig.R) in `dir`, and the data and demand
# estimates of chapter 30 in `demand`: demand_dgp.rds, demand_blp.rds, demand_logit.rds, demand_elast.rds.
# Nothing is estimated here and no random numbers are drawn.
#
# Key scheme (prices, costs, markups and surplus in USD; shares and price changes as fractions, not percent):
#   data_*            the simulated markets of chapter 30: numbers of markets, brands and observations, median brand share,
#                     and medians under the true demand of the marginal cost, markup, Lerner index and own-price elasticity
#   div12_<d>         diversion ratio from brand 1 to brand 2 under demand d in {true, blp, logit}
#   logit_mc_median   median cost backed out with the IV-logit demand under Bertrand
#   mc_<c>_*          cost backed out with the BLP demand under conduct c in {bert, coll}: median, its absolute value (coll),
#                     share of products with cost at or below zero
#   gmm_*             supply-side GMM objectives and their ratio, collusion over Bertrand
#   rv_*              Rivers-Vuong test, Bertrand minus collusion: difference of the objectives, its standard error and the
#                     statistic, clustered by market (_cluster) and with independent observations (_indep); crit_5pct is
#                     the two-sided 5% normal critical value; iv_<c>_coef and iv_<c>_t: coefficient of the rivals' cost
#                     shifter in the regression of cost c on the cost regressors, t clustered by market;
#                     half_t_coll = half of iv_coll_t
#   merger_<d>_*      merger of brands 1 and 2 under demand d: price rise of brand 1, brand 2 and the rivals, GUPPI of brands
#                     1 and 2 (medians over markets), loss of consumer surplus per consumer (mean over markets)
#   merger_logit_short_*   IV-logit against the true demand: one minus the ratio of the price rises of brand 2 / of the losses
#   eff_cut           cut in the marginal costs of brands 1 and 2 at which the median price change of brand 2 is zero
# ------------------------------------------------------------------
collect_numbers31 <- function(dir = ".", demand = "../30_demand_blp") {
  rd <- function(d, f) {
    p <- file.path(d, f)
    if (!file.exists(p)) stop("collect_numbers31: ", p, " is missing (run the script that writes it first)", call. = FALSE)
    readRDS(p)
  }
  out <- list()
  put <- function(k, v) {
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v)) stop("collect_numbers31: ", k, " is not one finite number", call. = FALSE)
    if (!is.null(out[[k]])) stop("collect_numbers31: duplicate key ", k, call. = FALSE)
    out[[k]] <<- unname(as.numeric(v))
  }
  M <- rd(dir, "merger.rds")$res; K <- rd(dir, "conduct.rds"); rv <- K$rv
  D <- rd(demand, "demand_dgp.rds"); B <- rd(demand, "demand_blp.rds"); L <- rd(demand, "demand_logit.rds"); E <- rd(demand, "demand_elast.rds")
  dt <- as.data.frame(D$dt)

  ## ---- data and demand of chapter 30 ----
  put("data_n_markets", D$Tm); put("data_n_brands", D$J); put("data_n_obs", nrow(dt))
  put("data_share_median", median(dt$s)); put("data_mc_median", median(dt$mc)); put("data_markup_median", median(dt$markup))
  put("data_lerner_median", median(dt$markup / dt$p)); put("data_own_elasticity_median", median(B$e_true))
  put("div12_true", E$div_true[["to_2"]]); put("div12_blp", E$div_blp[["to_2"]]); put("div12_logit", E$div_log[["to_2"]])
  put("logit_mc_median", median(L$mc_iv))

  ## ---- costs under the two conducts, GMM fit, Rivers-Vuong test ----
  put("mc_bert_median", median(K$mc_bert)); put("mc_bert_share_nonpos", mean(K$mc_bert <= 0))
  put("mc_coll_median", median(K$mc_coll)); put("mc_coll_median_abs", abs(median(K$mc_coll)))
  put("mc_coll_share_nonpos", mean(K$mc_coll <= 0))
  put("gmm_q_bert", K$Qb); put("gmm_q_coll", K$Qc); put("gmm_q_ratio", K$Qc / K$Qb)
  put("rv_diff", rv$diff); put("rv_se_cluster", rv$se_cluster); put("rv_stat_cluster", rv$stat_cluster)
  put("rv_se_indep", rv$se_indep); put("rv_stat_indep", rv$stat_indep); put("rv_crit_5pct", qnorm(0.975))
  put("rv_iv_bert_coef", rv$iv_bert[["coef"]]); put("rv_iv_bert_t", rv$iv_bert[["t"]])
  put("rv_iv_coll_coef", rv$iv_coll[["coef"]]); put("rv_iv_coll_t", rv$iv_coll[["t"]])
  put("rv_half_t_coll", rv$iv_coll[["t"]] / 2)

  ## ---- merger and efficiency threshold ----
  for (d in c("true", "blp", "logit")) {
    r <- M[[d]]; k <- function(x) paste0("merger_", d, "_", x)
    put(k("rise_brand1"), r$dP1); put(k("rise_brand2"), r$dP2); put(k("rise_rivals"), r$dPr)
    put(k("guppi_brand1"), r$guppi1); put(k("guppi_brand2"), r$guppi2); put(k("cs_loss"), -r$dCS)
  }
  put("merger_logit_short_rise_brand2", 1 - M$logit$dP2 / M$true$dP2)
  put("merger_logit_short_cs_loss", 1 - M$logit$dCS / M$true$dCS)
  put("eff_cut", K$e_star)
  out
}
