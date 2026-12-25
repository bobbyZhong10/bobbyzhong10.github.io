# ------------------------------------------------------------------
# numbers_def_added.R -- collect_numbers04_added(dir = "."): every quotable number of the C0 extension of chapter 4
# (block C0x; sections 3.7, 4.5, 4.6, 4.10 and the end of 6.1) as a flat named list of finite numeric scalars.
# 09_summary_added.R writes it to numbers_added.json with chapter_kit.R's write_numbers_json(..., file =
# "numbers_added.json"); tests/test_numbers_added_fresh.R checks the file against it. The chapter's numbers.json
# (collect_numbers04, numbers_def.R) is not touched.
#
# Reads res_c0x.rds in `dir` (08_c0_extension.R).
#
# Name scheme: c0x_<block>_<field>. Blocks: ms (monopsony), cartel (partial cartel), excl (naked exclusion),
# innov (innovation incentives). Conventions:
#   USD                 wages, prices, profits, surpluses, payments and fixed costs are in USD (ms: per hour of
#                       labour; cartel, excl, innov: per unit of operating activity on the Cirrus demand p = 12 - q)
#   ms_minwage<w>_      under a wage floor of w USD; ms_ce_E<e>_: constant-elasticity supply with elasticity e
#   cartel_k<k>_        cartel of k members out of n (k = 0: all firms price takers); gain_stay = pi^C(k) - pi^F(k-1)
#   cartel_stable_      the stable size (unique here; the code stops if not)
#   excl_..._F2         the second entry cost (Fent2); _m1: entry cost Fent_m1, at which the entrant needs one merchant
#   excl_neq_*          number of pure Nash equilibria of the signing game; _signers_<i>: signers in equilibrium i
#   innov_grid_c1<c>_   Arrow values at new marginal cost c
#   p                   decimal point written p in a name (E0p5, c10p5); flags are 0/1 numbers
# A non-finite value is an error (put() stops), as in chapter_kit.R's write_numbers_json.
# ------------------------------------------------------------------
collect_numbers04_added <- function(dir = ".") {
  p <- file.path(dir, "res_c0x.rds")
  if (!file.exists(p)) stop("res_c0x.rds is missing: run 08_c0_extension.R first")
  x <- readRDS(p)
  P <- x$params

  nums <- list()
  put <- function(name, value) {
    name <- paste0("c0x_", name)
    if (name %in% names(nums)) stop("collect_numbers04_added: duplicate key ", name)
    value <- as.numeric(value)
    if (length(value) != 1L) stop("collect_numbers04_added: ", name, " is not a scalar")
    if (!is.finite(value)) stop("collect_numbers04_added: ", name, " is not finite (", value, ")")
    nums[[name]] <<- value
    invisible(NULL)
  }
  pid <- function(v) gsub("\\.", "p", format(v, scientific = FALSE, drop0trailing = TRUE, trim = TRUE))

  ## ---- ms: monopsony ---------------------------------------------------------------------------------------
  for (k in c("r", "w0", "slope")) put(paste0("ms_", k), P$ms[[k]])
  lin <- x$ms$linear
  for (k in c("L", "w", "elas", "markdown", "inv_elas", "L_comp", "dwl", "worker_surplus", "rent", "wage_share"))
    put(paste0("ms_", k), lin[[k]])
  put("ms_mrp_minus_w", P$ms$r - lin$w)
  put("ms_L_shortfall_share", 1 - lin$L / lin$L_comp)                 # employment below competitive, as a share
  put("ms_total_surplus_comp", 0.5 * lin$L_comp * (P$ms$r - P$ms$w0))
  put("ms_dwl_share_comp", lin$dwl / (0.5 * lin$L_comp * (P$ms$r - P$ms$w0)))
  op <- x$ms$opt
  put("ms_opt_L", op$L); put("ms_opt_w", op$w); put("ms_opt_markdown", op$markdown); put("ms_opt_inv_elas", op$inv_elas)
  for (m in x$ms$min_wage) {
    nm <- paste0("ms_minwage", pid(m$wbar), "_")
    put(paste0(nm, "L"), m$L); put(paste0(nm, "dwl"), m$dwl); put(paste0(nm, "binding"), m$binding)
    put(paste0(nm, "L_rise"), m$L - lin$L)
  }
  ce <- x$ms$ce
  for (i in seq_len(nrow(ce))) {
    nm <- paste0("ms_ce_E", pid(ce$E[i]), "_")
    put(paste0(nm, "wage_share"), ce$wage_share[i]); put(paste0(nm, "markdown"), ce$markdown[i])
  }

  cc <- x$ms$ce_cited                                   # elasticities from Dube et al. (2020) as inputs (08 header)
  for (i in seq_len(nrow(cc))) {
    nm <- paste0("ms_ce_cited_E", pid(cc$E[i]), "_")
    put(paste0(nm, "wage_share"), cc$wage_share[i]); put(paste0(nm, "markdown"), cc$markdown[i])
  }

  ## ---- cartel: dominant cartel with a competitive fringe --------------------------------------------------
  for (k in c("n", "a", "cost", "gam")) put(paste0("cartel_", k), P$cartel[[k]])
  d <- x$cartel$detail; n <- P$cartel$n
  for (i in seq_len(nrow(d))) {
    nm <- paste0("cartel_k", d$k[i], "_")
    put(paste0(nm, "p"), d$p[i]); put(paste0(nm, "Q"), d$Q[i])
    for (f in c("pi_member", "pi_fringe", "q_member", "q_fringe", "gain_stay"))
      if (!is.na(d[[f]][i])) put(paste0(nm, f), d[[f]][i])
    if (d$k[i] >= 1) { put(paste0(nm, "internal"), d$internal[i]); put(paste0(nm, "external"), d$external[i]) }
    put(paste0(nm, "stable"), d$stable[i])
  }
  ks <- x$cartel$stable_k
  if (length(ks) != 1L) stop("collect_numbers04_added: expected one stable cartel size, found ", length(ks))
  put("cartel_stable_count", length(ks)); put("cartel_stable_k", ks)
  ds <- d[d$k == ks, ]; d0 <- d[d$k == 0, ]; dn <- d[d$k == n, ]
  put("cartel_stable_share_of_firms", ks / n)
  put("cartel_stable_price_rise", ds$p - d0$p); put("cartel_full_price_rise", dn$p - d0$p)
  put("cartel_stable_price_rise_share", (ds$p - d0$p) / (dn$p - d0$p))
  put("cartel_stable_fringe_over_member", ds$pi_fringe / ds$pi_member)
  put("cartel_stable_fringe_minus_member", ds$pi_fringe - ds$pi_member)
  put("cartel_full_member_over_stable_member", dn$pi_member / ds$pi_member)

  ## ---- excl: naked exclusion ------------------------------------------------------------------------------
  S <- x$excl$setup
  for (k in c("N", "cE", "Fent", "Fent2", "Fent_m1", "x_low", "x_high")) put(paste0("excl_", k), P$excl[[k]])
  for (k in c("pm", "m", "cs_m", "cs_e", "delta", "profit_per_merchant", "profit_monopoly", "entrant_profit_per_free"))
    put(paste0("excl_", k), S[[k]])
  put("excl_m_F2", x$excl$setup_F2$m); put("excl_m_m1", x$excl$setup_m1$m)
  for (nm in c("eq_low", "eq_high", "eq_m1", "eq_low_F2")) {
    e <- x$excl[[nm]]; key <- paste0("excl_n", nm)
    put(key, length(e$j))
    for (i in seq_along(e$j)) put(paste0(key, "_signers_", i), e$j[i])
  }
  put("excl_m1_all_sign_is_eq", as.numeric(P$excl$N %in% x$excl$eq_m1$j))
  for (k in c("guarantee_n", "guarantee_cost", "guarantee_n_F2", "guarantee_cost_F2", "chicago_buyer_loss",
              "dwl_monopoly", "cs_entry", "entrant_profit", "cs_exclusion", "welfare_entry", "welfare_exclusion",
              "welfare_loss"))
    put(paste0("excl_", k), x$excl[[k]])
  put("excl_guarantee_net", S$profit_monopoly - x$excl$guarantee_cost)          # negative: guarantee does not pay
  put("excl_guarantee_net_F2", S$profit_monopoly - x$excl$guarantee_cost_F2)
  put("excl_chicago_gap", x$excl$chicago_buyer_loss - S$profit_monopoly)

  ## ---- innov: Arrow and Gilbert-Newbery -------------------------------------------------------------------
  iv <- x$innov
  for (k in c("a", "cost", "c1")) put(paste0("innov_", k), P$innov[[k]])
  for (k in c("pm_old", "pm_new", "pi_m_old", "pi_m_new", "drastic_threshold")) put(paste0("innov_", k), iv[[k]])
  for (k in c("V_M", "V_C", "V_S", "drastic")) put(paste0("innov_", k), iv$arrow[[k]])
  put("innov_V_M_over_V_C", iv$arrow$V_M / iv$arrow$V_C)
  for (g in iv$arrow_grid) {
    nm <- paste0("innov_grid_c1", pid(g$c1), "_")
    for (k in c("V_M", "V_C", "V_S")) put(paste0(nm, k), g[[k]])
  }
  gc <- iv$gn$cournot
  for (k in c("q_incumbent", "q_entrant", "p", "pi_incumbent", "pi_entrant", "wtp_incumbent", "wtp_entrant"))
    put(paste0("innov_gn_cournot_", k), gc[[k]])
  put("innov_gn_cournot_joint_duopoly", gc$pi_incumbent + gc$pi_entrant)
  put("innov_gn_cournot_efficiency_gap", gc$pi_monopoly_new - gc$pi_incumbent - gc$pi_entrant)
  gb <- iv$gn$bertrand
  for (k in c("pi_incumbent", "pi_entrant", "wtp_incumbent", "wtp_entrant")) put(paste0("innov_gn_bertrand_", k), gb[[k]])

  ## ---- cited: numbers read in the papers (keys named by source and page; page = the page number printed in the
  ## journal) -------------------------------------------------------------------------------------------------
  cited <- list(
    # Cunningham, Ederer and Ma (2021), Journal of Political Economy 129(3): abstract, p. 649
    cited_cunninghamedererma_jpe2021_p649_killer_share_lo_pct = 5.3,
    cited_cunninghamedererma_jpe2021_p649_killer_share_hi_pct = 7.4,
    # p. 652: projects acquired by an incumbent with an overlapping drug, continued development less likely
    # than for drugs acquired by nonoverlapping incumbents
    cited_cunninghamedererma_jpe2021_p652_overlap_development_lower_pct = 23.4,
    # Dube, Jacobs, Naidu and Suri (2020), AER: Insights 2(1): abstract, p. 33 ("around 0.1")
    cited_dubejacobsnaidusuri_aeri2020_p33_elasticity_around = 0.1,
    # p. 34: honeypot recruitment elasticity range; retention elasticity range; precision-weighted average
    cited_dubejacobsnaidusuri_aeri2020_p34_recruitment_lo = 0.05,
    cited_dubejacobsnaidusuri_aeri2020_p34_recruitment_hi = 0.11,
    cited_dubejacobsnaidusuri_aeri2020_p34_retention_lo = 0.1,
    cited_dubejacobsnaidusuri_aeri2020_p34_retention_hi = 0.5,
    cited_dubejacobsnaidusuri_aeri2020_p34_precision_weighted_mean = 0.14,
    # p. 35: pooled experimental recruitment elasticity; preferred double ML estimate
    cited_dubejacobsnaidusuri_aeri2020_p35_pooled_recruitment = 0.06,
    cited_dubejacobsnaidusuri_aeri2020_p35_double_ml = 0.096,
    # p. 44: static markdowns, "workers paid less than 13 percent of their productivity"
    cited_dubejacobsnaidusuri_aeri2020_p44_wage_share_below_pct = 13
  )
  for (k in names(cited)) put(k, cited[[k]])

  nums
}
