# ------------------------------------------------------------------
# numbers_def_added.R -- collect_numbers_added(dir = "."): every quotable number of the duopoly block of
# chapter 34, section 2.3 (05_twosided_duopoly.R), the numbers of the worked example of 2.1 (04_twosided.R), and
# the numbers of the state-dependence example (sections 1, 3, 4 and 6; 01_dgp.R and 02_estimate.R) and of the
# tipping illustration (section 2.2; 03_figures.R), as a flat named list of
# finite numeric scalars. 06_summary_added.R writes it to numbers_added.json with
# chapter_kit.R's write_numbers_json(..., file = "numbers_added.json"); tests/test_numbers_added_fresh.R checks
# the file against it. The chapter has no numbers.json.
#
# Reads res_duopoly.rds (05_twosided_duopoly.R), res_twosided.rds (04_twosided.R, the example of 2.1),
# truth.rds (01_dgp.R), res_estimate.rds (02_estimate.R) and res34_tipping.rds (03_figures.R).
#
# Name scheme. d32_<block>_<item>; groups 1 = merchants, 2 = cardholders; fees are the closed forms (the numerical
# checks are in the .rds, not registered).
#   hs_     (a) both sides single-home, t_1 = t_2 = d32_hs_t: fees p1, p2; margins (fee - cost); profit per
#           platform; share_lhs = 4 t_1 t_2 and share_rhs = (alpha_1 + alpha_2)^2 (shared iff lhs > rhs);
#           t_min_sym = (alpha_1 + alpha_2)/2, the smallest common t with a shared market
#   tip_    (a) at t = d32_tip_t (below the region): symmetric candidate fees, its profit (negative), A's best
#           deviation (A's shares of merchants and cardholders, profit) and the gain; share_lhs as above. The
#           deviation cedes both sides to B; its fees are arbitrary (any fees that cede both sides do) and are
#           not registered. br_rounds and br_change_min: the platforms take turns playing best responses for
#           br_rounds rounds from three starts; br_change_min is the smallest, over the last ten rounds and the
#           starts, of the largest fee change in a round (fees never settle). hs_br_change_max is the largest such
#           change at t = d32_hs_t (fees settle)
#   cb_     (b) competitive bottleneck at t_2 = 2.0 (base_) and 1.5 (fierce_): fees, merchants per platform n1,
#           margins, profit; bound_t2 (shared cardholder side iff t_2 > bound); pigou_p1 = f_1 - alpha_2/2 (the
#           merchant fee that only passes on the merchant's gain to cardholders), markup1 = n_1/b_1;
#           disc_own = alpha_1 n_1 and disc_rival = alpha_1 alpha_2 b_1/2, the two terms that lower the cardholder fee
#   mg_     (c) merger at unchanged fees, sets net_ (t = 2.0) and dif_ (t = 5.0): pre-merger fees; consumer
#           surplus per member before (cs1_pre, cs2_pre) and after (cs1_post, cs2_post) at stand-alone value v;
#           totals over the two sides (cs_pre, cs_post); changes dcs1, dcs2, dcs; income = total fee income net of
#           cost (equal before and after); t_cross = alpha_1 + alpha_2 (consumer surplus rises iff t < t_cross)
#   sd34_   state dependence in the Cadence panel. true_ design values beta, delta, sigma_theta, sc; stay_rate,
#           switch_rate and share_A observed in the panel (months 2 to 10); stay_none, stay_het, stay_sd, stay_both
#           the exact stay rates with neither channel, heterogeneity only, state dependence only, both channels;
#           per estimator m in {naive, re, cre}: m_delta, m_se (naive clustered by merchant; re and cre from the
#           full Hessian), m_lo and m_hi (delta -/+ 1.96 se), m_beta, m_sc, m_rel_pct = 100 (delta / true - 1),
#           and for re and cre m_sigma, the sd of the random intercept. sc = delta / |beta|, dollars per month
#   tip34_  the tipping illustration of 2.2, P(n) = (1 - n)(v0 + v1 n): v0, v1, the price, and the two adoption
#           levels where P(n) equals the price, critical_mass (unstable) and high (stable)
#   legacy_ the numbers of 2.1, read from res_twosided.rds: alpha1, alpha2, f1, f2, merchant demand a1, b1,
#           monopoly fees mono_p1, mono_p2 and members mono_n1, mono_n2, isolated fees iso_p1,
#           iso_p2, externality discounts ext_merchant (alpha_2 n_2*) and ext_cardholder (alpha_1 n_1*), markups
#           markup_merchant, markup_cardholder, iso_markup_merchant
# A non-finite value is an error (put() stops), as in chapter_kit.R's write_numbers_json.
# ------------------------------------------------------------------
collect_numbers_added <- function(dir = ".") {
  p <- file.path(dir, "res_duopoly.rds"); q <- file.path(dir, "res_twosided.rds")
  tf <- file.path(dir, "truth.rds"); ef <- file.path(dir, "res_estimate.rds")
  gf <- file.path(dir, "res34_tipping.rds")
  if (!file.exists(p)) stop("res_duopoly.rds is missing: run 05_twosided_duopoly.R first")
  if (!file.exists(q)) stop("res_twosided.rds is missing: run 04_twosided.R first")
  if (!file.exists(tf)) stop("truth.rds is missing: run 01_dgp.R first")
  if (!file.exists(ef)) stop("res_estimate.rds is missing: run 02_estimate.R first")
  if (!file.exists(gf)) stop("res34_tipping.rds is missing: run 03_figures.R first")
  r <- readRDS(p); L <- readRDS(q); D <- readRDS(tf); E <- readRDS(ef); G <- readRDS(gf)

  nums <- list()
  put <- function(name, value) {
    if (name %in% names(nums)) stop("collect_numbers_added: duplicate key ", name)
    value <- as.numeric(value)
    if (length(value) != 1L) stop("collect_numbers_added: ", name, " is not a scalar")
    if (!is.finite(value)) stop("collect_numbers_added: ", name, " is not finite (", value, ")")
    nums[[name]] <<- value
    invisible(NULL)
  }

  ## ---- (a) both sides single-home ----
  hb <- r$eq$hs_base
  put("d32_hs_t", hb$par$t[1])
  put("d32_hs_p1", hb$closed$p[1]); put("d32_hs_p2", hb$closed$p[2])
  put("d32_hs_margin1", hb$closed$margin[1]); put("d32_hs_margin2", hb$closed$margin[2])
  put("d32_hs_profit", hb$closed$profit)
  put("d32_hs_share_lhs", hb$closed$share_lhs); put("d32_hs_share_rhs", hb$closed$share_rhs)
  put("d32_hs_t_min_sym", r$mg$t_shared)

  ## ---- (a) below the shared-equilibrium region (keys keep the prefix d32_tip_; the market need not tip there) ----
  tp <- r$tip
  put("d32_tip_t", tp$par$t[1]); put("d32_tip_share_lhs", tp$closed$share_lhs)
  put("d32_tip_cand_p1", tp$closed$p[1]); put("d32_tip_cand_p2", tp$closed$p[2])
  put("d32_tip_cand_profit", tp$cand_profit)
  put("d32_tip_dev_n1", tp$dev_n[1]); put("d32_tip_dev_n2", tp$dev_n[2])
  put("d32_tip_dev_profit", tp$dev_profit); put("d32_tip_gain", tp$gain)
  put("d32_tip_br_rounds", r$cycle$tip$rounds); put("d32_tip_br_change_min", min(r$cycle$tip$change_last10))
  put("d32_hs_br_change_max", max(r$cycle$base$change_last10))

  ## ---- (b) competitive bottleneck ----
  for (s in c("base", "fierce")) {
    e <- r$eq[[paste0("cb_", s)]]; cf <- e$closed
    put(paste0("d32_cb_", s, "_t2"), e$par$t2)
    put(paste0("d32_cb_", s, "_p1"), cf$p[1]); put(paste0("d32_cb_", s, "_p2"), cf$p[2])
    put(paste0("d32_cb_", s, "_n1"), cf$n1)
    put(paste0("d32_cb_", s, "_margin1"), cf$margin[1]); put(paste0("d32_cb_", s, "_margin2"), cf$margin[2])
    put(paste0("d32_cb_", s, "_profit"), cf$profit)
  }
  cb <- r$eq$cb_base$closed
  put("d32_cb_bound_t2", cb$bound_t2); put("d32_cb_pigou_p1", cb$pigou_p1); put("d32_cb_markup1", cb$markup1)
  put("d32_cb_disc_own", cb$disc_own); put("d32_cb_disc_rival", cb$disc_rival)

  ## ---- (c) merger at unchanged fees ----
  put("d32_mg_v", r$params$v[1]); put("d32_mg_t_cross", r$mg$t_cross)
  for (s in c("net", "dif")) {
    m <- r$mg[[s]]; k <- function(x) paste0("d32_mg_", s, "_", x)
    put(k("t"), m$t[1]); put(k("p1"), m$p[1]); put(k("p2"), m$p[2])
    put(k("cs1_pre"), m$cs_pre[1]); put(k("cs2_pre"), m$cs_pre[2])
    put(k("cs1_post"), m$cs_post[1]); put(k("cs2_post"), m$cs_post[2])
    put(k("cs_pre"), m$cs_total_pre); put(k("cs_post"), m$cs_total_post)
    put(k("dcs1"), m$dcs[1]); put(k("dcs2"), m$dcs[2]); put(k("dcs"), m$dcs_total)
    put(k("income"), m$income_pre)
  }

  ## ---- state dependence in the Cadence panel (sections 1, 3, 4 and 6) ----
  put("sd34_true_beta", D$beta); put("sd34_true_delta", D$delta)
  put("sd34_true_sigma_theta", D$sigma_theta); put("sd34_true_sc", D$sc_dollars)
  put("sd34_stay_rate", D$stay_rate); put("sd34_switch_rate", 1 - D$stay_rate); put("sd34_share_A", D$share_A)
  put("sd34_stay_none", D$stay_neither); put("sd34_stay_het", D$stay_no_sd)
  put("sd34_stay_sd", D$stay_no_hetero); put("sd34_stay_both", D$stay_full)
  rows <- c(naive = "Naive pooled logit", re = "RE logit (no IC fix)", cre = "Wooldridge CRE logit")
  for (m in names(rows)) {
    i <- which(E$tab$model == rows[[m]]); k <- function(x) paste0("sd34_", m, "_", x)
    d <- E$tab$delta[i]; se <- E$tab$delta_se[i]
    put(k("delta"), d); put(k("se"), se); put(k("lo"), d - 1.96 * se); put(k("hi"), d + 1.96 * se)
    put(k("beta"), E$tab$beta[i]); put(k("sc"), E$tab$sc_dollars[i]); put(k("rel_pct"), 100 * (d / D$delta - 1))
    if (m != "naive") put(k("sigma"), E$tab$sigma_theta[i])
  }

  ## ---- the tipping illustration (section 2.2) ----
  if (length(G$roots) != 2L) stop("collect_numbers_added: the price line must cross the demand curve twice")
  put("tip34_v0", G$v0); put("tip34_v1", G$v1); put("tip34_price", G$price)
  put("tip34_critical_mass", G$roots[1]); put("tip34_high", G$roots[2])

  ## ---- legacy_: the example of 2.1, read from res_twosided.rds ----
  put("legacy_alpha1", L$params$alpha1); put("legacy_alpha2", L$params$alpha2)
  put("legacy_f1", L$params$f1); put("legacy_f2", L$params$f2)
  put("legacy_a1", L$params$a1); put("legacy_b1", L$params$b1)
  put("legacy_mono_p1", L$p_star[1]); put("legacy_mono_p2", L$p_star[2])
  put("legacy_mono_n1", L$n_star[1]); put("legacy_mono_n2", L$n_star[2])
  put("legacy_iso_p1", L$p_naive[1]); put("legacy_iso_p2", L$p_naive[2])
  put("legacy_ext_merchant", L$ext_star[1]); put("legacy_ext_cardholder", L$ext_star[2])
  put("legacy_markup_merchant", L$markup_star[1]); put("legacy_markup_cardholder", L$markup_star[2])
  put("legacy_iso_markup_merchant", L$markup_naive[1])

  nums
}
