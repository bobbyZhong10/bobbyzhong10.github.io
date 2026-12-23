# ------------------------------------------------------------------
# tests/test_dgp.R -- checks on the simulated Heron data and truth36.rds written by 02_dgp.R.
# Run from the chapter code directory (tests/run_tests.R does this).
# The first block is the Task 12 brief's, with the truth fields named elas_it and elas_it_longrun
# (Ruling C11: the brief's theta_it and theta_it_longrun); added checks follow the marked line.
# ------------------------------------------------------------------
d <- readRDS(list.files(pattern = "_panel\\.rds$")[1]); tr <- readRDS("truth36.rds")
stopifnot(length(unique(d$firm)) == 1500, length(unique(d$year)) == 10, nrow(d) == 15000)
stopifnot(!any(grepl("omega|org", names(d), ignore.case = TRUE)))                     # the two things the researcher cannot see are not in the analysis data
stopifnot(tr$elas_it > 0, tr$elas_it_longrun > tr$elas_it, tr$share_it > 0, tr$share_it < 0.2)

## ---- added checks --------------------------------------------------------------------------
source("firm_fns.R")
P <- tr$params
fin <- function(x, k = 1L) is.numeric(x) && length(x) == k && all(is.finite(x))
dc <- readRDS("heron_panel_cf.rds"); pr <- readRDS("heron_prices.rds"); va <- readRDS("heron_value.rds")

# seeds: integers, all different, none of chapter 1's (1101 to 1103)
sd <- unlist(P$seed)
stopifnot(all(sd == round(sd)), !anyDuplicated(sd), !any(sd %in% 1101:1103))

# the generators reproduce the saved data from the stored seeds (F1 and F1c come from one draw)
set.seed(P$seed$F1); sim <- sim_heron_panel(P$F1)
stopifnot(identical(sim$panel, d), identical(sim$panel_cf, dc))
set.seed(P$seed$F2); stopifnot(identical(sim_heron_prices(P$F2), pr))
set.seed(P$seed$F3); v3 <- sim_heron_value(P$F3, tr$F1_last_year)
stopifnot(identical(v3$value, va), isTRUE(all.equal(v3$org_usd, tr$F3$org_usd, tolerance = 0)))

# truth fields follow from the parameters
stopifnot(abs(tr$elas_it - P$F1$elas_it) < 1e-15,
          abs(tr$elas_it_longrun - (P$F1$elas_it + P$F1$elas_org)) < 1e-15,
          abs(tr$cf_target - P$F1$elas_it) < 1e-15,                                  # F1c switches organisation capital off; its IT elasticity is the direct one
          abs(tr$price_decline - (exp(P$F2$dlambda) - 1)) < 1e-15, tr$price_decline < 0)
# fix round 1: the matched-model index's expected change follows the incumbents' path; characteristics are
# improve across entry cohorts (fix round 2) and exit does not depend on the pricing noise (parameters only)
stopifnot(abs(tr$matched_expected - (exp(P$F2$dlambda + P$F2$age_premium) - 1)) < 1e-15, P$F2$age_premium > 0,
          all(P$F2$g_x > 0), P$F2$p_exit > 0, is.null(P$F2$b_exit))      # fix round 2: cohorts improve
# seeds of the measurement-error variant and the unconditional F3 Monte Carlo are their own
stopifnot(all(c("F1me", "F1me_mc", "F3_mc_uncond") %in% names(P$seed)))
# share of IT from the DGP's prices and quantities: sum of IT user costs over sum of value added, all firm-years
stopifnot(abs(tr$share_it - sum(d$it_cost) / sum(d$va)) < 1e-12)

# F1 and F1c: same firms, same years, same IT path, labour and capital; only output and the cost columns
# computed from it differ
stopifnot(identical(d[, c("firm", "year", "k", "l", "kit")], dc[, c("firm", "year", "k", "l", "kit")]),
          !isTRUE(all.equal(d$y, dc$y)), !any(grepl("omega|org", names(dc), ignore.case = TRUE)))
stopifnot(all(is.finite(as.matrix(d[, -1]))), all(is.finite(as.matrix(dc[, -1]))))

# the proxy is strictly increasing in productivity at given IT capital (the inversion the control function needs)
stopifnot(P$F1$m_omega > 0, P$F1$m_omega + 2 * P$F1$m_omega2 * min(tr$F1c_omega) > 0)

# price data: models, years 1 to 10, three characteristics, positive prices; value data: one row per firm
stopifnot(setequal(unique(pr$year), 1:10), all(pr$price > 0), all(c("speed", "memory", "storage") %in% names(pr)),
          !anyDuplicated(pr[, c("model", "year")]))
stopifnot(nrow(va) == 1500, !any(grepl("org", names(va), ignore.case = TRUE)), all(va$value > 0))
stopifnot(fin(tr$F3$org_usd, 1500), all(tr$F3$org_usd > 0))
