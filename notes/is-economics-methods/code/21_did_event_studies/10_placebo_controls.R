# ==================================================================================================
# 21_did_event_studies / 10_placebo_controls.R  --  Task 29: added data, placebo outcome, second control group
#
# (1) kestrel_added.rds  = kestrel_panel.rds (unchanged) plus three columns, seed 193001:
#     y_pl       log monthly GMV of the platform's own first-party sales in the city. The commission cut
#                applies only to third-party sellers, so the true effect on y_pl is 0 in every cell:
#                y_pl_it = 7 + 0.8 city_fe_i + u_i + 0.008 t + 0.04 sin(2 pi t / 12) + e_it,
#                u_i ~ N(0, 0.2^2), e AR(1) with rho = 0.35 and innovation sd 0.03 (lgmv's noise).
#                Parallel trends hold exactly (level selection through city_fe only).
#     y_pl_viol  the violation variant, same draw (paired, seed shared): y_pl + s_g t with
#                s = cohort_slopes(s*) = s* (3, 2, 1) for cohorts 13, 19, 25, 0 for never-treated;
#                s* = trend_scale_at_margin(): the confounding trend whose largest pre-period event-study
#                coefficient (CS, not-yet-treated, base e = -1, e = -12..-2) is exactly the equivalence margin.
#     pop        city population, thousands of residents, time-invariant:
#                log pop_i = log(1500) + 2 (city_fe_i - mean city_fe) + 0.8 (m_i - 1) / 0.1 + v_i,
#                v_i ~ N(0, 0.3^2), m_i = tau_mult (the effect multiplier of 01_dgp.R).
#     Draw order after set.seed(193001): u (60), v (60), then the AR(1) noise city by city.
#     truth19_added.rds: cell-level effects with pop, the unit- and population-weighted true ATTs, the
#     placebo truths, the margin and s* (from the DGP constants only).
# (2) Placebo outcome: CS simple ATT on y_pl and on y_pl_viol (not-yet-treated controls, the call of
#     04_modern.R); the population value of the estimator on the violation trend (noise-free CS).
# (3) Second control group: CS simple ATT on lgmv with not-yet-treated (baseline, recomputed here with the
#     same call; no stored SE is used) and with never-treated controls; the SE of their difference from
#     the influence functions; group ATTs with analytic SEs.
# Estimand of (2) and (3): CS simple aggregation = the average of tau_it over all treated city-months
# (truth.rds$true_att_simple for lgmv; 0 for y_pl).
# Seeds: 193001 (data); 193021 (multiplier bootstrap, set before each att_gt); 193101, 193201, 193301
#   (the same fits again, SE ranges, G22).
# Writes: kestrel_added.rds, truth19_added.rds, res_placebo_cg.rds
# ==================================================================================================
source("added_fns.R")
p  <- readRDS("dgp_params.rds"); kp <- readRDS("kestrel_panel.rds"); tr <- readRDS("truth.rds")
SENS <- c(193101L, 193201L, 193301L)

## ---- (1) data ----------------------------------------------------------------------------------
margin <- eq_margin(p); margin_alt <- eq_margin_alt(p)
s_star <- trend_scale_at_margin(p, margin)
slopes <- cohort_slopes(s_star)

set.seed(193001)
cty <- unique(kp[, .(city_id, g, city_fe, tau_mult)])[order(city_id)]
cty[, u_pl := rnorm(.N, 0, 0.2)]
cty[, v_pop := rnorm(.N, 0, 0.3)]
cty[, pop := exp(log(1500) + 2 * (city_fe - mean(city_fe)) + 0.8 * (tau_mult - 1) / p$mult_sd + v_pop)]
ka <- merge(copy(kp), cty[, .(city_id, u_pl, pop)], by = "city_id")
setkey(ka, city_id, month)
ka[, eps_pl := {
  e <- numeric(.N)
  e[1] <- rnorm(1, 0, 0.03 / sqrt(1 - 0.35^2))
  for (s in 2:.N) e[s] <- 0.35 * e[s - 1] + rnorm(1, 0, 0.03)
  e
}, by = city_id]
ka[, y_pl := 7 + 0.8 * city_fe + u_pl + 0.008 * month + 0.04 * sin(2 * pi * month / 12) + eps_pl]
ka[, y_pl_viol := y_pl + ifelse(g == 0, 0, slopes[match(g, p$cohort_g)]) * month]
ka[, c("u_pl", "eps_pl") := NULL]
stopifnot(identical(ka$lgmv, kp[order(city_id, month)]$lgmv))
saveRDS(ka, "kestrel_added.rds")

cell <- ka[, .(city_id, month, g, D, event_time, tau_true, pop)]
att_unit <- cell[D == 1, mean(tau_true)]
att_pop  <- cell[D == 1, sum(pop * tau_true) / sum(pop)]
taubar   <- cell[D == 1, .(taubar = mean(tau_true), pop = pop[1]), by = city_id]
pl_viol_target <- cs_noise_free(p, slopes, "notyettreated", "varying", "simple")
truth2 <- list(cell = cell, att_unit = att_unit, att_pop = att_pop, taubar = taubar,
               cor_pop_effect = cor(taubar$pop, taubar$taubar),
               cor_logpop_effect = cor(log(taubar$pop), taubar$taubar),
               pl_true = 0, pl_viol_target = pl_viol_target, pl_viol_slopes = slopes,
               margin = margin, margin_alt = margin_alt, s_star = s_star,
               expected_cohort_att = expected_cohort_att(p),
               pop_params = list(base = 1500, a = 2, c = 0.8, sd = 0.3),
               pl_params = list(level = 7, load_cityfe = 0.8, sd_u = 0.2, trend = 0.008, season = 0.04,
                                ar_rho = 0.35, ar_sd = 0.03),
               seed = 193001L)
stopifnot(abs(att_unit - tr$true_att_simple) < 1e-15)
saveRDS(truth2, "truth19_added.rds")
cat(sprintf("kestrel_added.rds: %d rows; margin %.6f, s* %.7f; true ATT unit %.5f, pop %.5f\n",
            nrow(ka), margin, s_star, att_unit, att_pop))

## ---- (2)-(3) CS fits ---------------------------------------------------------------------------
fit_all <- function(yname, control_group) {
  f <- cs_fit(ka, yname, control_group, seed = 193021L)
  f$se_sens <- vapply(SENS, function(s) cs_fit(ka, yname, control_group, seed = s)$se, numeric(1))
  f
}
pack <- function(f) f[c("est", "se", "lo", "hi", "se_an", "se_sens")]
pl      <- fit_all("y_pl", "notyettreated")
pl_viol <- fit_all("y_pl_viol", "notyettreated")
cg_nyt  <- fit_all("lgmv", "notyettreated")
cg_nev  <- fit_all("lgmv", "nevertreated")
# difference never - not-yet: both aggregates are averages over the same 60 cities, so the SE of the
# difference is the SE of the difference of the two influence functions (analytic)
d_inf <- cg_nev$inf - cg_nyt$inf
cg_diff <- list(est = cg_nev$est - cg_nyt$est, se_an = sqrt(sum(d_inf^2)) / length(d_inf))

group_att <- function(control_group) {
  cs <- att_gt(yname = "lgmv", tname = "month", idname = "city_id", gname = "g", data = ka,
               control_group = control_group, clustervars = "city_id", bstrap = FALSE, cband = FALSE)
  a <- aggte(cs, type = "group", bstrap = FALSE)
  data.table(g = a$egt, est = a$att.egt, se_an = a$se.egt)
}
grp <- list(nyt = group_att("notyettreated"), nev = group_att("nevertreated"))

res <- list(pl = pack(pl), pl_viol = c(pack(pl_viol), list(target = pl_viol_target)),
            cg_nyt = pack(cg_nyt), cg_nev = pack(cg_nev), cg_diff = cg_diff, group = grp,
            truth = tr$true_att_simple, truth_by_g = tr$true_att_by_g,
            seeds = list(data = 193001L, boot = 193021L, sens = SENS),
            versions = c(did = as.character(packageVersion("did")), BMisc = as.character(packageVersion("BMisc"))))
saveRDS(res, "res_placebo_cg.rds")

show <- function(lbl, f) cat(sprintf("%-34s %8.5f  SE %.5f  [%8.5f, %8.5f]  analytic SE %.5f  SE over sens. seeds %.5f-%.5f\n",
                                     lbl, f$est, f$se, f$lo, f$hi, f$se_an, min(f$se_sens), max(f$se_sens)))
cat("\n== Placebo outcome and second control group (CS simple ATT) ==\n")
show("placebo y_pl (truth 0)", pl)
show(sprintf("placebo y_pl_viol (target %.5f)", pl_viol_target), pl_viol)
show(sprintf("lgmv, not-yet-treated (truth %.5f)", tr$true_att_simple), cg_nyt)
show("lgmv, never-treated", cg_nev)
cat(sprintf("never minus not-yet: %.5f (analytic SE %.5f)\n", cg_diff$est, cg_diff$se_an))
print(grp)
cat("Saved kestrel_added.rds, truth19_added.rds, res_placebo_cg.rds\n")
