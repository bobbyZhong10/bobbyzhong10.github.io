# ==================================================================================================
# 21_did_event_studies / 11_pretrend_equiv.R  --  Task 29: long vs short pre-period differences; an
#   equivalence test for pre-trends; its behaviour over repeated samples
#
# (1) Long and short differences. CS ATT(g, t) on lgmv with never-treated controls (the same control set
#     in every period, so the identity below is exact), analytic (influence-function) SEs, no bootstrap:
#       short ("varying" base):   ATT_s(g, t) = [Y_t - Y_{t-1}]_g - [Y_t - Y_{t-1}]_C,   t = 2..g-1
#       long  ("universal" base): ATT_l(g, t) = [Y_t - Y_{g-1}]_g - [Y_t - Y_{g-1}]_C,   t = 1..g-1
#     Identity: ATT_l(g, t) = -sum_{s = t+1}^{g-1} ATT_s(g, s) (long_from_short), every cohort and
#     pre-period. The two sets carry the same information in different bases; their pointwise intervals
#     answer different questions (one month's change against the change since t up to g - 1).
#     Registered for cohort 13: both sets side by side with SEs.
# (2) Equivalence test of H0: max_{e in -12..-2} |beta_e| >= delta against H1: max |beta_e| < delta, with
#     beta_e the CS event-study (dynamic aggregation) coefficients, not-yet-treated controls (the chapter's
#     main specification), base e = -1 (long differences), influence-function covariance. delta =
#     eq_margin(dgp_params) = half the smallest expected cohort ATT (added_fns.R; fixed in thresholds.md
#     before this script first ran; eq_margin reads no file, G24). Test: equiv_tost (intersection-union of
#     per-coefficient TOST, alpha = 0.05); for comparison the folded-normal IU test (Dette and Schumann
#     2024, eq. 4.4) and the stricter margin eq_margin_alt.
# (3) Monte Carlo, R = 300: replication r draws the whole chapter DGP afresh (gen_kestrel, seed 193500 + r)
#     under parallel trends (slopes 0) and with the linear pre-trend cohort_slopes(s*) whose population
#     value of max |beta_e| is exactly delta (the boundary of H0); both scenarios share the seed of the
#     replication (paired). Rates of declaring equivalence with Monte Carlo SEs.
# Seeds: 193501-193800 (Monte Carlo). (1) and (2) use no random numbers.
# Writes: res_pretrend_equiv.rds
# ==================================================================================================
source("added_fns.R")
suppressPackageStartupMessages(library(parallel))
p  <- readRDS("dgp_params.rds"); kp <- readRDS("kestrel_panel.rds")
WINDOW <- -12:-2

## ---- (1) long vs short -------------------------------------------------------------------------
gt_table <- function(base_period) {
  cs <- att_gt(yname = "lgmv", tname = "month", idname = "city_id", gname = "g", data = kp,
               control_group = "nevertreated", clustervars = "city_id", bstrap = FALSE, cband = FALSE,
               base_period = base_period)
  data.table(g = cs$group, t = cs$t, e = cs$t - cs$group, att = cs$att, se = cs$se)
}
short <- gt_table("varying")[t < g]
long  <- gt_table("universal")[t < g]
cmp <- rbindlist(lapply(p$cohort_g, function(gg) {
  s <- short[g == gg][order(t)]; l <- long[g == gg][order(t)]
  stopifnot(length(s$t) == gg - 2, all(s$t == 2:(gg - 1)), length(l$t) == gg - 1, all(l$t == 1:(gg - 1)))
  data.table(g = gg, t = l$t, long = l$att, long_from_short = long_from_short(s$att))
}))
cmp[, diff := long - long_from_short]
ls_res <- list(short = short, long = long, cmp = cmp, identity_maxdiff = max(abs(cmp$diff)),
               control_group = "nevertreated")
cat(sprintf("== Long vs short (never-treated controls): %d cells, max |long - cumulated short| = %.2e ==\n",
            nrow(cmp), ls_res$identity_maxdiff))
g13 <- merge(short[g == 13, .(e, short = att, short_se = se)], long[g == 13, .(e, long = att, long_se = se)],
             by = "e", all = TRUE)
print(g13[order(e)], digits = 4)

## ---- (2) equivalence test on the Kestrel data -----------------------------------------------------
margin <- eq_margin(p); margin_alt <- eq_margin_alt(p)
s_star <- trend_scale_at_margin(p, margin, WINDOW)
nf_star <- cs_noise_free(p, cohort_slopes(s_star), "notyettreated", "universal", "dynamic")
nf_pt   <- cs_noise_free(p, c(0, 0, 0), "notyettreated", "universal", "dynamic")

pre_window <- function(d) {
  u <- cs_pre_dynamic(d, "lgmv", "notyettreated", "universal")
  k <- match(WINDOW, u$e)
  list(e = u$e[k], beta = u$est[k], V = u$V[k, k, drop = FALSE])
}
w <- pre_window(kp)
eq <- list(e = w$e, beta = w$beta, V = w$V, se = sqrt(diag(w$V)), margin = margin, margin_alt = margin_alt,
           test = equiv_tost(w$beta, w$V, margin), folded = equiv_iu_folded(w$beta, w$V, margin),
           alt = equiv_tost(w$beta, w$V, margin_alt), alt_folded = equiv_iu_folded(w$beta, w$V, margin_alt),
           control_group = "notyettreated", base_period = "universal")
cat(sprintf("\n== Equivalence test, e = %d..%d, margin %.6f ==\n", min(WINDOW), max(WINDOW), margin))
print(data.table(e = eq$e, beta = eq$beta, se = eq$se, p_k = eq$test$p_k), digits = 4)
cat(sprintf("IU-TOST p = %.4f -> %s; folded-normal IU p = %.4f; at the stricter margin %.4f: p = %.4f\n",
            eq$test$p, if (eq$test$reject_nonequiv) "equivalence declared" else "equivalence NOT declared",
            eq$folded$p, margin_alt, eq$alt$p))

## ---- (3) Monte Carlo -------------------------------------------------------------------------------
R <- 300L
one_rep <- function(r) {
  setDTthreads(1L)
  out <- lapply(list(pt = c(0, 0, 0), bound = cohort_slopes(s_star)), function(sl) {
    d <- gen_kestrel(p, 193500L + r, slopes = sl)
    ww <- pre_window(d)
    c(tost = equiv_tost(ww$beta, ww$V, margin)$reject_nonequiv,
      folded = equiv_iu_folded(ww$beta, ww$V, margin)$reject_nonequiv,
      maxabs = max(abs(ww$beta)))
  })
  data.table(r = r, pt_tost = out$pt[["tost"]], pt_folded = out$pt[["folded"]], pt_maxabs = out$pt[["maxabs"]],
             bd_tost = out$bound[["tost"]], bd_folded = out$bound[["folded"]], bd_maxabs = out$bound[["maxabs"]])
}
t0 <- proc.time()[["elapsed"]]
reps <- rbindlist(mclapply(seq_len(R), one_rep, mc.cores = max(1L, min(8L, detectCores() - 2L)),
                           mc.preschedule = TRUE))
setorder(reps, r)
mc_time <- proc.time()[["elapsed"]] - t0
rate <- function(x) c(rate = mean(x), mcse = sqrt(mean(x) * (1 - mean(x)) / length(x)))
mc <- list(R = R, seeds = 193500L + seq_len(R), reps = reps,
           rate_pt = rate(reps$pt_tost)[["rate"]], rate_pt_mcse = rate(reps$pt_tost)[["mcse"]],
           rate_bound = rate(reps$bd_tost)[["rate"]], rate_bound_mcse = rate(reps$bd_tost)[["mcse"]],
           rate_pt_folded = rate(reps$pt_folded)[["rate"]], rate_pt_folded_mcse = rate(reps$pt_folded)[["mcse"]],
           rate_bound_folded = rate(reps$bd_folded)[["rate"]], rate_bound_folded_mcse = rate(reps$bd_folded)[["mcse"]],
           maxabs_pt_mean = mean(reps$pt_maxabs), maxabs_bound_mean = mean(reps$bd_maxabs))
cat(sprintf("\n== Monte Carlo (R = %d, %.0f s): share declaring equivalence ==\n", R, mc_time))
cat(sprintf("parallel trends:       IU-TOST %.3f (MCSE %.3f); folded IU %.3f (MCSE %.3f)\n",
            mc$rate_pt, mc$rate_pt_mcse, mc$rate_pt_folded, mc$rate_pt_folded_mcse))
cat(sprintf("pre-trend at margin:   IU-TOST %.3f (MCSE %.3f); folded IU %.3f (MCSE %.3f)\n",
            mc$rate_bound, mc$rate_bound_mcse, mc$rate_bound_folded, mc$rate_bound_folded_mcse))

saveRDS(list(ls = ls_res, eq = eq,
             margin = list(value = margin, alt = margin_alt, expected_cohort_att = expected_cohort_att(p),
                           s_star = s_star, window = WINDOW,
                           nf_star = nf_star, nf_pt = nf_pt,
                           nf_max_at_star = max(abs(nf_star[e %in% WINDOW, value])),
                           nf_max_pt = max(abs(nf_pt[e %in% WINDOW, value]))),
             mc = mc),
        "res_pretrend_equiv.rds")
cat("Saved res_pretrend_equiv.rds\n")
