# ==================================================================================================
# 21_did_event_studies / 12_panelmatch_weights.R  --  Task 29: matching on treatment history (PanelMatch);
#   unit-weighted against population-weighted ATT
#
# (1) PanelMatch 3.1.6: PanelMatch(lag = 4, refinement.method = "none", qoi = "att", lead = 0:5,
#     match.missing = TRUE, forbid.treatment.reversal = FALSE) on PanelData(unit.id = "city_id",
#     time.id = "month", treatment = "D", outcome = "lgmv"); PanelEstimate(se.method = "bootstrap",
#     number.iterations = 1000), per lead and pooled over the lead window. The interval is the package's
#     (percentile of the block-bootstrap estimates).
#     Treated observations: (i, g_i), the month each of the 52 treated cities adopts. Matched set of (i, g_i):
#     the cities with the same treatment history over g_i - 4..g_i - 1 (all untreated) that are untreated
#     at g_i, i.e. the not-yet-treated cities at g_i, equal weights (no refinement). Estimator at lead f:
#     mean over treated observations of (Y_{i, g_i + f} - Y_{i, g_i - 1}) minus the matched-set mean of the
#     same difference. Leads 0..5 end before the next cohort adopts (cohorts are six months apart), so no
#     matched control is treated in the lead window (checked below).
#     Estimand: delta(f) = mean over treated observations with a non-empty matched set of tau_{i, g_i + f};
#     pooled = mean of delta(0..5) (PanelEstimate's pooled estimate is the mean of the lead estimates,
#     checked below). True values from truth19_added.rds on exactly these matched sets.
#     Comparison rows on the same data: refinement.method = "mahalanobis" on I(lag(lgmv, 1:4)),
#     size.match = 5 (same treated observations, same estimand); CS dynamic aggregation (not-yet-treated,
#     base g - 1) at e = 0..5 and its mean.
# (2) Weighting. Unit-weighted target: the average of tau_it over treated city-months, every city equal
#     (truth.rds$true_att_simple). Population-weighted target: sum pop_i tau_it D_it / sum pop_i D_it
#     (truth19_added.rds). Estimates: CS simple aggregation, not-yet-treated controls, without and with
#     weightsname = "pop" (did's sampling weights; time-invariant). SE of their difference from the two
#     influence functions (same 60 cities; analytic).
# Seeds: 193011 (PanelMatch bootstrap, set before each PanelEstimate); 193031 (multiplier bootstrap of the
#   two CS fits); 193101, 193201, 193301 (all bootstraps again, SE ranges, G22).
# Fix round 1 (seeds 193041, 193800 + r for r = 1..200): see the block before saveRDS.
# Writes: res_panelmatch.rds
# ==================================================================================================
source("added_fns.R")
suppressPackageStartupMessages(library(PanelMatch))
ka <- readRDS("kestrel_added.rds"); t2 <- readRDS("truth19_added.rds"); tr <- readRDS("truth.rds")
SENS <- c(193101L, 193201L, 193301L); LAG <- 4L; LEADS <- 0:5; B <- 1000L

## ---- (1) PanelMatch ----------------------------------------------------------------------------
df <- as.data.frame(ka[, .(city_id = as.integer(city_id), month = as.integer(month), D = as.integer(D), lgmv)])
pd <- PanelData(panel.data = df, unit.id = "city_id", time.id = "month", treatment = "D", outcome = "lgmv")
match_sets <- function(refine) {
  if (refine == "none")
    PanelMatch(panel.data = pd, lag = LAG, refinement.method = "none", qoi = "att", lead = LEADS,
               match.missing = TRUE, forbid.treatment.reversal = FALSE)
  else
    PanelMatch(panel.data = pd, lag = LAG, refinement.method = "mahalanobis", qoi = "att", lead = LEADS,
               covs.formula = ~ I(lag(lgmv, 1:4)), size.match = 5, match.missing = TRUE,
               forbid.treatment.reversal = FALSE)
}
sm_mat <- function(pe) { s <- summary(pe); if (is.list(s) && !is.null(s$summary)) s$summary else s }
estimate <- function(sets, pooled, seed) {
  set.seed(seed)
  pe <- PanelEstimate(sets = sets, panel.data = pd, se.method = "bootstrap", number.iterations = B,
                      pooled = pooled)
  m <- sm_mat(pe)
  data.table(est = m[, "estimate"], se = m[, "std.error"], lo = m[, "2.5%"], hi = m[, "97.5%"])
}
cell <- t2$cell
tau_at <- function(i, t) cell[.(i, t), on = .(city_id, month), tau_true]
pm_block <- function(refine) {
  pmo <- match_sets(refine)
  ms <- pmo$att
  key <- do.call(rbind, strsplit(names(ms), ".", fixed = TRUE))
  tobs <- data.table(i = as.integer(key[, 1]), t = as.integer(key[, 2]),
                     size = vapply(ms, function(s) sum(attr(s, "weights") > 0), numeric(1)))
  ne <- tobs[size > 0]
  # true effect of each treated observation at each lead, and the matched controls' effects
  truth_f <- vapply(LEADS, function(f) mean(mapply(function(i, t) tau_at(i, t + f), ne$i, ne$t)), numeric(1))
  ctrl_tau <- max(vapply(seq_along(ms), function(k) {
    w <- attr(ms[[k]], "weights"); ids <- as.integer(names(w)[w > 0])
    if (!length(ids)) return(0)
    max(abs(vapply(LEADS, function(f) max(abs(tau_at(ids, tobs$t[k] + f))), numeric(1))))
  }, numeric(1)))
  leads <- estimate(pmo, FALSE, 193011L)
  pooled <- estimate(pmo, TRUE, 193011L)
  sens_leads <- lapply(SENS, function(s) estimate(pmo, FALSE, s)$se)
  sens_pooled <- vapply(SENS, function(s) estimate(pmo, TRUE, s)$se, numeric(1))
  leads[, `:=`(f = LEADS, truth = truth_f,
               se_rng_lo = do.call(pmin, sens_leads), se_rng_hi = do.call(pmax, sens_leads))]
  list(refine = refine, n_treated = nrow(tobs), n_nonempty = nrow(ne), share_dropped = 1 - nrow(ne) / nrow(tobs),
       set_size_min = min(ne$size), set_size_max = max(ne$size), set_size_mean = mean(ne$size),
       treated_obs = tobs, leads = leads,
       pooled = list(est = pooled$est, se = pooled$se, lo = pooled$lo, hi = pooled$hi, se_sens = sens_pooled),
       truth_pooled = mean(truth_f), controls_tau_max_abs = ctrl_tau)
}
pm   <- pm_block("none")
pm_m <- pm_block("mahalanobis")
stopifnot(abs(pm$pooled$est - mean(pm$leads$est)) < 1e-12)
cs_dyn <- cs_pre_dynamic(ka, "lgmv", "notyettreated", "varying")
cs_e <- data.table(e = cs_dyn$e, est = cs_dyn$est)[e %in% LEADS]

cat("== PanelMatch (lag 4, leads 0-5) ==\n")
cat(sprintf("treated observations %d, with non-empty matched set %d (share dropped %.3f); set size %d-%d\n",
            pm$n_treated, pm$n_nonempty, pm$share_dropped, pm$set_size_min, pm$set_size_max))
print(pm$leads, digits = 4)
cat(sprintf("pooled: %.5f (SE %.5f) [%.5f, %.5f], truth %.5f; SE over sens. seeds %.5f-%.5f\n",
            pm$pooled$est, pm$pooled$se, pm$pooled$lo, pm$pooled$hi, pm$truth_pooled,
            min(pm$pooled$se_sens), max(pm$pooled$se_sens)))
cat(sprintf("mahalanobis-refined pooled: %.5f (SE %.5f) [%.5f, %.5f]\n", pm_m$pooled$est, pm_m$pooled$se,
            pm_m$pooled$lo, pm_m$pooled$hi))
cat(sprintf("CS not-yet dynamic, mean over e = 0..5: %.5f (PanelMatch minus CS: %.2e)\n",
            mean(cs_e$est), pm$pooled$est - mean(cs_e$est)))

## ---- (2) weighting ---------------------------------------------------------------------------------
wfit <- function(wname) {
  f <- cs_fit(ka, "lgmv", "notyettreated", seed = 193031L, weightsname = wname)
  f$se_sens <- vapply(SENS, function(s) cs_fit(ka, "lgmv", "notyettreated", seed = s, weightsname = wname)$se,
                      numeric(1))
  f
}
w_unit <- wfit(NULL); w_pop <- wfit("pop")
d_inf <- w_pop$inf - w_unit$inf
pop_c <- unique(ka[, .(city_id, pop)])$pop
wt <- list(unit = w_unit[c("est", "se", "lo", "hi", "se_an", "se_sens")],
           pop = w_pop[c("est", "se", "lo", "hi", "se_an", "se_sens")],
           truth_unit = tr$true_att_simple, truth_pop = t2$att_pop, truth_gap = t2$att_pop - tr$true_att_simple,
           w_min = 0.1 * tr$true_att_simple,
           diff = list(est = w_pop$est - w_unit$est, se_an = sqrt(sum(d_inf^2)) / length(d_inf)),
           cor_pop_effect = t2$cor_pop_effect, cor_logpop_effect = t2$cor_logpop_effect,
           ess = sum(pop_c)^2 / sum(pop_c^2), pop_median = median(pop_c), pop_min = min(pop_c), pop_max = max(pop_c))
cat("\n== Unit- and population-weighted ATT (CS simple, not-yet-treated) ==\n")
cat(sprintf("unit: %.5f (SE %.5f) [%.5f, %.5f], truth %.5f\npop:  %.5f (SE %.5f) [%.5f, %.5f], truth %.5f\n",
            w_unit$est, w_unit$se, w_unit$lo, w_unit$hi, wt$truth_unit,
            w_pop$est, w_pop$se, w_pop$lo, w_pop$hi, wt$truth_pop))
cat(sprintf("difference of estimates %.5f (analytic SE %.5f); of truths %.5f; corr(pop, unit effect) %.3f; ESS %.1f\n",
            wt$diff$est, wt$diff$se_an, wt$truth_gap, wt$cor_pop_effect, wt$ess))

## ---- fix round 1 ------------------------------------------------------------------------------------
## (a) Every SE method PanelEstimate offers (?PanelEstimate, PanelMatch 3.1.6): "bootstrap" (above; the only
## method for the pooled estimate), "conditional" and "unconditional" (analytic, per lead; the help says
## the conditional method assumes independence across units but not across time, the unconditional one
## makes no such assumption). The package's bootstrap (PanelMatch:::handle_bootstrap) resamples units but
## keeps each unit's full-sample weighted outcome sum (matched sets and weights fixed), so in a resample
## the control weights of a set no longer sum to one and the common month effects between g - 1 and g + f
## stop cancelling: a plausible reason why its SE exceeds the estimator's sampling spread here (the Monte
## Carlo below measures it). Interval used for the assertion (thresholds.md, fix round 1): the city-cluster
## bootstrap of pm_point (added_fns.R), matched sets re-formed in every resample, seed 193041.
pkg_se <- function(method) {
  pe <- PanelEstimate(sets = match_sets("none"), panel.data = pd, se.method = method)
  m <- sm_mat(pe)
  data.table(f = LEADS, est = m[, "estimate"], se = m[, "std.error"], lo = m[, "2.5%"], hi = m[, "97.5%"])
}
pm$cond <- pkg_se("conditional"); pm$uncond <- pkg_se("unconditional")
pm$cluster <- pm_cluster_boot(ka, 1000L, 193041L, LEADS)
pm$cluster$se_sens <- vapply(SENS, function(s) pm_cluster_boot(ka, 1000L, s, LEADS)$se, numeric(1))
pm$if_mean <- cs_if_mean(ka, LEADS)
cat(sprintf("\n== PanelMatch SEs on the registered sample (pooled) ==\npackage bootstrap %.5f; city-cluster bootstrap %.5f [%.5f, %.5f]; influence function %.5f [%.5f, %.5f]\n",
            pm$pooled$se, pm$cluster$se, pm$cluster$lo, pm$cluster$hi, pm$if_mean$se, pm$if_mean$lo, pm$if_mean$hi))
cat("lead 0 SEs: package bootstrap", round(pm$leads$se[1], 5), " conditional", round(pm$cond$se[1], 5),
    " unconditional", round(pm$uncond$se[1], 5), " cluster", round(pm$cluster$leads$se[1], 5),
    " IF", round(pm$if_mean$lead0$se, 5), "\n")

## (b) concentration of the weighted influence function (why did's IQR-scale bootstrap SE exceeds the sd)
top5 <- function(inf) { s2 <- sort(inf^2, decreasing = TRUE); sum(s2[1:5]) / sum(s2) }
wt$top5_share_pop <- top5(w_pop$inf); wt$top5_share_unit <- top5(w_unit$inf)

## (c) Monte Carlo, R = 200, seeds 193800 + r. One replication = a fresh draw of the whole chapter DGP
## (gen_kestrel), then in the same stream the placebo outcome, its violation variant (slopes of 10) and the
## population (add_placebo_pop), then the replication's bootstrap draws. Recorded per replication:
## PanelMatch pooled and lead-0 estimates with their truths and every SE (package bootstrap, conditional,
## unconditional, city-cluster bootstrap, influence function); the placebo intervals (CS not-yet-treated
## simple, multiplier bootstrap as registered; analytic for comparison); the population gap.
p <- readRDS("dgp_params.rds")
mc_rep <- function(r) {
  setDTthreads(1L)
  d0 <- gen_kestrel(p, 193800L + r)
  d <- add_placebo_pop(d0, p, t2$pl_viol_slopes)
  pl  <- cs_fit(d, "y_pl", "notyettreated")
  plv <- cs_fit(d, "y_pl_viol", "notyettreated")
  dfr <- as.data.frame(d[, .(city_id = as.integer(city_id), month = as.integer(month), D = as.integer(D), lgmv)])
  pdr <- PanelData(panel.data = dfr, unit.id = "city_id", time.id = "month", treatment = "D", outcome = "lgmv")
  sets <- PanelMatch(panel.data = pdr, lag = LAG, refinement.method = "none", qoi = "att", lead = LEADS,
                     match.missing = TRUE, forbid.treatment.reversal = FALSE)
  bp <- sm_mat(PanelEstimate(sets = sets, panel.data = pdr, se.method = "bootstrap", number.iterations = B, pooled = TRUE))
  bl <- sm_mat(PanelEstimate(sets = sets, panel.data = pdr, se.method = "bootstrap", number.iterations = B))
  cn <- sm_mat(PanelEstimate(sets = sets, panel.data = pdr, se.method = "conditional"))
  un <- sm_mat(PanelEstimate(sets = sets, panel.data = pdr, se.method = "unconditional"))
  cl <- pm_cluster_boot(d, 1000L, NULL, LEADS)
  im <- cs_if_mean(d, LEADS)
  tr_f <- vapply(LEADS, function(f) d[D == 1 & event_time == f, mean(tau_true)], numeric(1))
  au <- d[D == 1, mean(tau_true)]; ap <- d[D == 1, sum(pop * tau_true) / sum(pop)]
  cv <- function(lo, hi, v) as.numeric(lo <= v & v <= hi)
  data.table(r = r, est = cl$est, truth = mean(tr_f), est0 = cl$leads$est[1], truth0 = tr_f[1],
             se_boot = bp[1, "std.error"], cov_boot = cv(bp[1, "2.5%"], bp[1, "97.5%"], mean(tr_f)),
             se_cl = cl$se, cov_cl = cv(cl$lo, cl$hi, mean(tr_f)),
             se_if = im$se, cov_if = cv(im$lo, im$hi, mean(tr_f)),
             se0_boot = bl[1, "std.error"], cov0_boot = cv(bl[1, "2.5%"], bl[1, "97.5%"], tr_f[1]),
             se0_cond = cn[1, "std.error"], cov0_cond = cv(cn[1, "2.5%"], cn[1, "97.5%"], tr_f[1]),
             se0_uncond = un[1, "std.error"], cov0_uncond = cv(un[1, "2.5%"], un[1, "97.5%"], tr_f[1]),
             se0_cl = cl$leads$se[1], cov0_cl = cv(cl$leads$lo[1], cl$leads$hi[1], tr_f[1]),
             se0_if = im$lead0$se, cov0_if = cv(im$lead0$lo, im$lead0$hi, tr_f[1]),
             pkg_minus_own = bp[1, "estimate"] - cl$est,
             pl_cover = cv(pl$lo, pl$hi, 0), pl_cover_an = cv(pl$est - qnorm(0.975) * pl$se_an, pl$est + qnorm(0.975) * pl$se_an, 0),
             plv_excl = 1 - cv(plv$lo, plv$hi, 0), plv_est = plv$est,
             gap = ap - au, below_wmin = as.numeric(ap - au < 0.1 * au))
}
suppressPackageStartupMessages(library(parallel))
t_mc <- proc.time()[["elapsed"]]
reps <- rbindlist(mclapply(1:200, mc_rep, mc.cores = max(1L, min(8L, detectCores() - 2L)), mc.preschedule = TRUE))
setorder(reps, r)
cat(sprintf("\nMonte Carlo: %.0f s\n", proc.time()[["elapsed"]] - t_mc))
stopifnot(nrow(reps) == 200L, max(abs(reps$pkg_minus_own)) < 1e-10)
rt <- function(x) c(mean(x), sqrt(mean(x) * (1 - mean(x)) / length(x)))
mcl <- list(R = 200L, seeds = 193800L + 1:200, reps = reps,
            sd_err_pooled = sd(reps$est - reps$truth), sd_err_lead0 = sd(reps$est0 - reps$truth0),
            mean_err_pooled = mean(reps$est - reps$truth))
for (nm in c("boot", "cl", "if")) {
  mcl[[paste0("mean_se_", nm)]] <- mean(reps[[paste0("se_", nm)]])
  x <- rt(reps[[paste0("cov_", nm)]]); mcl[[paste0("cover_", nm)]] <- x[1]; mcl[[paste0("cover_", nm, "_mcse")]] <- x[2]
}
for (nm in c("boot", "cond", "uncond", "cl", "if")) {
  mcl[[paste0("mean_se0_", nm)]] <- mean(reps[[paste0("se0_", nm)]])
  x <- rt(reps[[paste0("cov0_", nm)]]); mcl[[paste0("cover0_", nm)]] <- x[1]; mcl[[paste0("cover0_", nm, "_mcse")]] <- x[2]
}
x <- rt(reps$pl_cover); mcl$pl_cover_valid <- x[1]; mcl$pl_cover_valid_mcse <- x[2]
x <- rt(reps$pl_cover_an); mcl$pl_cover_valid_an <- x[1]; mcl$pl_cover_valid_an_mcse <- x[2]
x <- rt(reps$plv_excl); mcl$pl_excl_viol <- x[1]; mcl$pl_excl_viol_mcse <- x[2]
mcl$plv_mean_est <- mean(reps$plv_est)
x <- rt(reps$below_wmin); mcl$gap_below_wmin <- x[1]; mcl$gap_below_wmin_mcse <- x[2]
mcl$gap_mean <- mean(reps$gap); mcl$gap_min <- min(reps$gap); mcl$gap_max <- max(reps$gap)
cat(sprintf("PanelMatch pooled: sd of error %.5f; mean SE package boot %.5f, cluster %.5f, IF %.5f; coverage %.3f / %.3f / %.3f\n",
            mcl$sd_err_pooled, mcl$mean_se_boot, mcl$mean_se_cl, mcl$mean_se_if, mcl$cover_boot, mcl$cover_cl, mcl$cover_if))
cat(sprintf("lead 0: sd of error %.5f; mean SE boot %.5f cond %.5f uncond %.5f cluster %.5f IF %.5f; coverage %.3f %.3f %.3f %.3f %.3f\n",
            mcl$sd_err_lead0, mcl$mean_se0_boot, mcl$mean_se0_cond, mcl$mean_se0_uncond, mcl$mean_se0_cl, mcl$mean_se0_if,
            mcl$cover0_boot, mcl$cover0_cond, mcl$cover0_uncond, mcl$cover0_cl, mcl$cover0_if))
cat(sprintf("placebo: covers 0 %.3f (MCSE %.3f); violation excludes 0 %.3f (MCSE %.3f); gap below w_min %.3f\n",
            mcl$pl_cover_valid, mcl$pl_cover_valid_mcse, mcl$pl_excl_viol, mcl$pl_excl_viol_mcse, mcl$gap_below_wmin))

saveRDS(list(pm = pm, pm_maha = pm_m, cs_e0to5 = cs_e, wt = wt, mc = mcl,
             seeds = list(pm = 193011L, wt = 193031L, sens = SENS),
             versions = c(PanelMatch = as.character(packageVersion("PanelMatch")),
                          did = as.character(packageVersion("did")))),
        "res_panelmatch.rds")
cat("Saved res_panelmatch.rds\n")
