# ------------------------------------------------------------------
# 03_production.R -- block F1: the output elasticity of IT capital on the Heron panel.
#   (1) levels OLS of y on k, l, kit and year dummies, against IT's factor share and the direct elasticity;
#   (2) OLS on 1-, 3-, 5- and 7-year differences (end-year dummies), against the direct and long-run elasticities;
#   (3) on F1c (organisation capital switched off): levels OLS and the control function (cf_estimate), against
#       F1c's elasticity.
#   Fix round 1 adds: (4) the exact Frisch-Waugh split of the levels and difference coefficients into the direct
#       elasticity, omitted organisation capital, productivity and output noise (fw_decompose, using the hidden
#       productivity and organisation capital in truth36), on the registered panel and in every replication;
#       (5) the control function run on the MAIN panel (organisation capital on); (6) the measurement-error variant
#       F1me (report only): organisation capital and the productivity channel off, classical error in measured IT
#       capital with sd 0.10 and 0.20, difference coefficients at 1, 3, 5, 7 years. Its registered draw uses seed
#       3604 and its Monte Carlo (R = 1000) seed 3614; the two error sizes share one draw (a paired variant).
# Estimates on the registered data (02_dgp.R) come with conventional OLS standard errors. Inference for every
# estimator is the simulation range: R = 1000 fresh draws of the whole DGP (both panels from one draw, as in
# 02_dgp.R), the 2.5% and 97.5% quantiles of the estimates; Monte Carlo standard errors of the replication means
# are sd / sqrt(R). Seed of this Monte Carlo block: 3611 (truth36$params$seed$F1_mc).
# Reads heron_panel.rds, heron_panel_cf.rds, truth36.rds; writes res_prod.rds.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("firm_fns.R")
d <- readRDS("heron_panel.rds"); dc <- readRDS("heron_panel_cf.rds"); tr <- readRDS("truth36.rds")
P <- tr$params
lens <- c("1", "3", "5", "7")

## ---- estimates on the registered data ----------------------------------------------------------
lev <- levels_ols(d)
dif <- lapply(setNames(as.integer(lens), lens), function(l) long_diff_ols(d, l))
lev_c <- levels_ols(dc)
cf <- cf_estimate(dc, degree = 3L)
cf_grid <- seq(-0.05, 0.20, by = 0.0025)
cf_Q <- vapply(cf_grid, cf$Q, numeric(1))                  # the objective along a grid (figure, text)
hidden <- tr$hidden
dec_lev <- fw_decompose(d, hidden, P$F1, 0L)
dec_dif <- lapply(setNames(as.integer(lens), lens), function(l) fw_decompose(d, hidden, P$F1, l))
cf_main <- cf_estimate(d, degree = 3L)                     # control function on the main panel

## ---- Monte Carlo: R fresh draws of the whole DGP -----------------------------------------------
R <- 1000L
stopifnot(P$seed$F1_mc == 3611)
set.seed(3611)
t0 <- proc.time()[["elapsed"]]
mc <- t(vapply(seq_len(R), function(r) {
  s <- sim_heron_panel(P$F1)
  lc <- levels_ols(s$panel_cf)
  c(share = sum(s$panel$it_cost) / sum(s$panel$va),
    lev = levels_ols(s$panel)$b_it,
    setNames(vapply(as.integer(lens), function(l) long_diff_ols(s$panel, l)$b_it, numeric(1)), paste0("d", lens)),
    lev_c = lc$b_it, lev_c_se = lc$se_it,
    cf = cf_estimate(s$panel_cf, degree = 3L)$elas_it,
    # fix round 1: deterministic additions computed on the same draw (the random stream is unchanged)
    unlist(fw_decompose(s$panel, s$hidden, P$F1, 0L)[c("org", "prod", "noise")]),
    unlist(lapply(as.integer(lens), function(l) setNames(unlist(fw_decompose(s$panel, s$hidden, P$F1, l)[c("org", "prod", "noise")]),
                                                           paste0(c("org", "prod", "noise"), "_d", l)))),
    cf_main = cf_estimate(s$panel, degree = 3L)$elas_it)
}, numeric(25)))
mc_secs <- proc.time()[["elapsed"]] - t0

q <- function(x) unname(quantile(x, c(0.025, 0.975), type = 7))
summ <- function(x, est) list(range = q(x), mean = mean(x), sd = sd(x), mcse = sd(x) / sqrt(length(x)),
                              pctile = mean(x <= est))     # share of replications at or below the registered estimate
target <- tr$cf_target

ratio <- mc[, "lev"] / mc[, "share"]
res <- list(
  levels = c(list(b_it = lev$b_it, se_it = lev$se_it, b_k = lev$b_k, se_k = lev$se_k, b_l = lev$b_l, se_l = lev$se_l,
                  n = lev$n, reps = R), summ(mc[, "lev"], lev$b_it)),
  diff = list(
    b_it = vapply(dif, `[[`, numeric(1), "b_it"), se_it = vapply(dif, `[[`, numeric(1), "se_it"),
    b_k = vapply(dif, `[[`, numeric(1), "b_k"), b_l = vapply(dif, `[[`, numeric(1), "b_l"),
    n = vapply(dif, `[[`, numeric(1), "n"),
    range = setNames(lapply(lens, function(l) q(mc[, paste0("d", l)])), lens),
    mean = setNames(lapply(lens, function(l) mean(mc[, paste0("d", l)])), lens),
    sd = setNames(lapply(lens, function(l) sd(mc[, paste0("d", l)])), lens),
    mcse = setNames(lapply(lens, function(l) sd(mc[, paste0("d", l)]) / sqrt(R)), lens),
    pctile = setNames(lapply(lens, function(l) mean(mc[, paste0("d", l)] <= dif[[l]]$b_it)), lens),
    share_increasing = mean(apply(mc[, paste0("d", lens)], 1, function(b) all(diff(b) > 0))),
    reps = R),
  levels_c = c(list(b_it = lev_c$b_it, se_it = lev_c$se_it, n = lev_c$n,
                    # share of replications whose conventional 95% OLS interval covers the target
                    ci_cover_share = mean(abs(mc[, "lev_c"] - target) <= qnorm(0.975) * mc[, "lev_c_se"])),
               summ(mc[, "lev_c"], lev_c$b_it)),
  cf = c(list(elas_it = cf$elas_it, objective = cf$objective, beta_k = cf$beta_k, beta_l = cf$beta_l,
              n_step1 = cf$n_step1, n_step2 = cf$n_step2, degree = 3L, reps = R,
              # share of replications in which estimate -/+ 1.96 x (replication sd) covers the target
              cover_share = mean(abs(mc[, "cf"] - target) <= qnorm(0.975) * sd(mc[, "cf"])),
              # share of replications in which the control function is closer to the target than levels OLS
              closer_share = mean(abs(mc[, "cf"] - target) < abs(mc[, "lev_c"] - target)),
              grid = cf_grid, Q = cf_Q),
         summ(mc[, "cf"], cf$elas_it)),
  share = list(value = tr$share_it, range = q(mc[, "share"]), mean = mean(mc[, "share"])),
  # levels coefficient over factor share: registered value, its conventional standard error (se of the
  # coefficient over the share, the share being computed, not estimated) and its simulation range
  ratio = list(value = lev$b_it / tr$share_it, se = lev$se_it / tr$share_it, range = q(ratio), mean = mean(ratio)),
  mc = mc)

## ---- fix round 1: decompositions and the control function on the main panel ------------------------
dpart <- function(name) setNames(lapply(lens, function(l) dec_dif[[l]][[name]]), lens)
dmc <- function(name) setNames(lapply(lens, function(l) mean(mc[, paste0(name, "_d", l)])), lens)
rise <- res$diff$b_it[["7"]] - res$diff$b_it[["1"]]
res$decomp <- list(
  levels = dec_lev[c("b", "direct", "org", "prod", "noise")],
  levels_mc = list(org = mean(mc[, "org"]), prod = mean(mc[, "prod"]), noise = mean(mc[, "noise"]),
                   org_sd = sd(mc[, "org"]), prod_sd = sd(mc[, "prod"])),
  diff = list(org = dpart("org"), prod = dpart("prod"), noise = dpart("noise")),
  diff_mc = list(org = dmc("org"), prod = dmc("prod"), noise = dmc("noise")),
  # shares of the rise from 1 to 7 years, registered panel: (part(7) - part(1)) / (b(7) - b(1))
  rise = rise,
  rise_share_org = (dec_dif[["7"]]$org - dec_dif[["1"]]$org) / rise,
  rise_share_prod = (dec_dif[["7"]]$prod - dec_dif[["1"]]$prod) / rise,
  rise_share_noise = (dec_dif[["7"]]$noise - dec_dif[["1"]]$noise) / rise)
rise_mc <- res$diff$mean[["7"]] - res$diff$mean[["1"]]
res$decomp$rise_mc <- rise_mc
res$decomp$rise_mc_share_org <- (res$decomp$diff_mc$org[["7"]] - res$decomp$diff_mc$org[["1"]]) / rise_mc
res$decomp$rise_mc_share_prod <- (res$decomp$diff_mc$prod[["7"]] - res$decomp$diff_mc$prod[["1"]]) / rise_mc
res$cf_main <- c(list(elas_it = cf_main$elas_it, objective = cf_main$objective, reps = R), summ(mc[, "cf_main"], cf_main$elas_it))

## ---- fix round 1: measurement-error variant F1me (report only) -----------------------------------------
sd_me <- P$F1me$sd_me
me_fit <- function(panels) vapply(panels, function(pn) vapply(as.integer(lens), function(l) long_diff_ols(pn, l)$b_it, numeric(1)),
                                  numeric(length(lens)))       # rows: lengths, columns: error sizes
stopifnot(P$seed$F1me == 3604, P$seed$F1me_mc == 3614)
set.seed(3604)
me_reg <- me_fit(sim_heron_me(P$F1, sd_me))
set.seed(3614)
me_mc <- vapply(seq_len(R), function(r) me_fit(sim_heron_me(P$F1, sd_me)), matrix(0, length(lens), length(sd_me)))
sz <- sprintf("sd%03d", round(100 * sd_me))                   # "sd010", "sd020"
by_size <- function(f) setNames(lapply(seq_along(sd_me), function(j) setNames(lapply(seq_along(lens), function(i) f(i, j)), lens)), sz)
res$me <- list(sd_me = sd_me, reps = R,
  b = by_size(function(i, j) me_reg[i, j]),
  mean = by_size(function(i, j) mean(me_mc[i, j, ])), sd = by_size(function(i, j) sd(me_mc[i, j, ])),
  mcse = by_size(function(i, j) sd(me_mc[i, j, ]) / sqrt(R)), range = by_size(function(i, j) q(me_mc[i, j, ])),
  # attenuation predicted from the variances: elas_it x l sd_u^2 / (l sd_u^2 + 2 sd_me^2)
  pred = by_size(function(i, j) { l <- as.numeric(lens[i]); P$F1$elas_it * l * P$F1$sd_u^2 / (l * P$F1$sd_u^2 + 2 * sd_me[j]^2) }))
saveRDS(res, "res_prod.rds")
cat(sprintf("03_production.R: levels %.4f, diffs %s, levels_c %.4f, cf %.4f; %d replications in %.1f s; wrote res_prod.rds\n",
            lev$b_it, paste(sprintf("%.4f", res$diff$b_it), collapse = " "), lev_c$b_it, cf$elas_it, R, mc_secs))
