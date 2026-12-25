# ------------------------------------------------------------------
# 04_diffusion.R -- block N2 of the Linnet case (chapter 6, 1, 3.3 and 7): diffusion. Four sub-blocks, each with its
# own seed (truth$seeds), set once at the start of the sub-block; the placebo in (d) has a seed of its own (3709):
#   (a) 3705  Bass. The discrete mixed-influence process with known (p_inn, q_imi, m) = (0.03, 0.38, 1,200) a week
#             (bass_sim_discrete): one registered path, then 1,000 replications. Discrete Bass OLS of new adopters on
#             (1, cumulative adopters, its square) at the start of the week (bass_ols); m is the positive root of
#             c m^2 + b m + a = 0, p_inn = a/m, q_imi = -c m. Because the simulated process IS the discrete map,
#             a = p_inn m, b = q_imi - p_inn, c = -q_imi/m exactly (network_fns.R header). Variant: the same
#             paths cut at the peak week of the mean map (no new draws). Also the gap between the map and the
#             continuous-time closed form (bass_F) with the same p and q (the map is its weekly Euler step).
#   (b) 3706  Simple (one adopted neighbour suffices) and complex (two needed) contagion from a seed neighbourhood (one
#             user and all her neighbours; the same set for both). Ring lattices (nei = 5 and nei = 2) are
#             deterministic (seed user 1); Linnet's graph with 200 random seed users; 200 fresh small worlds with
#             nei = 5 at each rewiring probability in 0.01, 0.05, 0.2, 0.5, 1; 200 fresh small worlds with nei = 2 at
#             0.05. Final share and rounds to reach half the users.
#   (c) 3707  Seeding with a budget of 20 users on Linnet's graph, word of mouth (beta = 0.1 per adopted followee and
#             week) for 8 weeks, 500 replications: random, degree (20 highest degrees, ties by the sum of the
#             neighbours' degrees, then index; fixed) and dispersed (one random user in each of the 20 stretches of 100
#             ring positions). Every replication draws ONE matrix of weekly uniforms and uses it for all three
#             strategies (seeding_draw), so the comparison differs only in the seed sets.
#   (d) 3708  Homophily and influence. The registered panels (02_dgp.R, seed 3701): naive OLS of adoption on last
#             week's share of adopted followees with week dummies (at-risk user-weeks), the oracle that adds the
#             trait, a pooled regression without week dummies, the exact decomposition of the naive coefficient
#             (naive_decomp), descriptive adoption rates by the share of adopted followees. Then 500 replications on
#             Linnet's graph and traits, each with one fresh matrix of weekly uniforms for three panels: homophily only
#             (H), influence 0.05 (I) and traits shuffled at random across users with no influence (S). The model's
#             value of the naive coefficient in H (naive_predict). Conventional standard errors are kept with the
#             registered estimates and are registered with the _conv marker only. On the registered panels and in every
#             replication of H and I also the within-week coefficient on the share of followees who are adopted
#             long-range followees (rewired ties; Section 7). Last, the split of the registered naive coefficient by
#             source, and the placebo that moves whole users to random nodes of the graph.
# Reads linnet_graph.rds, linnet_panel_h.rds, linnet_panel.rds, truth.rds; writes res_n2.rds.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("network_fns.R")
suppressPackageStartupMessages(library(igraph))
gr <- readRDS("linnet_graph.rds"); tr <- readRDS("truth.rds"); P <- tr$params
ph <- readRDS("linnet_panel_h.rds"); pm <- readRDS("linnet_panel.rds")
n <- gr$n; ix <- edge_index(gr$edges, n); deg <- ix$deg
t0 <- proc.time()[["elapsed"]]

## ---- (a) Bass -------------------------------------------------------------------------------------------------
A <- P$n2a
set.seed(tr$seeds$n2a)
reg_new <- bass_sim_discrete(A$m, A$p_inn, A$q_imi, A$weeks)
reg <- bass_ols(reg_new)
paths <- vapply(seq_len(A$reps), function(r) bass_sim_discrete(A$m, A$p_inn, A$q_imi, A$weeks), integer(A$weeks))
fit_all <- function(k) { o <- bass_ols(k); c(o$coef, m = o$m, p_inn = o$p_inn, q_imi = o$q_imi, valid = as.numeric(o$valid)) }
est_full <- t(apply(paths, 2, fit_all))
mean_path <- bass_mean_path(A$m, A$p_inn, A$q_imi, A$weeks)
peak_week <- which.max(mean_path)
est_trunc <- t(apply(paths[seq_len(peak_week), , drop = FALSE], 2, fit_all))
F_euler <- cumsum(mean_path) / A$m; F_closed <- bass_F(seq_len(A$weeks), A$p_inn, A$q_imi)
bass <- list(
  true = list(p_inn = A$p_inn, q_imi = A$q_imi, m = A$m, a = A$p_inn * A$m, b = A$q_imi - A$p_inn, c = -A$q_imi / A$m),
  weeks = A$weeks, reps = A$reps, reg_new = reg_new, reg = reg,
  reg_fit_path = if (reg$valid) bass_mean_path(reg$m, reg$p_inn, reg$q_imi, A$weeks) else rep(NA_real_, A$weeks),
  est = est_full[, c("a", "b", "c", "m", "p_inn", "q_imi")], valid = est_full[, "valid"] == 1,
  mean_path = mean_path, peak_week_discrete = peak_week, t_peak_closed = bass_peak(A$p_inn, A$q_imi)$t_peak,
  F_euler = F_euler, F_closed = F_closed, max_gap_F = max(abs(F_euler - F_closed)), week_max_gap_F = which.max(abs(F_euler - F_closed)),
  trunc = list(weeks = peak_week, est = est_trunc[, c("a", "b", "c", "m", "p_inn", "q_imi")], valid = est_trunc[, "valid"] == 1,
               reg = bass_ols(reg_new[seq_len(peak_week)])))
cat(sprintf("(a) Bass: registered m %.1f p %.4f q %.4f; %d replications, valid %.3f; %.1f s\n", reg$m, reg$p_inn, reg$q_imi,
            A$reps, mean(bass$valid), proc.time()[["elapsed"]] - t0))

## ---- (b) simple and complex contagion ------------------------------------------------------------------------
Bp <- P$n2b
nb_seed <- function(ixs, v) c(v, ixs$src[ixs$tgt == v])
run_one <- function(edges, v, setting, nei, p, r, connected) {
  ixs <- edge_index(edges, n); S <- nb_seed(ixs, v)
  s1 <- contagion_count(ixs, 1, S, Bp$max_rounds); s2 <- contagion_count(ixs, 2, S, Bp$max_rounds)
  data.frame(setting = setting, nei = nei, p = p, rep = r, seed_user = v, seed_degree = ixs$deg[v], n_seeds = length(S), connected = connected,
             simple_final = s1$final, simple_half = s1$half, simple_rounds = s1$rounds,
             complex_final = s2$final, complex_half = s2$half, complex_rounds = s2$rounds,
             stopped = as.integer(s1$stopped || s2$stopped), stringsAsFactors = FALSE)
}
ring_edges <- function(nei) { e <- as_edgelist(make_lattice(n, nei = nei, periodic = TRUE), names = FALSE); storage.mode(e) <- "integer"; e }
sw_edges <- function(nei, p) { g <- sample_smallworld(1, n, nei, p); e <- as_edgelist(g, names = FALSE); storage.mode(e) <- "integer"
  list(e = e, connected = as.integer(is_connected(g))) }
set.seed(tr$seeds$n2b)
runs <- list(run_one(ring_edges(Bp$nei), 1L, "lattice5", Bp$nei, 0, 1L, 1L),
             run_one(ring_edges(Bp$nei_low), 1L, "lattice2", Bp$nei_low, 0, 1L, 1L))
for (r in seq_len(Bp$reps)) runs[[length(runs) + 1]] <- run_one(gr$edges, sample.int(n, 1), "linnet", gr$nei, gr$p_rewire, r, 1L)
for (p in Bp$p_grid) for (r in seq_len(Bp$reps)) {
  sw <- sw_edges(Bp$nei, p)
  runs[[length(runs) + 1]] <- run_one(sw$e, sample.int(n, 1), paste0("p", p), Bp$nei, p, r, sw$connected)
}
for (r in seq_len(Bp$reps)) {
  sw <- sw_edges(Bp$nei_low, Bp$p_low)
  runs[[length(runs) + 1]] <- run_one(sw$e, sample.int(n, 1), paste0("nei2_p", Bp$p_low), Bp$nei_low, Bp$p_low, r, sw$connected)
}
runs <- do.call(rbind, runs)
stopifnot(!any(runs$stopped == 1))
contagion <- list(runs = runs, settings = unique(runs$setting))
cat(sprintf("(b) contagion: %d runs; %.1f s\n", nrow(runs), proc.time()[["elapsed"]] - t0))
print(aggregate(cbind(simple_final, simple_half, complex_final) ~ setting, runs, mean))

## ---- (c) seeding ----------------------------------------------------------------------------------------------
Cp <- P$n2c
S_degree <- order(-deg, -nbr_sum(ix, deg), seq_len(n))[seq_len(Cp$B)]
set.seed(tr$seeds$n2c)
draws <- lapply(seq_len(Cp$reps), function(r) seeding_draw(ix, Cp$B, Cp$beta, Cp$weeks, S_degree))
strat <- c("random", "degree", "dispersed")
cover <- data.frame(rep = seq_len(Cp$reps), t(vapply(draws, function(d) d$final[strat], numeric(3))))
curve_of <- function(s) t(vapply(draws, function(d) d$curves[[s]], numeric(Cp$weeks + 1)))
curves <- lapply(setNames(strat, strat), function(s) { M <- curve_of(s)
  data.frame(week = 0:Cp$weeks, mean = colMeans(M), lo = apply(M, 2, quantile, 0.025), hi = apply(M, 2, quantile, 0.975)) })
overlap <- function(S) { a <- logical(n); a[S] <- TRUE; sum(nbr_count(ix, a) >= 2) }   # users tied to two or more seeds
seeding <- list(B = Cp$B, beta = Cp$beta, weeks = Cp$weeks, reps = Cp$reps, cover = cover, curves = curves,
                degree_seeds = S_degree, seed_sizes = unlist(lapply(draws, function(d) lengths(d$seeds))),
                seed_degree = c(random = mean(vapply(draws, function(d) mean(deg[d$seeds$random]), 0)),
                                degree = mean(deg[S_degree]),
                                dispersed = mean(vapply(draws, function(d) mean(deg[d$seeds$dispersed]), 0))),
                overlap = c(random = mean(vapply(draws, function(d) overlap(d$seeds$random), 0)),
                            degree = overlap(S_degree),
                            dispersed = mean(vapply(draws, function(d) overlap(d$seeds$dispersed), 0))))
cat(sprintf("(c) seeding: coverage after %d weeks random %.3f, degree %.3f, dispersed %.3f; %.1f s\n", Cp$weeks,
            mean(cover$random), mean(cover$degree), mean(cover$dispersed), proc.time()[["elapsed"]] - t0))

## ---- (d) homophily and influence ---------------------------------------------------------------------------------
D <- P$dgp; trait <- tr$trait; Tw <- D$weeks
rows_of <- function(p) { r <- p$at_risk == 1; list(user = p$user[r], week = p$week[r], y = as.numeric(p$adopt[r]), s = p$share_prev[r]) }
bins <- c(-Inf, 0, 0.2, 0.4, 0.6, 1)                                  # share 0, (0, 0.2], (0.2, 0.4], (0.4, 0.6], (0.6, 1]
rates <- function(rw) {
  b <- cut(rw$s, bins, labels = c("rate_bin_s0", "rate_bin_s0_20", "rate_bin_s20_40", "rate_bin_s40_60", "rate_bin_s60_100"))
  c(rate_s0 = mean(rw$y[rw$s == 0]), rate_s50 = mean(rw$y[rw$s >= 0.5]), tapply(rw$y, b, mean),
    n_s0 = sum(rw$s == 0), n_s50 = sum(rw$s >= 0.5))
}
fit_rows <- function(rw, x, infl) {
  nv <- lpm_within(rw$y, rw$week, cbind(share = rw$s))
  or <- lpm_within(rw$y, rw$week, cbind(share = rw$s, trait = x))
  list(naive = list(b = unname(nv$b), se_conv = unname(nv$se_conv)), oracle = list(b = or$b, se_conv = or$se_conv),
       pooled = list(b = cov(rw$s, rw$y) / var(rw$s)), decomp = naive_decomp(rw, x, D$h0, D$b_trait, infl),
       n_rows = length(rw$y), rates = rates(rw))
}
reg_d <- list(H = fit_rows(rows_of(ph), trait[rows_of(ph)$user], D$influence_h),
              I = fit_rows(rows_of(pm), trait[rows_of(pm)$user], D$influence_main))
# adopters who had at least one followee adopt before them (registered panels)
first_had <- function(p) { a <- p[p$adopt == 1, ]; c(share = mean(a$share_prev > 0), n_adopters = nrow(a)) }
reg_d$H$adopters <- first_had(ph); reg_d$I$adopters <- first_had(pm)
pred <- naive_predict(ix, trait, D$h0, D$b_trait, Tw)
# week dummies and the share of followees who are adopted long-range followees (numerator over the rewired ties, denominator
# all followees): rw = at-risk rows, week = each user's adoption week
lat <- lattice_rewired(gr$edges, n, gr$nei); ir <- edge_index(gr$edges[!lat, , drop = FALSE], n)
long_b <- function(rw, week) unname(lpm_within(rw$y, rw$week, cbind(share = part_share(ir, deg, week, Tw)[cbind(rw$user, rw$week)]))$b)
reg_d$H$long <- list(b = long_b(rows_of(ph), tr$week_h)); reg_d$I$long <- list(b = long_b(rows_of(pm), tr$week_main))

set.seed(tr$seeds$n2d)
rep_d <- function(r) {
  U <- matrix(runif(n * Tw), n, Tw); xs <- trait[sample.int(n)]
  sh <- adopt_sim(ix, trait, D$h0, D$b_trait, D$influence_h, U); rh <- adopt_rows(sh)
  si <- adopt_sim(ix, trait, D$h0, D$b_trait, D$influence_main, U); ri <- adopt_rows(si)
  rs <- adopt_rows(adopt_sim(ix, xs, D$h0, D$b_trait, 0, U))
  xh <- trait[rh$user]; xi <- trait[ri$user]; xsr <- xs[rs$user]
  dh <- naive_decomp(rh, xh, D$h0, D$b_trait, D$influence_h); di <- naive_decomp(ri, xi, D$h0, D$b_trait, D$influence_main)
  ds <- naive_decomp(rs, xsr, D$h0, D$b_trait, 0)
  oh <- lpm_within(rh$y, rh$week, cbind(share = rh$s, trait = xh)); oi <- lpm_within(ri$y, ri$week, cbind(share = ri$s, trait = xi))
  os <- lpm_within(rs$y, rs$week, cbind(share = rs$s, trait = xsr))
  nh <- lpm_within(rh$y, rh$week, cbind(share = rh$s))
  qh <- rates(rh); qs <- rates(rs)
  c(H_naive = dh$b, H_naive_se_conv = unname(nh$se_conv), H_oracle = unname(oh$b["share"]), H_oracle_trait = unname(oh$b["trait"]),
    H_pooled = cov(rh$s, rh$y) / var(rh$s), H_trait = dh$trait, H_noise = dh$noise, H_delta = dh$delta,
    I_naive = di$b, I_oracle = unname(oi$b["share"]), I_oracle_trait = unname(oi$b["trait"]), I_trait = di$trait, I_noise = di$noise,
    S_naive = ds$b, S_oracle = unname(os$b["share"]), S_pooled = cov(rs$s, rs$y) / var(rs$s),
    S_assort = assortativity_trait(gr$edges, xs),
    H_rate_s0 = qh[["rate_s0"]], H_rate_s50 = qh[["rate_s50"]], S_rate_s0 = qs[["rate_s0"]], S_rate_s50 = qs[["rate_s50"]],
    H_adopt = sum(rh$y) / n, I_adopt = sum(ri$y) / n, S_adopt = sum(rs$y) / n,
    H_long = long_b(rh, sh$week), I_long = long_b(ri, si$week))
}
mc <- as.data.frame(do.call(rbind, lapply(seq_len(P$n2d$reps), rep_d)))
## ---- (d) where the naive coefficient comes from --------------------------------------------------------------------
# On the STORED homophily panel: exact split by source (naive_split), the pooled coefficient's split into within and
# between weeks (pooled_split), the prediction with at-risk weights and with all users and its split by tie type
# (naive_predict_split), the within-week slope of the trait on the share on all users' rows, the week-1 and week-26
# means of the at-risk rows, and a placebo that keeps the graph and moves whole users, each with her own adoption record,
# to random nodes (relabel_naive; 300 relabellings, own seed 3709, set here after every other stream of this script).
sp_h <- naive_split(ph, trait, gr$edges, n, gr$nei, D$h0, D$b_trait, D$influence_h)
pool_h <- pooled_split(ph)
pred_split <- rbind(at_risk = naive_predict_split(gr$edges, n, gr$nei, trait, D$h0, D$b_trait, Tw, TRUE),
                    all_users = naive_predict_split(gr$edges, n, gr$nei, trait, D$h0, D$b_trait, Tw, FALSE))
tie_corr <- c(lattice = assortativity_trait(gr$edges[lat, , drop = FALSE], trait), rewired = assortativity_trait(gr$edges[!lat, , drop = FALSE], trait))
all_rows <- list(week = ph$week, s = ph$share_prev, x = trait[ph$user])
gi_a <- match(all_rows$week, sort(unique(all_rows$week))); st_a <- .within(all_rows$s, gi_a, max(gi_a))
delta_all <- sum(st_a * all_rows$x) / sum(st_a^2)
rh0 <- rows_of(ph)
wk_means <- sapply(c(1, Tw), function(t) { k <- rh0$week == t; c(n = sum(k), adopt = mean(rh0$y[k]), share = mean(rh0$s[k]), trait = mean(trait[rh0$user[k]])) })
colnames(wk_means) <- paste0("wk", c(1, Tw))
set.seed(P$n2d$relabel_seed)
relabel <- vapply(seq_len(P$n2d$relabel_reps), function(r) relabel_naive(ph, gr$edges, n, sample.int(n)), 0)
split <- list(naive = sp_h, pooled = pool_h, pred = pred_split, tie_corr = tie_corr, delta_all_rows = delta_all,
              week_means = wk_means, relabel = relabel, relabel_identity = relabel_naive(ph, gr$edges, n, seq_len(n)))
cat(sprintf("(d) split of naive H %.5f: lattice %.5f, rewired %.5f, followees' luck %.5f, own luck %.5f; pooled %.5f = %.4f x %.5f + %.4f x %.5f; pred %.5f / %.5f (all users); relabel mean %.5f sd %.5f\n",
            sp_h$b, sp_h$trait_lattice, sp_h$trait_rewired, sp_h$chance_followees, sp_h$chance_own, pool_h$pooled, pool_h$w, pool_h$within,
            1 - pool_h$w, pool_h$between, pred_split["at_risk", "total"], pred_split["all_users", "total"], mean(relabel), sd(relabel)))
homophily <- list(reg = reg_d, mc = mc, pred = pred, reps = P$n2d$reps, split = split)
cat(sprintf("(d) naive H %.4f (pred %.4f, mc mean %.4f [%.4f, %.4f]); oracle H %.4f [%.4f, %.4f]; shuffled naive [%.4f, %.4f]; oracle I %.4f [%.4f, %.4f]; naive I %.4f; %.1f s\n",
            reg_d$H$naive$b, pred, mean(mc$H_naive), quantile(mc$H_naive, 0.025), quantile(mc$H_naive, 0.975),
            reg_d$H$oracle$b[["share"]], quantile(mc$H_oracle, 0.025), quantile(mc$H_oracle, 0.975),
            quantile(mc$S_naive, 0.025), quantile(mc$S_naive, 0.975), reg_d$I$oracle$b[["share"]],
            quantile(mc$I_oracle, 0.025), quantile(mc$I_oracle, 0.975), reg_d$I$naive$b, proc.time()[["elapsed"]] - t0))

saveRDS(list(bass = bass, contagion = contagion, seeding = seeding, homophily = homophily), "res_n2.rds")
