# ------------------------------------------------------------------
# 02_dgp.R -- the Linnet data for chapter 6: the follow network and two weekly adoption panels.
# Generator: linnet_generate() in network_fns.R (equations in its header). Every parameter is the executor's choice,
# illustrative and internally consistent; none is a published estimate.
#
# Linnet: a review and user-generated-content community with 2,000 users. A new feature is released in week 1; the
# panels follow it for 26 weeks.
#   Network  igraph::sample_smallworld(1, 2000, nei = 5, p = 0.05): users sit on a ring, each tied to the five nearest
#            users on each side, and each end of each tie is rewired at random with probability 0.05 (igraph's variant
#            of Watts and Strogatz 1998), which leaves 939 of the 10,000 ties off the ring.
#            Ties are mutual follows; users are numbered by ring position. 10,000 ties, 10 a user on average.
#   Trait    x_i in (0, 1), an interest in the feature that the researcher does not observe. It is similar for users
#            close on the ring (moving average over 21 positions, weight 0.8, plus an individual part, weight 0.2), so
#            linked users have similar traits: homophily. Model correlation over a lattice tie 0.8 x 18/21 = 0.69 on
#            the normal scale; over a rewired tie 0.
#   Hazard   a user not yet adopted adopts in week t with probability
#                h_it = 0.002 + 0.06 x_i + influence x (share of her followees adopted by the end of week t - 1).
#            h stays in [0.002, 0.112], inside (0, 1), for every trait and share, so the linear probability model with
#            week dummies, the share and the trait is the true conditional expectation on the at-risk user-weeks: the
#            oracle regression is consistent for influence and b_trait (regressors predetermined; the mean over
#            replications is within about 1% of the truth). A hazard that is not additive and linear in trait and share makes
#            the coefficient depend on who is still at risk.
#   Panels   linnet_panel_h.rds: influence 0 (homophily only). linnet_panel.rds: influence 0.05. Both come from the same
#            graph, traits and weekly uniforms (paired variant, P18 precedent: one draw of U, used twice, so that the
#            two panels differ only in the influence coefficient; a user never adopts later in the main panel).
#            Columns: user, week, adopt (adopted in this week), adopted (by the end of this week), at_risk (not
#            adopted by the end of the previous week), share_prev (share of her followees adopted by the end of the
#            previous week). No trait column.
#   Bass     the market of block N2a (04_diffusion.R): m = 1,200 users of Linnet's 2,000, p_inn = 0.03 and q_imi = 0.38
#            a week (Task 26's N0 values), 26 weeks. Stored in truth37.rds$bass; simulated in 04 with seed 3705.
#
# Seeds (H9; each simulated block sets its own): 3701 here (graph, then trait, then the weekly uniforms); 3702 in
# 03_network_games.R; 3705 to 3708 in the four sub-blocks of 04_diffusion.R; 3709 for the relabelling placebo of N2d
# (fix round after the Task 28 review; stored as params$n2d$relabel_seed). 3703 is block N3's (Task 26); 3704 is
# reserved for N4 and unused. Parameters were calibrated on one-off seeds 99101 to 99113 (task-27-evidence/explore/)
# before these seeds were used; no seed was tuned.
#
# Outputs (in this directory): linnet_graph.rds (n, nei, p_rewire, edges: 10,000 x 2 integer matrix, smaller index
# first), linnet_panel_h.rds, linnet_panel.rds (52,000 rows each), truth37.rds (influence_h, influence_main,
# assortativity, bass, hazard parameters, the trait, seeds and every block's parameters).
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("network_fns.R")

seeds <- list(dgp = 3701L, n1 = 3702L, n2a = 3705L, n2b = 3706L, n2c = 3707L, n2d = 3708L)
P <- list(
  dgp = list(n = 2000L, nei = 5L, p_rewire = 0.05, half_window = 10L, lambda = 0.8, weeks = 26L,
             h0 = 0.002, b_trait = 0.06, influence_h = 0, influence_main = 0.05),
  # N1: linear-quadratic game a = cost = 1, comp = 0.08 (decay 0.08, decay x rho about 0.8); deletion of 30% of ties
  n1 = list(a = 1, cost = 1, comp = 0.08, del_share = 0.3, del_reps = 500L, top_k = 20L),
  # N2a: Bass market (also truth37$bass); 1,000 replications; a variant cut at the mean map's peak week
  n2a = list(m = 1200L, p_inn = 0.03, q_imi = 0.38, weeks = 26L, reps = 1000L),
  # N2b: seed = one user and all her neighbours; simple (k >= 1) and complex (k >= 2) contagion
  n2b = list(nei = 5L, p_grid = c(0.01, 0.05, 0.2, 0.5, 1), nei_low = 2L, p_low = 0.05, reps = 200L, max_rounds = 10000L),
  # N2c: 20 seeds, word of mouth beta = 0.1 a week per adopted followee, 8 weeks, 500 replications
  n2c = list(B = 20L, beta = 0.1, weeks = 8L, reps = 500L),
  # N2d: 500 replications of the adoption draw on Linnet's graph and traits (homophily, main, shuffled traits)
  n2d = list(reps = 500L,
             # fix round after the Task 28 review: the relabelling placebo on the stored homophily panel, its own seed
             relabel_seed = 3709L, relabel_reps = 300L))

set.seed(seeds$dgp)
L <- linnet_generate(P$dgp)
D <- P$dgp
graph <- list(n = D$n, nei = D$nei, p_rewire = D$p_rewire, edges = L$edges)
truth <- list(
  n_users = D$n, nei = D$nei, p_rewire = D$p_rewire, weeks = D$weeks, half_window = D$half_window, lambda = D$lambda,
  h0 = D$h0, b_trait = D$b_trait, influence_h = D$influence_h, influence_main = D$influence_main,
  trait = L$trait, assortativity = assortativity_trait(L$edges, L$trait),
  hazard_min = D$h0 + D$b_trait * min(L$trait), hazard_max = D$h0 + D$b_trait * max(L$trait) + D$influence_main,
  bass = list(p_inn = P$n2a$p_inn, q_imi = P$n2a$q_imi, m = P$n2a$m, weeks = P$n2a$weeks),
  week_h = L$week_h, week_main = L$week_main,
  seeds = seeds, params = P)

saveRDS(graph, "linnet_graph.rds")
saveRDS(L$panel_h, "linnet_panel_h.rds")
saveRDS(L$panel_main, "linnet_panel.rds")
saveRDS(truth, "truth37.rds")
cat(sprintf("Linnet: %d users, %d ties, assortativity %.3f; adopted by week %d: %.3f (homophily), %.3f (influence %.2f)\n",
            D$n, nrow(L$edges), truth$assortativity, D$weeks, mean(!is.na(L$week_h)), mean(!is.na(L$week_main)), D$influence_main))
