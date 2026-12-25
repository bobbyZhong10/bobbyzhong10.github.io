# ------------------------------------------------------------------
# tests/test_conclusions.R -- chapter 6: the conclusions of blocks N1 (03_network_games.R,
# res_n1.rds) and N2 (04_diffusion.R, res_n2.rds), with direction. Run from the chapter code directory
# (tests/run_tests.R does this; covers() comes from chapter_kit.R).
#
# Directions and thresholds follow from the model. Ranges are recomputed here from the stored replication draws
# (2.5% and 97.5% quantiles); registered single-draw estimates are re-estimated here from the saved panels with
# explicit dummy regressions, not read back from the same computation.
# ------------------------------------------------------------------
source("network_fns.R")
suppressPackageStartupMessages(library(igraph))
tr <- readRDS("truth.rds"); gr <- readRDS("linnet_graph.rds"); n1 <- readRDS("res_n1.rds"); n2 <- readRDS("res_n2.rds")
ph <- readRDS("linnet_panel_h.rds"); pm <- readRDS("linnet_panel.rds")
P <- tr$params; n <- tr$n_users
q2 <- function(v) unname(quantile(v, c(0.025, 0.975), type = 7))
hm <- n2$homophily; mc <- hm$mc; B <- n2$bass; ct <- n2$contagion$runs; se <- n2$seeding; gm <- n1$game

## ---- main conclusions ----------------------------------------------------------------------------------------
# (d) homophily only: the naive range lies above 0, the oracle range covers 0; traits shuffled: the naive range
# covers 0; influence panel: the oracle range covers the influence coefficient
stopifnot(q2(mc$H_naive)[1] > 0, covers(q2(mc$H_oracle), tr$influence_h), covers(q2(mc$S_naive), 0),
          covers(q2(mc$I_oracle), tr$influence_main))
# (a) the discrete Bass OLS ranges cover the three true values
bv <- B$est[B$valid, , drop = FALSE]
stopifnot(covers(q2(bv[, "m"]), tr$bass$m), covers(q2(bv[, "p_inn"]), tr$bass$p_inn), covers(q2(bv[, "q_imi"]), tr$bass$q_imi))
# (b) complex contagion reaches a larger final share on the lattice than on the rewired graph; simple contagion
# reaches half the users sooner on the rewired graphs than on the lattice
fm <- function(set, col) { v <- ct[ct$setting == set, col]; stopifnot(length(v) >= 1, !anyNA(v)); mean(v) }
stopifnot(fm("lattice5", "complex_final") > fm("p1", "complex_final"),
          fm("lattice2", "complex_final") > fm("nei2_p0.05", "complex_final"),
          fm("p1", "simple_half") < fm("lattice5", "simple_half"), fm("linnet", "simple_half") < fm("lattice5", "simple_half"),
          fm("nei2_p0.05", "simple_half") < fm("lattice2", "simple_half"))
# (c) seeding the most-tied users covers on average at least as much as random seeding (same budget, graph, draws)
stopifnot(mean(se$cover$degree) >= mean(se$cover$random))
# N1: the key player's removal lowers total effort at least as much as that of every user with the most ties, and
# strictly more than at least one of them. The second part can fail only if every most-tied user's drop equals the key
# player's (for example a single most-tied user who is the key player).
# The informative comparison on Linnet is the registered n1_key_over_maxdeg_mean (1.055).
stopifnot(gm$key_drop >= max(gm$maxdeg_drop), any(gm$key_drop > gm$maxdeg_drop))
# N1: after deleting three tenths of the ties at random the Bonacich ranking is no longer the same
stopifnot(max(n1$deletion$spearman) < 1)
# every replication count at least 200
rand_sets <- setdiff(unique(ct$setting), c("lattice5", "lattice2"))
stopifnot(nrow(mc) >= 200, nrow(B$est) >= 200, nrow(se$cover) >= 200, length(n1$deletion$spearman) >= 200,
          all(vapply(rand_sets, function(s) sum(ct$setting == s), 0) >= 200))

## ---- (d) homophily and influence ---------------------------------------------------------------
# the registered homophily panel itself shows the "contagion": a positive naive coefficient
stopifnot(hm$reg$H$naive$b > 0, hm$reg$I$naive$b > tr$influence_main)
# re-estimate the registered coefficients with explicit week dummies (lm.fit) on the saved panels
fit_dummies <- function(p, with_trait) {
  r <- p$at_risk == 1; y <- p$adopt[r]; s <- p$share_prev[r]; w <- p$week[r]; x <- tr$trait[p$user[r]]
  D <- outer(w, sort(unique(w)), "==") * 1
  X <- if (with_trait) cbind(D, s, x) else cbind(D, s)
  lm.fit(X, y)$coefficients[["s"]]
}
stopifnot(abs(fit_dummies(ph, FALSE) - hm$reg$H$naive$b) < 1e-12, abs(fit_dummies(ph, TRUE) - hm$reg$H$oracle$b[["share"]]) < 1e-12,
          abs(fit_dummies(pm, FALSE) - hm$reg$I$naive$b) < 1e-12, abs(fit_dummies(pm, TRUE) - hm$reg$I$oracle$b[["share"]]) < 1e-12)
# exact decomposition of the naive coefficient, recomputed here by an independent route (residuals of explicit
# dummy regressions): b = influence + b_trait * delta + noise, delta = within-week slope of the trait on the share,
# noise = within-week slope of the hazard residual y - h on the share
decomp_here <- function(p, infl) {
  r <- p$at_risk == 1; y <- p$adopt[r]; s <- p$share_prev[r]; w <- p$week[r]; x <- tr$trait[p$user[r]]
  D <- outer(w, sort(unique(w)), "==") * 1; st <- lm.fit(D, s)$residuals
  eps <- y - (tr$h0 + tr$b_trait * x + infl * s)
  c(b = sum(st * y) / sum(st^2), trait = tr$b_trait * sum(st * x) / sum(st^2), noise = sum(st * eps) / sum(st^2))
}
for (k in c("H", "I")) {
  infl <- if (k == "H") tr$influence_h else tr$influence_main; dh <- decomp_here(if (k == "H") ph else pm, infl); dc <- hm$reg[[k]]$decomp
  stopifnot(abs(dc$trait + dc$influence + dc$noise - hm$reg[[k]]$naive$b) < 1e-12, abs(dc$influence - infl) < 1e-15,
            abs(dh[["b"]] - hm$reg[[k]]$naive$b) < 1e-10, abs(dh[["trait"]] - dc$trait) < 1e-10, abs(dh[["noise"]] - dc$noise) < 1e-10,
            abs(dh[["trait"]] + infl + dh[["noise"]] - dh[["b"]]) < 1e-12)
}
stopifnot(hm$reg$H$decomp$trait > 0, hm$reg$H$decomp$delta > 0)
# the model's prediction (naive_predict): recomputed from the truth and the graph; the replication mean of the
# naive coefficient lies within 10% of it; the noise part has mean zero (within 3 Monte Carlo standard errors);
# the trait part is positive in every replication
pred <- naive_predict(edge_index(gr$edges, n), tr$trait, tr$h0, tr$b_trait, tr$weeks)
R <- nrow(mc)
stopifnot(abs(pred - hm$pred) < 1e-12, pred > 0, abs(mean(mc$H_naive) / pred - 1) < 0.10,
          abs(mean(mc$H_noise)) <= 3 * sd(mc$H_noise) / sqrt(R), all(mc$H_trait > 0),
          max(abs(mc$H_trait + mc$H_noise - mc$H_naive)) < 1e-12)
# influence panel: the naive coefficient overstates the influence in at least 97.5% of replications; the shuffle
# removes the similarity of linked users
stopifnot(q2(mc$I_naive)[1] > tr$influence_main, covers(q2(mc$S_assort), 0), max(abs(mc$S_assort)) < tr$assortativity / 4)
# the oracle's trait coefficient recovers b_trait in both panels
stopifnot(covers(q2(mc$H_oracle_trait), tr$b_trait), covers(q2(mc$I_oracle_trait), tr$b_trait))

## ---- (a) Bass ----------------------------------------------------------------------------------
stopifnot(mean(B$valid) >= 0.99, B$reg$valid, B$reg$m > 0, B$reg$other_root < 0,
          abs(B$true$a - tr$bass$p_inn * tr$bass$m) < 1e-12, abs(B$true$b - (tr$bass$q_imi - tr$bass$p_inn)) < 1e-15,
          abs(B$true$c + tr$bass$q_imi / tr$bass$m) < 1e-15, length(B$reg_new) == tr$bass$weeks, sum(B$reg_new) <= tr$bass$m)
rb <- bass_ols(B$reg_new); stopifnot(abs(rb$m - B$reg$m) < 1e-9, abs(rb$q_imi - B$reg$q_imi) < 1e-12)
# the root used for m is the positive one: m = (-b - sqrt(b^2 - 4ac)) / (2c) solves c m^2 + b m + a = 0
with(as.list(B$reg$coef), stopifnot(abs(c * B$reg$m^2 + b * B$reg$m + a) < 1e-6 * a))

## ---- (b) contagion -----------------------------------------------------------------------------
# lattices are deterministic: from a seed neighbourhood (one user and her 2 nei neighbours) a simple contagion adds
# 2 nei users a round, a complex one 2 (nei - 1); half the users are reached when the block first holds n / 2
half_pred <- function(nei, add) ceiling((n / 2 - (2 * nei + 1)) / add)
stopifnot(fm("lattice5", "simple_final") == 1, fm("lattice5", "complex_final") == 1,
          fm("lattice5", "simple_half") == half_pred(5, 10), fm("lattice5", "complex_half") == half_pred(5, 8),
          fm("lattice2", "simple_half") == half_pred(2, 4), fm("lattice2", "complex_half") == half_pred(2, 2))
# simple contagion reaches every user of a connected graph; the same seed set is used for both contagions
stopifnot(all(ct$simple_final[ct$connected == 1] == 1), all(ct$connected[ct$setting %in% c("lattice5", "lattice2", "linnet")] == 1),
          all(ct$complex_final <= ct$simple_final + 1e-15),
          all(ct$n_seeds == 1 + ct$seed_degree))   # exact bookkeeping identity (seed set = user + her ties)

## ---- (c) seeding -------------------------------------------------------------------------------
# same budget for the three strategies; the same weekly draws: the first three replications re-run here
stopifnot(all(se$seed_sizes == se$B), length(se$degree_seeds) == se$B)
ixg <- edge_index(gr$edges, n)
set.seed(tr$seeds$n2c)
for (r in 1:3) {
  d3 <- seeding_draw(ixg, se$B, se$beta, se$weeks, se$degree_seeds)
  stopifnot(identical(unname(d3$final), unname(unlist(se$cover[r, c("random", "degree", "dispersed")]))))
}
stopifnot(all(se$cover$degree >= se$B / n), mean(ixg$deg[se$degree_seeds]) > mean(ixg$deg))

## ---- N1 ----------------------------------------------------------------------------------------
gs <- n1$graphs
L <- setNames(gs$L, gs$graph); C <- setNames(gs$C, gs$graph)
stopifnot(C[["linnet"]] > 0.5 * C[["lattice"]], C[["linnet"]] > 10 * C[["er"]],               # small world (Watts and Strogatz)
          L[["linnet"]] < 0.2 * L[["lattice"]], L[["linnet"]] < 3 * L[["er"]])
# the lattice's two statistics in closed form: clustering 3(K - 2) / (4(K - 1)) with K = 10 ties; path length =
# mean over the other users of ceiling(ring distance / 5)
kk <- c(rep(1:999, 2), 1000)
stopifnot(abs(C[["lattice"]] - 3 * 8 / (4 * 9)) < 1e-12, abs(L[["lattice"]] - mean(ceiling(kk / 5))) < 1e-12)
# the game: equilibrium exists; the key player's drop equals the drop found by removing that user and solving again
G <- matrix(0, n, n); G[gr$edges] <- 1; G[gr$edges[, 2:1]] <- 1
stopifnot(gm$decay * gm$rho < 1, abs(gm$rho - spectral_radius(G)) < 1e-9)
full <- lq_equilibrium(G, gm$a, gm$cost, gm$comp)$total
for (v in c(gm$key, gm$maxdeg[which.min(gm$maxdeg_drop)]))
  stopifnot(abs((full - lq_equilibrium(G[-v, -v], gm$a, gm$cost, gm$comp)$total) / gm$intercentrality[v] - 1) < 1e-8)
stopifnot(gm$key == which.max(gm$intercentrality), all(ixg$deg[gm$maxdeg] == max(ixg$deg)))
# deletion: correlations positive and below one, overlaps between 0 and 1
dl <- n1$deletion
stopifnot(all(dl$spearman > 0), all(dl$top_overlap >= 0 & dl$top_overlap <= 1), abs(dl$share - 0.3) < 1e-15)

## ---- where the naive coefficient comes from (stored homophily panel) -------------------------------------------------
sp <- hm$split; sn <- sp$naive; bh <- hm$reg$H$naive$b
# the parts sum to the registered coefficient; they refine the registered trait and noise parts
stopifnot(abs(sn$b - bh) < 1e-12,
          abs(sn$trait_lattice + sn$trait_rewired + sn$chance_followees + sn$chance_own + sn$influence - bh) < 1e-10,
          abs(sn$trait_lattice + sn$trait_rewired + sn$chance_followees - hm$reg$H$decomp$trait) < 1e-10,
          abs(sn$chance_own - hm$reg$H$decomp$noise) < 1e-10, sn$influence == 0,
          sn$n_lattice + sn$n_rewired == nrow(gr$edges))
# the lattice part recomputed with dense matrices (independent of nbr_sum and .within)
A <- matrix(0, n, n); A[gr$edges] <- 1; A[gr$edges[, 2:1]] <- 1
rdist <- abs(gr$edges[, 1] - gr$edges[, 2]); lat <- pmin(rdist, n - rdist) <= tr$nei
Al <- matrix(0, n, n); Al[gr$edges[lat, , drop = FALSE]] <- 1; Al[gr$edges[lat, 2:1, drop = FALSE]] <- 1
Fm <- sapply(seq_len(tr$weeks), function(t) 1 - (1 - tr$h0 - tr$b_trait * tr$trait)^(t - 1))
r <- ph$at_risk == 1; d <- ph[r, ]; dmw <- function(v) v - ave(v, d$week); s_t <- dmw(d$share_prev)
ml <- ((Al %*% Fm) / rowSums(A))[cbind(d$user, d$week)]
stopifnot(abs(tr$b_trait * sum(dmw(ml) * tr$trait[d$user]) / sum(s_t^2) - sn$trait_lattice) < 1e-10)
# pooled coefficient = w x within + (1 - w) x between, within = the week-dummy coefficient
pl <- sp$pooled
stopifnot(abs(pl$w * pl$within + (1 - pl$w) * pl$between - hm$reg$H$pooled$b) < 1e-10, abs(pl$within - bh) < 1e-12,
          abs(pl$pooled - hm$reg$H$pooled$b) < 1e-12, pl$w > 0, pl$w < 1)
# prediction: the at-risk version is the registered one; lattice + rewired = total
stopifnot(abs(sp$pred["at_risk", "total"] - hm$pred) < 1e-12,
          max(abs(sp$pred[, "lattice"] + sp$pred[, "rewired"] - sp$pred[, "total"])) < 1e-12)
# relabelling placebo: identity relabelling reproduces the coefficient; with the followees' histories unrelated to the
# user's own trait the range covers 0; its seed is the chapter's own and used nowhere else
rs <- tr$params$n2d$relabel_seed
stopifnot(abs(sp$relabel_identity - bh) < 1e-12, length(sp$relabel) == tr$params$n2d$relabel_reps, length(sp$relabel) >= 200,
          covers(q2(sp$relabel), 0), rs %in% 3701:3799, !(rs %in% c(unlist(tr$seeds), 3703, 3704)))
# the first relabelling by another route: moving user p1[j] to node j leaves every at-risk row and outcome as stored and
# gives the user the ties of her new node, so the ties are renamed and the shares recomputed with a dense matrix
set.seed(rs); p1 <- sample.int(n); e1 <- cbind(p1[gr$edges[, 1]], p1[gr$edges[, 2]])
A1 <- matrix(0, n, n); A1[e1] <- 1; A1[e1[, 2:1]] <- 1
lag_adopted <- function(p) cbind(0, matrix(p$adopted[order(p$week, p$user)], n)[, -tr$weeks])
s1 <- dmw(((A1 %*% lag_adopted(ph)) / rowSums(A1))[cbind(d$user, d$week)])
stopifnot(abs(sum(s1 * d$adopt) / sum(s1^2) - sp$relabel[1]) < 1e-12)

## ---- the coefficient on adopted long-range followees (Section 7, second trap) -----------------------------------------
# the registered panels' coefficients recomputed with dense matrices: numerator over the rewired ties, denominator all ties
long_here <- function(p) {
  q <- p[p$at_risk == 1, ]; v <- (((A - Al) %*% lag_adopted(p)) / rowSums(A))[cbind(q$user, q$week)]; v <- v - ave(v, q$week)
  sum(v * q$adopt) / sum(v^2)
}
stopifnot(abs(long_here(ph) - hm$reg$H$long$b) < 1e-12, abs(long_here(pm) - hm$reg$I$long$b) < 1e-12)
# over the replications the coefficient is near 0 without influence and positive on average with it
stopifnot(covers(q2(mc$H_long), 0), abs(mean(mc$H_long)) < 0.1 * tr$influence_main, mean(mc$I_long) > 0.5 * tr$influence_main)
# its standard deviation is over a third (no influence) and nearly half (influence) of the influence that was set, and each
# registered panel's coefficient lies inside the other design's range: a single panel does not separate the two
stopifnot(sd(mc$H_long) > tr$influence_main / 3, sd(mc$I_long) > sd(mc$H_long), sd(mc$I_long) < tr$influence_main / 2,
          covers(q2(mc$I_long), hm$reg$H$long$b), covers(q2(mc$H_long), hm$reg$I$long$b))
