# ------------------------------------------------------------------
# tests/test_dgp.R -- chapter 6, Task 27: the Linnet data written by 02_dgp.R (linnet_graph.rds,
# linnet_panel_h.rds, linnet_panel.rds, truth37.rds) and the functions Task 27 appends to network_fns.R.
# Run from the chapter code directory (tests/run_tests.R does this).
#
# Directions and thresholds were fixed before the first registered run and are derived in
# task-27-evidence/thresholds.md (rule K1.1). Function checks compare each function with a computation that does not
# rearrange it (dense adjacency matrices, explicit dummy regressions, breadth-first distances, igraph).
# ------------------------------------------------------------------
source("network_fns.R")
suppressPackageStartupMessages(library(igraph))
tr <- readRDS("truth37.rds"); gr <- readRDS("linnet_graph.rds")
ph <- readRDS("linnet_panel_h.rds"); pm <- readRDS("linnet_panel.rds")
n <- tr$n_users; Tw <- tr$weeks

## ---- the brief's checks ---------------------------------------------------------------------------------------
# graph: about 2,000 users, nei = 5 on each side (10,000 ties), connected, simple
g <- graph_from_edgelist(gr$edges, directed = FALSE)
stopifnot(n == 2000, gr$n == n, vcount(g) == n, ecount(g) == n * tr$nei, tr$nei == 5, is_connected(g),
          !any(which_multiple(g)), !any(which_loop(g)), abs(mean(degree(g)) - 2 * tr$nei) < 1e-12)
# the analysis panels hold no trait column (the researcher does not see the trait)
cols <- c("user", "week", "adopt", "adopted", "at_risk", "share_prev")
for (p in list(ph, pm)) stopifnot(identical(names(p), cols), !any(grepl("trait|type|taste", names(p), ignore.case = TRUE)))
# homophily: the correlation of the trait at the two ends of a tie is above the threshold fixed beforehand
stopifnot(tr$assortativity > 0.4, abs(tr$assortativity - assortativity_trait(gr$edges, tr$trait)) < 1e-12,
          abs(tr$assortativity - assortativity(g, tr$trait, directed = FALSE)) < 1e-10)          # igraph, independent
# truth: no influence in the homophily panel, positive influence in the main panel
stopifnot(tr$influence_h == 0, tr$influence_main > 0, tr$weeks == 26)
# the hazard h0 + b_trait x + influence s stays inside (0, 1) for every x in (0, 1) and s in [0, 1], so the linear
# probability model with the trait is the conditional expectation (thresholds.md, D3)
stopifnot(tr$h0 > 0, tr$b_trait > 0, tr$h0 + tr$b_trait + tr$influence_main < 1, all(tr$trait > 0), all(tr$trait < 1),
          tr$hazard_min > 0, tr$hazard_max < 1)
stopifnot(identical(names(tr$bass), c("p_inn", "q_imi", "m", "weeks")), tr$bass$q_imi > tr$bass$p_inn,
          tr$bass$p_inn + tr$bass$q_imi < 1)

## ---- added checks: panels ---------------------------------------------------------------------------------------
adj <- as_adj_list(g, mode = "all")
wk_of <- function(p) { w <- rep(NA_integer_, n); a <- p[p$adopt == 1, ]; w[a$user] <- a$week; w }
wh <- wk_of(ph); wm <- wk_of(pm)
for (p in list(ph, pm)) {
  w <- wk_of(p); W <- ifelse(is.na(w), Tw + 1L, w)
  stopifnot(nrow(p) == n * Tw, identical(p$user, rep(seq_len(n), Tw)), identical(p$week, rep(seq_len(Tw), each = n)),
            all(tapply(p$adopt, p$user, sum) <= 1),                                            # one adoption at most
            identical(p$adopted, as.integer(W[p$user] <= p$week)),                             # cumulative status
            identical(p$at_risk, as.integer(W[p$user] >= p$week)),                             # not adopted before the week
            all(p$adopt <= p$at_risk), all(p$share_prev >= 0 & p$share_prev <= 1))
  # share_prev = share of followees adopted by the end of the previous week, recomputed from igraph's adjacency lists
  # (own adoption excluded; week 1 sees no adopters): catches a lag or a self-inclusion error
  sp <- unlist(lapply(seq_len(Tw), function(t) vapply(adj, function(nb) mean(W[as.integer(nb)] <= t - 1), 0)))
  stopifnot(max(abs(sp - p$share_prev)) < 1e-15, all(p$share_prev[p$week == 1] == 0))
}
# paired variant (same users, traits and weekly draws): influence can only bring adoption forward
stopifnot(all(ifelse(is.na(wm), Tw + 1L, wm) <= ifelse(is.na(wh), Tw + 1L, wh)), sum(!is.na(wm)) > sum(!is.na(wh)))
# the generator reproduces the saved data from the stored seed
set.seed(tr$seeds$dgp); re <- linnet_generate(tr$params$dgp)
stopifnot(identical(re$edges, gr$edges), identical(re$trait, tr$trait), identical(re$panel_h, ph), identical(re$panel_main, pm))
# seeds: the chapter's own range, all different, none used by Task 26 (3703) or the inserted chapters (Task 21 list)
sd <- unlist(tr$seeds)
stopifnot(all(sd %in% 3701:3708), !anyDuplicated(sd), !any(sd %in% c(3703, 3704)))

## ---- added checks: functions appended in Task 27 -----------------------------------------------------------------
set.seed(99271)                                   # one-off seed for random test inputs (disjoint from 3701-3708)
G <- as.matrix(as_adjacency_matrix(g, sparse = FALSE)); dimnames(G) <- NULL
ix <- edge_index(gr$edges, n)
ad <- runif(n) < 0.3; w <- rnorm(n)
stopifnot(identical(ix$deg, as.integer(rowSums(G))), identical(nbr_count(ix, ad), as.integer(drop(G %*% ad))),
          max(abs(nbr_sum(ix, w) - drop(G %*% w))) < 1e-12)
# within-week OLS = OLS with explicit week dummies (coefficients and conventional standard errors)
rr <- ph$at_risk == 1; yy <- ph$adopt[rr]; ss <- ph$share_prev[rr]; ww <- ph$week[rr]; xx <- tr$trait[ph$user[rr]]
fw <- lpm_within(yy, ww, cbind(share = ss, trait = xx))
D <- outer(ww, sort(unique(ww)), "==") * 1; Xf <- cbind(D, ss, xx); fl <- lm.fit(Xf, yy)
Vf <- sum(fl$residuals^2) / (length(yy) - ncol(Xf)) * solve(crossprod(Xf))
stopifnot(max(abs(fw$b - fl$coefficients[c("ss", "xx")])) < 1e-12,
          max(abs(fw$se_conv - sqrt(diag(Vf))[ncol(Xf) - 1:0])) < 1e-12)
# Bass OLS: on the noise-free discrete map the regression fits exactly and returns the three parameters
bm <- bass_mean_path(1000, 0.04, 0.5, 30); bo <- bass_ols(bm)
rel <- function(x, y) abs(x / y - 1)
stopifnot(bo$valid, rel(bo$m, 1000) < 1e-8, rel(bo$p_inn, 0.04) < 1e-8, rel(bo$q_imi, 0.5) < 1e-8, bo$other_root < 0,
          rel(bo$coef[["a"]], 0.04 * 1000) < 1e-8, rel(bo$coef[["b"]], 0.5 - 0.04) < 1e-8, rel(bo$coef[["c"]], -0.5 / 1000) < 1e-8)
set.seed(99272); bs <- bass_sim_discrete(500, 0.05, 0.4, 20)
stopifnot(sum(bs) <= 500, all(bs >= 0), is.integer(bs))
# count contagion = share-threshold contagion (Task 26's threshold_spread) on the regular lattice with q = k / degree,
# and = a dense-matrix implementation on small random graphs
lat <- make_lattice(n, nei = 5, periodic = TRUE); el <- as_edgelist(lat, names = FALSE); il <- edge_index(el, n)
Gl <- as.matrix(as_adjacency_matrix(lat, sparse = FALSE)); dimnames(Gl) <- NULL
for (k in 1:2) {
  s0 <- c(1:6, 1995:2000)
  stopifnot(identical(contagion_count(il, k, s0)$adopted, threshold_spread(Gl, k / 10, s0)$adopted))
}
dense_count <- function(Gs, k, seeds) { a <- seq_len(nrow(Gs)) %in% seeds; repeat { nw <- !a & drop(Gs %*% a) >= k; if (!any(nw)) break; a <- a | nw }; a }
for (r in 1:20) {
  gs <- sample_gnp(40, 0.12); es <- as_edgelist(gs, names = FALSE); if (nrow(es) == 0) next
  Gs <- as.matrix(as_adjacency_matrix(gs, sparse = FALSE)); sd0 <- sample(40, 4); k <- sample(1:3, 1)
  cc <- contagion_count(edge_index(es, 40), k, sd0)
  stopifnot(identical(cc$adopted, dense_count(Gs, k, sd0)), abs(cc$final - mean(cc$adopted)) < 1e-15)
}
# word of mouth with beta = 1 is breadth-first spread: after t weeks, every user within t ties of a seed
s1 <- c(5, 900); Um <- matrix(runif(n * 4), n, 4); dd <- apply(distances(g, v = s1), 2, min)
stopifnot(max(abs(wom_spread(ix, s1, 1, Um) - vapply(1:4, function(t) mean(dd <= t), 0))) < 1e-15,
          max(abs(wom_spread(ix, s1, 0, Um) - 2 / n)) < 1e-15)
# sparse Bonacich = dense Bonacich (Task 26's bonacich_c) on the Linnet graph
stopifnot(max(abs(bonacich_sparse(ix, 0.08) / bonacich_c(G, 0.08) - 1)) < 1e-10)
# adoption simulator: without trait or influence the adoption week is the first week with U < h0
Ut <- matrix(runif(n * Tw), n, Tw); st <- adopt_sim(ix, rep(0.5, n), 0.05, 0, 0, Ut)
fw1 <- apply(Ut < 0.05, 1, function(v) if (any(v)) which(v)[1] else NA_integer_)
stopifnot(identical(st$week, fw1))
# dispersed seeding: one user in each of B equal stretches of the ring
sdp <- seed_dispersed(n, 20); stopifnot(length(sdp) == 20, identical(as.integer((sdp - 1) %/% 100), 0:19))
