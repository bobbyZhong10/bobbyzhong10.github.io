# ------------------------------------------------------------------
# 01_theory.R -- chapter 6, hand block N0 of the Linnet case: the numbers the text works through
# by hand for Theorems 1 to 10.
#
# Usage (from the chapter code directory):  Rscript 01_theory.R
# Writes res_n0.rds. Deterministic: every number is a closed form from network_fns.R (header: models, assumptions,
# regions of validity), so two runs give identical files. The closed forms are checked against independent
# numerical solutions and enumerations in tests/test_fns.R; the conclusions in tests/test_theory.R.
#
# Scenario: Linnet is a review and user-generated-content community with a follow network. Every parameter below is
# the executor's choice, illustrative and internally consistent; none is a published estimate. Amounts in USD.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("network_fns.R")

edges <- rbind(c(1, 2), c(1, 4), c(1, 5), c(2, 3))
G5 <- matrix(0, 5, 5)
for (k in seq_len(nrow(edges))) G5[edges[k, 1], edges[k, 2]] <- G5[edges[k, 2], edges[k, 1]] <- c(1, 1, 1, 2)[k]

P <- list(
  # 3.1-3.2 five Linnet users. User 1 follows and is followed by users 2, 4 and 5 (ordinary ties, weight 1); user 2
  # and user 3 are a strong tie (weight 2: they reply to each other every day). Linear-quadratic game in posting
  # effort: u_i = a x_i - (cost/2) x_i^2 + comp x_i sum_j g_ij x_j with a = 1, cost = 1, comp = 0.2.
  # No unweighted five-node graph has a key player different from the most-tied user (exhaustive search,
  # task-26-evidence/thresholds.md); the strong tie is what separates the two here.
  network = list(G = G5, a = 1, cost = 1, comp = 0.2),
  # 3.4 binary signals of precision 0.7 (the BHW coin rule for indifferent agents)
  cascade = list(prec = 0.7),
  # 3.3 Bass coefficients per week for a new Linnet feature: innovation 0.03, imitation 0.38
  bass = list(p_inn = 0.03, q_imi = 0.38),
  # 4.3 two Linnet moderators share a public good (hours of moderation); Cobb-Douglas weight on private time 0.5;
  # endowments in hours per week: equal (10, 10), unequal (12, 8), very unequal (16, 4) -- total 20 in each case
  pg = list(a_priv = 0.5, w_equal = c(10, 10), w_unequal = c(12, 8), w_poor = c(16, 4)),
  # 4.4 Tullock contest for a featured-review prize of 1,000 USD with 2, 5 and 10 contestants (r = 1)
  tullock = list(V = 1000, n = c(2, 5, 10)),
  # 4.2 five heavy posters share the front-page feed: return per post a - b X with a = 10, b = 1 (USD per post,
  # X = total posts per day), private cost c = 2 USD per post
  commons = list(n = 5, a = 10, b = 1, c = 2),
  # 4.1 career concerns (two periods): discount 0.9, prior variance of ability 1, cost 1; output noise variance
  # 1 (set 1) or 4 (set 2: a noisier measure of a creator's work); a five-period profile for set 1
  career = list(set1 = c(delta = 0.9, var_ability = 1, var_noise = 1, cost = 1),
                set2 = c(delta = 0.9, var_ability = 1, var_noise = 4, cost = 1), T_profile = 5),
  # 4.1 reputation (Klein and Leffler via chapter 2's Theorem 16): a Linnet seller sells 100 units a month;
  # high quality costs 10 USD a unit, low quality 6 USD; monthly discount 0.9 (set 1) or 0.95 (set 2)
  reputation = list(set1 = c(delta = 0.90, c_high = 10, c_low = 6, q = 100),
                    set2 = c(delta = 0.95, c_high = 10, c_low = 6, q = 100)),
  # 4.4 two-reviewer tournament: output = effort + N(0, 10^2) noise (USD of value), effort cost 0.05 e^2 / 2;
  # prize spread 20 USD (set 1) or the first-best spread 1/g0 (set 2)
  tournament = list(set1 = c(dW = 20, sigma = 10, cost = 0.05), set2 = c(dW = NA, sigma = 10, cost = 0.05))
)
P$tournament$set2[["dW"]] <- tournament_effort(1, P$tournament$set2[["sigma"]], P$tournament$set2[["cost"]])$dW_first_best

## ---- 3.1-3.2 network, centrality, equilibrium effort, key player ------------------------------------------
Nw <- P$network
eq <- lq_equilibrium(Nw$G, Nw$a, Nw$cost, Nw$comp)
ic <- intercentrality(Nw$G, eq$decay)
drop_i <- vapply(seq_len(nrow(Nw$G)), function(i) eq$total - lq_equilibrium(Nw$G[-i, -i], Nw$a, Nw$cost, Nw$comp)$total, 0)
deg <- rowSums(Nw$G > 0)
network <- list(degree = deg, strength = rowSums(Nw$G), eigen = eigen_c(Nw$G), bonacich = bonacich_c(Nw$G, eq$decay),
                decay = eq$decay, rho = eq$rho, x = eq$x, total = eq$total, intercentrality = ic, drop = drop_i,
                key_player = which.max(ic), max_degree = which.max(deg), bonacich_top = which.max(bonacich_c(Nw$G, eq$decay)),
                eigen_top = which.max(eigen_c(Nw$G)))

## ---- 3.4 cascade: the first pair of agents and the limit ------------------------------------------------
c2 <- cascade_probs(P$cascade$prec, 2); cinf <- cascade_probs(P$cascade$prec, Inf)
cascade <- list(pair_up = c2[["pair_up"]], pair_down = c2[["pair_down"]], pair_none = c2[["pair_none"]],
                after4_wrong = cascade_probs(P$cascade$prec, 4)[["wrong"]],
                limit_correct = cinf[["correct"]], limit_wrong = cinf[["wrong"]],
                own_pair_up = cascade_probs(P$cascade$prec, 2, tie = "own")[["pair_up"]],
                own_limit_wrong = cascade_probs(P$cascade$prec, Inf, tie = "own")[["wrong"]])

## ---- 3.3 Bass peak ------------------------------------------------------------------------------------
bass <- bass_peak(P$bass$p_inn, P$bass$q_imi)
bass$F_at_10 <- bass_F(10, P$bass$p_inn, P$bass$q_imi); bass$F_at_26 <- bass_F(26, P$bass$p_inn, P$bass$q_imi)

## ---- 4.3 two-person public good ------------------------------------------------------------------------
pg <- list(equal = pg_nash(P$pg$w_equal, P$pg$a_priv), unequal = pg_nash(P$pg$w_unequal, P$pg$a_priv),
           poor = pg_nash(P$pg$w_poor, P$pg$a_priv), G_samuelson = pg_samuelson(P$pg$w_equal, P$pg$a_priv))
stopifnot(sum(P$pg$w_equal) == sum(P$pg$w_unequal), sum(P$pg$w_unequal) == sum(P$pg$w_poor))

## ---- 4.4 Tullock contest ---------------------------------------------------------------------------------
tullock <- do.call(rbind, lapply(P$tullock$n, function(n) {
  t <- tullock_eq(n, P$tullock$V); data.frame(n = n, x = t$x, total = t$total, dissipation = t$dissipation, payoff = t$payoff)
}))

## ---- 4.2 commons and the Pigou tax ------------------------------------------------------------------------
Cm <- P$commons
commons <- commons_eq(Cm$n, Cm$a, Cm$b, Cm$c)
taxed <- commons_eq(Cm$n, Cm$a, Cm$b, Cm$c, tax = commons$tax_pigou)
commons$X_taxed <- taxed$X_nash; commons$x_taxed <- taxed$x_nash
commons$marginal_external_cost <- Cm$b * commons$X_opt * (Cm$n - 1) / Cm$n      # b X* (n - 1)/n, equals the tax

## ---- 4.1 career concerns and reputation ----------------------------------------------------------------------
ce <- function(v, T = 2) career_effort(v[["delta"]], v[["var_ability"]], v[["var_noise"]], v[["cost"]], T)
career <- list(set1 = list(e = ce(P$career$set1), signal_weight = P$career$set1[["var_ability"]] /
                             (P$career$set1[["var_ability"]] + P$career$set1[["var_noise"]])),
               set2 = list(e = ce(P$career$set2), signal_weight = P$career$set2[["var_ability"]] /
                             (P$career$set2[["var_ability"]] + P$career$set2[["var_noise"]])),
               profile = ce(P$career$set1, P$career$T_profile), first_best = 1 / P$career$set1[["cost"]])
rp <- function(v) {
  r <- reputation_premium(v[["delta"]], v[["c_high"]], v[["c_low"]], v[["q"]])
  r$thm16_cutoff <- ((r$p_min - v[["c_low"]]) - (r$p_min - v[["c_high"]])) / (r$p_min - v[["c_low"]])   # (T - R)/(T - P), P = 0
  r$interest <- 1 / v[["delta"]] - 1
  r
}
reputation <- list(set1 = rp(P$reputation$set1), set2 = rp(P$reputation$set2))

## ---- 4.4 tournament -----------------------------------------------------------------------------------------
te <- function(v) tournament_effort(v[["dW"]], v[["sigma"]], v[["cost"]])
tournament <- list(set1 = te(P$tournament$set1), set2 = te(P$tournament$set2), first_best = 1 / P$tournament$set1[["cost"]])

saveRDS(list(params = P, network = network, cascade = cascade, bass = bass, pg = pg, tullock = tullock,
             commons = commons, career = career, reputation = reputation, tournament = tournament), "res_n0.rds")
cat("01_theory.R: res_n0.rds written\n")
cat(sprintf("  key player %d, most ties %d; total effort %.4f; cascade pair up/down/none %.4f/%.4f/%.4f; Bass peak %.4f\n",
            network$key_player, network$max_degree, network$total, cascade$pair_up, cascade$pair_down, cascade$pair_none, bass$t_peak))
