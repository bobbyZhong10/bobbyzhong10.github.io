# ------------------------------------------------------------------
# 03_network_games.R -- block N1 of the Linnet case (chapter 6, 3.1 and 3.2): network structure, the linear-quadratic
# game on Linnet's follow network, the key player, and how fragile centrality is when ties are missing.
#
# Usage (from the chapter code directory):  Rscript 03_network_games.R      (after 02_dgp.R)
# Reads linnet_graph.rds and truth37.rds; writes res_n1.rds. Seed 3702 (truth37$seeds$n1), set once: first the
# Erdos-Renyi comparison graph, then the 500 deletions.
#   (1) Small world: average shortest path length L (igraph::mean_distance) and average local clustering C
#       (igraph::transitivity, type "average"; the global one too) of Linnet's graph, of a G(n, m) random graph with
#       the same number of users and ties, and of the unrewired ring lattice (igraph::make_lattice, nei = 5).
#   (2) Game: u_i = a x_i - (cost/2) x_i^2 + comp x_i sum_j g_ij x_j with a = cost = 1, comp = 0.08 (Ballester,
#       Calvo-Armengol and Zenou 2006, no global substitution; network_fns.R). Equilibrium effort = Bonacich
#       centrality with decay comp/cost; it exists iff decay x rho(G) < 1. The drop in total effort when user i
#       leaves is her intercentrality b_i^2 / m_ii (exact). Key player = argmax; most-tied users = every user with
#       the maximum number of ties (several can tie: Linnet's graph is close to regular). Each drop is also
#       recomputed by removing the user and solving the game again.
#   (3) Missing ties: in each of 500 replications 30% of the ties are deleted at random; Bonacich centrality (same
#       decay) is recomputed on the remaining graph (bonacich_sparse) and compared with the full graph's: Spearman
#       correlation over all users, overlap of the two top-20 sets, whether the top user stays on top.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("network_fns.R")
suppressPackageStartupMessages(library(igraph))
gr <- readRDS("linnet_graph.rds"); tr <- readRDS("truth37.rds"); P <- tr$params$n1
n <- gr$n; m <- nrow(gr$edges)
set.seed(tr$seeds$n1)

## ---- (1) small world ---------------------------------------------------------------------------------------
g <- graph_from_edgelist(gr$edges, directed = FALSE)
ger <- sample_gnm(n, m)
glat <- make_lattice(n, nei = gr$nei, periodic = TRUE)
gstat <- function(h, name) data.frame(graph = name, L = mean_distance(h), C = transitivity(h, "average"),
                                      C_global = transitivity(h, "global"), connected = as.integer(is_connected(h)),
                                      n_ties = ecount(h), stringsAsFactors = FALSE)
graphs <- rbind(gstat(g, "linnet"), gstat(ger, "er"), gstat(glat, "lattice"))

## ---- (2) the game, the key player, the most-tied users --------------------------------------------------------
ix <- edge_index(gr$edges, n); deg <- ix$deg
G <- matrix(0, n, n); G[gr$edges] <- 1; G[gr$edges[, 2:1]] <- 1
eq <- lq_equilibrium(G, P$a, P$cost, P$comp)
ic <- P$a / P$cost * intercentrality(G, eq$decay)                  # drop in total effort when each user leaves
key <- which.max(ic); maxdeg <- which(deg == max(deg))
drop_exact <- function(v) eq$total - lq_equilibrium(G[-v, -v], P$a, P$cost, P$comp)$total
game <- list(a = P$a, cost = P$cost, comp = P$comp, decay = eq$decay, rho = eq$rho, total = eq$total, x = eq$x,
             intercentrality = ic, key = key, key_degree = deg[key], key_drop = ic[key], key_drop_exact = drop_exact(key),
             maxdeg = maxdeg, maxdeg_drop = ic[maxdeg], maxdeg_drop_exact = vapply(maxdeg, drop_exact, 0),
             key_in_maxdeg = as.integer(key %in% maxdeg),
             key_ic_rank = 1L, maxdeg_ic_rank = rank(-ic)[maxdeg],
             key_deg_rank = sum(deg > deg[key]) + 1L,                    # 1 + number of users with strictly more ties
             n_ic_above_maxdeg_best = sum(ic > max(ic[maxdeg])),
             rank_corr_deg_ic = cor(deg, ic, method = "spearman"),
             top_by_ic = order(-ic)[1:10])
degree <- list(mean = mean(deg), sd = sd(deg), min = min(deg), max = max(deg), n_max = length(maxdeg),
               table = table(factor(deg, levels = min(deg):max(deg))))

## ---- (3) missing ties ------------------------------------------------------------------------------------------
b_full <- bonacich_sparse(ix, eq$decay)
stopifnot(max(abs(b_full / bonacich_c(G, eq$decay) - 1)) < 1e-10)
top_full <- order(-b_full)[seq_len(P$top_k)]
keep_n <- m - round(P$del_share * m)
del <- t(vapply(seq_len(P$del_reps), function(r) {
  keep <- sort(sample.int(m, keep_n))
  b <- bonacich_sparse(edge_index(gr$edges[keep, , drop = FALSE], n), eq$decay)
  c(spearman = cor(b_full, b, method = "spearman"),
    top_overlap = length(intersect(top_full, order(-b)[seq_len(P$top_k)])) / P$top_k,
    top1_same = as.numeric(which.max(b) == which.max(b_full)),
    key_rank = rank(-b)[key])
}, numeric(4)))
deletion <- list(share = P$del_share, reps = P$del_reps, kept = keep_n, k = P$top_k,
                 spearman = del[, "spearman"], top_overlap = del[, "top_overlap"], top1_same = del[, "top1_same"],
                 key_rank = del[, "key_rank"], b_full = b_full)

saveRDS(list(graphs = graphs, degree = degree, game = game, deletion = deletion, params = P), "res_n1.rds")
print(graphs, digits = 4)
cat(sprintf("game: decay*rho = %.3f, total effort %.1f; key player %d (degree %d, drop %.2f = %.1f%%); most-tied: %d users of degree %d, drops %s\n",
            eq$decay * eq$rho, eq$total, key, deg[key], ic[key], 100 * ic[key] / eq$total, length(maxdeg), max(deg),
            paste(sprintf("%.2f", ic[maxdeg]), collapse = ", ")))
cat(sprintf("deletion of 30%%: Spearman mean %.3f [%.3f, %.3f]; top-20 overlap mean %.3f; top user stays %.2f\n",
            mean(deletion$spearman), quantile(deletion$spearman, 0.025), quantile(deletion$spearman, 0.975),
            mean(deletion$top_overlap), mean(deletion$top1_same)))
