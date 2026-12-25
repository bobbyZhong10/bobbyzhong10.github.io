# ============================================================
# Chapter 32 - collect_numbers32(dir): the printed numbers of the chapter as a nested list of
# numeric scalars, computed from the stored results of scripts 01 and 02. 04_summary.R writes the list
# to numbers.json, and tests/test_numbers_fresh.R compares the file with it.
#
# Reads, in `dir`: dgp.rds (script 01), ct.rds (script 02), and script 02 for one constant.
#
#   entry_data          Section 6.1: markets with 0 to 3 entrants, share with at least one, entry rates
#                       of the brands, correlation of market size with the number of entrants
#   independent_probit  Sections 1 and 6.2: share of markets with two or more entrants, in the independent
#                       probit and in the data, and the correlation of the entry of A and B
#   ordered_probit      Sections 4.1 and 6.3: size coefficient, cut points, and s_3/s_2, the ratio of the
#                       per-firm thresholds
#   multiplicity        Sections 1 and 6.4: markets with 1, 2 and 3 equilibria, share with more than one
#   estimated_set       Sections 1, 4.4 and 6.4: simulation draws, grid step, and for each tolerance on
#                       1000 Q_n the end points of the estimated set of delta
#   selection_rule      Sections 1 and 6.4: simulated maximum likelihood under two selection rules
#   set_monte_carlo     Sections 4.4 and 6.4: the estimated set in new data sets of the same design
# ============================================================
collect_numbers32 <- function(dir = ".") {
  D <- readRDS(file.path(dir, "dgp.rds")); CT <- readRDS(file.path(dir, "ct.rds"))
  size <- D$dt_m$size; N <- D$Nentry; Fpot <- ncol(D$config)

  ## independent probit, as in script 01: probability of 0 and of exactly 1 entrant in each market
  indep <- glm(enter ~ size + Z, data = D$long, family = binomial(link = "probit"))
  pm <- matrix(fitted(indep), ncol = Fpot, byrow = TRUE)
  P0 <- apply(1 - pm, 1, prod)
  P1 <- rowSums(sapply(1:Fpot, function(f) pm[, f] * apply(1 - pm[, -f, drop = FALSE], 1, prod)))

  ## tolerance of the tighter set, read from the line of script 02 that defines inset05
  src <- grep("^inset05<-", readLines(file.path(dir, "02_multiplicity_ciliberto_tamer.R"), warn = FALSE), value = TRUE)
  stopifnot(length(src) == 1L)
  tight <- as.numeric(sub(".*<= *([0-9.]+)\\].*", "\\1", src))

  nums <- list(
    entry_data = list(
      markets = length(N), markets_0_entrants = sum(N == 0), markets_1_entrant = sum(N == 1),
      markets_2_entrants = sum(N == 2), markets_3_entrants = sum(N == 3),
      share_at_least_one_entrant = mean(N >= 1),
      entry_rate_A = mean(D$config[, 1]), entry_rate_B = mean(D$config[, 2]), entry_rate_C = mean(D$config[, 3]),
      cor_size_entrants = cor(size, N)),
    independent_probit = list(
      share_two_or_more_model = mean(1 - P0 - P1), share_two_or_more_data = mean(N >= 2),
      cor_entry_A_B = cor(D$config[, 1], D$config[, 2])),
    ordered_probit = list(
      size_coefficient = unname(D$br$gS), cut_1 = D$br$cuts[1], cut_2 = D$br$cuts[2], cut_3 = D$br$cuts[3],
      threshold_ratio_s3_s2 = D$br$sthr[3] / D$br$sthr[2]),
    multiplicity = list(
      markets_1_equilibrium = sum(CT$mult == 1), markets_2_equilibria = sum(CT$mult == 2),
      markets_3_equilibria = sum(CT$mult == 3), share_multiple = CT$mult_share),
    estimated_set = list(
      draws_per_market = CT$S, grid_step = round(CT$grid[2] - CT$grid[1], 2),
      tolerance = CT$tol, lower = min(CT$inset), upper = max(CT$inset),
      tight_tolerance = tight,
      tight_lower = min(CT$inset05), tight_upper = max(CT$inset05)),
    selection_rule = list(
      draws_per_market = CT$S_nll, grid_step = round(CT$gridB[2] - CT$gridB[1], 2),
      delta_hat_most_profitable_first = CT$dA, delta_hat_brand_priority = CT$dB,
      min_nll_most_profitable_first = min(CT$nllA), min_nll_brand_priority = min(CT$nllB)),
    set_monte_carlo = list(
      data_sets = CT$R, draws_per_market = CT$S,
      share_contains_truth = unname(CT$mc_share["contains"]), share_empty = unname(CT$mc_share["empty"])))

  ok <- vapply(unlist(nums, recursive = FALSE), function(v) is.numeric(v) && length(v) == 1L && is.finite(v), logical(1))
  if (!all(ok)) stop("collect_numbers32: not a finite scalar: ", paste(names(ok)[!ok], collapse = ", "))
  nums
}
