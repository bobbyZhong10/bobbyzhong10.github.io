# tests/test_conclusions.R
# The conclusions that chapter 32 draws from the Volt data, checked on the stored results.
# Run from the code directory:  Rscript tests/test_conclusions.R
D <- readRDS("dgp.rds"); CT <- readRDS("ct.rds"); tr <- D$truth
source("numbers_def.R"); n <- collect_numbers32()
Mkt <- nrow(D$config); config <- D$config * 1L

## ---- all Nash equilibria, enumerated independently of script 02 --------------------------------
# rows of `prof` are the 8 entry profiles; a profile is an equilibrium when every entrant has nonnegative
# profit and every other brand would have negative profit
prof <- as.matrix(expand.grid(A = 0:1, B = 0:1, C = 0:1))
equilibria <- function(base, delta) {
  rivals <- rowSums(prof) - prof
  gain <- matrix(base, 8, 3, byrow = TRUE) - delta * rivals
  which(rowSums((gain >= 0) == (prof == 1)) == 3)
}
base <- tr$b0 + tr$bS * D$dt_m$size + tr$a_Z * D$Z + D$xi + D$eps
eq <- lapply(seq_len(Mkt), function(m) equilibria(base[m, ], tr$delta))
stopifnot(identical(lengths(eq), as.integer(CT$mult)), all(lengths(eq) >= 1))
# the observed profile, built by entry in order of profitability, is an equilibrium in every market
obs <- 1L + as.vector(config %*% c(1L, 2L, 4L))
stopifnot(all(mapply(function(s, o) o %in% s, eq, obs)))
# the number of entrants is the same in all equilibria of a market; who enters is not
n_eq <- lapply(eq, function(s) unique(rowSums(prof)[s]))
stopifnot(all(lengths(n_eq) == 1), n$multiplicity$share_multiple > 0.05, n$multiplicity$share_multiple < 0.15)

## ---- the independent probit overstates how crowded markets are (Sections 1 and 6.2) ------------
p <- n$independent_probit
stopifnot(p$share_two_or_more_model > p$share_two_or_more_data, abs(p$cor_entry_A_B) < 0.1)

## ---- ordered probit on the number (Sections 4.1 and 6.3) ---------------------------------------
cuts <- D$br$cuts; gS <- unname(D$br$gS); step <- diff(cuts)
stopifnot(gS > 0, all(step > 0), abs(step[2] / step[1] - 1) < 0.05)       # increasing, almost evenly spaced
ratio <- function(shift) { s <- (cuts / gS + shift) / (1:3); s[3] / s[2] }  # s_3/s_2 after adding a constant to the index
stopifnot(D$br$sthr[1] < 0, abs(ratio(0) - n$ordered_probit$threshold_ratio_s3_s2) < 1e-10, ratio(0) > 1, ratio(10) < 1)

## ---- criterion and estimated set (Sections 4.4 and 6.4) ----------------------------------------
Q <- 1000 * CT$Q; g <- CT$grid; i0 <- which.min(abs(g - tr$delta))
at <- function(tol) g[Q <= tol]
stopifnot(all(Q > 0),                                                      # never exactly zero
          all(diff(Q[g < 1.15]) < 0), all(diff(Q[g > 1.15]) > 0),
          Q[i0 - 3] > 5 * Q[i0 + 3],                                       # steep below the truth, flat above it
          isTRUE(all.equal(at(0.15), c(1.1, 1.2, 1.3, 1.4))), isTRUE(all.equal(at(0.05), c(1.2, 1.3))),
          isTRUE(all.equal(min(CT$inset), tr$delta)), min(CT$inset05) > tr$delta)
# "all three enter" is the only equilibrium whenever it is one, so its two bounds are equal, and its
# probability falls strictly in delta: one equality that pins delta down
all3 <- 8L
for (d in g) {
  e <- lapply(seq_len(Mkt), function(m) equilibria(base[m, ], d)); has <- vapply(e, function(s) all3 %in% s, logical(1))
  stopifnot(all(lengths(e)[has] == 1), identical(has, apply(base, 1, min) >= 2 * d))
}

## ---- point estimates under two selection rules (Sections 1, 6.4 and 7) -------------------------
s <- n$selection_rule
stopifnot(abs(s$delta_hat_most_profitable_first - CT$gridB[which.min(CT$nllA)]) < 1e-12,
          abs(s$delta_hat_brand_priority - CT$gridB[which.min(CT$nllB)]) < 1e-12,
          s$delta_hat_brand_priority < s$delta_hat_most_profitable_first,                       # the wrong rule is lower
          abs(s$delta_hat_brand_priority - tr$delta) < abs(s$delta_hat_most_profitable_first - tr$delta),  # and closer here
          s$min_nll_most_profitable_first < s$min_nll_brand_priority)                           # the correct rule fits better

## ---- the set in new data sets: about half contain the truth, about two fifths are empty --------
m <- n$set_monte_carlo
stopifnot(abs(m$share_contains_truth - 1 / 2) < 0.05, abs(m$share_empty - 2 / 5) < 0.05)

cat("test_conclusions: OK\n")
