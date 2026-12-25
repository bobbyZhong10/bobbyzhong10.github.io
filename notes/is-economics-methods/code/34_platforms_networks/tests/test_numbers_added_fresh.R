# ------------------------------------------------------------------
# tests/test_numbers_added_fresh.R -- numbers_added.json equals collect_numbers_added() to 1e-12; every key
# starts with d32_, sd34_, tip34_ or legacy_ (test_state_dependence.R checks the sd34_ keys); every legacy_ key is
# the value stored in res_twosided.rds (read, not typed); the two crossings of the tipping illustration solve its
# equation, one from below and one from above.
# Run from the chapter code directory (tests/run_tests.R does this).
# ------------------------------------------------------------------
source("numbers_def_added.R"); j <- jsonlite::read_json("numbers_added.json"); n <- collect_numbers_added()
stopifnot(setequal(names(j), names(n)), all(abs(unlist(j[names(n)]) - unlist(n)) < 1e-12))
stopifnot(all(startsWith(names(n), "d32_") | startsWith(names(n), "sd34_") |
                startsWith(names(n), "tip34_") | startsWith(names(n), "legacy_")))
L <- readRDS("res_twosided.rds")
want <- list(legacy_alpha1 = L$params$alpha1, legacy_alpha2 = L$params$alpha2, legacy_f1 = L$params$f1,
             legacy_f2 = L$params$f2, legacy_a1 = L$params$a1, legacy_b1 = L$params$b1,
             legacy_mono_p1 = L$p_star[1], legacy_mono_p2 = L$p_star[2], legacy_mono_n1 = L$n_star[1],
             legacy_mono_n2 = L$n_star[2], legacy_iso_p1 = L$p_naive[1], legacy_iso_p2 = L$p_naive[2],
             legacy_ext_cardholder = L$ext_star[2], legacy_ext_merchant = L$ext_star[1],
             legacy_markup_cardholder = L$markup_star[2], legacy_markup_merchant = L$markup_star[1],
             legacy_iso_markup_merchant = L$markup_naive[1])
stopifnot(setequal(grep("^legacy_", names(n), value = TRUE), names(want)))
for (k in names(want)) stopifnot(identical(n[[k]], as.numeric(want[[k]])))

## ---- the tipping illustration of 2.2: P(n) = (1 - n)(v0 + v1 n) at the price ----
P <- function(x) (1 - x) * (n$tip34_v0 + n$tip34_v1 * x)
slope <- function(x) n$tip34_v1 - n$tip34_v0 - 2 * n$tip34_v1 * x
stopifnot(length(grep("^tip34_", names(n))) == 5L, abs(P(n$tip34_critical_mass) - n$tip34_price) < 1e-12,
          abs(P(n$tip34_high) - n$tip34_price) < 1e-12)
stopifnot(0 < n$tip34_critical_mass, n$tip34_critical_mass < n$tip34_high, n$tip34_high < 1)
stopifnot(slope(n$tip34_critical_mass) > 0, slope(n$tip34_high) < 0)     # unstable, then stable
stopifnot(sprintf("%.2f", c(n$tip34_v0, n$tip34_v1, n$tip34_price)) == c("0.15", "1.35", "0.22"),
          sprintf("%.3f", c(n$tip34_critical_mass, n$tip34_high)) == c("0.063", "0.826"))
