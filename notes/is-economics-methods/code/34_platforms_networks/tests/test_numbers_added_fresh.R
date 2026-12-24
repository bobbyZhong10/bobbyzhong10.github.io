# ------------------------------------------------------------------
# tests/test_numbers_added_fresh.R -- numbers_added.json equals collect_numbers32_added() to 1e-12; every key
# starts with d32_, sd34_ or legacy_ (test_state_dependence.R checks the sd34_ keys); every legacy_ key is the value stored in res24_twosided.rds (read, not typed).
# Run from the chapter code directory (tests/run_tests.R does this).
# ------------------------------------------------------------------
source("numbers_def_added.R"); j <- jsonlite::read_json("numbers_added.json"); n <- collect_numbers32_added()
stopifnot(setequal(names(j), names(n)), all(abs(unlist(j[names(n)]) - unlist(n)) < 1e-12))
stopifnot(all(startsWith(names(n), "d32_") | startsWith(names(n), "sd34_") | startsWith(names(n), "legacy_")))
L <- readRDS("res24_twosided.rds")
want <- list(legacy_alpha1 = L$params$alpha1, legacy_alpha2 = L$params$alpha2, legacy_f1 = L$params$f1,
             legacy_f2 = L$params$f2, legacy_a1 = L$params$a1, legacy_b1 = L$params$b1,
             legacy_mono_p1 = L$p_star[1], legacy_mono_p2 = L$p_star[2], legacy_mono_n1 = L$n_star[1],
             legacy_mono_n2 = L$n_star[2], legacy_iso_p1 = L$p_naive[1], legacy_iso_p2 = L$p_naive[2],
             legacy_ext_cardholder = L$ext_star[2], legacy_ext_merchant = L$ext_star[1],
             legacy_markup_cardholder = L$markup_star[2], legacy_markup_merchant = L$markup_star[1],
             legacy_iso_markup_merchant = L$markup_naive[1])
stopifnot(setequal(grep("^legacy_", names(n), value = TRUE), names(want)))
for (k in names(want)) stopifnot(identical(n[[k]], as.numeric(want[[k]])))
