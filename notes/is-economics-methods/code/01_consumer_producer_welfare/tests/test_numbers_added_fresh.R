# ------------------------------------------------------------------
# tests/test_numbers_added_fresh.R -- numbers_added.json equals collect_numbers01_added() to 1e-12
# (block W4; the brief's one-line specification, written out).
# Run from the chapter code directory (tests/run_tests.R does this).
# ------------------------------------------------------------------
source("numbers_def_added.R"); j <- jsonlite::read_json("numbers_added.json"); n <- collect_numbers01_added()
stopifnot(setequal(names(j), names(n)), all(abs(unlist(j[names(n)]) - unlist(n)) < 1e-12))
# every key starts with w4_
stopifnot(all(startsWith(names(n), "w4_")))
