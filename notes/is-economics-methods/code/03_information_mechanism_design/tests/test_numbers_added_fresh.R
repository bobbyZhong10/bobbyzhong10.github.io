# ------------------------------------------------------------------
# tests/test_numbers_added_fresh.R -- numbers_added.json equals collect_numbers03_added() to 1e-12 (block V5).
# Run from the chapter code directory (tests/run_tests.R does this).
# ------------------------------------------------------------------
source("numbers_def_added.R"); j <- jsonlite::read_json("numbers_added.json"); n <- collect_numbers03_added()
stopifnot(setequal(names(j), names(n)), all(abs(unlist(j[names(n)]) - unlist(n)) < 1e-12))
# every key starts with v5_, and none collides with a key of the chapter's numbers.json
stopifnot(all(startsWith(names(n), "v5_")), !any(names(n) %in% names(jsonlite::read_json("numbers.json"))))
