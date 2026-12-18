# ------------------------------------------------------------------
# tests/test_numbers_added_fresh.R -- numbers_added.json equals collect_numbers04_added() to 1e-12 (C0 extension).
# The chapter's numbers.json is checked by test_numbers_fresh.R and is not touched by the extension.
# Run from the chapter code directory (tests/run_tests.R does this).
# ------------------------------------------------------------------
source("numbers_def_added.R"); j <- jsonlite::read_json("numbers_added.json"); n <- collect_numbers04_added()
stopifnot(setequal(names(j), names(n)), all(abs(unlist(j[names(n)]) - unlist(n)) < 1e-12))
# every key starts with c0x_, and no key collides with the chapter's numbers.json
stopifnot(all(startsWith(names(n), "c0x_")), !any(names(n) %in% names(jsonlite::read_json("numbers.json"))))
