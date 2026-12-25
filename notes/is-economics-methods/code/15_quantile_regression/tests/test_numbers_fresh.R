# ------------------------------------------------------------------
# tests/test_numbers_fresh.R -- numbers.json must not be older than the res_*.rds files
# it is built from: its keys and values equal collect_numbers() to 1e-12.
# Run from the chapter code directory (tests/run_tests.R does this).
# ------------------------------------------------------------------
source("numbers_def.R"); j <- jsonlite::read_json("numbers.json"); n <- collect_numbers()
stopifnot(setequal(names(j), names(n)), all(abs(unlist(j[names(n)]) - unlist(n)) < 1e-12))
# numbers_cited.json is a JSON object: the numbers the text takes from cited papers
stopifnot(is.list(jsonlite::read_json("numbers_cited.json")))
