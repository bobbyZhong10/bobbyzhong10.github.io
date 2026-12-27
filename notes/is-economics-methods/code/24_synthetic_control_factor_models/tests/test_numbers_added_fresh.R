# tests/test_numbers_added_fresh.R
# numbers_added.json must not be older than res_event.rds and res_event_mc.rds: recompute the registry with
# collect_numbers_added() (numbers_def_added.R) and compare it with the file 12_summary_added.R wrote.
# Run from the code directory:  Rscript tests/test_numbers_added_fresh.R
source("numbers_def_added.R"); j <- jsonlite::read_json("numbers_added.json"); n <- collect_numbers_added()
stopifnot(setequal(names(j), names(n)), all(abs(unlist(j[names(n)]) - unlist(n)) <= 1e-12 * pmax(1, abs(unlist(n)))))
stopifnot(length(n) > 100, all(vapply(n, function(v) is.numeric(v) && length(v) == 1L && is.finite(v), logical(1))), all(startsWith(names(n), "s5_")))
# no key of the two registries of the chapter has the same name
stopifnot(!any(names(n) %in% names(jsonlite::read_json("numbers.json"))))
cat("test_numbers_added_fresh: OK\n")
