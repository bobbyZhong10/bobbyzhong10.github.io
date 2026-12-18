# tests/test_numbers_added_fresh.R
# numbers_added.json must not be older than the files it is read from: recompute the registry with
# collect_numbers21_added() (numbers_def_added.R) and compare it with the file 12_summary_added.R wrote.
# Run from the code directory:  Rscript tests/test_numbers_added_fresh.R
#
# Part 1 is tests/test_numbers_fresh.R for numbers_added.json. Part 2 adds guards.

## ---- Part 1 --------------------------------------------------------------------------------------
source("numbers_def_added.R"); j <- jsonlite::read_json("numbers_added.json"); n <- collect_numbers21_added()
stopifnot(setequal(names(j), names(n)), all(abs(unlist(j[names(n)]) - unlist(n)) < 1e-12))

## ---- Part 2: guards ------------------------------------------------------------------------------
stopifnot(length(n) > 50, all(vapply(n, function(v) is.numeric(v) && length(v) == 1L && is.finite(v), logical(1))),
          length(unlist(j[names(n)])) == length(n))
# every key carries one of the three prefixes of the brief; the old keys stay in numbers.json
stopifnot(all(grepl("^(pc|pred|plot)_", names(n))))
# the old registries are untouched (md5 of the files fingerprinted in causal_gates/legacy/sha256_21.txt)
md5 <- unname(tools::md5sum(c("numbers.json", "numbers_cited.json")))
stopifnot(identical(md5, c("a29f6cf18ccd8db2613dba405d8a0c47", "a2b08d348968dfb6f10f0073e0bf54df")))

cat("test_numbers_added_fresh: OK\n")
