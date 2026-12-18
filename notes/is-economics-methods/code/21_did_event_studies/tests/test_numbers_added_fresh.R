# tests/test_numbers_added_fresh.R
# numbers_added.json must not be older than the .rds files it is read from: recompute the registry
# with collect_numbers19_added() (numbers_def_added.R) and compare it with the file that
# 14_summary_added.R wrote. Run from the code directory:  Rscript tests/test_numbers_added_fresh.R
#
# Part 1 is the chapter 23 test of the same name, for numbers_added.json. Part 2 adds guards.

## ---- Part 1 --------------------------------------------------------------------------------------
source("numbers_def_added.R"); j <- jsonlite::read_json("numbers_added.json"); n <- collect_numbers19_added()
stopifnot(setequal(names(j), names(n)), all(abs(unlist(j[names(n)]) - unlist(n)) < 1e-12))

## ---- Part 2: guards ------------------------------------------------------------------------------
stopifnot(length(n) > 100, all(vapply(n, function(v) is.numeric(v) && length(v) == 1L && is.finite(v), logical(1))),
          length(unlist(j[names(n)])) == length(n))
# every key carries one of the six prefixes of the brief; no legacy_ keys (G23: chapter 21's old
# numbers are in numbers.json)
stopifnot(all(grepl("^(pl|cg2|ls|eq|pm|wt)_", names(n))))
# the old registries are untouched (md5 of the files fingerprinted in causal_gates/legacy/sha256_19.txt)
md5 <- unname(tools::md5sum(c("numbers.json", "numbers_cited.json")))
stopifnot(identical(md5, c("d3f6fee76d4c1bbe0e2ce1eeb2a383e9", "54f13d4c5040900a9e129b4453cc28c2")))

cat("test_numbers_added_fresh: OK\n")
