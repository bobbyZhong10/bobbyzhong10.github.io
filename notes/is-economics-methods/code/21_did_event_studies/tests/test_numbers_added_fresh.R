# tests/test_numbers_added_fresh.R
# numbers_added.json must not be older than the .rds files it is read from: recompute the registry
# with collect_numbers_added() (numbers_def_added.R) and compare it with the file that
# 14_summary_added.R wrote. Run from the code directory:  Rscript tests/test_numbers_added_fresh.R
# Part 1 makes that comparison; Part 2 checks the form of the registry and the files of the other scripts.

## ---- Part 1 --------------------------------------------------------------------------------------
source("numbers_def_added.R"); j <- jsonlite::read_json("numbers_added.json"); n <- collect_numbers_added()
stopifnot(setequal(names(j), names(n)), all(abs(unlist(j[names(n)]) - unlist(n)) < 1e-12))

## ---- Part 2: guards ------------------------------------------------------------------------------
stopifnot(length(n) > 100, all(vapply(n, function(v) is.numeric(v) && length(v) == 1L && is.finite(v), logical(1))),
          length(unlist(j[names(n)])) == length(n))
# every key carries one of the six prefixes of numbers_def_added.R
stopifnot(all(grepl("^(pl|cg2|ls|eq|pm|wt)_", names(n))))
# the registries written by the other scripts are the registered files (md5)
md5 <- unname(tools::md5sum(c("numbers.json", "numbers_cited.json")))
stopifnot(identical(md5, c("805d0cdd83a1dfc0585dd7f22bd5b7cb", "54f13d4c5040900a9e129b4453cc28c2")))

cat("test_numbers_added_fresh: OK\n")
