# tests/test_numbers_added_fresh.R
# numbers_added.json must not be older than the .rds files it is read from: recompute the registry with
# collect_numbers24_added() (numbers_def_added.R) and compare it with the file that 11_summary_added.R wrote.
# Run from the code directory:  Rscript tests/test_numbers_added_fresh.R
# Seeds: none.
#
# Part 1 is the chapter 23 test of the same name, for numbers_added.json. Part 2 adds guards.

## ---- Part 1 --------------------------------------------------------------------------------------------------
source("numbers_def_added.R"); j <- jsonlite::read_json("numbers_added.json"); n <- collect_numbers24_added()
stopifnot(setequal(names(j), names(n)), all(abs(unlist(j[names(n)]) - unlist(n)) < 1e-12))

## ---- Part 2: guards ------------------------------------------------------------------------------------------
stopifnot(length(n) > 100, all(vapply(n, function(v) is.numeric(v) && length(v) == 1L && is.finite(v), logical(1))),
          length(unlist(j[names(n)])) == length(n))
# every key carries one of the four prefixes of the brief
stopifnot(all(grepl("^(rs|stk|dd|legacy)_", names(n))))
# chapter 26 has no numbers.json (its old numbers live only in the stored .rds; G27): none is created here
stopifnot(!file.exists("numbers.json"))
# the old files read by the added code are the fingerprinted originals (causal_gates/legacy/sha256_24.txt)
sha <- unname(tools::sha256sum(c("halcyon.rds", "res_dml.rds", "res_mc.rds", "res_naive.rds", "truth.rds")))
stopifnot(identical(sha, c("4f9333ccb582950be501566a07f682f496f32d26f57d766972104cc887982b6f",
                           "85cad2eff14964aea1f5c2b9c039811b2ed7e2fb6331c979ff265918e7b65c97",
                           "6034bff55084fad804007fd9258472bd4666ea9717483f77462be0fbef612895",
                           "94e641ffaa3e7e9e1e6c6008589e742bd9e6e2187ea94c76ff68761b745f067d",
                           "1c354093c4d42328609ef5e3ba06f3fa4b87a6dfcabff3b70108550c55d9d991")))
# no run-time measurement enters the registry (it must be byte-identical across runs)
stopifnot(!any(grepl("sec|time|wall", names(n))))

cat("test_numbers_added_fresh: OK\n")
