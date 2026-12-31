# tests/test_numbers_added_fresh.R
# numbers_added.json must not be older than the .rds files it is read from: recompute the registry with
# collect_numbers_added() (numbers_def_added.R) and compare it with the file that 11_summary_added.R wrote.
# Run from the code directory:  Rscript tests/test_numbers_added_fresh.R
# Seeds: none.
#
# Part 1 compares the two. Part 2 adds guards.

## ---- Part 1 --------------------------------------------------------------------------------------------------
source("numbers_def_added.R"); j <- jsonlite::read_json("numbers_added.json"); n <- collect_numbers_added()
stopifnot(setequal(names(j), names(n)), all(abs(unlist(j[names(n)]) - unlist(n)) < 1e-12))

## ---- Part 2: guards ------------------------------------------------------------------------------------------
stopifnot(length(n) > 100, all(vapply(n, function(v) is.numeric(v) && length(v) == 1L && is.finite(v), logical(1))),
          length(unlist(j[names(n)])) == length(n))
# every key carries one of the four prefixes listed in numbers_def_added.R
stopifnot(all(grepl("^(rs|stk|dd|legacy)_", names(n))))
# numbers_added.json is the only computed registry of chapter 26: no numbers.json
stopifnot(!file.exists("numbers.json"))
# the stored results of 01 to 06 and 03b that the registry and scripts 07 to 09 read are the registered files
sha <- unname(tools::sha256sum(c("halcyon.rds", "res_dml.rds", "res_mc.rds", "res_naive.rds", "truth.rds",
                                 "res_cf.rds", "res_policy.rds")))
stopifnot(identical(sha, c("4f9333ccb582950be501566a07f682f496f32d26f57d766972104cc887982b6f",
                           "85cad2eff14964aea1f5c2b9c039811b2ed7e2fb6331c979ff265918e7b65c97",
                           "6034bff55084fad804007fd9258472bd4666ea9717483f77462be0fbef612895",
                           "94e641ffaa3e7e9e1e6c6008589e742bd9e6e2187ea94c76ff68761b745f067d",
                           "1c354093c4d42328609ef5e3ba06f3fa4b87a6dfcabff3b70108550c55d9d991",
                           "1481aebba0fe10182f8691beac67658d998a83634294d5a503b60b558a22d3ba",
                           "aa5086594c22da78dbd430595bca0bba8417be3e4f8b1235cdabdcdc69434d82")))
# no run-time measurement enters the registry (it must be byte-identical across runs)
stopifnot(!any(grepl("sec|time|wall", names(n))))
# Section 1 prints exp(0.517) = 1.68: the exponential of the registered difference in means
stopifnot(abs(log(n$legacy_dim_ratio) - readRDS("res_naive.rds")$dim[["est"]]) < 1e-12,
          sprintf("%.2f", n$legacy_dim_ratio) == "1.68", sprintf("%.2f", exp(0.517)) == "1.68")

cat("test_numbers_added_fresh: OK\n")
