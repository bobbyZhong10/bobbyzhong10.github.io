# tests/test_numbers_fresh.R
# numbers_added.json must not be older than the .rds files it is read from: recompute the
# registry with collect_numbers15_added() (numbers_def_added.R) and compare it with the file
# 11_summary_added.R wrote. Run from the code directory:  Rscript tests/test_numbers_fresh.R
#
# Part 1 is the Task 14 brief's requirement (agreement to 1e-12). Part 2 adds guards.

## ---- Part 1: the brief ------------------------------------------------------------
source("numbers_def_added.R"); j <- jsonlite::read_json("numbers_added.json"); n <- collect_numbers15_added()
stopifnot(setequal(names(j), names(n)), all(abs(unlist(j[names(n)]) - unlist(n)) < 1e-12))

## ---- Part 2: guards ---------------------------------------------------------------
stopifnot(length(n) > 40, all(vapply(n, function(v) is.numeric(v) && length(v) == 1L && is.finite(v), logical(1))),
          length(unlist(j[names(n)])) == length(n))
# legacy keys are read from the frozen .rds files, not retyped
d <- readRDS("northwind.rds"); rn <- readRDS("res_naive_reg.rds")
stopifnot(any(startsWith(names(n), "legacy_")), n$legacy_true_att_cia == d$truths$true_ATT_cia,
          n$legacy_naive == unname(rn$naive))
# an inserted chapter has no numbers.json (Task 14 brief, Step 4)
stopifnot(!file.exists("numbers.json"))

cat("test_numbers_fresh: OK\n")
