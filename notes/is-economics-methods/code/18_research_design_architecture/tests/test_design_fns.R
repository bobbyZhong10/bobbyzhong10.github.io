# tests/test_design_fns.R
# Unit tests for the hand-coded helpers in design_fns.R: smd(), implied_effect().
# Run from the code directory:  Rscript tests/test_design_fns.R
#
# Part 1 is the Task 11 brief's test, verbatim (the smd line is the same line as chapter 17's
# test of its own copy of smd, ruling C10). Part 2 adds hand-computed cases.
source("design_fns.R")

## ---- Part 1: the brief ------------------------------------------------------------
stopifnot(abs(smd(c(1, 2, 3, 4), c(1, 1, 0, 0)) - (-2 / sqrt(0.5))) < 1e-12)
stopifnot(abs(implied_effect(0.03, 0.25) - 0.12) < 1e-12, inherits(try(implied_effect(0.03, 0), silent = TRUE), "try-error"))

## ---- Part 2: hand-computed cases ----------------------------------------------------
x <- c(1, 2, 3, 4, 5); d <- c(1, 1, 0, 0, 0)
# weights move the means only; the denominator stays the unweighted pooled SD (as chapter 17):
# treated mean 1.5, weighted control mean 5 (weights 0, 0, 1), SD sqrt((0.5 + 1) / 2)
stopifnot(abs(smd(x, d, w = c(1, 1, 0, 0, 1)) - (-3.5 / sqrt(0.75))) < 1e-12,
          abs(smd(x, d, w = rep(1, 5)) - smd(x, d)) < 1e-12)
# argument checks
stopifnot(inherits(try(smd(x, c(1, 1, 0, 0)), silent = TRUE), "try-error"),
          inherits(try(smd(x, d, w = c(1, 1, 1, 1, -1)), silent = TRUE), "try-error"),
          inherits(try(implied_effect(0.03, -0.1), silent = TRUE), "try-error"),
          inherits(try(implied_effect(0.03, 1.2), silent = TRUE), "try-error"),
          inherits(try(implied_effect(c(0.03, 0.04), 0.5), silent = TRUE), "try-error"))
stopifnot(abs(implied_effect(-0.02, 1) - (-0.02)) < 1e-12)

# design_fns.R holds only the two helpers of the brief's Interfaces (fix round 1, finding 4): the
# design stage sources it, so it must contain no outcome-generating code
env <- new.env(); sys.source("design_fns.R", envir = env)
stopifnot(setequal(ls(env), c("smd", "implied_effect")))
src <- readLines("design_fns.R")
stopifnot(!any(grepl("\\b(rnorm|rbinom|runif|sample|complete_ra|set\\.seed)\\(", src)))

cat("test_design_fns: OK\n")
