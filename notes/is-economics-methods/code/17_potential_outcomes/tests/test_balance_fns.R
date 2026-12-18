# tests/test_balance_fns.R
# Unit tests for the hand-coded helpers in balance_fns.R: smd(), var_ratio(), subclass_att().
# Run from the code directory:  Rscript tests/test_balance_fns.R
#
# Part 1 is the Task 14 brief's test, verbatim (the smd line is the same line as chapter 18's
# test of its own copy of smd, ruling C10). Part 2 adds hand-computed cases.
source("balance_fns.R")

## ---- Part 1: the brief ------------------------------------------------------------
stopifnot(abs(smd(c(1, 2, 3, 4), c(1, 1, 0, 0)) - (-2 / sqrt(0.5))) < 1e-12)
stopifnot(abs(var_ratio(c(0, 2, 0, 4), c(1, 1, 0, 0)) - 0.25) < 1e-12)

## ---- Part 2: hand-computed cases ----------------------------------------------------
x <- c(1, 2, 3, 4, 5); d <- c(1, 1, 0, 0, 0)
# unit weights change nothing
stopifnot(abs(smd(x, d, w = rep(1, 5)) - smd(x, d)) < 1e-12,
          abs(var_ratio(x, d, w = rep(1, 5)) - var_ratio(x, d)) < 1e-12)
# weights move the means only; the denominator stays the unweighted pooled SD:
# treated mean 1.5, weighted control mean 5 (weights 0, 0, 1), SD sqrt((0.5 + 1) / 2)
stopifnot(abs(smd(x, d, w = c(1, 1, 0, 0, 1)) - (-3.5 / sqrt(0.75))) < 1e-12)
# a zero weight drops the unit from the weighted variance: control (0, 4, 8) with weights
# (1, 0, 1) has variance var(c(0, 8)) = 32; treated (1, 3) has variance 2
stopifnot(abs(var_ratio(c(1, 3, 0, 4, 8), d, w = c(1, 1, 1, 0, 1)) - 2 / 32) < 1e-12)
# argument checks
stopifnot(inherits(try(smd(x, c(1, 1, 0, 0)), silent = TRUE), "try-error"),
          inherits(try(smd(x, d, w = c(1, 1, 1, 1, -1)), silent = TRUE), "try-error"))

# subclass_att: K = 1 is the difference in means with the Neyman SE
set.seed(150601)            # toy data for this test only (header seed list in balance_fns.R)
yy <- rnorm(40); dd <- rep(0:1, 20); pp <- runif(40)
s1 <- subclass_att(yy, dd, pp, K = 1)
stopifnot(abs(s1$est - (mean(yy[dd == 1]) - mean(yy[dd == 0]))) < 1e-12,
          abs(s1$se - sqrt(var(yy[dd == 1]) / 20 + var(yy[dd == 0]) / 20)) < 1e-12)
# K = 2 by hand: treated PS (.2, .3, .7, .8) put the cut at their median 0.5;
# stratum 1: treated (1, 2) vs controls (0, 1) -> 1; stratum 2: treated (5, 6) vs controls (3, 5) -> 1.5;
# two treated in each stratum -> est = (1 + 1.5) / 2 = 1.25
# SE: each stratum's Neyman variance (0.5/2 + 0.5/2 = 0.5, then 0.5/2 + 2/2 = 1.25) times (1/2)^2
yk <- c(1, 2, 5, 6, 0, 1, 3, 5); dk <- c(1, 1, 1, 1, 0, 0, 0, 0); pk <- c(.2, .3, .7, .8, .1, .4, .6, .9)
s2 <- subclass_att(yk, dk, pk, K = 2)
stopifnot(abs(s2$est - 1.25) < 1e-12, abs(s2$se - sqrt(0.25 * 0.5 + 0.25 * 1.25)) < 1e-12)
# a stratum without two controls is an error, not a silent drop
stopifnot(inherits(try(subclass_att(yk, dk, c(.2, .3, .7, .8, .1, .4, .45, .3), K = 2), silent = TRUE), "try-error"))

cat("test_balance_fns: OK\n")
