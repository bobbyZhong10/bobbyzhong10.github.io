# tests/test_added.R
# The teaching conclusions of the blocks Task 14 adds to chapter 17, checked against
# res_balance.rds (07_balance.R), res_subclass_cem.rds (08_subclass_cem.R) and
# res_placebo.rds (09_placebo.R). Run from the code directory:  Rscript tests/test_added.R
#
# Setup: the same objects test_reproduce.R loads (d, rn) and chapter_kit.R for covers().
# Part 1 is the Task 14 brief's test, code verbatim except the CEM line, which ruling C11
# replaces with thresholds fixed from the data-generating process before 08 was first run.
# Part 2 adds guards that keep Part 1 from passing vacuously. Directions and thresholds are
# never changed after a run.
source("../../tools/R/chapter_kit.R")
d <- readRDS("northwind.rds"); rn <- readRDS("res_naive_reg.rds")

## ---- Part 1: the brief ------------------------------------------------------------------
b <- readRDS("res_balance.rds"); s <- readRDS("res_subclass_cem.rds"); p <- readRDS("res_placebo.rds")
att <- d$truths$true_ATT_cia; bias <- function(e) abs(e - att)
stopifnot(max(abs(b$smd$raw)) > 0.1, max(abs(b$smd$matched)) < max(abs(b$smd$raw)), max(abs(b$smd$ipw)) < max(abs(b$smd$raw)))
stopifnot(max(abs(b$smd$ebal)) < 1e-3)                                   # entropy balancing equalises the means (within solver tolerance)
stopifnot(bias(b$att_ebal$est) < bias(rn$naive))
stopifnot(bias(s$sub5$est) < bias(rn$naive), bias(s$sub10$est) < bias(rn$naive))
# CEM drops treated units and the estimand moves with them (ruling C11). Thresholds from the
# DGP, derived before the first run (population Monte Carlo of the 01_dgp.R design, n = 6000,
# cutpoints seq(-2, 2, by = 0.5) on size, dig and eff, industry exact): expected share of
# treated firms in cells without a control 0.32, expected true ATT among retained treated
# minus the ATT -0.031 (retained adopters are the lower-gain ones). Each threshold is set at
# a bit over half of the expected value, and the shift bound is above ruling C11's 0.01.
stopifnot(s$cem$n_treated_dropped / s$cem$n_treated > 0.20, s$cem$true_att_retained < att - 0.015)
stopifnot(covers(p$cia, 0), !covers(p$fail, 0))                          # placebo passes in the CIA arm, is rejected in the CIA-fails arm

## ---- Part 2: guards -------------------------------------------------------------------------
covs <- c("size", "dig", "eff", "indA", "indB", "indC", "indD")
for (tab in list(b$smd, b$vr))
  stopifnot(is.data.frame(tab), identical(names(tab), c("covariate", "raw", "matched", "ipw", "ebal")),
            identical(as.character(tab$covariate), covs), all(is.finite(as.matrix(tab[, -1]))))
stopifnot(all(b$vr[, -1] > 0))
# the entropy-balancing hand check of 07_balance.R: positive weights, treated means hit
stopifnot(b$ebal_check$min_w > 0, b$ebal_check$max_abs_gap < 1e-6, b$ebal_check$loglin_resid < 1e-6)
stopifnot(is.finite(b$att_ebal$se), b$att_ebal$se > 0)
for (e in list(s$sub5, s$sub10)) stopifnot(is.finite(e$est), is.finite(e$se), e$se > 0)
stopifnot(s$cem$n_treated == sum(d$obs$D_cia), s$cem$n_treated_dropped < s$cem$n_treated,
          is.finite(s$cem$att_est))
for (e in list(p$cia, p$fail)) stopifnot(e$lo < e$est, e$est < e$hi)
stopifnot(p$fail$lo > 0)                       # the CIA-fails arm's adopters already had higher pre-treatment outcomes (U loads on both)
pre <- readRDS("northwind_pre.rds")
stopifnot(length(pre$Y_pre) == nrow(d$obs), all(is.finite(pre$Y_pre)))

cat("test_added: OK\n")
