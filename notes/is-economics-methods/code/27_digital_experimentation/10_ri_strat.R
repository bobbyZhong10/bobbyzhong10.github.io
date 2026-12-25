# ------------------------------------------------------------------
# 10_ri_strat.R -- randomization inference with permutations within strata, against permutations across strata, in a
# Lumen experiment whose treated share differs by segment (chapter 27, Section 6.6).
#
# ESTIMAND / NULL: finite population (Fisher). The 4,000 users of lumen_design.rds and their potential outcomes are
# fixed; the test is of the sharp null of no effect for any user, and its reference distribution is the distribution
# of the statistic over the assignments the design could have produced, with the outcome held fixed.
# Design (constructed; rule from lumen_design_rule(), which reads lumen_design.rds only): randomization within the four
# segments with treated shares (0.5, 0.5, 0.5, 0.25): heavy users are capped at a quarter. Registered assignment
# seed 253031. Data: y = y0 + 0.30 d (lumen_outcomes_added.rds).
# Statistics: |stratified estimator| ("strat", weights n_g / n) and |difference in means| ("dim").
# p-value (1 + #{|T_b| >= |T_obs|}) / (B + 1) over B permutations, Monte Carlo error sqrt(p (1 - p) / B):
#   within  permute d inside each segment (perm_within): the reference distribution of this design;
#   across  permute d over all users: the reference distribution of complete randomization, wrong here.
# Main p-values: B = 4,999 (within: seed 253032, across: seed 253033; the two statistics use the same draws);
# sensitivity of the within p-value: seeds 253104, 253105, 253106.
# Size by Monte Carlo on a placebo outcome with a true effect of zero: pre-period revenue x_pre (measured before the
# experiment). Replication r = 1..200 uses seed 253300 + r for its assignment (same design), then B = 999 within-
# segment and B = 999 across-sample permutations from the same stream.
# Why across-strata permutation fails here: heavy users (high x_pre and y0) are under-represented among the treated,
# so under the null the difference in means is centred at sum_g (n1g/n1 - n0g/n0) mean_g(y), far from 0, while the
# across-strata reference distribution is centred at 0. Permuting within segments reproduces the centring.
# Writes res_ri_strat.rds. Run from this directory: Rscript 10_ri_strat.R
# ------------------------------------------------------------------
if (!file.exists("added_fns.R")) stop("10_ri_strat.R: run it from the chapter 27 code directory", call. = FALSE)
source("added_fns.R")
rule <- lumen_design_rule(".")
s <- rule$s; sh <- rule$share_capped; n <- rule$n
d <- assign_strat(s, sh, seed = 253031)                             # design: reads no outcome
out <- readRDS("lumen_outcomes_added.rds"); des <- readRDS("lumen_design.rds")
stopifnot(identical(out$id, rule$id))
y <- ifelse(d == 1L, out$y1, out$y0); xp <- des$x_pre; tau <- mean(out$y1 - out$y0)
ng <- as.numeric(table(s)); n1g <- as.numeric(tapply(d, s, sum)); n1 <- sum(d); n0 <- n - n1

## ---- the registered experiment ----------------------------------------------------------------------------
dm <- dim_est(y, d); sm <- strat_est(y, d, s)
Bm <- 4999L
pw_s <- ri_pvalue(y, d, s, Bm, seed = 253032, scheme = "within", stat = "strat")
pw_d <- ri_pvalue(y, d, s, Bm, seed = 253032, scheme = "within", stat = "dim")
pa_s <- ri_pvalue(y, d, s, Bm, seed = 253033, scheme = "across", stat = "strat")
pa_d <- ri_pvalue(y, d, s, Bm, seed = 253033, scheme = "across", stat = "dim")
p_sens <- vapply(c(253104, 253105, 253106), function(sd) ri_pvalue(y, d, s, Bm, seed = sd)$p, numeric(1))
# the centre of the difference in means under the sharp null, exact for this design: sum_g (n1g/n1 - n0g/n0) mean_g
null_centre <- function(v) sum((n1g / n1 - (ng - n1g) / n0) * tapply(v, s, mean))
run <- list(dim = dm$est, dim_se = dm$se, strat = sm$est, strat_se = sm$se,
            p_within = pw_s$p, p_within_mcse = pw_s$mcse, p_across = pa_s$p, p_across_mcse = pa_s$mcse,
            p_within_dim = pw_d$p, p_within_dim_mcse = pw_d$mcse, p_across_dim = pa_d$p, p_across_dim_mcse = pa_d$mcse,
            p_within_seeds = c(pw_s$p, p_sens), dim_null_centre_y0 = null_centre(out$y0))

## ---- size on the placebo outcome (seeds 253300 + r) --------------------------------------------------------
R <- 200L; Bs <- 999L
rej <- t(vapply(seq_len(R), function(r) {
  set.seed(253300L + r)
  dr <- assign_strat(s, sh)
  Dw <- ri_draws(dr, s, Bs, "within"); Da <- ri_draws(dr, s, Bs, "across")
  pv <- function(D, stat) {
    t0 <- ri_stat_many(xp, dr, s, stat)
    (1 + sum(abs(ri_stat_many(xp, D, s, stat)) >= abs(t0) - 1e-10 * max(1, abs(t0)))) / (Bs + 1)
  }
  c(w_s = pv(Dw, "strat"), w_d = pv(Dw, "dim"), a_s = pv(Da, "strat"), a_d = pv(Da, "dim"),
    dim = ri_stat_many(xp, dr, s, "dim"))
}, numeric(5)))
rt <- function(k) mc_rate(rej[, k] <= 0.05)
size <- list(R = R, B = Bs, within_rate = rt("w_s")$rate, within_mcse = rt("w_s")$mcse,
             across_rate = rt("a_s")$rate, across_mcse = rt("a_s")$mcse,
             within_dim_rate = rt("w_d")$rate, within_dim_mcse = rt("w_d")$mcse,
             across_dim_rate = rt("a_d")$rate, across_dim_mcse = rt("a_d")$mcse,
             placebo_dim_mean = mean(rej[, "dim"]), placebo_dim_mcse = sd(rej[, "dim"]) / sqrt(R),
             placebo_dim_null_centre = null_centre(xp),
             placebo_dim_sd_across = sd(xp) * sqrt(1 / n1 + 1 / n0))

res <- list(run = run, size = size,
            params = list(n = n, shares = sh, n_g = ng, n1_g = n1g, n1 = n1, tau = tau, B_main = Bm, B_size = Bs,
                          seeds = c(run = 253031, within = 253032, across = 253033, sens1 = 253104, sens2 = 253105,
                                    sens3 = 253106, size_first = 253301, size_last = 253500)))
saveRDS(res, "res_ri_strat.rds")

f4 <- function(v) sprintf("%.4f", v)
cat(sprintf("10 stratified RI: n = %d, treated %d, shares %s\n", n, n1, paste(sh, collapse = "/")))
cat("  run: DIM", f4(dm$est), "stratified", f4(sm$est), "(", f4(sm$se), ") | p within", f4(pw_s$p), "(mcse", f4(pw_s$mcse),
    ") across", f4(pa_s$p), "| DIM statistic: within", f4(pw_d$p), "across", f4(pa_d$p), "| within p over seeds",
    paste(f4(run$p_within_seeds), collapse = " "), "\n")
cat("  placebo size (R = 200): within", f4(size$within_rate), "(mcse", f4(size$within_mcse), ") across", f4(size$across_rate),
    "| DIM: within", f4(size$within_dim_rate), "across", f4(size$across_dim_rate), "| placebo DIM mean",
    f4(size$placebo_dim_mean), "centre", f4(size$placebo_dim_null_centre), "\n")
