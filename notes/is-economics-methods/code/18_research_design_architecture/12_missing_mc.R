# =====================================================================
# 18_research_design_architecture / 12_missing_mc.R
# Block R, Monte Carlo: for every recording rule, 20,000 samples of 2,000 merchants; mean and standard
# deviation of every estimator of the coefficient on d, mean standard error, and coverage of the 95%
# interval est +- 1.96 se for the truth (1). Extra rows:
#   ipw_known  the weighted estimator with the standard error that takes the weights as known
#   single     the first completed data set analysed as if the imputed scores were data
# Writes res_missing_mc.rds: $table (rule x estimator x mean, sd, mean_se, coverage), $R, $seeds.
# Seeds: 161511 (mcar), 161521 (mar), 161531 (on_x), 161541 (both), used by no other block. Two optional
# arguments: replications, and a number added to every seed (to check that printed digits do not
# depend on the seeds; the registered run uses 20000 and 0, other runs write a file check_missing_mc_<replications>_<shift>.rds).
# Run from this directory:  Rscript 12_missing_mc.R   (about 20 minutes)
# =====================================================================
source("moderator_missing_fns.R")
arg <- as.integer(commandArgs(trailingOnly = TRUE))
R <- if (length(arg) >= 1) arg[1] else 20000L; shift <- if (length(arg) >= 2) arg[2] else 0L
seeds <- c(mcar = 161511L, mar = 161521L, on_x = 161531L, both = 161541L) + shift

one <- function(pr) {
  z <- gen_R(R_PAR$n, pr); w <- ipw(z); m0 <- mi(z, R_PAR$M, use_y = FALSE); m1 <- mi(z, R_PAR$M)
  rbind(simple_fits(z), ipw = w[c("est", "se")], ipw_known = w[c("est", "se_known")],
        mi_no_y = m0[c("est", "se")], mi = m1[c("est", "se")], single = m1[c("single", "single_se")])
}
tab <- lapply(names(seeds), function(k) {
  set.seed(seeds[[k]])
  a <- replicate(R, one(miss[[k]]))
  o <- cbind(mean = rowMeans(a[, "est", ]), sd = apply(a[, "est", ], 1, sd), mean_se = rowMeans(a[, "se", ]),
             coverage = rowMeans(abs(a[, "est", ] - R_PAR$bd) <= qnorm(0.975) * a[, "se", ]))
  cat(k, "\n"); print(round(o, 4)); o
})
names(tab) <- names(seeds)
if (R == 20000L && shift == 0L) saveRDS(list(table = tab, R = R, seeds = seeds), "res_missing_mc.rds") else
  saveRDS(list(table = tab, R = R, seeds = seeds), sprintf("check_missing_mc_%d_%d.rds", R, shift))
