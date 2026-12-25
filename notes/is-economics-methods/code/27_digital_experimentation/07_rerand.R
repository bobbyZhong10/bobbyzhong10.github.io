# ------------------------------------------------------------------
# 07_rerand.R -- rerandomization in a Lumen experiment with 4,000 users (chapter 27, Section 6.6).
#
# ESTIMAND: finite population. The 4,000 users of lumen_design.rds and their potential outcomes are fixed; the only
# randomness is the assignment. tau = mean(y1 - y0) = 0.30, an additive effect (6 % of mean revenue 5). Variances are
# randomization variances: under complete randomization with n1 = n0 = 2,000, Var(difference in means) = S^2 n / (n1 n0)
# exactly (S^2 with divisor n - 1), for the outcome and for each covariate.
# Conditions of Morgan and Rubin (2012), Theorem 3.1 (p. 1271) and Theorem 3.2 (p. 1273), all true by construction:
# equal arms (p_w = 1/2), additive treatment effect, normal covariates (so normal covariate means).
#   Theorem 3.1: cov(xbar_T - xbar_C | M <= a) = v_a cov(xbar_T - xbar_C), v_a = P(chi2_{k+2} <= a) / P(chi2_k <= a).
#   Theorem 3.2: Var(tau_hat | M <= a) = (1 - (1 - v_a) R^2) Var(tau_hat), R^2 the squared multiple correlation of the
#                outcome with the covariates within an arm (here: the finite-population R^2 of y0 on X).
# Inference after rerandomization (Morgan and Rubin 2012, section 2.2, pp. 1268-1269): the usual (Neyman) standard error
# ignores the acceptance rule and is conservative; a randomization test whose reference assignments satisfy the same
# rule M <= a is exact, and inverting it for an additive effect gives an interval that accounts for the design.
#
# Stages (the design stage opens lumen_design.rds only; tests/test_added.R runs it alone in a folder without the
# outcome file and checks that it reproduces the registered assignments):
#   POPULATION  seed 253001: gen_lumen_users(4000) -> lumen_design.rds (id, covariates, segment) and
#               lumen_outcomes_added.rds (id, y0, y1); then every object is removed.
#   DESIGN      lumen_design_rule(): k = 4 covariates (x_pre, eng, tenure, ltv), p_a = 0.10, a = qchisq(0.10, 4).
#               Registered assignment: rerandomize(..., seed = 253002). Streams: 2,000 accepted draws (253003), 2,000
#               accepted reference draws for randomization inference (253004), 2,000 complete randomizations (253005),
#               three further reference sets for the single run's interval (253101, 253102, 253103).
#   ANALYSIS    variance ratios (Monte Carlo against the exact complete-randomization variance), acceptance rate,
#               coverage and width of four intervals, the single run.
#   FAILURE CASE constructed sample (seed 253006; accepted draws 253007; reference 253008): n = 100, one very large
#               account (x1 = 80, about 24 times the median), so the covariate mean is not normal. Equal arms and the
#               additive effect still hold; only the normal-means condition of Theorem 3.1 fails.
# Monte Carlo standard errors: a variance with known centre 0 is estimated by mean(e^2), with standard error sd(e^2)/sqrt(R).
# Writes lumen_design.rds, lumen_outcomes_added.rds, res_rerand.rds. Run from this directory: Rscript 07_rerand.R
# ------------------------------------------------------------------
if (!file.exists("added_fns.R")) stop("07_rerand.R: run it from the chapter 27 code directory", call. = FALSE)

## ==== POPULATION STAGE (the users as they are; the designer sees only lumen_design.rds) ========================
source("added_fns.R")
pop <- gen_lumen_users(4000L, seed = 253001, tau = 0.30)
saveRDS(pop$design, "lumen_design.rds")
saveRDS(pop$outcomes, "lumen_outcomes_added.rds")
rm(list = ls())
## ==== DESIGN STAGE (reads lumen_design.rds only) ================================================================
rm(list = ls())
source("added_fns.R")
rule <- lumen_design_rule(".")
X <- rule$X; n <- rule$n; n1 <- rule$n1; k <- rule$k; a <- rule$a
d_obs <- rerandomize(X, n1, a, seed = 253002)                      # the registered experiment
set.seed(253003); mc_rr <- rerand_draws(X, n1, a, 2000L)          # Monte Carlo: accepted assignments
set.seed(253004); ref_rr <- rerand_draws(X, n1, a, 2000L)         # reference set (same acceptance rule)
set.seed(253005); idx_cr <- t(replicate(2000L, sample.int(n, n1)))  # complete randomization
ref_sens <- lapply(c(253101, 253102, 253103), function(sd) { set.seed(sd); rerand_draws(X, n1, a, 2000L)$idx })
design_checksum <- vapply(c(list(mc_rr$idx, ref_rr$idx, idx_cr), ref_sens),
                          function(m) sum(as.numeric(m) * seq_along(m)), numeric(1))
## ==== ANALYSIS STAGE (reads lumen_outcomes_added.rds) ===========================================================
out <- readRDS("lumen_outcomes_added.rds")
stopifnot(identical(out$id, rule$id))
y0 <- out$y0; y1 <- out$y1; tau <- mean(y1 - y0); n0 <- n - n1
stopifnot(max(abs(y1 - y0 - tau)) < 1e-12)                          # additive effect
R2 <- summary(lm(y0 ~ X))$r.squared
Vy <- var(y0) * n / (n1 * n0); Vx <- apply(X, 2, var) * n / (n1 * n0)   # exact complete-randomization variances
va <- v_a(k, a); theory_y <- 1 - (1 - va) * R2

# per-draw quantities from a matrix of treated indices (rows = assignments)
draw_stats <- function(idx) {
  R <- nrow(idx); iv <- as.vector(idx); sy <- sum(y0)
  s1 <- rowSums(matrix(y0[iv], R)); q1 <- rowSums(matrix(y0[iv]^2, R))
  d0 <- s1 / n1 - (sy - s1) / n0                                    # tau_hat - tau (additive effect)
  v1 <- (q1 - s1^2 / n1) / (n1 - 1); v0 <- ((sum(y0^2) - q1) - (sy - s1)^2 / n0) / (n0 - 1)
  dx <- sapply(seq_len(k), function(j) { s1x <- rowSums(matrix(X[iv, j], R)); s1x / n1 - (sum(X[, j]) - s1x) / n0 })
  list(d0 = d0, se = sqrt(v1 / n1 + v0 / n0), dx = dx)
}
to_w <- function(idx) { W <- matrix(0, nrow(idx), n); W[cbind(rep(seq_len(nrow(idx)), ncol(idx)), as.vector(idx))] <- 1; W }
z975 <- qnorm(0.975)

st_rr <- draw_stats(mc_rr$idx); st_ref <- draw_stats(ref_rr$idx); st_cr <- draw_stats(idx_cr)
R <- nrow(mc_rr$idx); B <- nrow(ref_rr$idx)

## ---- acceptance probability (stream 253003: every candidate is a complete-randomization draw) ----------------
acc <- mc_rate(mc_rr$M_all <= a); Mm <- mc_mean(mc_rr$M_all)

## ---- variance ratios: Monte Carlo variance (known centre 0) over the exact complete-randomization variance ----
q <- rowMeans(sweep(st_rr$dx^2, 2, Vx, "/"))                      # average over the k covariates
vx_each <- lapply(seq_len(k), function(j) mc_var_known(st_rr$dx[, j], Vx[j]))
vy <- mc_var_known(st_rr$d0, Vy)
q_cr <- rowMeans(sweep(st_cr$dx^2, 2, Vx, "/")); vy_cr <- mc_var_known(st_cr$d0, Vy)

## ---- coverage at the truth -----------------------------------------------------------------------------------
cov_neyman <- abs(st_rr$d0) <= z975 * st_rr$se                    # tau_hat - tau = d0
p_at_truth <- function(d0, ref_d0) (1 + vapply(abs(d0), function(t) sum(abs(ref_d0) >= t), numeric(1))) / (length(ref_d0) + 1)
cov_ri <- p_at_truth(st_rr$d0, st_ref$d0) > 0.05                  # reference: same acceptance rule
cov_ri_cr <- p_at_truth(st_rr$d0, st_cr$d0) > 0.05                # reference: complete randomization
cov_neyman_cr <- abs(st_cr$d0) <= z975 * st_cr$se                 # baseline: Neyman under complete randomization
rate_ri <- mean(cov_ri); mcse_ri <- sqrt(rate_ri * (1 - rate_ri) / R + 0.05 * 0.95 / B)
rate_ricr <- mean(cov_ri_cr); mcse_ricr <- sqrt(rate_ricr * (1 - rate_ricr) / R + 0.05 * 0.95 / B)

## ---- widths: Neyman, and the inverted randomization tests (reference with and without the rule) ---------------
W_mc <- to_w(mc_rr$idx)
inv_widths <- function(ref_idx, ref_d0) {
  ov <- to_w(ref_idx) %*% t(W_mc)                                  # B x R overlaps |T_b and T_r|
  cc <- ov / n1 - (n1 - ov) / n0
  ci <- t(vapply(seq_len(R), function(r) ri_ci_from_parts(tau + st_rr$d0[r], ref_d0 + tau * cc[, r], cc[, r]), numeric(2)))
  list(width = ci[, 2] - ci[, 1], cover = ci[, 1] <= tau & tau <= ci[, 2])
}
iw_ri <- inv_widths(ref_rr$idx, st_ref$d0); iw_ricr <- inv_widths(idx_cr, st_cr$d0)
rm(W_mc)
# Monte Carlo error of the widths of the randomization intervals. Every draw uses the same reference set, so the
# draw-to-draw spread (sd / sqrt(R)) misses the error of the estimated reference quantile, which dominates. That part
# is taken from the order statistics around the 95th percentile of |tau_hat - tau| over the reference set:
# se(q) = (q(0.95 + h) - q(0.95 - h)) / 2, h = sqrt(0.05 * 0.95 / B); the width is about 2 q, so its share is 2 se(q).
q_se <- function(ref_d0) { h <- sqrt(0.05 * 0.95 / length(ref_d0)); unname(diff(quantile(abs(ref_d0), c(0.95 - h, 0.95 + h)))) / 2 }
w_n <- 2 * z975 * st_rr$se
width_summary <- list(neyman_mean = mean(w_n), neyman_mcse = sd(w_n) / sqrt(R),
                      ri_mean = mean(iw_ri$width), ri_mcse = sqrt(var(iw_ri$width) / R + (2 * q_se(st_ref$d0))^2),
                      ri_cr_mean = mean(iw_ricr$width), ri_cr_mcse = sqrt(var(iw_ricr$width) / R + (2 * q_se(st_cr$d0))^2))
width_summary$ratio_ri_neyman <- width_summary$ri_mean / width_summary$neyman_mean
width_summary$ratio_ri_neyman_mcse <- width_summary$ratio_ri_neyman *
  sqrt((width_summary$ri_mcse / width_summary$ri_mean)^2 + (width_summary$neyman_mcse / width_summary$neyman_mean)^2)

## ---- the registered experiment (seed 253002) ------------------------------------------------------------------
yobs <- ifelse(d_obs == 1L, y1, y0)
run_dm <- dim_est(yobs, d_obs)
parts <- function(ref_idx) {
  Rb <- nrow(ref_idx); iv <- as.vector(ref_idx)
  s1 <- rowSums(matrix(yobs[iv], Rb)); w1 <- rowSums(matrix(d_obs[iv], Rb))
  list(a = s1 / n1 - (sum(yobs) - s1) / n0, cc = w1 / n1 - (n1 - w1) / n0)
}
pr <- parts(ref_rr$idx); pc <- parts(idx_cr)
ci_ri <- ri_ci_from_parts(run_dm$est, pr$a, pr$cc); ci_ricr <- ri_ci_from_parts(run_dm$est, pc$a, pc$cc)
ci_sens <- t(vapply(ref_sens, function(m) { z <- parts(m); ri_ci_from_parts(run_dm$est, z$a, z$cc) }, numeric(2)))
p_ri0 <- (1 + sum(abs(pr$a) >= abs(run_dm$est))) / (B + 1)       # H0: tau = 0 (imputed y0 = yobs)
p_ricr0 <- (1 + sum(abs(pc$a) >= abs(run_dm$est))) / (nrow(idx_cr) + 1)
run <- list(est = run_dm$est, se = run_dm$se, lo = run_dm$est - z975 * run_dm$se, hi = run_dm$est + z975 * run_dm$se,
            p_neyman = 2 * pnorm(-abs(run_dm$est / run_dm$se)), ri_lo = ci_ri[["lo"]], ri_hi = ci_ri[["hi"]],
            ri_cr_lo = ci_ricr[["lo"]], ri_cr_hi = ci_ricr[["hi"]], p_ri = p_ri0, p_ri_cr = p_ricr0,
            M = attr(d_obs, "M"), tries = attr(d_obs, "tries"),
            ri_lo_seeds = c(ci_ri[["lo"]], ci_sens[, "lo"]), ri_hi_seeds = c(ci_ri[["hi"]], ci_sens[, "hi"]))

## ==== FAILURE CASE: one very large account in a small sample ===================================================
fail_pop <- function(seed) {
  set.seed(seed); nf <- 100L
  v <- rnorm(nf); x1 <- exp(1 + 0.8 * rnorm(nf)); x2 <- 0.6 * v + 0.8 * rnorm(nf)
  x1[1] <- 80                                                      # account 1: the large account (constructed)
  y0f <- 2 + x1 + 2 * v + rnorm(nf, 0, 2)
  list(X = cbind(x1 = x1, x2 = x2), y0 = y0f, y1 = y0f + 0.30)
}
fp <- fail_pop(253006); Xf <- fp$X; nf <- nrow(Xf); n1f <- nf %/% 2L; n0f <- nf - n1f; kf <- 2L
paf <- 0.10; af <- qchisq(paf, kf)
set.seed(253007); fmc <- rerand_draws(Xf, n1f, af, 2000L)          # design: covariates only
set.seed(253008); fref <- rerand_draws(Xf, n1f, af, 2000L)
fstats <- function(idx) {
  Rf <- nrow(idx); iv <- as.vector(idx); y <- fp$y0
  s1 <- rowSums(matrix(y[iv], Rf)); q1 <- rowSums(matrix(y[iv]^2, Rf))
  d0 <- s1 / n1f - (sum(y) - s1) / n0f
  v1 <- (q1 - s1^2 / n1f) / (n1f - 1); v0 <- ((sum(y^2) - q1) - (sum(y) - s1)^2 / n0f) / (n0f - 1)
  dx <- sapply(1:2, function(j) { s1x <- rowSums(matrix(Xf[iv, j], Rf)); s1x / n1f - (sum(Xf[, j]) - s1x) / n0f })
  list(d0 = d0, se = sqrt(v1 / n1f + v0 / n0f), dx = dx)
}
fs_mc <- fstats(fmc$idx); fs_ref <- fstats(fref$idx)
Vxf <- apply(Xf, 2, var) * nf / (n1f * n0f); Vyf <- var(fp$y0) * nf / (n1f * n0f)
R2f <- summary(lm(fp$y0 ~ Xf))$r.squared; vaf <- v_a(kf, af)
f_acc <- mc_rate(fmc$M_all <= af)
f_x1 <- mc_var_known(fs_mc$dx[, 1], Vxf[1]); f_x2 <- mc_var_known(fs_mc$dx[, 2], Vxf[2]); f_y <- mc_var_known(fs_mc$d0, Vyf)
f_cov_n <- mc_rate(abs(fs_mc$d0) <= z975 * fs_mc$se)
f_ri <- mean(p_at_truth(fs_mc$d0, fs_ref$d0) > 0.05)
x1c <- Xf[, 1] - mean(Xf[, 1])
fail <- list(n = nf, n1 = n1f, k = kf, R = nrow(fmc$idx), B = nrow(fref$idx), pa = paf, a = af, va = vaf,
             large = Xf[1, 1], x1_median = median(Xf[, 1]), x1_skew = mean(x1c^3) / mean(x1c^2)^1.5,
             R2 = R2f, theory_y = 1 - (1 - vaf) * R2f, n_candidates = length(fmc$M_all),
             acc_rate = f_acc$rate, acc_rate_mcse = f_acc$mcse,
             var_ratio_x1 = f_x1$ratio, var_ratio_x1_mcse = f_x1$ratio_mcse,
             var_ratio_x2 = f_x2$ratio, var_ratio_x2_mcse = f_x2$ratio_mcse,
             var_ratio_y = f_y$ratio, var_ratio_y_mcse = f_y$ratio_mcse,
             cover_neyman_rate = f_cov_n$rate, cover_neyman_mcse = f_cov_n$mcse,
             cover_ri_rate = f_ri, cover_ri_mcse = sqrt(f_ri * (1 - f_ri) / nrow(fmc$idx) + 0.05 * 0.95 / nrow(fref$idx)))
lt <- mc_rate(apply(fmc$idx, 1, function(i) 1L %in% i))            # accepted draws with the large account treated
fail$large_in_treated_rate <- lt$rate; fail$large_in_treated_mcse <- lt$mcse

## ==== results ====================================================================================================
res <- list(
  params = list(n = n, n1 = n1, k = k, covariates = rule$covariates, pa = rule$pa, a = a, tau = tau, R = R, B = B,
                seeds = c(sample = 253001, run = 253002, mc = 253003, ref = 253004, cr = 253005,
                          sens1 = 253101, sens2 = 253102, sens3 = 253103, fail_sample = 253006, fail_mc = 253007,
                          fail_ref = 253008)),
  R2 = R2, va = va, var_ratio_y_theory = theory_y,
  acc_rate = acc$rate, acc_rate_mcse = acc$mcse, n_candidates = length(mc_rr$M_all),
  M_cr_mean = Mm$mean, M_cr_mean_mcse = Mm$mcse,
  var_ratio_x = mean(q), var_ratio_x_mcse = sd(q) / sqrt(R),
  var_ratio_x_each = setNames(vapply(vx_each, `[[`, 0, "ratio"), rule$covariates),
  var_ratio_x_each_mcse = setNames(vapply(vx_each, `[[`, 0, "ratio_mcse"), rule$covariates),
  var_ratio_y = vy$ratio, var_ratio_y_mcse = vy$ratio_mcse,
  cr_check = list(var_ratio_x = mean(q_cr), var_ratio_x_mcse = sd(q_cr) / sqrt(R),
                  var_ratio_y = vy_cr$ratio, var_ratio_y_mcse = vy_cr$ratio_mcse),
  sd = list(rr_true = sqrt(vy$var), cr_exact = sqrt(Vy), neyman_se_rr = mean(st_rr$se), neyman_se_cr = mean(st_cr$se)),
  cover = list(neyman_rate = mean(cov_neyman), neyman_mcse = mc_rate(cov_neyman)$mcse,
               ri_rate = rate_ri, ri_mcse = mcse_ri, ri_cr_rate = rate_ricr, ri_cr_mcse = mcse_ricr,
               neyman_cr_rate = mean(cov_neyman_cr), neyman_cr_mcse = mc_rate(cov_neyman_cr)$mcse,
               ri_inverted_rate = mean(iw_ri$cover), ri_inverted_mcse = mc_rate(iw_ri$cover)$mcse),
  width = width_summary,
  run = run, fail = fail,
  design = list(d_obs = d_obs, checksum = design_checksum),
  draws = list(tau_hat_rr = tau + st_rr$d0, tau_hat_cr = tau + st_cr$d0, se_rr = st_rr$se,
               ref_q = quantile(abs(st_ref$d0), 0.95, names = FALSE), fail_tau_hat = 0.30 + fs_mc$d0)
)
saveRDS(res, "res_rerand.rds")

f3 <- function(v) sprintf("%.4f", v)
cat(sprintf("07 rerandomization: n = %d, k = %d, p_a = %.2f, a = %.4f, v_a = %.4f, R^2 = %.4f\n", n, k, rule$pa, a, va, R2))
cat("  acceptance", f3(acc$rate), "(mcse", f3(acc$mcse), ") of", length(mc_rr$M_all), "candidates; mean M", f3(Mm$mean), "\n")
cat("  covariate variance ratio", f3(mean(q)), "(mcse", f3(sd(q) / sqrt(R)), ") theory", f3(va), "| each",
    paste(f3(res$var_ratio_x_each), collapse = " "), "\n")
cat("  outcome variance ratio", f3(vy$ratio), "(mcse", f3(vy$ratio_mcse), ") theory", f3(theory_y), "\n")
cat("  coverage: Neyman", f3(res$cover$neyman_rate), "| RI same rule", f3(rate_ri), "| RI complete-rand. reference",
    f3(rate_ricr), "| Neyman under CR", f3(res$cover$neyman_cr_rate), "\n")
cat("  widths: Neyman", f3(res$width$neyman_mean), "| RI same rule", f3(res$width$ri_mean), "| RI CR reference",
    f3(res$width$ri_cr_mean), "\n")
cat("  run: est", f3(run$est), "SE", f3(run$se), "Neyman [", f3(run$lo), f3(run$hi), "] RI [", f3(run$ri_lo), f3(run$ri_hi),
    "] tries", run$tries, "\n")
cat("  failure case: acceptance", f3(f_acc$rate), "(p_a 0.10) | x1 ratio", f3(f_x1$ratio), "(v_a", f3(vaf), ") | x2",
    f3(f_x2$ratio), "| y", f3(f_y$ratio), "(theory", f3(fail$theory_y), ") | RI cover", f3(f_ri), "Neyman", f3(f_cov_n$rate), "\n")
