# =====================================================================
# 25_sensitivity_partial_identification / 06_falsification.R
# Falsification block F (new data, nova_falsification.rds): a lagged outcome used as a placebo
# outcome, and two control groups whose biases point in opposite directions.
# DGP (FAL_PAR, draw_fal() below), 8,000 Nova merchants:
#   x ~ N(0,1) baseline performance (observed); u ~ N(0,1) management capability and v ~ N(0,1) local
#   demand (both unobserved); e_pre, e ~ N(0, 0.75^2); two uniforms for the offer and the adoption.
#   last year's log sales  y_pre = 1.9 + 0.45 x + 0.50 u + 0.55 v + e_pre  (decided before any offer)
#   this year's            Y(0)  = 2 + 0.45 x + 0.65 u + 0.55 v + e,   Y(1) = Y(0) + 0.20
#   The platform offers the AI assistant to some merchants; an offered merchant adopts or declines.
#   Treated = offered adopters; control I = offered decliners; control II = merchants not offered.
#   Variant A (selection on observables holds): offer with probability 0.5 for everyone; adoption
#     among the offered with probability plogis(-0.2 + 0.7 x). Given x, neither control group
#     differs from the adopters in u or v.
#   Variant B (it fails): the platform offers the tool first where local demand is weak, offer
#     probability plogis(-1.5 v); adoption among the offered plogis(-0.2 + 0.7 x + 0.9 u) (Nova's
#     selection on management). Control I (decliners, same offer as the adopters) has lower u than
#     the adopters at every x: the estimate with control I is biased upward. Control II (not offered)
#     has higher v than the adopters (offer falls in v) and average u: its v gap pulls the estimate
#     down by about 0.53 against about 0.27 up from u, so the estimate with control II is biased
#     downward. With biases of opposite sign the truth lies between the two estimates (bracketing).
#   The two variants share one seed and every draw (x, u, v, both noises, both uniforms); they differ
#   only in the offer and adoption rules, so any difference between them comes from selection on u
#   and v. Last year's sales load 0.50 on u against 0.65 now, so under B the lagged-outcome placebo
#   detects the failure but is smaller than the bias it reveals.
# Estimates: OLS of the outcome on the treatment indicator and x within the treated plus one control
#   group, classical standard errors, t-based 95% intervals (exact here: under A the errors are
#   normal, homoskedastic and independent of treatment and x within each comparison).
#   I, II, pool          log sales; control I, control II, both controls
#   plac_I, plac_II      placebo: last year's log sales in place of this year's (true effect 0)
#   ctrldiff             control II minus control I on log sales, adjusted for x (Rosenbaum 1987's
#                        comparison of two control groups; 0 when both are valid)
#   did_I, did_II        this year's minus last year's log sales (a difference-in-differences
#                        comparison; under B it removes only part of the u bias, 0.65 - 0.50 remains)
# Monte Carlo: R = 2,000 new samples of 8,000 from the same DGP, one RNG stream from
#   set.seed(233201); coverage, rejection and bracketing rates with binomial Monte Carlo standard
#   errors, mean estimates with sd / sqrt(R).
# Writes:
#   nova_falsification.rds   $a, $b (data frames: merchant_id, x, y_pre, log_sales, offered, adopt,
#                            group, and the unobserved u_management, v_demand), $par, $seed, $tau
#   res_falsification.rds    $a, $b: estimates (est, se, lo, hi) and group sizes; $a$plac_I_covers0;
#                            $b$bracket; $mc: R, seed, $a and $b summaries, $draws (R x 35 matrix)
#   truth23.rds              adds $fal (tau, par)
# Seeds: set.seed(233001) for block F (both variants; reason above) and set.seed(233201) for its
#   Monte Carlo (new; the chapter's inherited seed is 1515).
# Run from this directory:  Rscript 06_falsification.R   (about 30 seconds)
# =====================================================================
source("sens_fns.R")

FAL_PAR <- list(n = 8000L, tau = 0.20, mu_pre = 1.9, mu = 2, bx = 0.45, bu = 0.65, bu_pre = 0.50, bv = 0.55, sd_e = 0.75,
                a0 = -0.2, gx = 0.7, gu = 0.9, kappa = 1.5, p_offer_a = 0.5)

# one draw of the block: shared variables and the treatment of each variant
draw_fal <- function(n = FAL_PAR$n, par = FAL_PAR) {
  x <- rnorm(n); u <- rnorm(n); v <- rnorm(n)
  e_pre <- rnorm(n, sd = par$sd_e); e <- rnorm(n, sd = par$sd_e)
  u_offer <- runif(n); u_adopt <- runif(n)
  y_pre <- par$mu_pre + par$bx * x + par$bu_pre * u + par$bv * v + e_pre
  y0 <- par$mu + par$bx * x + par$bu * u + par$bv * v + e
  arm <- function(p_offer, p_adopt) {
    offered <- as.integer(u_offer < p_offer); adopt <- offered * as.integer(u_adopt < p_adopt)
    list(offered = offered, adopt = adopt, log_sales = y0 + par$tau * adopt,
         group = ifelse(adopt == 1, "adopter", ifelse(offered == 1, "decliner", "not_offered")))
  }
  list(x = x, u = u, v = v, y_pre = y_pre,
       a = arm(rep(par$p_offer_a, n), plogis(par$a0 + par$gx * x)),
       b = arm(plogis(-par$kappa * v), plogis(par$a0 + par$gx * x + par$gu * u)))
}

# OLS of y on the indicator w and x among rows `keep`; t interval
fit_w <- function(y, w, x, keep) {
  o <- ols(y[keep], cbind(1, w[keep], x[keep])); k <- sum(keep)
  ci <- o$coef[2] + c(-1, 1) * qt(0.975, k - 3) * o$se[2]
  list(est = unname(o$coef[2]), se = unname(o$se[2]), lo = ci[1], hi = ci[2])
}
analyse <- function(x, y_pre, arm) {
  g <- arm$group; d <- arm$adopt; y <- arm$log_sales
  TI <- g != "not_offered"; TII <- g != "decliner"; C <- g != "adopter"; ii <- as.integer(g == "not_offered")
  list(n = c(T = sum(g == "adopter"), I = sum(g == "decliner"), II = sum(g == "not_offered")),
       I = fit_w(y, d, x, TI), II = fit_w(y, d, x, TII), pool = fit_w(y, d, x, rep(TRUE, length(y))),
       plac_I = fit_w(y_pre, d, x, TI), plac_II = fit_w(y_pre, d, x, TII),
       ctrldiff = fit_w(y, ii, x, C), did_I = fit_w(y - y_pre, d, x, TI), did_II = fit_w(y - y_pre, d, x, TII))
}
as_frame <- function(F, arm) {
  data.frame(merchant_id = sprintf("F%04d", seq_along(F$x)), x = F$x, y_pre = F$y_pre, log_sales = arm$log_sales,
             offered = arm$offered, adopt = arm$adopt, group = arm$group, u_management = F$u, v_demand = F$v,
             stringsAsFactors = FALSE)
}

## ---- block F: one sample, both variants -------------------------------------------------------
set.seed(233001)  # block F
F <- draw_fal()
fd <- list(a = as_frame(F, F$a), b = as_frame(F, F$b), par = FAL_PAR, seed = 233001, tau = FAL_PAR$tau)
saveRDS(fd, "nova_falsification.rds")
ra <- analyse(F$x, F$y_pre, F$a); rb <- analyse(F$x, F$y_pre, F$b)
tau <- FAL_PAR$tau
in_ci <- function(e, v) as.numeric(e$lo <= v && v <= e$hi)
ra$plac_I_covers0 <- in_ci(ra$plac_I, 0)
rb$bracket <- as.numeric(rb$II$est < tau && tau < rb$I$est)

## ---- Monte Carlo ------------------------------------------------------------------------------
R <- 2000L
stats_of <- function(r) c(r$I$est, r$I$se, r$II$est, r$II$se, r$pool$est, r$plac_I$est, r$plac_I$se, r$plac_II$est,
                          r$plac_II$se, r$ctrldiff$est, r$did_I$est, in_ci(r$I, tau), in_ci(r$II, tau), in_ci(r$pool, tau),
                          in_ci(r$plac_I, 0), in_ci(r$plac_II, 0))
nm <- c("I_est", "I_se", "II_est", "II_se", "pool_est", "plac_I_est", "plac_I_se", "plac_II_est", "plac_II_se", "ctrldiff_est",
        "did_I_est", "I_cover", "II_cover", "pool_cover", "plac_I_cover", "plac_II_cover")
set.seed(233201)  # Monte Carlo of block F
t0 <- proc.time()[["elapsed"]]
draws <- t(vapply(seq_len(R), function(r) {
  G <- draw_fal(); a <- analyse(G$x, G$y_pre, G$a); b <- analyse(G$x, G$y_pre, G$b)
  c(stats_of(a), in_ci(a$ctrldiff, 0), stats_of(b), in_ci(b$ctrldiff, 0), as.numeric(b$II$est < tau && tau < b$I$est))
}, numeric(2 * length(nm) + 3)))
colnames(draws) <- c(paste0("a_", c(nm, "ctrldiff_cover")), paste0("b_", c(nm, "ctrldiff_cover")), "b_bracket")
secs <- proc.time()[["elapsed"]] - t0
pr <- function(v) list(p = mean(v), mcse = sqrt(mean(v) * (1 - mean(v)) / length(v)))
mn <- function(v) list(m = mean(v), mcse = sd(v) / sqrt(length(v)))
summ <- function(pfx) {
  col <- function(k) draws[, paste0(pfx, k)]
  out <- list()
  for (k in c("I_cover", "II_cover", "pool_cover", "plac_I_cover", "plac_II_cover", "ctrldiff_cover")) {
    p <- pr(col(k)); out[[k]] <- p$p; out[[paste0(k, "_mcse")]] <- p$mcse
  }
  for (k in c("plac_I", "plac_II")) {
    p <- pr(1 - col(paste0(k, "_cover"))); out[[paste0(k, "_reject")]] <- p$p; out[[paste0(k, "_reject_mcse")]] <- p$mcse
  }
  p <- pr(1 - col("ctrldiff_cover")); out$ctrldiff_reject <- p$p; out$ctrldiff_reject_mcse <- p$mcse
  for (k in c("I", "II", "pool", "did_I")) {
    m <- mn(col(paste0(k, "_est")) - tau); out[[paste0(k, "_bias")]] <- m$m; out[[paste0(k, "_bias_mcse")]] <- m$mcse
  }
  for (k in c("plac_I", "plac_II", "ctrldiff")) {
    m <- mn(col(paste0(k, "_est"))); out[[paste0(k, "_mean")]] <- m$m; out[[paste0(k, "_mean_mcse")]] <- m$mcse
  }
  for (k in c("I_se", "plac_I_se")) { m <- mn(col(k)); out[[paste0(k, "_mean")]] <- m$m; out[[paste0(k, "_mean_mcse")]] <- m$mcse }
  out
}
mc <- list(R = R, seed = 233201, a = summ("a_"), b = summ("b_"))
p <- pr(draws[, "b_bracket"]); mc$b$bracket <- p$p; mc$b$bracket_mcse <- p$mcse

saveRDS(list(a = ra, b = rb, mc = mc, draws = draws, seconds = secs), "res_falsification.rds")
tr <- readRDS("truth23.rds"); tr$fal <- list(tau = tau, par = FAL_PAR); saveRDS(tr, "truth23.rds")

f3 <- function(e) sprintf("%.3f [%.3f, %.3f]", e$est, e$lo, e$hi)
cat(sprintf("06_falsification: groups A %s | B %s\n", paste(ra$n, collapse = "/"), paste(rb$n, collapse = "/")))
for (v in c("a", "b")) {
  r <- if (v == "a") ra else rb
  cat(sprintf("  %s: ctrl I %s | ctrl II %s | pooled %s\n     placebo I %s | placebo II %s | II - I %s | DiD I %s\n", toupper(v),
              f3(r$I), f3(r$II), f3(r$pool), f3(r$plac_I), f3(r$plac_II), f3(r$ctrldiff), f3(r$did_I)))
}
cat(sprintf("  MC (R = %d, %.0f s): A placebo I covers 0 in %.4f, ctrl I covers truth %.4f, ctrl II %.4f | B bias I %.3f, II %.3f, placebo rejects %.4f, bracket %.4f\n",
            R, secs, mc$a$plac_I_cover, mc$a$I_cover, mc$a$II_cover, mc$b$I_bias, mc$b$II_bias, mc$b$plac_I_reject, mc$b$bracket))
