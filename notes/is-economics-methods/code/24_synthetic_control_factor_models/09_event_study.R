# =====================================================================
# 24_synthetic_control_factor_models / 09_event_study.R
# Block S5: an event study with stock returns (Sections 3.9, 4.4 and 6.8).
#
# Setting: 50 listed sellers of the Aster marketplace, daily stock returns in percent over 640
# trading days. Untreated returns follow the market model Y_it(0) = alpha_i + mu_i f_t + u_it with
# an observed market return f_t; u_it contains an industry shock h_t that the analyst does not
# observe, so two firms' u_it on the same day have correlation rho = 0.10. The event is the
# announcement that the firm will use Aster's fulfillment service; it raises the firm's value by
# 1.5 percent on event day 0. The same panel of untreated returns is used twice:
#   spread   firm k announces on day 131 + 10 (k - 1): no two event windows overlap
#   shared   all firms have the event on day 321 (Aster announces for all of them at once)
# Estimation window: event days -130 to -11 (T_E = 120); event window: -1 to 1.
# Leakage variant (spread): 40% of the effect arrives in equal parts on event days -5 to -2.
#
# Seed: 24005 (gen_S5 in event_fns.R), used by this block only; no other script's random numbers
# are touched. The design constants are in s5_design().
# Writes aster_S5.rds (data) and res_event.rds (estimates). Run from this directory:
#   Rscript 09_event_study.R      (a few seconds)
# =====================================================================
source("event_fns.R")
source("sc_fns.R")                                             # conformal_p (cyclic shifts)
S5 <- gen_S5(24005); d <- S5$design
saveRDS(S5, "aster_S5.rds")
f <- S5$f; e0 <- c("0" = d$tau)
leak_days <- d$leak_w[1]:d$leak_w[2]
e_leak <- setNames(c(rep(d$leak * d$tau / length(leak_days), length(leak_days)), (1 - d$leak) * d$tau), c(leak_days, 0))

one_design <- function(G, path) {
  Y <- ev_add_effect(S5$Y0, G, path)
  ev_days <- d$ev_w[1]:d$ev_w[2]
  fit <- function(model, w = d$ev_w) ev_panel(Y, f, G, d$est_w, w, model, path_w = c(-10L, 10L))
  mm <- fit("market"); tt <- ev_tests(mm); gap <- fit("market", d$gap_w)
  models <- lapply(c(market = "market", adjusted = "adjusted", mean = "mean"), function(m) {
    p <- fit(m)
    list(est = mean(p$car), se = sd(p$car) / sqrt(p$N), sd_exact = ev_exact_sd(f, G, d$est_w, d$ev_w, S5$sigma, d$rho, m)) })
  raw <- vapply(seq_len(d$n_firms), function(i) sum(Y[G[i] + ev_days, i]), 0)
  cum <- apply(mm$AR_path, 2, cumsum)
  list(tests = tt, models = models, sd_exact = models$market$sd_exact, c_mean = mean(mm$c), c_range = range(mm$c),
       raw = mean(raw), raw_day0 = mean(Y[cbind(G, seq_len(d$n_firms))]), mkt = mean(vapply(G, function(g) sum(f[g + ev_days]), 0)),
       # what a constant-mean and a market-adjusted model add to the mean CAR through the market, at the true loadings
       shift_mean = mean(S5$mu * vapply(G, function(g) sum(f[g + ev_days] - mean(f[g + d$est_w[1]:d$est_w[2]])), 0)),
       shift_adjusted = mean((S5$mu - 1) * vapply(G, function(g) sum(f[g + ev_days]), 0) + S5$alpha * length(ev_days)),
       pre = list(est = mean(gap$car), se = sd(gap$car) / sqrt(gap$N), sd_exact = ev_exact_sd(f, G, d$est_w, d$gap_w, S5$sigma, d$rho)),
       path = data.frame(e = -10:10, car = rowMeans(cum), se = apply(cum, 1, sd) / sqrt(d$n_firms)),
       s2 = mm$s2, mu_hat = mm$b[2, ])
}
spread <- one_design(S5$G_spread, e0); shared <- one_design(S5$G_shared, e0); leak <- one_design(S5$G_spread, e_leak)

# Conformal test of Section 3.7 on the equal-weighted portfolio of the shared design: 120 estimation days
# and 3 event days, the market model fitted on all 123 days under H0 of no effect. p_signed: the same
# placements with |sum of the 3 gaps| as the statistic instead of the sum of the 3 absolute gaps.
g <- d$shared_event; days <- c(g + d$est_w[1]:d$est_w[2], g + d$ev_w[1]:d$ev_w[2])
rp <- rowMeans(ev_add_effect(S5$Y0, S5$G_shared, e0))[days]; yhat <- fitted(lm(rp ~ f[days]))
signed <- function(u, h) { S <- abs(colSums(matrix(u[combn(length(u), h)], h))); S0 <- abs(sum(tail(u, h))); mean(S >= S0 - 1e-12) }
conf <- list(p = ev_conformal(rp - yhat, 3), p_signed = signed(rp - yhat, 3), gaps = tail(rp - yhat, 3), n_subsets = choose(123, 3),
             p_block = conformal_p(rp, yhat, T0 = 120, scheme = "moving_block"))

# Arithmetic of the variance factor c = h + h^2 / T_E (the factor term left out) for a short and a long window
arith <- function(h, T_E = 120) list(h = h, c = h + h^2 / T_E, se_ratio = sqrt((h + h^2 / T_E) / h), share = (h / T_E) / (1 + h / T_E))
res <- list(spread = spread, shared = shared, leak = leak, conformal = conf, theory = ev_theory(S5),
            arith = list(short = arith(3), long = arith(250)), truth = list(tau = d$tau, leak_before = d$leak * d$tau, leak_in = (1 - d$leak) * d$tau),
            sigma_mean = mean(S5$sigma), mu_range = range(S5$mu), mu_mean = mean(S5$mu), design = d, seed = S5$seed)
saveRDS(res, "res_event.rds")

pr <- function(nm, x) {
  cat(sprintf("%-7s mean CAR[-1,1] %.3f (cross-sectional se %.3f, portfolio se %.3f, exact sd %.3f), truth %.2f\n", nm, x$tests$est,
              x$tests$se_cs, x$tests$se_ts, x$sd_exact, d$tau))
  cat("        stat ", paste(names(x$tests$stat), sprintf("%.2f", x$tests$stat), collapse = "  "), "\n        p    ",
      paste(names(x$tests$p), sprintf("%.4f", x$tests$p), collapse = "  "), " | rbar", sprintf("%.4f", x$tests$rbar), "\n")
  cat("        models:", paste(names(x$models), sprintf("%.3f (%.3f; exact %.3f)", sapply(x$models, `[[`, "est"), sapply(x$models, `[[`, "se"),
      sapply(x$models, `[[`, "sd_exact")), collapse = " | "), "\n")
  cat(sprintf("        raw window return %.3f, market %.3f, shift mean model %.3f, shift adjusted %.3f | pre-window CAR[-10,-2] %.3f (%.3f; exact %.3f) | c %.3f\n",
              x$raw, x$mkt, x$shift_mean, x$shift_adjusted, x$pre$est, x$pre$se, x$pre$sd_exact, x$c_mean))
}
pr("spread", spread); pr("shared", shared); pr("leak", leak)
cat(sprintf("conformal, shared portfolio: p %.4f over all %s placements, cyclic shifts %.4f\n", conf$p, format(conf$n_subsets, big.mark = ","), conf$p_block))
print(unlist(res$theory)); print(unlist(res$arith))
