# ------------------------------------------------------------------
# tests/test_duopoly.R -- the registered conclusions of 05_twosided_duopoly.R (res_duopoly.rds), with
# directions and thresholds derived by hand from the model. The labels in the comments number the checks: A1 to A5
# both sides single-home, B1 to B4 the competitive bottleneck, C1 and C2 the merger.
# Stored results are checked against fresh computations (closed forms from the parameters, gradients,
# a global best response, numerical integration), not only against themselves.
# Run from the chapter code directory (tests/run_tests.R does this).
# ------------------------------------------------------------------
source("duopoly_fns.R")
r <- readRDS("res_duopoly.rds")
L <- readRDS("res_twosided.rds")
P <- r$params

## ---- parameters are the chapter's 2.1 values, read from the results of 04_twosided.R ----
stopifnot(identical(P$alpha, c(L$params$alpha1, L$params$alpha2)), identical(P$f, c(L$params$f1, L$params$f2)),
          identical(P$a1, L$params$a1), identical(P$b1, L$params$b1))

## ---- every equilibrium: closed form = numerical FOC solution = best-response limits; global best response ----
for (nm in c("hs_base", "hs_dif", "cb_base", "cb_fierce")) {
  e <- r$eq[[nm]]
  cf <- if (e$model == "hs") hs_closed(e$par) else cb_closed(e$par)        # recomputed from the parameters
  stopifnot(cf$shared, max(abs(cf$p - e$closed$p)) < 1e-15)
  stopifnot(max(abs(c(e$foc$pA, e$foc$pB) - c(cf$p, cf$p))) < 1e-8)                      # A1 / B1
  prof <- if (e$model == "hs") hs_profit else cb_profit
  g <- num_grad(function(x) prof(x, cf$p, e$par), cf$p)
  stopifnot(max(abs(g)) < 1e-8, max(abs(e$grad_closed)) < 1e-8)
  stopifnot(nrow(e$br$limits) >= 5, all(e$br$converged))                                 # A2 / B1
  stopifnot(max(abs(sweep(e$br$limits, 2, c(cf$p, cf$p)))) < 1e-8)
  stopifnot(e$global$gain <= 1e-9)                                                       # A3
}
# a fresh global best response to the closed form, for one equilibrium of each model
for (nm in c("hs_base", "cb_fierce")) {
  e <- r$eq[[nm]]; br <- best_response(e$model, e$closed$p, e$par)
  stopifnot(max(abs(br$p - e$closed$p)) < 1e-8)
}

## ---- (a) the subsidy falls on the side that confers the larger gain on the other side (A4) ----
hb <- r$eq$hs_base$closed
stopifnot(identical(r$eq$hs_base$par$t, c(2, 2)), P$alpha[1] > P$alpha[2])
stopifnot(hb$margin[2] < hb$margin[1], hb$p[2] < P$f[2])

## ---- (a) no shared equilibrium below 4 t1 t2 = (alpha1 + alpha2)^2 (A5) ----
tp <- r$tip
stopifnot(4 * prod(tp$par$t) < sum(P$alpha)^2, tp$par$t[1] * tp$par$t[2] > prod(P$alpha))
stopifnot(tp$hess_eig[1] > 0, tp$hess_eig[2] < 0, tp$gain > 0.01)
cft <- hs_closed(tp$par); dev <- best_response("hs", cft$p, tp$par)
stopifnot(dev$profit - hs_profit(cft$p, cft$p, tp$par) > 0.01)

## ---- (a) taking turns playing best responses: fees keep cycling at t = 1.7 and settle at t = 2.0 ----
# 0.5 is a round number below the smallest change of a round found at t = 1.7
cy <- r$cycle; p0 <- r$eq$hs_base$closed$p
stopifnot(identical(cy$tip$par, tp$par), identical(cy$base$par, r$eq$hs_base$par), cy$tip$rounds == 60,
          cy$base$rounds == 60, length(cy$tip$paths) == 3, length(cy$base$paths) == 3)
for (z in cy$tip$paths) {
  w <- z[51:60, ]
  stopifnot(min(w[, "change"]) > 0.5)                                       # some fee moves in every round
  stopifnot(min(w[, "pA1"]) < P$f[1], max(w[, "pA1"]) > cft$p[1] + 1)       # and the merchant fee goes down and up again
  stopifnot(any(diff(w[, "pA1"]) > 1), any(diff(w[, "pA1"]) < -1))
}
for (z in cy$base$paths)
  stopifnot(max(z[51:60, "change"]) < 1e-5, max(abs(z[60, 1:4] - c(p0, p0))) < 1e-5)
# the stored paths are best responses: ten rounds recomputed from the first start
z <- br_path("hs", cy$tip$starts[[1]]$pA, cy$tip$starts[[1]]$pB, tp$par, 10)
stopifnot(max(abs(z - cy$tip$paths[[1]][1:10, ])) < 1e-6)

## ---- (b) competitive bottleneck: relations between the two sides' fees (B2 to B4) ----
cbb <- r$eq$cb_base$closed; cbf <- r$eq$cb_fierce$closed
stopifnot(r$eq$cb_base$par$t2 == 2, r$eq$cb_fierce$par$t2 == 1.5, r$eq$cb_fierce$par$t2 > cbb$bound_t2)
stopifnot(abs(cbb$p[1] - cbf$p[1]) < 1e-8, abs((cbb$p[2] - cbf$p[2]) - 0.5) < 1e-8)               # B2
for (cc in list(cbb, cbf)) {
  stopifnot(abs(cc$p[1] - (P$f[1] - P$alpha[2] * 0.5 + cc$n1 / P$b1)) < 1e-8, cc$n1 / P$b1 > 0)   # B3
}
mono_fee <- function(n2) (P$f[1] + P$a1 / P$b1 + (P$alpha[1] - P$alpha[2]) * n2) / 2
stopifnot(abs(mono_fee(0.5) - cbb$p[1]) < 1e-12, abs(mono_fee(L$n_star[2]) - L$p_star[1]) < 1e-4)
stopifnot(cbf$p[2] < P$f[2], cbf$p[1] > P$f[1])                                                  # B4

## ---- (c) merger: opposite signs; closed form = integration; participation; fee income unchanged (C1, C2) ----
mg <- r$mg
stopifnot(mg$net$dcs_total > 0.1, mg$dif$dcs_total < -0.1)                                        # C1
stopifnot(mg$net$t[1] < mg$t_cross, mg$dif$t[1] > mg$t_cross, mg$net$t[1] > mg$t_shared, mg$dif$t[1] > mg$t_shared)
for (s in c("net", "dif")) {
  m <- mg[[s]]; pr <- hs_par(P$alpha, P$f, m$t); cf <- hs_closed(pr)
  stopifnot(max(abs(cf$p - m$p)) < 1e-15)
  stopifnot(max(abs(mg_cs(pr, cf$p, P$v, "pre", "integrate") - m$cs_pre)) < 1e-8,
            max(abs(mg_cs(pr, cf$p, P$v, "post", "integrate") - m$cs_post)) < 1e-8)
  stopifnot(abs(m$dcs_total - sum(m$cs_post - m$cs_pre)) < 1e-12)
  stopifnot(m$min_util_pre >= 0, m$min_util_post >= 0, abs(m$income_post - m$income_pre) < 1e-12)
}
stopifnot(identical(r$eq$hs_base$par$t, mg$net$t), identical(r$eq$hs_dif$par$t, mg$dif$t))

## ---- numbers of 2.1: read from res_twosided.rds, rounding to what the worked example of 2.1 prints ----
printed <- c(alpha1 = "3.0", alpha2 = "0.6", f1 = "1.0", f2 = "1.0", mono_p1 = "1.384", mono_p2 = "0.684",
             mono_n1 = "0.263", mono_n2 = "0.237", iso_p1 = "1.100", iso_p2 = "1.000", ext_cardholder = "0.789",
             ext_merchant = "0.142", markup_cardholder = "0.474", markup_merchant = "0.526",
             iso_markup_merchant = "0.100")
vals <- c(alpha1 = L$params$alpha1, alpha2 = L$params$alpha2, f1 = L$params$f1, f2 = L$params$f2,
          mono_p1 = L$p_star[1], mono_p2 = L$p_star[2], mono_n1 = L$n_star[1], mono_n2 = L$n_star[2],
          iso_p1 = L$p_naive[1], iso_p2 = L$p_naive[2], ext_cardholder = L$ext_star[2], ext_merchant = L$ext_star[1],
          markup_cardholder = L$markup_star[2], markup_merchant = L$markup_star[1],
          iso_markup_merchant = L$markup_naive[1])
for (k in names(printed)) {
  dp <- nchar(sub("^[^.]*\\.", "", printed[[k]]))
  stopifnot(sprintf(paste0("%.", dp, "f"), vals[[k]]) == printed[[k]])
}
src <- "../../src/34_platforms_networks.md"
if (file.exists(src)) {
  # the paragraph is found by its opening words, in the Chinese or in the English page
  opening <- c("把这个公式在 Cadence 上算一遍", "Let us work through this formula on Cadence")
  Encoding(opening) <- "UTF-8"          # so that the match does not depend on the locale
  page <- readLines(src, encoding = "UTF-8")
  line <- page[grepl(opening[1], page, fixed = TRUE) | grepl(opening[2], page, fixed = TRUE)]
  stopifnot(length(line) == 1L, all(vapply(printed, function(s) grepl(s, line, fixed = TRUE), logical(1))))
}
