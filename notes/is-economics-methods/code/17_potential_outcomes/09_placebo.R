# ============================================================================
# 09_placebo.R  —  placebo test on a pre-treatment outcome, CIA arm and CIA-fails arm
#   New data block: a pre-treatment outcome Y_pre for the same 6000 Study B firms, written
#   to northwind_pre.rds (northwind.rds is not touched). Y_pre is last year's untreated
#   outcome, built from the same structural pieces as Y(0) in 01_dgp.R with a fresh noise:
#       Y_pre_i = mu(X_i) + phi_pre * U_i + eps_pre_i,  phi_pre = phi = 0.30,
#       eps_pre_i ~ N(0, sd_pre^2),  sd_pre = sd_eps = 0.40.
#   No firm was treated last year, so the true effect of D on Y_pre is zero in both arms.
#   The "effect" on Y_pre is estimated with the same adjustment the chapter applies to Y:
#   AIPW for the ATT (logit PS on size, dig, eff, ind; linear outcome model fitted on the
#   controls), SE from a nonparametric bootstrap that refits both models, 95% normal CI.
#   CIA arm (D_cia): selection does not load on U, so given X adopters and non-adopters
#   have the same Y_pre on average and the placebo should pass. CIA-fails arm (D_fail):
#   selection loads on U, which also moves Y_pre, so the placebo "effect" is about
#   phi_pre times the adjusted gap in U.
# Seeds: set.seed(150901) — the pre-treatment noise eps_pre (one draw of 6000);
#        set.seed(150902) — bootstrap draws (B = 1000 for the CIA arm, then B = 1000 for
#        the CIA-fails arm, in that order, from one stream).
#   Not one of the chapter's existing seeds (20260711, 101, 202).
# Writes northwind_pre.rds: list(Y_pre, params = list(phi_pre, sd_pre, seed)).
# Writes res_placebo.rds: $cia, $fail = list(est, lo, hi, se, raw_gap) (raw_gap: unadjusted
#   difference in mean Y_pre, adopters minus non-adopters).
# ============================================================================
d   <- readRDS("northwind.rds")
obs <- d$obs
n   <- nrow(obs)
phi_pre <- d$params$phi
sd_pre  <- d$params$sd_eps

set.seed(150901)
eps_pre <- rnorm(n, 0, sd_pre)
Y_pre <- as.numeric(obs$mu + phi_pre * obs$U + eps_pre)
saveRDS(list(Y_pre = Y_pre, params = list(phi_pre = phi_pre, sd_pre = sd_pre, seed = 150901L)),
        "northwind_pre.rds")

aipw_att <- function(Y, D, dat) {
  dd <- cbind(dat[, c("size", "dig", "eff", "ind")], D = D, Y = Y)
  e  <- predict(glm(D ~ size + dig + eff + ind, data = dd, family = binomial), type = "response")
  m0 <- predict(lm(Y ~ size + dig + eff + ind, data = dd[dd$D == 0, ]), newdata = dd)
  w  <- e / (1 - e)
  mean((D * (Y - m0) - (1 - D) * w * (Y - m0)) / mean(D))
}

set.seed(150902)
B <- 1000L
placebo <- function(D) {
  est <- aipw_att(Y_pre, D, obs)
  bt  <- replicate(B, { ix <- sample(n, replace = TRUE); aipw_att(Y_pre[ix], D[ix], obs[ix, ]) })
  se  <- sd(bt)
  list(est = est, lo = est - qnorm(0.975) * se, hi = est + qnorm(0.975) * se, se = se,
       raw_gap = mean(Y_pre[D == 1]) - mean(Y_pre[D == 0]))
}
pl_cia  <- placebo(obs$D_cia)
pl_fail <- placebo(obs$D_fail)

cat("==== Placebo: AIPW 'effect' of adoption on the pre-treatment outcome ====\n")
cat(sprintf("CIA arm      : raw gap %.4f; adjusted %.4f  SE %.4f  95%% CI [%.4f, %.4f]\n",
            pl_cia$raw_gap, pl_cia$est, pl_cia$se, pl_cia$lo, pl_cia$hi))
cat(sprintf("CIA-fails arm: raw gap %.4f; adjusted %.4f  SE %.4f  95%% CI [%.4f, %.4f]\n",
            pl_fail$raw_gap, pl_fail$est, pl_fail$se, pl_fail$lo, pl_fail$hi))

saveRDS(list(cia = pl_cia, fail = pl_fail), "res_placebo.rds")
