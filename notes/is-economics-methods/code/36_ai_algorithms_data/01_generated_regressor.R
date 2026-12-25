# ------------------------------------------------------------------
# 01_generated_regressor.R -- the LLM-generated-regressor problem.
#
# A researcher wants the effect of a product's true review "sentiment"
# x_star on its sales y. x_star is latent. They run a large language
# model over each product's reviews to score sentiment, producing a
# NOISY measure x_hat = x_star + u (the LLM is imperfect). They then
# regress y on x_hat and read off the coefficient.
#
# Because x_hat is a mismeasured regressor, OLS is attenuated:
#   plim beta_hat = beta * reliability,  reliability = var(x*)/var(x_hat).
# The naive standard error is a valid SE of the naive slope around
# beta * reliability; the naive interval fails because it is centred on
# the wrong value (bias), not because the SE is too small. After the
# correction, the corrected regressor is generated from an estimated
# reliability (Pagan 1984), so its SE must add the first-step sampling
# error (bootstrap below).
#
# Fix: a small GOLD-STANDARD validation subsample of size n_L where a
# human hand-labels the true x_star. From it we (a) estimate the
# reliability and correct the attenuation (errors-in-variables), and
# (b) form the equivalent regression-calibration estimate. Neither is a
# prediction-powered (PPI) estimate; the chapter describes PPI but does
# not run it.
# ------------------------------------------------------------------
set.seed(22)

## ---- dimensions & truth -----------------------------------------
N     <- 4000        # products with LLM-scored sentiment
n_L   <- 400         # gold-standard hand-labeled subsample
b0    <- 1.0
b1    <- 2.0         # TRUE effect of sentiment on sales
sig_e <- 1.5         # outcome noise
sig_u <- 1.0         # LLM measurement-error sd (x_hat = x* + u)

## ---- generate latent sentiment, outcome, LLM measure ------------
x_star <- rnorm(N, 0, 1)
y      <- b0 + b1 * x_star + rnorm(N, 0, sig_e)
x_hat  <- x_star + rnorm(N, 0, sig_u)          # LLM score = truth + noise

reliab_true <- var(x_star) / (var(x_star) + sig_u^2)   # ~ 1/(1+1) = 0.5

## ---- (1) naive OLS on the LLM measure ---------------------------
m_naive <- lm(y ~ x_hat)
b_naive <- coef(m_naive)["x_hat"]
se_naive <- summary(m_naive)$coefficients["x_hat", "Std. Error"]

## ---- (2) gold-standard-only OLS (small labeled set) -------------
lab <- sample(N, n_L)
m_gold <- lm(y[lab] ~ x_star[lab])
b_gold <- coef(m_gold)[2]
se_gold <- summary(m_gold)$coefficients[2, "Std. Error"]

## ---- (3) errors-in-variables correction using validation --------
## Estimate reliability from the labeled set (where both x* and x_hat
## are observed): reliability = var(x*)/var(x_hat), estimated by the
## slope of x* on x_hat (regression-calibration).
lab_df <- data.frame(x_star = x_star[lab], x_hat = x_hat[lab])
reliab_hat <- coef(lm(x_star ~ x_hat, data = lab_df))[2]   # ~ var(x*)/var(x_hat)
b_eiv <- b_naive / reliab_hat

## ---- (4) measurement-error-corrected (regression calibration) ---
## Predict x* from x_hat using the labeled set, impute on the full
## sample, then regress y on the calibrated regressor. Equivalent to
## the EIV correction but framed as combining labeled + unlabeled data
## (the same large-machine-sample plus small-gold-sample idea, not PPI).
cal <- lm(x_star ~ x_hat, data = lab_df)
x_cal <- predict(cal, newdata = data.frame(x_hat = x_hat))
m_rc <- lm(y ~ x_cal)
b_rc <- coef(m_rc)["x_cal"]

## bootstrap SE for the corrected estimate (accounts for the
## generation/calibration step that the naive SE ignores). The labeled
## products are part of the N products, so each draw resamples products
## once and carries their label status along: the naive slope and the
## reliability come from the same draw and keep their covariance.
## B is large enough that the third decimal of the SE does not depend
## on the seed (about 20 seconds).
set.seed(2201)
B <- 200000; bs <- numeric(B)
is_lab <- seq_len(N) %in% lab
slope <- function(v, w) cov(v, w) / var(w)       # OLS slope of v on w
for (b in 1:B) {
  ib <- sample(N, N, replace = TRUE)
  il <- ib[is_lab[ib]]                           # labeled products in this draw
  bs[b] <- slope(y[ib], x_hat[ib]) / slope(x_star[il], x_hat[il])
}
se_eiv <- sd(bs)

cat("== LLM-generated-regressor problem (true beta1 = 2.0) ==\n")
cat(sprintf("Reliability (true) = %.3f, estimated from labels = %.3f\n",
            reliab_true, reliab_hat))
cat(sprintf("(1) naive OLS on x_hat      beta = %.3f (SE %.3f)  [attenuated ~%.0f%%]\n",
            b_naive, se_naive, 100 * (1 - b_naive / b1)))
cat(sprintf("(2) gold-only OLS (n_L=%d)  beta = %.3f (SE %.3f)  [unbiased, imprecise]\n",
            n_L, b_gold, se_gold))
cat(sprintf("(3) EIV / reliability-corrected beta = %.3f (bootstrap SE %.3f)\n", b_eiv, se_eiv))
cat(sprintf("(4) regression-calibration      beta = %.3f\n", b_rc))
cat(sprintf("Naive SE (%.3f) vs corrected SE (%.3f): SEs of two different estimators\n",
            se_naive, se_eiv))

# Rscript writes spaces in --file= as "~+~"; decode them so paths with spaces work.
saveRDS(list(b1 = b1, reliab_true = reliab_true, reliab_hat = reliab_hat,
             b_naive = b_naive, se_naive = se_naive,
             b_gold = b_gold, se_gold = se_gold,
             b_eiv = b_eiv, se_eiv = se_eiv, b_rc = b_rc,
             N = N, n_L = n_L, B = B),
        file.path(dirname(normalizePath(gsub("~+~", " ", sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE))),
          "res_genreg.rds"))
cat("Saved res_genreg.rds\n")
