# ============================================================================
# 07_balance.R  —  Study B (observational, CIA arm): covariate balance before and after
#   (a) 1:1 nearest-neighbour PS matching with replacement (the 04_matching_ipw_aipw.R
#       setting: MatchIt, distance = "glm", link = "logit", estimand = "ATT")
#   (b) IPW for the ATT (treated weight 1, control weight e/(1-e), logit PS as in 04)
#   (c) entropy balancing for the ATT: control weights w_i >= 0 that solve
#           min_w  sum_{D_i = 0} w_i log(w_i / q_i)        (q_i = 1, uniform base weights)
#           s.t.   sum_{D_i = 0} w_i X_i = sum_{D_i = 1} X_i,   sum_{D_i = 0} w_i = n_1
#       on X = (size, dig, eff, indB, indC, indD): the weighted control means equal the
#       treated means. Solver: ebal::ebalance (Newton on the dual; tolerance tightened to
#       1e-8 on the scale of the sums). The script then checks by hand that the solution
#       meets every constraint, that the weights are positive, and that log w is exactly
#       linear in (1, X) (the dual form w_i = exp(lambda_0 + lambda' X_i)).
#   Balance measures per covariate (size, dig, eff and the four industry dummies):
#   standardized difference smd() and variance ratio var_ratio() from balance_fns.R.
#   ATT by entropy balancing: treated mean minus the w-weighted control mean; SE from a
#   nonparametric bootstrap that re-solves the weights in every draw.
# Seeds: set.seed(150701) — bootstrap draws for the entropy-balancing SE (B = 1000).
#   Not one of the chapter's existing seeds (20260711, 101, 202).
# Writes res_balance.rds: $smd, $vr (data.frames: covariate, raw, matched, ipw, ebal),
#   $att_ebal = list(est, se), $ebal_check = list(max_abs_gap, min_w, sum_w, loglin_resid,
#   converged), $max_abs_smd (named vector by method).
# ============================================================================
suppressMessages({ library(MatchIt); library(ebal) })
source("balance_fns.R")

d   <- readRDS("northwind.rds")
obs <- d$obs
obs$D <- obs$D_cia
obs$Y <- obs$Y_cia
Xrhs <- ~ size + dig + eff + ind

# covariate matrix: three continuous covariates and all four industry dummies
Xall <- cbind(size = obs$size, dig = obs$dig, eff = obs$eff,
              sapply(levels(obs$ind), function(l) as.numeric(obs$ind == l)))
colnames(Xall)[4:7] <- paste0("ind", levels(obs$ind))
covs <- colnames(Xall)

# ---- (a) matching, as in 04 ---------------------------------------------------
mi <- matchit(update(Xrhs, D ~ .), data = obs, method = "nearest",
              distance = "glm", link = "logit", estimand = "ATT", replace = TRUE)
w_match <- mi$weights                       # treated 1, matched controls > 0, others 0

# ---- (b) IPW, as in 04 ----------------------------------------------------------
ps_fit <- glm(update(Xrhs, D ~ .), data = obs, family = binomial)
e <- predict(ps_fit, type = "response")
w_ipw <- ifelse(obs$D == 1, 1, e / (1 - e))

# ---- (c) entropy balancing ------------------------------------------------------
Xeb <- Xall[, c("size", "dig", "eff", "indB", "indC", "indD")]   # indA is implied by the total
solve_ebal <- function(D, X) {
  eb <- ebalance(Treatment = D, X = X, constraint.tolerance = 1e-8, max.iterations = 200)
  if (!eb$converged) stop("07_balance.R: ebalance did not converge", call. = FALSE)
  eb
}
eb <- solve_ebal(obs$D, Xeb)
w_eb <- numeric(nrow(obs)); w_eb[obs$D == 1] <- 1; w_eb[obs$D == 0] <- eb$w

# hand check of the optimisation problem's constraints and of the dual form
X0 <- Xeb[obs$D == 0, , drop = FALSE]; X1 <- Xeb[obs$D == 1, , drop = FALSE]
n1 <- nrow(X1)
gap <- colSums(eb$w * X0) / sum(eb$w) - colMeans(X1)            # weighted control minus treated means
loglin <- lm.fit(cbind(1, X0), log(eb$w))
ebal_check <- list(max_abs_gap = max(abs(gap)), min_w = min(eb$w), sum_w = sum(eb$w),
                   loglin_resid = max(abs(loglin$residuals)), converged = eb$converged)
stopifnot(abs(ebal_check$sum_w - n1) < 1e-6, ebal_check$max_abs_gap < 1e-9, ebal_check$min_w > 0,
          ebal_check$loglin_resid < 1e-8)

att_eb_fun <- function(Y, D, w0) mean(Y[D == 1]) - sum(w0 * Y[D == 0]) / sum(w0)
att_eb <- att_eb_fun(obs$Y, obs$D, eb$w)

set.seed(150701)
B <- 1000L
boot <- replicate(B, {
  ix <- sample(nrow(obs), replace = TRUE)
  ebb <- solve_ebal(obs$D[ix], Xeb[ix, , drop = FALSE])
  att_eb_fun(obs$Y[ix], obs$D[ix], ebb$w)
})
se_eb <- sd(boot)

# ---- balance tables ----------------------------------------------------------------
tab <- function(f) {
  data.frame(covariate = covs,
             raw     = sapply(covs, function(v) f(Xall[, v], obs$D)),
             matched = sapply(covs, function(v) f(Xall[, v], obs$D, w_match)),
             ipw     = sapply(covs, function(v) f(Xall[, v], obs$D, w_ipw)),
             ebal    = sapply(covs, function(v) f(Xall[, v], obs$D, w_eb)),
             row.names = NULL, stringsAsFactors = FALSE)
}
smd_tab <- tab(smd)
vr_tab  <- tab(var_ratio)
max_abs_smd <- sapply(smd_tab[, -1], function(z) max(abs(z)))

cat("==== Study B (CIA arm): covariate balance ====\n")
cat("standardized differences:\n"); print(smd_tab, digits = 3, row.names = FALSE)
cat("variance ratios:\n");          print(vr_tab,  digits = 3, row.names = FALSE)
cat("max |SMD| by method:\n");      print(round(max_abs_smd, 4))
cat(sprintf("matched controls used     : %d distinct\n", sum(w_match > 0 & obs$D == 0)))
cat(sprintf("entropy balancing check   : max |mean gap| %.2e, min w %.4f, sum w %.6f (n1 = %d), log-linear resid %.2e\n",
            ebal_check$max_abs_gap, ebal_check$min_w, ebal_check$sum_w, n1, ebal_check$loglin_resid))
cat(sprintf("ATT entropy balancing     : %.4f  bootstrap SE %.4f (B = %d)\n", att_eb, se_eb, B))
cat(sprintf("true ATT (CIA)            : %.4f\n", d$truths$true_ATT_cia))

saveRDS(list(smd = smd_tab, vr = vr_tab, att_ebal = list(est = att_eb, se = se_eb),
             ebal_check = ebal_check, max_abs_smd = max_abs_smd),
        "res_balance.rds")
