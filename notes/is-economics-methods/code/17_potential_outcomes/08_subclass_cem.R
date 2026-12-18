# ============================================================================
# 08_subclass_cem.R  —  Study B (observational, CIA arm): two coarse ways to compare like
#   with like
#   (a) subclassification on the estimated propensity score (logit PS as in 04), K = 5 and
#       K = 10 strata cut at quantiles of the treated units' PS; subclass_att() from
#       balance_fns.R (treated-count weights -> ATT; within-stratum Neyman SE)
#   (b) coarsened exact matching for the ATT, MatchIt::matchit(method = "cem"): size, dig and
#       eff coarsened into half-standard-deviation bins with cutpoints seq(-2, 2, by = 0.5)
#       (ten bins, open beyond +-2), industry matched exactly. Treated firms in a cell with no
#       control are discarded; the estimate is the CEM-weighted difference in means (HC1 SE
#       from sandwich), and its estimand is the ATT of the RETAINED adopters, whose true value
#       is the mean of tau over them. The script checks MatchIt's discards by hand against
#       its own cells.
#   The coarsening was chosen before this script was first run, from the data-generating
#   process alone (expected discard share 0.32 and estimand shift -0.031 at n = 6000; see
#   tests/test_added.R), not from the results on northwind.rds.
# Seeds: none (no random step: the PS fit, the strata and the CEM cells are deterministic).
# Writes res_subclass_cem.rds: $sub5, $sub10 = list(est, se); $cem = list(n_treated,
#   n_treated_dropped, att_est, att_se, true_att_retained, n_control_retained, cutpoints).
# ============================================================================
suppressMessages({ library(MatchIt); library(sandwich) })
source("balance_fns.R")

d   <- readRDS("northwind.rds")
obs <- d$obs
obs$D <- obs$D_cia
obs$Y <- obs$Y_cia
Xrhs <- ~ size + dig + eff + ind
att  <- d$truths$true_ATT_cia

# ---- (a) subclassification -------------------------------------------------------
ps_fit <- glm(update(Xrhs, D ~ .), data = obs, family = binomial)
e <- predict(ps_fit, type = "response")
sub5  <- subclass_att(obs$Y, obs$D, e, K = 5)
sub10 <- subclass_att(obs$Y, obs$D, e, K = 10)

# ---- (b) coarsened exact matching -------------------------------------------------
cp <- seq(-2, 2, by = 0.5)
mc <- matchit(update(Xrhs, D ~ .), data = obs, method = "cem", estimand = "ATT",
              cutpoints = list(size = cp, dig = cp, eff = cp))
w_cem <- mc$weights
kept_t <- unname(obs$D == 1 & w_cem > 0)
n_treated <- sum(obs$D == 1)
n_dropped <- sum(obs$D == 1 & w_cem == 0)

# hand check: a treated firm is kept exactly when its cell (bins of size, dig, eff and the
# industry) holds at least one control
cell <- with(obs, paste(findInterval(size, cp), findInterval(dig, cp), findInterval(eff, cp), ind))
ctrl_cells <- unique(cell[obs$D == 0])
kept_hand <- obs$D == 1 & cell %in% ctrl_cells
if (!identical(kept_hand, kept_t)) stop("08_subclass_cem.R: MatchIt's CEM discards differ from the hand-built cells", call. = FALSE)

fit_cem <- lm(Y ~ D, data = obs, weights = w_cem, subset = w_cem > 0)
att_cem <- unname(coef(fit_cem)["D"])
se_cem  <- sqrt(vcovHC(fit_cem, type = "HC1")["D", "D"])
true_att_retained <- mean(obs$tau[kept_t])

cat("==== Study B (CIA arm): subclassification and CEM ====\n")
cat(sprintf("subclassification K = 5  : %.4f  SE %.4f\n", sub5$est, sub5$se))
cat(sprintf("subclassification K = 10 : %.4f  SE %.4f\n", sub10$est, sub10$se))
cat(sprintf("CEM treated kept/dropped : %d / %d of %d (%.1f%% dropped); controls kept %d\n",
            sum(kept_t), n_dropped, n_treated, 100 * n_dropped / n_treated, sum(obs$D == 0 & w_cem > 0)))
cat(sprintf("CEM ATT estimate         : %.4f  SE %.4f\n", att_cem, se_cem))
cat(sprintf("true ATT, retained       : %.4f   (all adopters: %.4f; shift %.4f)\n",
            true_att_retained, att, true_att_retained - att))

saveRDS(list(sub5 = sub5, sub10 = sub10,
             cem = list(n_treated = n_treated, n_treated_dropped = n_dropped,
                        att_est = att_cem, att_se = se_cem,
                        true_att_retained = true_att_retained,
                        n_control_retained = sum(obs$D == 0 & w_cem > 0), cutpoints = cp)),
        "res_subclass_cem.rds")
