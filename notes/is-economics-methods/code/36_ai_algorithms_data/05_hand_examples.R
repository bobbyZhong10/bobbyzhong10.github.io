# ------------------------------------------------------------------
# 05_hand_examples.R -- the two hand examples of the chapter-36 insertions (Task 54). No random numbers.
#
# (a) Section 2.3 card: the real option of adopting an AI system. The present value V of its benefits follows a
#     geometric Brownian motion with drift g = 0 and volatility sigma_V; adoption costs I = USD 1 million once;
#     the interest rate is 4%; today V0 = USD 1.5 million, so the NPV rule (invest when V >= I) says invest now.
#     The option rule invests when V first reaches V* = b / (b - 1) I. Reported at sigma_V = 0.2 (base; b = 2 and
#     V* = 2 I, so the card can be checked by hand) and 0.3 (high), with V* on a volatility grid. The closed form
#     is checked against b from the quadratic by uniroot and V* by maximising the trigger value (ro_case).
#     Closed form: Dixit and Pindyck (1994); McDonald and Siegel (1986).
# (b) Section 2.7 card: prediction and judgment. A firm acts (payoff USD 100 thousand in state H, -80 thousand
#     in state L) or passes (0); P(H) = 0.5. Prediction: a signal right with probability 0.6 (the manager's own
#     forecast) or 0.9 (an AI prediction). Judgment: knowing the state-contingent payoffs; without it the firm
#     knows only the average payoff of acting (USD 10 thousand) and acts whatever the signal. Values form a 2 x 2
#     table; the cross difference measures complementarity. A contrast case replaces "no judgment" by a
#     misjudged loss (USD 20 thousand instead of 80): there the cross difference is negative.
#
# Writes res34_hand.rds. Notation of the chapter (partI_additions/notation_additions.md 5.14): volatility
# sigma with a subscript (sigma_V), the interest rate with a subscript or in words, the threshold V* without
# an overbar; code names: r -> interest rate, g -> drift of V, b -> root of the characteristic equation.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("added_fns.R")

params <- list(
  ro = list(I = 1, V0 = 1.5, r = 0.04, g = 0, sigma_base = 0.2, sigma_high = 0.3,
            sigma_grid = seq(0.10, 0.40, by = 0.05)),
  pj = list(prior = 0.5, gain = 100, loss = 80, q_human = 0.6, q_ai = 0.9, perceived_loss = 20))

## ---- (a) real option ----
R <- params$ro
ro <- list(base = ro_case(R$V0, R$I, R$r, R$g, R$sigma_base),
           high = ro_case(R$V0, R$I, R$r, R$g, R$sigma_high),
           threshold_grid = sapply(R$sigma_grid, function(s) ro_threshold(R$I, R$r, R$g, s)))

## ---- (b) prediction and judgment ----
J <- params$pj
main <- pj_table(J$q_human, J$q_ai, J$prior, J$gain, J$loss, "average")
alt  <- pj_table(J$q_human, J$q_ai, J$prior, J$gain, J$loss, "perceived", J$perceived_loss)
pj <- list(value = main$value, cross = main$cross, cutoff = main$cutoff,
           cutoff_perceived = J$perceived_loss / (J$gain + J$perceived_loss),
           post_human = pj_posterior(J$q_human, J$prior), post_ai = pj_posterior(J$q_ai, J$prior),
           avg_act = J$prior * J$gain - (1 - J$prior) * J$loss,
           judgment_value_human = main$value["human", "with"] - main$value["human", "without"],
           judgment_value_ai = main$value["ai", "with"] - main$value["ai", "without"],
           prediction_value_without = main$value["ai", "without"] - main$value["human", "without"],
           prediction_value_with = main$value["ai", "with"] - main$value["human", "with"],
           alt = list(value = alt$value, cross = alt$cross))

## ---- print ----
cat("== (a) Real option of AI adoption (USD million) ==\n")
for (k in c("base", "high")) with(ro[[k]], cat(sprintf(
  "sigma_V = %.2f: b = %.4f, b/(b-1) = %.4f, V* = %.4f (numerical %.8f), F(V0) = %.4f, NPV = %.4f, waiting worth %.4f\n",
  sigma, b, mult, threshold, threshold_num, option_value, npv, wait_value)))
cat(sprintf("V* on sigma_V = %s: %s\n", paste(R$sigma_grid, collapse = ", "),
            paste(sprintf("%.3f", ro$threshold_grid), collapse = ", ")))
cat("== (b) Prediction and judgment (USD thousand) ==\n")
print(round(pj$value, 4))
cat(sprintf("cross difference = %.4f; contrast (misjudged loss) values %s, cross difference = %.4f\n",
            pj$cross, paste(round(pj$alt$value, 4), collapse = ", "), pj$alt$cross))

saveRDS(list(params = params, ro = ro, pj = pj), "res34_hand.rds")
cat("Saved res34_hand.rds\n")
