# =====================================================================
# 18_research_design_architecture / 10_interaction.R
# Block X, interaction terms (Sections 3.10, 4.9 and 6.8). A tool is given at random to half of 12,000
# merchants recruited evenly over 0 to 60 months on the platform. The true effect on next-month sales is
# 1500 - 1.5 (tenure - 20)^2 USD: it peaks at 20 months and is negative for the oldest merchants.
#   main     linear interaction model lm(sales ~ tool * tenure): effect b1 + b3 tenure with HC2 standard
#            errors; the same model with tenure centred at 30; the model without the term tenure;
#            the effect in three bins fixed in advance (0-20, 20-40, 40-60 months); a Wald test that the
#            effect is linear
#   variant  the same merchants and draws, but merchants with 40 months or more cannot get the tool
# Functions: moderator_missing_fns.R. Exact probability limits: limits_X() there.
# Writes res_interaction.rds: $main and $variant (coef: table of coefficients, effects: effect_at() at
# 0, 10, 30, 50 and 60 months with 95% bounds and the truth, bins: bin_effects() with bounds and the
# truth, grid: effect_at() on 0 to 60 for the figure, test: linearity_test(), main only), $centred,
# $no_tenure, $limits, $par, $data (for 13_interaction_figure.R).
# Seed: set.seed(161401), used by no other block.
# Run from this directory:  Rscript 10_interaction.R   (a few seconds)
# =====================================================================
source("moderator_missing_fns.R")

set.seed(161401)   # block X
X <- gen_X()
X$tool_v  <- ifelse(X$tenure < 40, X$tool, 0)            # variant: no tool from 40 months on
X$sales_v <- X$y0 + X$tool_v * tau_x(X$tenure)

z <- qnorm(0.975)
bounds <- function(t) cbind(t, lo = t[, "est"] - z * t[, "se"], hi = t[, "est"] + z * t[, "se"])
tab <- function(f) cbind(est = coef(f), se = sqrt(diag(sandwich::vcovHC(f, type = "HC2"))))
analyse <- function(d) {
  f <- lm(sales ~ tool * tenure, data = d); at <- c(0, 10, 30, 50, 60)
  b <- bounds(bin_effects(d$sales, d$tool, d$tenure, X_PAR$breaks))
  list(coef = tab(f), effects = cbind(bounds(effect_at(f, at)), truth = tau_x(at)), bins = cbind(b, truth = tau_x(b[, "mid"])),
       grid = bounds(effect_at(f, 0:60)))
}
main <- analyse(X)
main$test <- linearity_test(X$sales, X$tool, X$tenure, X_PAR$breaks)
variant <- analyse(data.frame(tenure = X$tenure, tool = X$tool_v, sales = X$sales_v))

centred <- tab(lm(sales ~ tool * I(tenure - 30), data = X))
no_tenure <- tab(lm(sales ~ tool + tool:tenure, data = X))
stopifnot(abs(centred["tool", ] - unlist(main$effects[main$effects$x == 30, c("est", "se")])) < 1e-6)

saveRDS(list(main = main, variant = variant, centred = centred, no_tenure = no_tenure, limits = limits_X(),
             par = X_PAR, data = X[, c("tenure", "tool", "tool_v")]), "res_interaction.rds")

print(round(main$coef, 2)); print(round(centred, 2)); print(round(no_tenure, 2))
print(round(main$effects, 2)); print(round(main$bins, 2)); print(signif(main$test, 4))
cat("variant\n"); print(round(variant$coef, 2)); print(round(variant$effects, 2)); print(round(variant$bins, 2))
str(limits_X())
