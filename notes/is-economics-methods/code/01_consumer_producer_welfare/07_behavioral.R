# ------------------------------------------------------------------
# 07_behavioral.R -- block W4 of chapter 1 (section 4.5, behavioural foundations): four hand calculations for
# Plover's subscribers, in USD. Writes res_w4.rds. Uses no random numbers (no seed: every number is a closed
# form or a deterministic iteration). Functions: behavioral_fns.R (sources and pages in its header).
#
# Notation (notation_additions.md 5.12): beta, delta, c_t, t^exp, t^naive, t^soph (present bias); p, p^hid, m
# (attention; the code field `theta` is m, Chetty, Looney and Kroft's theta); v_j, P^0_j, P_j, lambda_info
# (rational inattention); x^ref, p^ref, nu(.), lambda_loss (reference dependence).
#
# (1) Present bias -- O'Donoghue and Rabin (1999), Example 1 (p.109) set in Plover's terms. Plover retires its old
#     app; a subscriber must move her downloaded library to the new app once, in one of the next T = 4 weeks. The
#     move costs her time at once, in USD equivalents c = (5, 7, 10, 15): it gets dearer each week because the old
#     app loses features and more of the library has to be downloaded again. The reward (keeping the library) comes
#     when the old app closes after week 4, whenever she moves, so it cancels. beta = 0.6, delta = 1 (weekly
#     discounting ignored, as in their Example 1). Loss of each type = its cost minus the exponential agent's
#     cost, judged from the long-run (delta-only) view of week 0; with delta = 1 the plain cost difference.
# (2) Limited attention and salience -- the hand-block subscriber of W0 (Cobb-Douglas, premium budget share
#     a = 0.4, budget w = 100 USD a month), after the rise of the premium price to p = 4 USD an hour. Plover adds a
#     streaming fee of p^hid = 0.50 USD an hour shown only at checkout. She chooses premium hours as if the price
#     were p + m p^hid: x_1 = a w / (p + m p^hid), m = 0.35, the point estimate of Chetty, Looney and Kroft (2009,
#     p.1155: theta_tau = 0.35 in their grocery experiment; for a small tax theta_tau is about theta, p.1168).
#     Responses = minus the derivative of x_1 (hours per month per USD per hour) with respect to the posted price
#     and to the fee; theta = their ratio, Chetty, Looney and Kroft's definition for a specific tax (p.1167;
#     eq. (2), p.1149 for elasticities). The fee she does not see is paid all the same: the extra premium spending
#     comes out of her other consumption (the misperceived budget is not modelled further).
# (3) Rational inattention -- Matejka and McKay (2015). A subscriber picks one of three monthly plans before she
#     knows next month's use; states light, regular, heavy with prior g = (0.5, 0.3, 0.2); net values v_j(s) in USD
#     (rows: states; columns: basic, standard, premium): light (6, 4, 0), regular (6, 9, 6), heavy (6, 11, 16).
#     lambda_info (USD per nat) = 1 (cheap information) and 3.5 (costly information); the P^0_j are solved, not
#     assumed (ri_solve). Reported: the probabilities in the heavy state, where premium is best. Above about
#     lambda_info = 4.5 she learns nothing and always picks standard, the plan with the highest prior mean
#     (6.9 USD against 6 and 5); not reported as a number.
# (4) Reference dependence and loss aversion -- the standard plan's monthly fee is 10 USD, the reference price
#     p^ref the subscribers are used to. Each of a continuum of subscribers values the plan at V, uniform on
#     [0, 30] USD, and keeps it iff V - p + nu(-p - (-p^ref)) >= 0: consumption utility plus a gain-loss term on
#     the money paid (the additive structure of Koszegi and Rabin 2006, p.1134, with a piecewise-linear nu),
#     lambda_loss = 2.25 (Tversky and Kahneman 1992, p.311). Response = change in the share keeping the plan, in
#     percentage points, to a 1 USD rise and to a 1 USD cut. Under the uniform V the ratio is (1 + lambda_loss)/2.
# Usage: Rscript 07_behavioral.R (from any directory). Under a second.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("behavioral_fns.R")

params <- list(
  pb   = list(cost = c(5, 7, 10, 15), beta = 0.6, delta = 1),
  attn = list(a = 0.4, w = 100, p = 4, p_hid = 0.5, m = 0.35),
  ri   = list(V = rbind(light   = c(basic = 6, standard = 4,  premium = 0),
                        regular = c(basic = 6, standard = 9,  premium = 6),
                        heavy   = c(basic = 6, standard = 11, premium = 16)),
              prior = c(light = 0.5, regular = 0.3, heavy = 0.2),
              info_cost_cheap = 1, info_cost_costly = 3.5, focal_state = "heavy"),
  ref  = list(p_ref = 10, dp = 1, v_lo = 0, v_hi = 30, loss_weight = 2.25)
)

## ---- (1) present bias -------------------------------------------------------------------------------------
P <- params$pb
t_exp  <- act_period(P$cost, beta = 1,      delta = P$delta, type = "naive")
t_nv   <- act_period(P$cost, beta = P$beta, delta = P$delta, type = "naive")
t_soph <- act_period(P$cost, beta = P$beta, delta = P$delta, type = "sophisticated")
lr_cost <- function(t) P$delta^t * P$cost[t]          # long-run (week-0, delta only) cost of moving in week t
pb <- list(period_exponential = t_exp, period_naive = t_nv, period_sophisticated = t_soph,
           cost_exponential = P$cost[t_exp], cost_naive = P$cost[t_nv], cost_sophisticated = P$cost[t_soph],
           loss_naive = lr_cost(t_nv) - lr_cost(t_exp), loss_sophisticated = lr_cost(t_soph) - lr_cost(t_exp))
# the comparisons behind the naif's waiting: in week t she weighs c_t against beta * (cheapest later cost)
pb$naive_now  <- P$cost[1:3]
pb$naive_wait <- vapply(1:3, function(t) P$beta * min(P$delta^(1:(4 - t)) * P$cost[(t + 1):4]), numeric(1))
# the sophisticate's comparisons: in week t she weighs c_t against beta * delta^(tau - t) * c_tau, tau the week in
# which her later selves would move (the sophisticated solution of the remaining weeks)
pb$soph_tau  <- vapply(1:3, function(t) t + act_period(P$cost[(t + 1):4], P$beta, P$delta, "sophisticated"), numeric(1))
pb$soph_wait <- vapply(1:3, function(t) P$beta * P$delta^(pb$soph_tau[t] - t) * P$cost[pb$soph_tau[t]], numeric(1))

## ---- (2) limited attention and salience ------------------------------------------------------------------
A <- params$attn
p_perc <- A$p + A$m * A$p_hid                          # the price she acts on
x1 <- A$a * A$w / p_perc
resp_posted <- A$a * A$w / p_perc^2                    # -dx1/dp
resp_hidden <- A$m * A$a * A$w / p_perc^2              # -dx1/dp_hid
attn <- list(theta = resp_hidden / resp_posted, response_posted_price = resp_posted,
             response_hidden_fee = resp_hidden, price_perceived = p_perc, price_paid = A$p + A$p_hid,
             hours = x1, hours_full_attention = A$a * A$w / (A$p + A$p_hid),
             spend_premium = (A$p + A$p_hid) * x1, spend_premium_planned = A$a * A$w)
attn$spend_surprise <- attn$spend_premium - attn$spend_premium_planned

## ---- (3) rational inattention ----------------------------------------------------------------------------
R <- params$ri
sol_cheap  <- ri_solve(R$V, R$prior, R$info_cost_cheap)
sol_costly <- ri_solve(R$V, R$prior, R$info_cost_costly)
stopifnot(sol_cheap$converged, sol_costly$converged)
best <- which.max(R$V[R$focal_state, ])
ri <- list(prob = sol_costly$cond[R$focal_state, ],                    # focal state, costly information
           prob_cheap = sol_cheap$cond[R$focal_state, ],
           prob_best_cheap_info = sol_cheap$cond[R$focal_state, best],
           prob_best_costly_info = sol_costly$cond[R$focal_state, best],
           best = names(best), prior_mean = colSums(R$prior * R$V),
           cheap = sol_cheap, costly = sol_costly)
# the same state with uniform P^0 (plain logit) at the costly information cost, for contrast
ri$prob_costly_uniform_p0 <- ri_logit(R$V[R$focal_state, ], rep(1 / 3, 3), R$info_cost_costly)

## ---- (4) reference dependence and loss aversion ----------------------------------------------------------
Q <- params$ref
share_keep <- function(p) {                            # share with V - p + nu(-p - (-p_ref)) >= 0, V ~ U[v_lo, v_hi]
  cutoff <- p - ref_value(-p, ref = -Q$p_ref, loss_weight = Q$loss_weight)
  min(1, max(0, (Q$v_hi - cutoff) / (Q$v_hi - Q$v_lo)))
}
s0 <- share_keep(Q$p_ref); s_up <- share_keep(Q$p_ref + Q$dp); s_dn <- share_keep(Q$p_ref - Q$dp)
ref <- list(share_base = s0, share_rise = s_up, share_cut = s_dn,
            response_price_rise = 100 * (s0 - s_up), response_price_cut = 100 * (s_dn - s0))
ref$ratio <- ref$response_price_rise / ref$response_price_cut
# without loss aversion (lambda_loss = 1) the two responses are equal
ref$response_no_loss_aversion <- 100 * (Q$dp * 2 / (Q$v_hi - Q$v_lo))

res_w4 <- list(params = params, pb = pb, attn = attn, ri = ri, ref = ref)
saveRDS(res_w4, "res_w4.rds")
cat(sprintf("W4: periods exp/naive/soph = %d/%d/%d, naive loss %.2f USD; m = %.2f, responses %.4f vs %.4f h per USD;\n",
            t_exp, t_nv, t_soph, pb$loss_naive, attn$theta, resp_posted, resp_hidden))
cat(sprintf("    P(premium | heavy) cheap %.4f, costly %.4f; keep-share responses rise %.4f pp, cut %.4f pp\n",
            ri$prob_best_cheap_info, ri$prob_best_costly_info, ref$response_price_rise, ref$response_price_cut))
cat("Saved res_w4.rds\n")
