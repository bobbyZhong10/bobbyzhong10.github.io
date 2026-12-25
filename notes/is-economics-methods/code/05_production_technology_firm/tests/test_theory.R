# tests/test_theory.R -- chapter 5: the conclusions of 01_theory.R's three result files.
# The first block asserts the main conclusions; the later blocks add sizes, side conditions and the thresholds.

f0 <- readRDS("res_f0.rds"); tk <- readRDS("res_task.rds"); kh <- readRDS("res_hierarchy.rds"); hu <- f0$holdup
stopifnot(all(hu$surplus[c("none", "B", "S")] < hu$surplus[["first_best"]]))               # underinvestment under every ownership structure
stopifnot(hu$e_B[["B"]] > hu$e_B[["none"]], hu$e_B[["none"]] > hu$e_B[["S"]], hu$e_S[["S"]] > hu$e_S[["none"]])
stopifnot(hu$best_owner_B_important == "B", hu$best_owner_S_important == "S")              # the party whose investment matters more owns the assets
stopifnot(f0$relational$delta_min_integrated != f0$relational$delta_min_market)            # integration changes the temptation to renege
stopifnot(f0$delegation$delegate_small_bias == 1, f0$delegation$delegate_large_bias == 0)
stopifnot(f0$training$firm_share_competitive == 0, f0$training$firm_share_compressed > 0)  # general training: the firm pays nothing in a competitive market and a part under wage compression
stopifnot(f0$gpt$invest_decentralized < f0$gpt$invest_joint)
stopifnot(f0$make_or_buy$k_star_low_coord > f0$make_or_buy$k_star_base)                    # lower coordination costs move the threshold to the right: more transactions go through the market
stopifnot(all(diff(tk$table$labor_share) < 0))                                             # the labour share falls monotonically as the automation threshold rises
stopifnot(tk$so_so$dY > 0, tk$so_so$dw < 0, tk$brilliant$dw > 0, tk$so_so$dshare < 0, tk$brilliant$dshare < 0)
stopifnot(kh$half_c$z_worker > kh$base$z_worker, kh$half_h$z_worker < kh$base$z_worker)    # the two costs have opposite effects on the range of problems workers solve themselves
stopifnot(kh$half_c$span > kh$base$span, kh$base$z_worker > 0, is.finite(kh$base$span))

## ==== sizes and side conditions ====================================
## direction and size of the relational-contract comparison.
## Model: Baker, Gibbons and Murphy (2002), Proposition p.56 and their first result (p.59): with widely varying
## supply prices (dP large relative to dQ) integration removes the alternative-use value from the reneging
## temptation, so the integrated cutoff is LOWER. Threshold: at least 0.05 apart (visible at two decimals).
stopifnot(f0$relational$delta_min_market - f0$relational$delta_min_integrated >= 0.05)
stopifnot(f0$relational$T_int < f0$relational$T_mkt, f0$relational$gain > 0)
## hold-up: the third ownership case of Grossman and Hart (1986, p.708): both investments important -> non-integration
stopifnot(hu$best_owner_base == "none")
## task model: every row of F4 and both scenarios are technology-constrained (I* = I) and satisfy Assumption 3
stopifnot(identical(names(tk$table), c("I", "labor_share", "wage", "output")), all(diff(tk$table$I) > 0))
stopifnot(all(tk$checks$constrained == 1), all(tk$checks$assumption3 == 1), all(tk$scenarios$constrained == 1), all(tk$scenarios$assumption3 == 1))
stopifnot(tk$so_so$dY > 0, tk$brilliant$dY > 0, abs(tk$so_so$dshare - tk$brilliant$dshare) < 1e-12)
## multitask example: interior efforts in every case
stopifnot(all(f0$multitask$effort_low > 0), all(f0$multitask$effort_high > 0), all(f0$multitask$effort_sep > 0))
## delegation flags agree with Dessein's cutoff
stopifnot(f0$delegation$b_small < f0$delegation$b_del, f0$delegation$b_large > f0$delegation$b_del)
## knowledge hierarchy: cheaper communication also widens the span (Garicano 2000, Proposition 5(2)); optimiser converged
stopifnot(kh$half_h$span > kh$base$span, kh$base$convergence == 0, kh$half_c$convergence == 0, kh$half_h$convergence == 0)

## ==== each registered threshold does what its name says ====================
source("firm_fns.R")
th <- f0$thresholds; tt <- tk$thresholds; Tk <- tk$params
te <- function(I, a) task_eq(I, Tk$N, Tk$K, Tk$L, A_K = a, g = Tk$g)
dw_step <- function(a) te(Tk$I1, a)$w - te(Tk$I0, a)$w
eps <- 1e-3
stopifnot(dw_step(tt$A_K_dw_zero_step * (1 - eps)) < 0, dw_step(tt$A_K_dw_zero_step * (1 + eps)) > 0)                 # (a)
stopifnot(te(Tk$I0, tt$A_K_dlnw_zero_I0 * (1 - eps))$dlnw_dI < 0, te(Tk$I0, tt$A_K_dlnw_zero_I0 * (1 + eps))$dlnw_dI > 0)  # (b)
stopifnot(tt$A_K_dlnw_zero_I0 < tt$A_K_dw_zero_step)                                                               # marginal != step
stopifnot(te(Tk$I1, tt$A_K_min_constrained_I1 * (1 - eps))$constrained == 0, te(Tk$I1, tt$A_K_min_constrained_I1 * (1 + eps))$constrained == 1)  # (c)
stopifnot(te(Tk$I0, tt$A_K_max_assumption3_I0 * (1 - eps))$assumption3 == 1, te(Tk$I0, tt$A_K_max_assumption3_I0 * (1 + eps))$assumption3 == 0)
rowok <- function(a) all(vapply(Tk$I_grid, function(I) { e <- te(I, a); e$constrained == 1 && e$assumption3 == 1 }, TRUE))
stopifnot(rowok(tt$A_K_table_lo * (1 + eps)), rowok(tt$A_K_table_hi * (1 - eps)), !rowok(tt$A_K_table_lo * (1 - eps)), !rowok(tt$A_K_table_hi * (1 + eps)))  # (d)
stopifnot(Tk$A_K > tt$A_K_table_lo, Tk$A_K < tt$A_K_table_hi, Tk$A_K_so_so > tt$A_K_min_constrained_I1, Tk$A_K_brilliant < tt$A_K_max_assumption3_I0)
Rl <- f0$params$relational
gapr <- function(d) { r <- relational_bgm(max(Rl$QL, Rl$PL + d + 1), Rl$dQ, Rl$PL, d, Rl$kappa, Rl$bonus); r$delta_min_market - r$delta_min_integrated }
stopifnot(gapr(th$relational_dP_min_gap05 * (1 - eps)) < 0.05, gapr(th$relational_dP_min_gap05 * (1 + eps)) > 0.05, th$relational_dP_gt_dQ == 1)  # (e)
stopifnot(gapr(Rl$dQ * (1 - eps)) < 0, gapr(Rl$dQ * (1 + eps)) > 0)                                                # direction flips at dP = dQ
Mp <- f0$params$multitask
e2 <- function(s2) multitask_effort(multitask_rates(Mp$b, Mp$C, diag(c(Mp$Sigma11, s2)), Mp$A), Mp$C)[2]
stopifnot(e2(th$multitask_Sigma22_e2_zero * (1 - eps)) > 0, e2(th$multitask_Sigma22_e2_zero * (1 + eps)) < 0, Mp$Sigma22_hi < th$multitask_Sigma22_e2_zero)  # (f)
wI <- function(I) te(I, Tk$A_K)$w
stopifnot(wI(tt$I_wage_peak) > wI(tt$I_wage_peak - eps), wI(tt$I_wage_peak) > wI(tt$I_wage_peak + eps),
          abs(tt$w_at_peak - wI(tt$I_wage_peak)) < 1e-12, tt$w_at_peak >= max(tk$table$wage))                       # (g)
