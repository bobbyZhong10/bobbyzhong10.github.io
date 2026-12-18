# ------------------------------------------------------------------
# 01_theory.R -- chapter 5, deterministic computation blocks F0, F4, F5 of the Heron case.
#
# Usage (from the chapter code directory):  Rscript 01_theory.R
# Writes res_f0.rds (hand block F0), res_task.rds (block F4, task model) and res_hierarchy.rds (block F5,
# knowledge hierarchy). No random numbers: every number is a closed form, a root (uniroot) or a numerical
# optimum (optim), so two runs give byte-identical files. Functions and their sources: firm_fns.R (header).
#
# Scenario (design 5.1 and section 10; names_additions.md): Heron is a panel of 1,500 mid-sized firms that
# invest in IT. Block F0 works through one representative Heron firm. Amounts are in thousand USD unless a
# field name or comment says otherwise. Every parameter below is the executor's choice (design section 10),
# illustrative and internally consistent; none is a published estimate.
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("firm_fns.R")

P <- list(
  # 3.1 factor shares: capital weight a_K = 0.3; capital per worker doubles from 1 to 2 (capital in units of
  # 100 thousand USD per worker); sigma below and above 1
  shares = list(a_K = 0.3, kl_lo = 1, kl_hi = 2, sigma_lo = 0.5, sigma_hi = 1.5),
  # 3.2 two-period growth accounting for the Heron sector (log changes per year): true TFP growth 0.010,
  # markup multiplier 1.2, ordinary capital K, labour L, IT capital (fast growth, small share), and
  # organisation capital with elasticity 0.05 and growth 0.06 that is unmeasured and paid nothing. Reading that
  # holds in the code: the measured revenue shares sum to 1/1.2 = 0.833, so the measured inputs' elasticities
  # M s_j sum to 1; with organisation capital's 0.05 the full technology has returns 1.05 in all inputs, i.e.
  # the measured inputs alone have returns (1) below those of the full technology (1.05). The 0.05 is an
  # unmeasured, unpaid input, not part of the revenue shares.
  growth = list(dlnOmega = 0.010, M = 1.2, s = c(K = 0.200, L = 0.600, IT = 1 / 1.2 - 0.800),
                dx = c(K = 0.03, L = 0.01, IT = 0.20), e_org = 0.05, g_org = 0.06),
  # 3.3 task model (Acemoglu and Restrepo 2018, static, sigma = 1): a Heron back-office unit with 100 workers
  # and 100 machine units; gamma(i) = exp(5 i); machine productivity A_K; output in thousand USD per year
  task = list(N = 1, K = 100, L = 100, g = 5, A_K = 40, A_K_so_so = 14, A_K_brilliant = 70,
              I0 = 0.40, I1 = 0.45, I_grid = seq(0.30, 0.60, by = 0.05)),
  # 4.1 hold-up: Heron (buyer B) redesigns its processes (e_B), its software vendor (seller S) customises
  # its code (e_S); inside marginal values x (thousand USD per unit of investment), cost e^2/2; outside
  # options keep the share mu of an agent's marginal value: owns no asset 0.2, its own asset 0.5, both 0.8
  holdup = list(x_base = c(B = 30, S = 30), x_B_imp = c(B = 40, S = 20), x_S_imp = c(B = 20, S = 40),
                mu = c(none = 0.2, own = 0.5, both = 0.8)),
  # 4.2 relational contract (Baker, Gibbons and Murphy 2002), per month: value of a custom module to Heron
  # Q in {1,200, 1,400}, its value in alternative use P in {100, 1,100} (widely varying), upstream action
  # costs a^2 / (2 kappa) with Pr(Q high) = a, bonus 200 for high Q (the first-best bonus, = dQ)
  relational = list(QL = 1200, dQ = 200, PL = 100, dP = 1000, kappa = 1 / 250, bonus = 200),
  # 4.3 multitask: an IT project lead; task 1 delivered features (well measured), task 2 maintainability
  # (noise variance 0.2 or 1.0); marginal value 1 thousand USD per unit of effort on each task; effort costs
  # substitutes (C12 = 0.3); CARA coefficient A = 2 per thousand USD
  multitask = list(b = c(1, 1), C = matrix(c(1, 0.3, 0.3, 1), 2), Sigma11 = 0.2, Sigma22_lo = 0.2,
                   Sigma22_hi = 1.0, A = 2),
  # 4.3 delegation (Dessein 2002): the regional IT budget's ideal size omega ~ uniform on [0, 1] million USD;
  # the regional manager's bias b = 0.10 or 0.35 million USD
  delegation = list(b_small = 0.10, b_large = 0.35),
  # 4.4 knowledge hierarchy (Garicano 2000): problem difficulty exponential with rate 1; learning cost c per unit
  # of knowledge and helping time h per problem passed up (as a share of a worker's day); output per capita in
  # thousand USD per worker-day (a solved problem is worth 1)
  hierarchy = list(c = 0.10, h = 0.20, rate = 1),
  # 4.5 training (Acemoglu and Pischke 1999, full competition): y(q) = 12 q (thousand USD per week of
  # training), cost c(q) = q^2 (c2 = 2), separation probability 0.2, worker bargaining power 0.5; outside wage
  # v(q) = phi y(q) with phi = 1 (competitive) or 0.7 (compressed)
  training = list(y1 = 12, c2 = 2, p_sep = 0.2, beta = 0.5, phi_comp = 1, phi_compressed = 0.7),
  # 3.4 GPT card (Bresnahan and Trajtenberg 1995): a = 1, complementarity kappa = 0.5, each sector keeps 0.4
  gpt = list(a = 1, kappa = 0.5, theta_G = 0.4, theta_A = 0.4),
  # 4.1 make-or-buy card (Williamson 1979; Malone, Yates and Benjamin 1987): governance cost per
  # transaction-year, market 20 + 200 k, hierarchy 80 + 40 k, k in [0, 1]; IT cuts market coordination cost to 0.7
  make_or_buy = list(m0 = 20, m1 = 200, h0 = 80, h1 = 40, coord_low = 0.7),
  # 4.5 spillover card (Tambe and Hitt 2014): value added 50 million USD; elasticity 0.03 with respect to the IT
  # stock of the firms its IT staff came from; that stock rises from 20 to 30 million USD
  spillover = list(y0_musd = 50, e_ext = 0.03, ext0_musd = 20, ext1_musd = 30)
)

## ---- F0 -----------------------------------------------------------------------------------------
S <- P$shares
shares <- list(
  cd = ces_share(S$kl_lo, 1, S$a_K, 1), cd_hi = ces_share(S$kl_hi, 1, S$a_K, 1),
  ces_lo_sigma_kl_lo = ces_share(S$kl_lo, 1, S$a_K, S$sigma_lo), ces_lo_sigma_kl_hi = ces_share(S$kl_hi, 1, S$a_K, S$sigma_lo),
  ces_hi_sigma_kl_lo = ces_share(S$kl_lo, 1, S$a_K, S$sigma_hi), ces_hi_sigma_kl_hi = ces_share(S$kl_hi, 1, S$a_K, S$sigma_hi))

G <- P$growth
contrib <- G$s * G$dx                                       # revenue share x growth
dy <- G$dlnOmega + G$M * sum(contrib) + G$e_org * G$g_org   # true output growth (elasticities = M s)
resid <- solow_residual(dy, G$dx, G$s)
growth <- c(list(dy = dy, residual = resid, dlnOmega = G$dlnOmega, markup_bias = (G$M - 1) * sum(contrib),
                 omitted_bias = G$e_org * G$g_org, sum_contrib = sum(contrib), sum_shares = sum(G$s)),
            setNames(as.list(contrib), paste0("contrib_", names(contrib))))
stopifnot(abs(growth$residual - (growth$dlnOmega + growth$markup_bias + growth$omitted_bias)) < 1e-15)

Tk <- P$task
t0 <- task_eq(Tk$I0, Tk$N, Tk$K, Tk$L, A_K = Tk$A_K, g = Tk$g)
t1 <- task_eq(Tk$I1, Tk$N, Tk$K, Tk$L, A_K = Tk$A_K, g = Tk$g)
task <- list(I0 = Tk$I0, I1 = Tk$I1, share0 = t0$labor_share, share1 = t1$labor_share, Y0 = t0$Y, Y1 = t1$Y,
             w0 = t0$w, w1 = t1$w, R0 = t0$R, gap0 = t0$gap, dlnw_dI0 = t0$dlnw_dI, displacement0 = 1 / t0$labor_share,
             I_tilde = t0$I_tilde)

H <- P$holdup
hb <- holdup_ownership(H$x_base[["B"]], H$x_base[["S"]], H$mu)
hB <- holdup_ownership(H$x_B_imp[["B"]], H$x_B_imp[["S"]], H$mu)
hS <- holdup_ownership(H$x_S_imp[["B"]], H$x_S_imp[["S"]], H$mu)
holdup <- list(e_B = hb$e_B, e_S = hb$e_S, surplus = hb$surplus, best_owner_base = hb$best_owner,
               best_owner_B_important = hB$best_owner, best_owner_S_important = hS$best_owner,
               B_important = hB[c("e_B", "e_S", "surplus")], S_important = hS[c("e_B", "e_S", "surplus")],
               ratio_threshold = holdup_ratio_threshold(H$mu))

Rl <- P$relational
relational <- relational_bgm(Rl$QL, Rl$dQ, Rl$PL, Rl$dP, Rl$kappa, Rl$bonus)

Mt <- P$multitask
mt_lo <- multitask_rates(Mt$b, Mt$C, diag(c(Mt$Sigma11, Mt$Sigma22_lo)), Mt$A)
mt_hi <- multitask_rates(Mt$b, Mt$C, diag(c(Mt$Sigma11, Mt$Sigma22_hi)), Mt$A)
mt_sep_lo <- multitask_rates(Mt$b, diag(2), diag(c(Mt$Sigma11, Mt$Sigma22_lo)), Mt$A)
mt_sep_hi <- multitask_rates(Mt$b, diag(2), diag(c(Mt$Sigma11, Mt$Sigma22_hi)), Mt$A)
multitask <- list(rates_low = mt_lo, rates_high = mt_hi, rates_sep_low = mt_sep_lo, rates_sep_high = mt_sep_hi,
                  effort_low = multitask_effort(mt_lo, Mt$C), effort_high = multitask_effort(mt_hi, Mt$C),
                  effort_sep = multitask_effort(mt_sep_hi, diag(2)),
                  single_task = 1 / (1 + Mt$A * Mt$C[1, 1] * Mt$Sigma11))      # chapter 3 Theorem 5 benchmark

Dl <- P$delegation
d_s <- delegation_choice(Dl$b_small); d_l <- delegation_choice(Dl$b_large)
delegation <- list(b_small = Dl$b_small, b_large = Dl$b_large, b_del = d_s$b_del,
                   delegate_small_bias = d_s$delegate, delegate_large_bias = d_l$delegate,
                   N_small = d_s$N, N_large = d_l$N, loss_control_small = d_s$loss_control,
                   loss_delegate_small = d_s$loss_delegate, loss_control_large = d_l$loss_control,
                   loss_delegate_large = d_l$loss_delegate, b_informative = 0.25)   # CS: N >= 2 iff b < 1/4

Hh <- P$hierarchy
kh_base <- kh_optimum(Hh$c, Hh$h, Hh$rate)
span <- list(z_worker = kh_base$z_worker, share_passed_up = exp(-Hh$rate * kh_base$z_worker), h = Hh$h,
             span = 1 / (Hh$h * exp(-Hh$rate * kh_base$z_worker)))

Tr <- P$training
tr_c <- training_fc(Tr$y1, Tr$phi_comp, Tr$c2, Tr$p_sep, Tr$beta)
tr_x <- training_fc(Tr$y1, Tr$phi_compressed, Tr$c2, Tr$p_sep, Tr$beta)
training <- list(firm_share_competitive = tr_c$firm_share, firm_share_compressed = tr_x$firm_share,
                 q_competitive = tr_c$q, q_compressed = tr_x$q, cost_competitive = tr_c$cost, cost_compressed = tr_x$cost,
                 firm_pays_compressed = tr_x$firm_pays, worker_pays_compressed = tr_x$worker_pays,
                 worker_pays_competitive = tr_c$worker_pays)

Gp <- P$gpt
gp <- gpt_invest(Gp$a, Gp$kappa, Gp$theta_G, Gp$theta_A)
gpt <- list(invest_decentralized = gp$q_G_dec, invest_joint = gp$q_G_joint, V_dec = gp$V_dec, V_joint = gp$V_joint)

Mb <- P$make_or_buy
make_or_buy <- list(k_star_base = make_or_buy_kstar(Mb$m0, Mb$m1, Mb$h0, Mb$h1, 1),
                    k_star_low_coord = make_or_buy_kstar(Mb$m0, Mb$m1, Mb$h0, Mb$h1, Mb$coord_low))

Sp <- P$spillover
sg <- spillover_gain(Sp$y0_musd, Sp$e_ext, Sp$ext0_musd, Sp$ext1_musd)
spillover <- list(dlny = sg$dlny, gain_musd = sg$gain, e_ext = Sp$e_ext)

res_f0 <- list(params = P[c("shares", "growth", "holdup", "relational", "multitask", "delegation", "training",
                            "gpt", "make_or_buy", "spillover")],
               shares = shares, growth = growth, task = task, holdup = holdup, relational = relational,
               multitask = multitask, delegation = delegation, span = span, training = training, gpt = gpt,
               make_or_buy = make_or_buy, spillover = spillover)
## range thresholds for F0 (fix round 1): roots, not typed values
gap_rel <- function(dP) { r <- relational_bgm(max(Rl$QL, Rl$PL + dP + 1), Rl$dQ, Rl$PL, dP, Rl$kappa, Rl$bonus)
  r$delta_min_market - r$delta_min_integrated }        # independent of Q_L (only Q_L > P_H is required)
e2_of <- function(s2) multitask_effort(multitask_rates(Mt$b, Mt$C, diag(c(Mt$Sigma11, s2)), Mt$A), Mt$C)[2]
res_f0$thresholds <- list(
  # (e) smallest Delta P with market - integrated cutoff >= 0.05 (C15 threshold), and the simple direction condition
  relational_dP_min_gap05 = stats::uniroot(function(d) gap_rel(d) - 0.05, c(Rl$dQ, Rl$dP), tol = 1e-12)$root,
  relational_dP_gt_dQ = as.integer(Rl$dP > Rl$dQ),
  # (f) noise variance of task 2 above which task 2's effort turns negative (cost (1/2) e'Ce, no e_bar)
  multitask_Sigma22_e2_zero = stats::uniroot(e2_of, c(Mt$Sigma22_hi, 100), tol = 1e-13)$root)
saveRDS(res_f0, "res_f0.rds")

## ---- F4: task model table and so-so versus brilliant automation ----------------------------------
rows <- lapply(Tk$I_grid, function(I) task_eq(I, Tk$N, Tk$K, Tk$L, A_K = Tk$A_K, g = Tk$g))
tab <- data.frame(I = Tk$I_grid, labor_share = vapply(rows, `[[`, 0, "labor_share"),
                  wage = vapply(rows, `[[`, 0, "w"), output = vapply(rows, `[[`, 0, "Y"))
checks <- data.frame(I = Tk$I_grid, constrained = vapply(rows, `[[`, 0L, "constrained"),
                     assumption3 = vapply(rows, `[[`, 0L, "assumption3"), gap = vapply(rows, `[[`, 0, "gap"),
                     dlnw_dI = vapply(rows, `[[`, 0, "dlnw_dI"))
shift <- function(A_K) {
  e0 <- task_eq(Tk$I0, Tk$N, Tk$K, Tk$L, A_K = A_K, g = Tk$g); e1 <- task_eq(Tk$I1, Tk$N, Tk$K, Tk$L, A_K = A_K, g = Tk$g)
  list(dY = e1$Y - e0$Y, dw = e1$w - e0$w, dshare = e1$labor_share - e0$labor_share,
       Y0 = e0$Y, w0 = e0$w, gap0 = e0$gap, gap1 = e1$gap, A_K = A_K,
       chk = c(constrained = e0$constrained * e1$constrained, assumption3 = e0$assumption3 * e1$assumption3))
}
# A_K = 14 (so-so) and 70 (brilliant) sit on either side of the threshold A_K = 35.26 at which the wage change
# for THIS DISCRETE STEP (I 0.40 -> 0.45) is zero (f4_thr_A_K_dw_zero_step). That threshold belongs to the step;
# it is not the paper's marginal condition (Acemoglu and Restrepo 2018, Proposition 3: d ln w / dI = 0 at a given
# I), which at I = 0.40 is A_K = 26.08 (f4_thr_A_K_dlnw_zero_I0p40).
so_so <- shift(Tk$A_K_so_so); brilliant <- shift(Tk$A_K_brilliant)
scen <- data.frame(case = c("so_so", "brilliant"), constrained = c(so_so$chk[["constrained"]], brilliant$chk[["constrained"]]),
                   assumption3 = c(so_so$chk[["assumption3"]], brilliant$chk[["assumption3"]]))
so_so$chk <- NULL; brilliant$chk <- NULL
## range thresholds (fix round 1): every value is a root found by uniroot, none is typed in
te <- function(I, A_K) task_eq(I, Tk$N, Tk$K, Tk$L, A_K = A_K, g = Tk$g)
root <- function(f, lo, hi) stats::uniroot(f, c(lo, hi), tol = 1e-13)$root
a3_margin <- function(I, A_K) { e <- te(I, A_K); log(e$R / A_K) - log(e$w / task_gamma(Tk$N, Tk$g)) }   # > 0: Assumption 3 holds
thresholds <- list(
  # (a) wage change for the step I0 -> I1 is zero (threshold FOR THIS STEP only)
  A_K_dw_zero_step = root(function(a) te(Tk$I1, a)$w - te(Tk$I0, a)$w, Tk$A_K_so_so, Tk$A_K_brilliant),
  # (b) marginal condition d ln w / dI = 0 at I = I0 (Proposition 3 with sigma = 1, fixed L)
  A_K_dlnw_zero_I0 = root(function(a) te(Tk$I0, a)$dlnw_dI, 1, 1000),
  # (c) lower bound: automation binds at I1 (cost-saving gap at I1 is zero); upper bound: Assumption 3 at I0
  A_K_min_constrained_I1 = root(function(a) task_gap(Tk$I1, Tk$N, Tk$K, Tk$L, a, Tk$g), 1, 1000),
  A_K_max_assumption3_I0 = root(function(a) a3_margin(Tk$I0, a), Tk$A_K, 1000),
  # (d) range of A_K over which every F4 row is constrained and satisfies Assumption 3
  A_K_table_lo = max(vapply(Tk$I_grid, function(I) root(function(a) task_gap(I, Tk$N, Tk$K, Tk$L, a, Tk$g), 0.01, 1e4), 0)),
  A_K_table_hi = min(vapply(Tk$I_grid, function(I) root(function(a) a3_margin(I, a), 1, 1e4), 0)),
  # (g) continuous peak of the wage in the F4 setting (d ln w / dI = 0 at the base A_K)
  I_wage_peak = root(function(I) te(I, Tk$A_K)$dlnw_dI, min(Tk$I_grid), max(Tk$I_grid)))
thresholds$w_at_peak <- te(thresholds$I_wage_peak, Tk$A_K)$w
res_task <- list(params = Tk, table = tab, checks = checks, so_so = so_so, brilliant = brilliant, scenarios = scen,
                 thresholds = thresholds)
saveRDS(res_task, "res_task.rds")

## ---- F5: knowledge hierarchy, each cost halved ----------------------------------------------------
pick <- function(o) list(z_worker = o$z_worker, span = o$span, z_solver = o$z_solver, net_output = o$net_output,
                         F_worker = o$F_worker, convergence = o$convergence)
res_hierarchy <- list(params = Hh,
                      base = pick(kh_base),
                      half_c = pick(kh_optimum(Hh$c / 2, Hh$h, Hh$rate)),
                      half_h = pick(kh_optimum(Hh$c, Hh$h / 2, Hh$rate)))
saveRDS(res_hierarchy, "res_hierarchy.rds")

cat("01_theory.R: wrote res_f0.rds, res_task.rds, res_hierarchy.rds\n")
