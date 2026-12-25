# ------------------------------------------------------------------
# numbers_def.R -- collect_numbers(dir = "."): every quotable number of chapter 6 as a flat
# named list of finite numeric scalars (08_summary.R passes it to chapter_kit.R's write_numbers_json).
#
# Reads in `dir` res_n0.rds (01_theory.R), res_n3.rds (05_cascades_reviews.R) and res_n4.rds
# (06_contribution_contests.R), then the Linnet data (02_dgp.R), res_n1.rds (03_network_games.R) and res_n2.rds
# (04_diffusion.R).
#
# Name scheme: <prefix>_<object>_<field>. Prefixes: n0 (hand block N0), n3 (block N3), n4 (block N4); dgp, n1, n2 (the
# Linnet data, blocks N1 and N2) are described where they start.
# Conventions:
#   nodes        _i1 ... _i5 are the five users of block N0 (user 1 is the most-tied user, user 2 the key player)
#   p            decimal point in a parameter value inside a key: p070 is precision 0.70, Q35 is quality 3.5
#   n            _n2, _n10 ... the number of players, members or entrants
#   indices      key_player, max_degree, n_local_max ... are integers stored as numbers
#   _mcse        Monte Carlo standard error (block N3); no conventional standard error is registered here
#   amounts      USD unless the comment says otherwise; contributions in hours per week; ratings in stars
# A non-finite value or a duplicate key is an error (put() stops).
# ------------------------------------------------------------------
collect_numbers <- function(dir = ".") {
  rd <- function(f) {
    p <- file.path(dir, f)
    if (!file.exists(p)) stop(f, " is missing: run the script that writes it first")
    readRDS(p)
  }
  n0 <- rd("res_n0.rds"); n3 <- rd("res_n3.rds"); n4 <- rd("res_n4.rds")

  nums <- list()
  put <- function(name, value) {
    if (name %in% names(nums)) stop("collect_numbers: duplicate key ", name)
    value <- as.numeric(value)
    if (length(value) != 1L) stop("collect_numbers: ", name, " is not a scalar")
    if (!is.finite(value)) stop("collect_numbers: ", name, " is not finite (", value, ")")
    nums[[name]] <<- value
    invisible(NULL)
  }
  pid <- function(x, d = 2) gsub("\\.", "", formatC(x, format = "f", digits = d))
  P <- n0$params

  ## ---- n0: 3.1-3.2 network, centrality, equilibrium, key player (Theorem 1; model card 3.1) -----------------
  nw <- n0$network
  put("n0_net_a", P$network$a); put("n0_net_cost", P$network$cost); put("n0_net_comp", P$network$comp)
  put("n0_net_decay", nw$decay); put("n0_net_rho", nw$rho); put("n0_net_decay_rho", nw$decay * nw$rho)
  put("n0_net_strong_tie_weight", max(P$network$G))
  for (i in seq_along(nw$degree)) {
    s <- paste0("_i", i)
    put(paste0("n0_net_degree", s), nw$degree[i]); put(paste0("n0_net_strength", s), nw$strength[i])
    put(paste0("n0_net_eigen", s), nw$eigen[i]); put(paste0("n0_net_bonacich", s), nw$bonacich[i])
    put(paste0("n0_net_x", s), nw$x[i]); put(paste0("n0_net_intercentrality", s), nw$intercentrality[i])
    put(paste0("n0_net_drop", s), nw$drop[i])
  }
  put("n0_net_total", nw$total)
  put("n0_net_key_player", nw$key_player); put("n0_net_max_degree", nw$max_degree)
  put("n0_net_bonacich_top", nw$bonacich_top); put("n0_net_eigen_top", nw$eigen_top)
  put("n0_net_drop_key", nw$drop[nw$key_player]); put("n0_net_drop_maxdeg", nw$drop[nw$max_degree])
  put("n0_net_drop_key_pct", 100 * nw$drop[nw$key_player] / nw$total)
  put("n0_net_drop_maxdeg_pct", 100 * nw$drop[nw$max_degree] / nw$total)

  ## ---- n0: 3.4 cascades (Theorem 4) -------------------------------------------------------------------------
  cs <- n0$cascade
  put("n0_casc_prec", P$cascade$prec)
  for (k in names(cs)) put(paste0("n0_casc_", k), cs[[k]])

  ## ---- n0: 3.3 Bass (Theorem 2) -------------------------------------------------------------------------------
  put("n0_bass_p_inn", P$bass$p_inn); put("n0_bass_q_imi", P$bass$q_imi)
  for (k in c("t_peak", "F_peak", "f_peak", "F_at_10", "F_at_26")) put(paste0("n0_bass_", k), n0$bass[[k]])

  ## ---- n0: 4.3 two-person public good (Theorem 8) ----------------------------------------------------------
  put("n0_pg_a_priv", P$pg$a_priv)
  for (cs_ in c("equal", "unequal", "poor")) {
    e <- n0$pg[[cs_]]; w <- P$pg[[paste0("w_", cs_)]]
    put(paste0("n0_pg_", cs_, "_w1"), w[1]); put(paste0("n0_pg_", cs_, "_w2"), w[2])
    put(paste0("n0_pg_", cs_, "_g1"), e$g[1]); put(paste0("n0_pg_", cs_, "_g2"), e$g[2])
    put(paste0("n0_pg_", cs_, "_G"), e$G)
  }
  put("n0_pg_G_samuelson", n0$pg$G_samuelson); put("n0_pg_nash_over_samuelson", n0$pg$equal$G / n0$pg$G_samuelson)

  ## ---- n0: 4.4 Tullock (Theorem 9) -----------------------------------------------------------------------------
  put("n0_tullock_V", P$tullock$V)
  tl <- n0$tullock
  for (j in seq_len(nrow(tl))) for (k in c("x", "total", "dissipation", "payoff"))
    put(paste0("n0_tullock_", k, "_n", tl$n[j]), tl[[k]][j])

  ## ---- n0: 4.2 commons and Pigou (Theorem 7) ---------------------------------------------------------------
  cm <- n0$commons
  for (k in c("n", "a", "b", "c")) put(paste0("n0_commons_", k), P$commons[[k]])
  for (k in c("x_nash", "X_nash", "X_opt", "tax_pigou", "overuse", "welfare_nash", "welfare_opt", "X_taxed", "x_taxed",
              "marginal_external_cost")) put(paste0("n0_commons_", k), cm[[k]])
  put("n0_commons_welfare_loss_pct", 100 * (1 - cm$welfare_nash / cm$welfare_opt))

  ## ---- n0: 4.1 career concerns (Theorem 5) and reputation (Theorem 6) -----------------------------------------
  for (st in c("set1", "set2")) {
    v <- P$career[[st]]
    for (k in names(v)) put(paste0("n0_career_", st, "_", k), v[[k]])
    put(paste0("n0_career_", st, "_e1"), n0$career[[st]]$e[1]); put(paste0("n0_career_", st, "_signal_weight"), n0$career[[st]]$signal_weight)
  }
  for (t in seq_along(n0$career$profile)) put(paste0("n0_career_profile_e", t), n0$career$profile[t])
  put("n0_career_first_best", n0$career$first_best)
  for (st in c("set1", "set2")) {
    v <- P$reputation[[st]]
    for (k in names(v)) put(paste0("n0_rep_", st, "_", k), v[[k]])
    for (k in c("p_min", "premium", "rent", "temptation", "thm16_cutoff", "interest")) put(paste0("n0_rep_", st, "_", k), n0$reputation[[st]][[k]])
  }

  ## ---- n0: 4.4 tournament (Theorem 10) ----------------------------------------------------------------------
  for (st in c("set1", "set2")) {
    v <- P$tournament[[st]]
    for (k in names(v)) put(paste0("n0_tourn_", st, "_", k), v[[k]])
    put(paste0("n0_tourn_", st, "_e"), n0$tournament[[st]]$e); put(paste0("n0_tourn_", st, "_g0"), n0$tournament[[st]]$g0)
  }
  put("n0_tourn_first_best", n0$tournament$first_best)

  ## ---- n3: cascades (Theorem 4) --------------------------------------------------------------------------------
  ct <- n3$cascade
  put("n3_casc_n_agents", n3$n_agents); put("n3_casc_reps", ct$reps[1])
  for (j in seq_len(nrow(ct))) {
    s <- paste0("_p", pid(ct$prec[j]))
    for (k in c("closed_correct", "closed_wrong", "closed_none", "sim_correct", "sim_wrong", "sim_none", "limit_wrong"))
      put(paste0("n3_casc_", k, s), ct[[k]][j])
    put(paste0("n3_casc_wrong", s, "_mcse"), ct$mcse_wrong[j]); put(paste0("n3_casc_correct", s, "_mcse"), ct$mcse_correct[j])
    put(paste0("n3_casc_none", s, "_mcse"), ct$mcse_none[j])
    put(paste0("n3_casc_wrong_gap", s), ct$sim_wrong[j] - ct$closed_wrong[j])
  }
  put("n3_casc_max_abs_z_wrong", max(abs(ct$sim_wrong - ct$closed_wrong) / ct$mcse_wrong))

  ## ---- n3: reviews (model card 3.5) --------------------------------------------------------------------------
  R3 <- n3$reviews; rv <- R3$table
  put("n3_rev_sigma", R3$sigma); put("n3_rev_cutoff", R3$cutoff); put("n3_rev_k", R3$k); put("n3_rev_h", R3$h)
  put("n3_rev_reps", rv$reps[1]); put("n3_rev_k_nosel", rv$k_nosel[1])
  for (j in seq_len(nrow(rv))) {
    s <- paste0("_Q", pid(rv$Q[j], 1))
    for (k in c("post_prob", "closed_mean", "sim_mean", "bias", "bias_sim", "var_ratio_closed", "var_ratio_sim", "k_sel",
                "k_sel_sim", "buyers_sel", "buyers_per_k_sim", "buyers_per_k_closed", "qhat_mean", "qhat_sd"))
      put(paste0("n3_rev_", k, s), rv[[k]][j])
    put(paste0("n3_rev_mean", s, "_mcse"), rv$mcse_mean[j])
    put(paste0("n3_rev_inflate", s), rv$k_sel[j] / rv$k_nosel[j])
  }
  put("n3_rev_gap_true", max(rv$Q) - min(rv$Q))
  put("n3_rev_gap_posted", rv$closed_mean[which.max(rv$Q)] - rv$closed_mean[which.min(rv$Q)])

  ## ---- n4: group size and voluntary contribution (Theorem 8, model card 4.3) ----------------------------------
  Pp <- n4$params$pg
  put("n4_pg_w", Pp$w); put("n4_pg_a", Pp$a); put("n4_pg_glow", Pp$glow)
  pt <- n4$pg
  for (j in seq_len(nrow(pt))) for (k in c("g_pure", "G_pure", "g_glow", "G_glow", "G_samuelson", "nash_over_samuelson"))
    put(paste0("n4_pg_", k, "_n", pt$n[j]), pt[[k]][j])
  for (k in names(n4$limits)) put(paste0("n4_pg_limit_", k), n4$limits[[k]])

  ## ---- n4: contests and the number of entrants (model card 4.4) ---------------------------------------------
  C4 <- n4$contest; Pc <- n4$params$contest
  put("n4_contest_V", Pc$V); put("n4_contest_cost", Pc$cost); put("n4_contest_n_max", max(Pc$n))
  put("n4_contest_kappa_bar", C4$kappa_bar); put("n4_contest_kappa_bar_n", C4$kappa_bar_n); put("n4_contest_kappa_soc", C4$kappa_soc)
  for (st in c("high_noise", "low_noise")) {
    S <- C4[[st]]; tb <- S$table; pre <- paste0("n4_contest_", sub("_noise", "", st), "_")
    put(paste0(pre, "s"), S$s); put(paste0(pre, "kappa"), S$kappa)
    for (n in c(1, 2, 3, 5, 7, 10, 20, 50)) {
      put(paste0(pre, "effort_n", n), tb$effort[n]); put(paste0(pre, "best_n", n), tb$best[n])
      put(paste0(pre, "total_n", n), tb$total[n]); put(paste0(pre, "payoff_n", n), tb$payoff[n])
    }
    put(paste0(pre, "best_increasing"), as.numeric(all(diff(tb$best) > 0)))
  }
  lo <- C4$low_noise
  put("n4_contest_low_n_local_max", lo$n_local_max); put("n4_contest_low_n_local_min", lo$n_local_min)
  put("n4_contest_low_n_recover", lo$n_recover)
  put("n4_contest_low_best_local_max", lo$table$best[lo$n_local_max]); put("n4_contest_low_best_local_min", lo$table$best[lo$n_local_min])

  ## ==== prefixes dgp_, n1_, n2_ ===========================================================================

  ## The Linnet data and blocks N1, N2. Prefixes dgp (02_dgp.R, truth.rds, the panels), n1
  ## (03_network_games.R, res_n1.rds), n2 (04_diffusion.R, res_n2.rds). Conventions for these keys:
  ##   _mean, _sd, _mcse  replication mean, standard deviation, Monte Carlo standard error sd / sqrt(reps)
  ##   _range_lo/_hi      simulation range: 2.5% and 97.5% quantiles over the replications (_reps)
  ##   _pctile            share of replications at or below the registered single-draw estimate
  ##   _se_conv           conventional OLS standard error (homoskedastic formula) of a registered estimate: kept for
  ##                      reference only; the text quotes _sd and _range_* as precision, never a _conv key
  ##   _share             a fraction (0.25 = 25%); _pct is 100 x a fraction
  ##   settings (n2_cont_) lattice5 / lattice2 = unrewired ring with 5 / 2 neighbours a side; linnet = Linnet's graph;
  ##                      sw_pNNN = fresh small worlds with 5 neighbours a side, each end of a tie rewired with
  ##                      probability NNN/100;
  ##                      nei2_p005 = fresh small worlds with 2 neighbours a side, probability 0.05
  ##   strategies (n2_seed_) random, degree, dispersed; panels (n2d) hom = homophily only, inf = influence 0.05,
  ##                      shuf = traits shuffled across users (no influence)
  ##   _long              the within-week coefficient on the share of followees who are adopted long-range followees
  ##                      (numerator over the rewired ties, denominator all followees); _sd_over_influence divides its
  ##                      replication standard deviation by the influence of the influence panel, 0.05, in both panels
  tr <- rd("truth.rds"); n1 <- rd("res_n1.rds"); n2 <- rd("res_n2.rds")
  ph <- rd("linnet_panel_h.rds"); pmn <- rd("linnet_panel.rds"); gr <- rd("linnet_graph.rds")
  q2 <- function(v) unname(quantile(v, c(0.025, 0.975), type = 7))
  putr <- function(stem, v) { r <- q2(v); put(paste0(stem, "_range_lo"), r[1]); put(paste0(stem, "_range_hi"), r[2]) }
  putmc <- function(stem, v) {
    stopifnot(all(is.finite(v)))
    put(paste0(stem, "_mean"), mean(v)); put(paste0(stem, "_sd"), sd(v)); put(paste0(stem, "_mcse"), sd(v) / sqrt(length(v)))
    putr(stem, v)
  }
  pct <- function(v, x) mean(v <= x)

  ## ---- dgp: Linnet's parameters, truth and panels -------------------------------------------------------------
  for (k in names(tr$seeds)) put(paste0("dgp_seed_", k), tr$seeds[[k]])
  put("dgp_n_users", tr$n_users); put("dgp_nei", tr$nei); put("dgp_p_rewire", tr$p_rewire); put("dgp_weeks", tr$weeks)
  put("dgp_n_ties", nrow(gr$edges)); put("dgp_mean_degree", 2 * nrow(gr$edges) / tr$n_users)
  put("dgp_half_window", tr$half_window); put("dgp_window", 2 * tr$half_window + 1); put("dgp_lambda", tr$lambda)
  put("dgp_corr_lattice_tie_normal", tr$lambda * (1 - 3 / (2 * tr$half_window + 1)))   # model, normal scale, ring distance 1..5
  put("dgp_h0", tr$h0); put("dgp_b_trait", tr$b_trait); put("dgp_influence_h", tr$influence_h); put("dgp_influence_main", tr$influence_main)
  put("dgp_hazard_min", tr$hazard_min); put("dgp_hazard_max", tr$hazard_max)
  put("dgp_hazard_bound_max", tr$h0 + tr$b_trait + tr$influence_main)                    # bound over x in (0, 1), s in [0, 1]
  put("dgp_assortativity", tr$assortativity)
  put("dgp_trait_mean", mean(tr$trait)); put("dgp_trait_sd", sd(tr$trait))
  for (pn in c("h", "main")) {
    p <- if (pn == "h") ph else pmn; w <- if (pn == "h") tr$week_h else tr$week_main
    put(paste0("dgp_", pn, "_adopted_share"), mean(!is.na(w))); put(paste0("dgp_", pn, "_adopters"), sum(!is.na(w)))
    put(paste0("dgp_", pn, "_rows_at_risk"), sum(p$at_risk)); put(paste0("dgp_", pn, "_adopted_share_wk13"), mean(!is.na(w) & w <= 13))
  }
  put("dgp_panel_rows", nrow(ph))
  put("dgp_main_earlier_users", sum(ifelse(is.na(tr$week_main), tr$weeks + 1, tr$week_main) < ifelse(is.na(tr$week_h), tr$weeks + 1, tr$week_h)))
  put("dgp_bass_p_inn", tr$bass$p_inn); put("dgp_bass_q_imi", tr$bass$q_imi); put("dgp_bass_m", tr$bass$m); put("dgp_bass_weeks", tr$bass$weeks)

  ## ---- n1: small world, the game on Linnet, the key player, missing ties ----------------------------------------
  gs <- n1$graphs
  for (j in seq_len(nrow(gs))) for (k in c("L", "C", "C_global", "connected")) put(paste0("n1_", gs$graph[j], "_", k), gs[[k]][j])
  Lg <- setNames(gs$L, gs$graph); Cg <- setNames(gs$C, gs$graph)
  put("n1_L_linnet_over_er", Lg[["linnet"]] / Lg[["er"]]); put("n1_L_linnet_over_lattice", Lg[["linnet"]] / Lg[["lattice"]])
  put("n1_C_linnet_over_er", Cg[["linnet"]] / Cg[["er"]]); put("n1_C_linnet_over_lattice", Cg[["linnet"]] / Cg[["lattice"]])
  dg <- n1$degree
  put("n1_deg_mean", dg$mean); put("n1_deg_sd", dg$sd); put("n1_deg_min", dg$min); put("n1_deg_max", dg$max); put("n1_deg_n_max", dg$n_max)
  gm <- n1$game; ic <- gm$intercentrality
  for (k in c("a", "cost", "comp", "decay", "rho", "total")) put(paste0("n1_game_", k), gm[[k]])
  put("n1_game_decay_rho", gm$decay * gm$rho)
  put("n1_game_x_mean", mean(gm$x)); put("n1_game_x_min", min(gm$x)); put("n1_game_x_max", max(gm$x))
  put("n1_game_x_cv", sd(gm$x) / mean(gm$x))                                   # effort = Bonacich centrality here (a = cost = 1)
  put("n1_key_user", gm$key); put("n1_key_degree", gm$key_degree); put("n1_key_deg_rank", gm$key_deg_rank)
  put("n1_key_drop", gm$key_drop); put("n1_key_drop_exact", gm$key_drop_exact); put("n1_key_drop_pct", 100 * gm$key_drop / gm$total)
  put("n1_key_in_maxdeg", gm$key_in_maxdeg)
  put("n1_maxdeg_n", length(gm$maxdeg))
  for (u in seq_along(gm$maxdeg)) {                      # each user tied at the maximal number of ties, by user number
    put(paste0("n1_maxdeg_user_", u), gm$maxdeg[u]); put(paste0("n1_maxdeg_drop_", u), gm$maxdeg_drop[u])
    put(paste0("n1_maxdeg_drop_pct_", u), 100 * gm$maxdeg_drop[u] / gm$total)
    put(paste0("n1_maxdeg_is_key_", u), as.numeric(gm$maxdeg[u] == gm$key))
  }
  put("n1_key_above_maxdeg_n", sum(gm$key_drop > gm$maxdeg_drop))   # tied users whose drop is strictly below the key player's
  put("n1_maxdeg_drop_mean", mean(gm$maxdeg_drop)); put("n1_maxdeg_drop_min", min(gm$maxdeg_drop)); put("n1_maxdeg_drop_max", max(gm$maxdeg_drop))
  put("n1_maxdeg_drop_mean_pct", 100 * mean(gm$maxdeg_drop) / gm$total)
  put("n1_maxdeg_best_ic_rank", min(gm$maxdeg_ic_rank)); put("n1_maxdeg_worst_ic_rank", max(gm$maxdeg_ic_rank))
  put("n1_n_ic_above_maxdeg_best", gm$n_ic_above_maxdeg_best)
  put("n1_key_over_maxdeg_mean", gm$key_drop / mean(gm$maxdeg_drop)); put("n1_key_minus_maxdeg_mean", gm$key_drop - mean(gm$maxdeg_drop))
  put("n1_drop_min", min(ic)); put("n1_drop_median", median(ic)); put("n1_key_over_median_drop", gm$key_drop / median(ic))
  put("n1_rank_corr_deg_ic", gm$rank_corr_deg_ic)
  dl <- n1$deletion
  put("n1_del_share", dl$share); put("n1_del_reps", dl$reps); put("n1_del_kept", dl$kept); put("n1_del_top_k", dl$k)
  putmc("n1_del_spearman", dl$spearman); put("n1_del_spearman_max", max(dl$spearman)); put("n1_del_spearman_min", min(dl$spearman))
  putmc("n1_del_top_overlap", dl$top_overlap)
  put("n1_del_top1_same_share", mean(dl$top1_same))
  put("n1_del_key_rank_median", median(dl$key_rank)); putr("n1_del_key_rank", dl$key_rank)
  put("n1_bonacich_cv", sd(dl$b_full) / mean(dl$b_full)); put("n1_bonacich_max_over_min", max(dl$b_full) / min(dl$b_full))

  ## ---- n2a: Bass --------------------------------------------------------------------------------------------------
  B <- n2$bass; bv <- B$est[B$valid, , drop = FALSE]
  for (k in c("p_inn", "q_imi", "m", "a", "b", "c")) put(paste0("n2_bass_true_", k), B$true[[k]])
  put("n2_bass_weeks", B$weeks); put("n2_bass_reps", B$reps); put("n2_bass_valid_share", mean(B$valid))
  for (k in c("a", "b", "c")) put(paste0("n2_bass_reg_", k), B$reg$coef[[k]])
  for (k in c("m", "p_inn", "q_imi", "other_root")) put(paste0("n2_bass_reg_", k), B$reg[[k]])
  put("n2_bass_reg_adopters", sum(B$reg_new)); put("n2_bass_reg_peak_week", which.max(B$reg_new)); put("n2_bass_reg_peak_new", max(B$reg_new))
  for (k in c("m", "p_inn", "q_imi", "a", "b", "c")) {
    putmc(paste0("n2_bass_", k), bv[, k])
    put(paste0("n2_bass_", k, "_pctile"), pct(bv[, k], if (k %in% c("a", "b", "c")) B$reg$coef[[k]] else B$reg[[k]]))
  }
  Tb <- B$trunc; tv <- Tb$est[Tb$valid, , drop = FALSE]
  put("n2_bass_trunc_weeks", Tb$weeks); put("n2_bass_trunc_valid_share", mean(Tb$valid))
  for (k in c("m", "p_inn", "q_imi")) { put(paste0("n2_bass_trunc_", k, "_median"), median(tv[, k])); putr(paste0("n2_bass_trunc_", k), tv[, k]) }
  put("n2_bass_trunc_reg_valid", as.numeric(Tb$reg$valid))
  if (Tb$reg$valid) put("n2_bass_trunc_reg_m", Tb$reg$m)
  put("n2_bass_peak_week_discrete", B$peak_week_discrete); put("n2_bass_t_peak_closed", B$t_peak_closed)
  put("n2_bass_mean_path_peak_new", max(B$mean_path)); put("n2_bass_max_gap_F", B$max_gap_F); put("n2_bass_week_max_gap_F", B$week_max_gap_F)
  put("n2_bass_F_euler_wk6", B$F_euler[6]); put("n2_bass_F_closed_wk6", B$F_closed[6])

  ## ---- n2b: simple and complex contagion -------------------------------------------------------------------------
  ct <- n2$contagion$runs
  lab <- c(lattice5 = "lattice5", lattice2 = "lattice2", linnet = "linnet", p0.01 = "sw_p001", p0.05 = "sw_p005",
           p0.2 = "sw_p020", p0.5 = "sw_p050", p1 = "sw_p100", nei2_p0.05 = "nei2_p005")
  for (s in names(lab)) {
    d <- ct[ct$setting == s, ]; st <- paste0("n2_cont_", lab[[s]])
    put(paste0(st, "_reps"), nrow(d)); put(paste0(st, "_nei"), d$nei[1]); put(paste0(st, "_p"), d$p[1])
    put(paste0(st, "_connected_share"), mean(d$connected)); put(paste0(st, "_n_seeds_mean"), mean(d$n_seeds))
    for (cn in c("simple", "complex")) {
      fin <- d[[paste0(cn, "_final")]]; hf <- d[[paste0(cn, "_half")]]
      put(paste0(st, "_", cn, "_final_mean"), mean(fin)); put(paste0(st, "_", cn, "_half_share"), mean(!is.na(hf)))
      if (nrow(d) > 1) putr(paste0(st, "_", cn, "_final"), fin)
      if (any(!is.na(hf))) {
        put(paste0(st, "_", cn, "_half_mean"), mean(hf, na.rm = TRUE))
        if (nrow(d) > 1 && sum(!is.na(hf)) >= 40) putr(paste0(st, "_", cn, "_half"), hf[!is.na(hf)])
      }
    }
    if (nrow(d) > 1) put(paste0(st, "_complex_takeoff_share"), mean(d$complex_final >= 0.5))
  }

  ## ---- n2c: seeding ----------------------------------------------------------------------------------------------
  sd_ <- n2$seeding; cv <- sd_$cover
  put("n2_seed_B", sd_$B); put("n2_seed_beta", sd_$beta); put("n2_seed_weeks", sd_$weeks); put("n2_seed_reps", sd_$reps)
  put("n2_seed_budget_share", sd_$B / tr$n_users)
  for (s in c("random", "degree", "dispersed")) {
    putmc(paste0("n2_seed_", s, "_cover"), cv[[s]])
    put(paste0("n2_seed_", s, "_seed_degree"), sd_$seed_degree[[s]]); put(paste0("n2_seed_", s, "_overlap"), sd_$overlap[[s]])
    put(paste0("n2_seed_", s, "_cover_wk4_mean"), sd_$curves[[s]]$mean[sd_$curves[[s]]$week == 4])
  }
  putmc("n2_seed_deg_minus_rnd", cv$degree - cv$random); put("n2_seed_deg_ge_rnd_share", mean(cv$degree >= cv$random))
  putmc("n2_seed_disp_minus_rnd", cv$dispersed - cv$random); put("n2_seed_disp_ge_rnd_share", mean(cv$dispersed >= cv$random))
  putmc("n2_seed_deg_minus_disp", cv$degree - cv$dispersed)

  ## ---- n2d: homophily and influence --------------------------------------------------------------------------------
  hm <- n2$homophily; mc <- hm$mc; R <- nrow(mc)
  put("n2_hom_reps", R)
  for (pn in c("hom", "inf")) {
    rg <- hm$reg[[if (pn == "hom") "H" else "I"]]; st <- paste0("n2_", pn)
    put(paste0(st, "_naive_b"), rg$naive$b); put(paste0(st, "_naive_se_conv"), rg$naive$se_conv)
    put(paste0(st, "_oracle_b"), rg$oracle$b[["share"]]); put(paste0(st, "_oracle_se_conv"), rg$oracle$se_conv[["share"]])
    put(paste0(st, "_oracle_b_trait"), rg$oracle$b[["trait"]]); put(paste0(st, "_oracle_b_trait_se_conv"), rg$oracle$se_conv[["trait"]])
    put(paste0(st, "_pooled_b"), rg$pooled$b); put(paste0(st, "_rows"), rg$n_rows)
    for (k in c("trait", "influence", "noise", "delta", "oracle_noise")) put(paste0(st, "_decomp_", k), rg$decomp[[k]])
    put(paste0(st, "_decomp_trait_share"), rg$decomp$trait / rg$naive$b)
    for (k in names(rg$rates)) if (is.finite(rg$rates[[k]])) put(paste0(st, "_", k), rg$rates[[k]])
    put(paste0(st, "_rate_ratio"), rg$rates[["rate_s50"]] / rg$rates[["rate_s0"]])
    put(paste0(st, "_adopters_prior_share"), rg$adopters[["share"]]); put(paste0(st, "_adopters_n"), rg$adopters[["n_adopters"]])
  }
  put("n2_hom_pred", hm$pred); put("n2_hom_mean_over_pred", mean(mc$H_naive) / hm$pred)
  # base rates and percentiles of further single draws
  put("n2_hom_rate_all", sum(ph$adopt) / sum(ph$at_risk)); put("n2_inf_rate_all", sum(pmn$adopt) / sum(pmn$at_risk))
  put("n2_hom_naive_over_rate_all", hm$reg$H$naive$b / (sum(ph$adopt) / sum(ph$at_risk)))
  put("n2_hom_oracle_b_trait_pctile", pct(mc$H_oracle_trait, hm$reg$H$oracle$b[["trait"]]))
  put("n2_inf_oracle_b_trait_pctile", pct(mc$I_oracle_trait, hm$reg$I$oracle$b[["trait"]]))
  put("n2_hom_decomp_delta_pctile", pct(mc$H_delta, hm$reg$H$decomp$delta))
  put("n2_hom_rate_s0_pctile", pct(mc$H_rate_s0, hm$reg$H$rates[["rate_s0"]]))
  put("n2_hom_rate_s50_pctile", pct(mc$H_rate_s50, hm$reg$H$rates[["rate_s50"]]))
  put("n2_hom_reg_over_pred", hm$reg$H$naive$b / hm$pred)
  for (k in c("naive", "oracle", "oracle_trait", "pooled", "trait", "noise", "delta")) putmc(paste0("n2_hom_mc_", k), mc[[paste0("H_", k)]])
  put("n2_hom_naive_pctile", pct(mc$H_naive, hm$reg$H$naive$b)); put("n2_hom_oracle_pctile", pct(mc$H_oracle, hm$reg$H$oracle$b[["share"]]))
  put("n2_hom_pooled_pctile", pct(mc$H_pooled, hm$reg$H$pooled$b))
  put("n2_hom_naive_se_conv_mean", mean(mc$H_naive_se_conv)); put("n2_hom_naive_sd_over_se_conv", sd(mc$H_naive) / mean(mc$H_naive_se_conv))
  putmc("n2_hom_mc_rate_s0", mc$H_rate_s0); putmc("n2_hom_mc_rate_s50", mc$H_rate_s50)
  put("n2_hom_mc_rate_ratio_mean", mean(mc$H_rate_s50 / mc$H_rate_s0))
  putmc("n2_hom_mc_adopt", mc$H_adopt)
  for (k in c("naive", "oracle", "oracle_trait", "trait", "noise")) putmc(paste0("n2_inf_mc_", k), mc[[paste0("I_", k)]])
  put("n2_inf_naive_pctile", pct(mc$I_naive, hm$reg$I$naive$b)); put("n2_inf_oracle_pctile", pct(mc$I_oracle, hm$reg$I$oracle$b[["share"]]))
  put("n2_inf_mc_naive_bias_mean", mean(mc$I_naive) - tr$influence_main)
  put("n2_inf_naive_over_influence", hm$reg$I$naive$b / tr$influence_main)
  putmc("n2_inf_mc_adopt", mc$I_adopt)
  for (pn in c("hom", "inf")) {
    k <- if (pn == "hom") "H" else "I"; v <- mc[[paste0(k, "_long")]]
    put(paste0("n2_", pn, "_long_b"), hm$reg[[k]]$long$b); putmc(paste0("n2_", pn, "_mc_long"), v)
    put(paste0("n2_", pn, "_mc_long_sd_over_influence"), sd(v) / tr$influence_main)
  }
  for (k in c("naive", "oracle", "pooled", "assort")) putmc(paste0("n2_shuf_mc_", k), mc[[paste0("S_", k)]])
  put("n2_shuf_mc_assort_max_abs", max(abs(mc$S_assort)))
  putmc("n2_shuf_mc_rate_s0", mc$S_rate_s0); putmc("n2_shuf_mc_rate_s50", mc$S_rate_s50)
  put("n2_shuf_mc_rate_ratio_mean", mean(mc$S_rate_s50 / mc$S_rate_s0))
  putmc("n2_shuf_mc_adopt", mc$S_adopt)

  ## ---- n2d: where the naive coefficient comes from (stored H panel) ----------------------------------------------------
  ##   split_*      exact split of n2_hom_naive_b: shared trait through lattice ties and through rewired ties (the
  ##                followees' expected adoption given their traits, times own trait), followees' adoption luck times
  ##                own trait, own adoption luck times the share; _share = part / n2_hom_naive_b
  ##   pooled_*     n2_hom_pooled_b = w x within (= n2_hom_naive_b) + (1 - w) x between
  ##   pred_*       naive_predict with at-risk weights (= n2_hom_pred) and with all users; split by tie type
  ##   relabel_*    the naive coefficient on the stored panel after whole users, each with her own adoption record, are
  ##                moved to random nodes of the graph
  ##   _gap_in_mcse (replication mean - truth) / mcse
  sp <- hm$split; sn <- sp$naive
  for (k in c("trait_lattice", "trait_rewired", "chance_followees", "chance_own")) {
    put(paste0("n2_hom_split_", k), sn[[k]]); put(paste0("n2_hom_split_", k, "_share"), sn[[k]] / hm$reg$H$naive$b)
  }
  put("n2_hom_split_shared_trait", sn$trait_lattice + sn$trait_rewired)
  put("n2_hom_split_shared_trait_share", (sn$trait_lattice + sn$trait_rewired) / hm$reg$H$naive$b)
  put("n2_hom_split_chance", sn$chance_followees + sn$chance_own)
  put("n2_hom_split_n_lattice_ties", sn$n_lattice); put("n2_hom_split_n_rewired_ties", sn$n_rewired)
  put("n2_hom_tie_corr_lattice", sp$tie_corr[["lattice"]]); put("n2_hom_tie_corr_rewired", sp$tie_corr[["rewired"]])
  put("n2_hom_pooled_w", sp$pooled$w); put("n2_hom_pooled_within", sp$pooled$within); put("n2_hom_pooled_between", sp$pooled$between)
  put("n2_hom_pred_all_users", sp$pred["all_users", "total"])
  put("n2_hom_pred_all_users_over_at_risk", sp$pred["all_users", "total"] / sp$pred["at_risk", "total"])
  put("n2_hom_pred_lattice", sp$pred["at_risk", "lattice"]); put("n2_hom_pred_rewired", sp$pred["at_risk", "rewired"])
  put("n2_hom_pred_lattice_share", sp$pred["at_risk", "lattice"] / sp$pred["at_risk", "total"])
  put("n2_hom_delta_all_rows", sp$delta_all_rows)
  for (w in colnames(sp$week_means)) for (k in rownames(sp$week_means)) put(paste0("n2_hom_", w, "_", k), sp$week_means[k, w])
  put("n2_hom_relabel_seed", tr$params$n2d$relabel_seed); put("n2_hom_relabel_reps", length(sp$relabel))
  putmc("n2_hom_relabel", sp$relabel); put("n2_hom_relabel_max", max(sp$relabel))
  put("n2_inf_mc_oracle_gap_in_mcse", (mean(mc$I_oracle) - tr$influence_main) / (sd(mc$I_oracle) / sqrt(R)))
  put("n2_hom_mc_oracle_gap_in_mcse", (mean(mc$H_oracle) - tr$influence_h) / (sd(mc$H_oracle) / sqrt(R)))


  nums
}
