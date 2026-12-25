# ------------------------------------------------------------------
# numbers_def.R -- collect_numbers33(dir = "."): every quotable number of chapter 33 as a flat named list of
# finite numeric scalars. 03_summary.R writes the list to numbers.json; tests/test_numbers_fresh.R checks the
# file against it.
#
# Reads, in `dir`: dgp.rds (01_dgp_nfxp.R) and ccp.rds (02_ccp_counterfactual_fig.R).
#
# Name scheme
#   const_*    Euler constant (the mean of a standard Type-I extreme value shock)
#   dgp_*      design: number of staleness levels K, largest staleness, discount factor, true theta1 and RC,
#              probability that staleness rises by 0, 1 or 2 when the merchant keeps the tools, panel size
#   policy_*   P(upgrade | x) of the true model at the staleness levels the chapter quotes
#   panel_*    simulated panel: upgrade rate, mean staleness, largest staleness that occurs and its frequency
#   nfxp_*     nested fixed point estimates with beta fixed at its true value; se from the inverse Hessian
#   myopic_*   the same likelihood with beta = 0; theta1_ratio is the estimate over the truth
#   loglik_*   log-likelihood of the panel at the two stored estimates; gap = nfxp - myopic
#   ccp_*      Hotz-Miller two-step estimates
#   cf_*       fixed subsidy per upgrade, stationary upgrade rate: base (without), sub (with), delta (change),
#              ratio (delta over the delta at the true parameters); by parameter set true, nfxp, myopic
#   norm_*     normalization check at the true parameters, kappa in {-1, 0, +1} (km1, k0, kp1): change in the
#              upgrade rate under the fixed subsidy (fixed) and under the 30% cut of the upgrade cost (prop)
# A non-finite value or a duplicate key is an error (put() stops).
# ------------------------------------------------------------------

# P(upgrade | x) at (theta1, RC, beta): iterate the log-sum Bellman operator to its fixed point.
# Tr holds the transition matrices under keep (Pk) and upgrade (P0), as stored by 01_dgp_nfxp.R.
upgrade_prob33 <- function(theta1, RC, beta, xs, Tr, tol = 1e-12, maxit = 5000) {
  V <- numeric(length(xs))
  for (it in seq_len(maxit)) {
    v0 <- as.vector(-theta1 * xs + beta * Tr$Pk %*% V)
    v1 <- as.vector(-RC + beta * Tr$P0 %*% V)
    m <- pmax(v0, v1)
    Vn <- m + log(exp(v0 - m) + exp(v1 - m))
    done <- max(abs(Vn - V)) < tol
    V <- Vn
    if (done) return(plogis(v1 - v0))
  }
  stop("upgrade_prob33: no convergence after ", maxit, " iterations")
}

# Log-likelihood of the panel (x = staleness, i = upgrade) at (theta1, RC, beta).
loglik33 <- function(par, beta, D) {
  p <- upgrade_prob33(par[1], par[2], beta, D$xs, D$Tr)[D$dat$x + 1]
  sum(ifelse(D$dat$i == 1, log(p), log1p(-p)))
}

collect_numbers33 <- function(dir = ".") {
  rd <- function(f) {
    p <- file.path(dir, f)
    if (!file.exists(p)) stop(f, " is missing: run the script that writes it first")
    readRDS(p)
  }
  D <- rd("dgp.rds"); C <- rd("ccp.rds")

  nums <- list()
  put <- function(name, value) {
    if (name %in% names(nums)) stop("collect_numbers33: duplicate key ", name)
    value <- as.numeric(value)
    if (length(value) != 1L) stop("collect_numbers33: ", name, " is not a scalar")
    if (!is.finite(value)) stop("collect_numbers33: ", name, " is not finite (", value, ")")
    nums[[name]] <<- value
    invisible(NULL)
  }

  ## ---- constant and design (sections 3.2 and 6.1) ----
  put("const_euler_gamma", -digamma(1))
  put("dgp_K", D$K); put("dgp_x_max", max(D$xs)); put("dgp_beta", D$beta)
  put("dgp_theta1", D$truth$theta1); put("dgp_RC", D$truth$RC)
  for (j in 0:2) put(paste0("dgp_prob_rise_", j), D$pj[j + 1])
  put("dgp_merchants", length(unique(D$dat$mid)))
  put("dgp_periods", nrow(D$dat) / length(unique(D$dat$mid))); put("dgp_obs", nrow(D$dat))

  ## ---- optimal policy and simulated panel (sections 3.2 and 6.1) ----
  for (x in c(0, 5, 10, 15, 19)) put(paste0("policy_pup_x", x), D$sol$Pup[x + 1])
  put("panel_upgrade_rate", mean(D$dat$i)); put("panel_mean_staleness", mean(D$dat$x))
  put("panel_x_max", max(D$dat$x)); put("panel_n_at_x_max", sum(D$dat$x == max(D$dat$x)))

  ## ---- estimates (sections 4.1, 4.3 and 6.2 to 6.4) ----
  put("nfxp_theta1", D$nfxp$par[1]); put("nfxp_theta1_se", D$nfxp$se[1])
  put("nfxp_RC", D$nfxp$par[2]); put("nfxp_RC_se", D$nfxp$se[2])
  put("myopic_theta1", D$myopic[1]); put("myopic_RC", D$myopic[2])
  put("myopic_theta1_ratio", D$myopic[1] / D$truth$theta1)
  ll_nfxp <- loglik33(D$nfxp$par, D$beta, D); ll_myopic <- loglik33(D$myopic, 0, D)
  put("loglik_nfxp", ll_nfxp); put("loglik_myopic", ll_myopic); put("loglik_gap", ll_nfxp - ll_myopic)
  put("ccp_theta1", C$ccp[[1]]); put("ccp_RC", C$ccp[[2]])

  ## ---- fixed subsidy per upgrade (sections 4.5 and 6.5) ----
  cf <- list(true = C$cf_true, nfxp = C$cf_dyn, myopic = C$cf_myo)
  for (k in names(cf)) {
    put(paste0("cf_base_", k), cf[[k]][["base_up.uprate"]])
    put(paste0("cf_sub_", k), cf[[k]][["sub_up.uprate"]])
    put(paste0("cf_delta_", k), cf[[k]][["d_up.uprate"]])
  }
  for (k in c("nfxp", "myopic"))
    put(paste0("cf_ratio_", k), cf[[k]][["d_up.uprate"]] / cf$true[["d_up.uprate"]])

  ## ---- normalization check (section 7) ----
  for (r in seq_len(nrow(C$norm_check))) {
    tag <- c("km1", "k0", "kp1")[match(C$norm_check[r, "kappa"], -1:1)]
    put(paste0("norm_fixed_", tag), C$norm_check[r, "d_fixed"])
    put(paste0("norm_prop_", tag), C$norm_check[r, "d_prop"])
  }

  nums
}
