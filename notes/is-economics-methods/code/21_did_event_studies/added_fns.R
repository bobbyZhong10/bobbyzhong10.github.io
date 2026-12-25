# ==================================================================================================
# 21_did_event_studies / added_fns.R  --  helpers of scripts 10 to 14 of chapter 21
#
#   gen_kestrel(p, seed, slopes)      a fresh Kestrel panel from the chapter's DGP (01_dgp.R, same draw
#                                     order: with seed 11 and slopes 0 it reproduces kestrel_panel.rds);
#                                     slopes = extra linear trend per month in Y(0) for cohorts 13/19/25
#   cohort_slopes(s)                  the confounding-trend shape s * (3, 2, 1) for cohorts 13/19/25
#                                     (earlier adopters on steeper growth paths; never-treated 0)
#   expected_cohort_att(p)            E[ATT(g)] for each cohort, from the DGP constants alone
#   eq_margin(p)                      the equivalence margin: half the smallest expected cohort ATT
#   eq_margin_alt(p)                  the stricter reading: half the smallest expected event-time effect
#   long_from_short(short)            short (varying-base) pre-period coefficients, t = 2..g-1 -> long
#                                     (universal base g-1) coefficients, t = 1..g-1
#   equiv_tost(beta, V, margin)       intersection-union equivalence test of max_k |beta_k| < margin,
#                                     one TOST per coefficient (conservative; see its header)
#   equiv_iu_folded(beta, V, margin)  the per-coefficient folded-normal IU test of Dette and Schumann
#                                     (2024, p. 1293, eqs. 4.3-4.4), for comparison
#   cs_fit(...)                       did::att_gt + aggte with this chapter's call, returning est, se, CI
#   cs_pre_dynamic(...)               CS dynamic (event-study) coefficients with their influence-function
#                                     covariance (no bootstrap)
#   trend_scale_at_margin(p, margin)  scale s such that, with slopes cohort_slopes(s), the population
#                                     value of the largest |pre-period coefficient| in the test window is
#                                     exactly the margin (CS is linear in Y: computed on a noise-free panel)
#   cs_noise_free(p, slopes, ...)     CS applied to Y = trend only (the population value of the estimator
#                                     under a deterministic trend; city and month effects difference out)
#
# Seeds: none here (gen_kestrel takes the seed from its caller).
# Packages: data.table, did.
# ==================================================================================================
suppressPackageStartupMessages({ library(data.table); library(did) })

## ---- the chapter's DGP, as a function --------------------------------------------------------
## Same statements, same order of random draws as 01_dgp.R (city_fe, tau_mult, then the AR(1)
## noise city by city). `slopes` adds slopes[k] * month to Y(0) of cohort k (k = 1, 2, 3 for
## g = 13, 19, 25); with slopes = 0 the panel is the chapter's DGP exactly.
gen_kestrel <- function(p, seed, slopes = c(0, 0, 0)) {
  set.seed(seed)
  n_cities <- p$n_cities
  tau_profile <- function(e) {
    ifelse(e <= 5, p$tau0 + (p$tau5 - p$tau0) * e / 5,
    ifelse(e <= 12, p$tau5 + (p$plateau - p$tau5) * (e - 5) / 7,
           p$plateau + p$slope_late * (e - 12)))
  }
  cities <- data.table(city_id = 1:n_cities,
                       g = c(rep(p$cohort_g, times = p$cohort_size), rep(0L, p$n_never)))
  cities[, cohort := ifelse(g == 0, "never", paste0("g", g))]
  cities[, city_fe := rnorm(n_cities, 0, p$sd_cityfe) +
           ifelse(g == 0, 0, p$level_shift[match(g, p$cohort_g)])]
  cities[, tau_mult := pmax(rnorm(n_cities, 1, p$mult_sd), 0.5)]
  months <- data.table(month = 1:p$T_months)
  months[, month_fe := p$trend_common * month + p$season_amp * sin(2 * pi * month / 12)]
  dt <- CJ(city_id = 1:n_cities, month = 1:p$T_months)
  dt <- merge(dt, cities, by = "city_id")
  dt <- merge(dt, months, by = "month")
  setkey(dt, city_id, month)
  ar_rho <- p$ar_rho; ar_sd <- p$ar_sd
  dt[, eps := {
    e <- numeric(.N)
    e[1] <- rnorm(1, 0, ar_sd / sqrt(1 - ar_rho^2))
    for (s in 2:.N) e[s] <- ar_rho * e[s - 1] + rnorm(1, 0, ar_sd)
    e
  }, by = city_id]
  dt[, event_time := ifelse(g > 0, month - g, NA_integer_)]
  dt[, D := as.integer(g > 0 & month >= g)]
  dt[, tau_true := 0]
  dt[D == 1, tau_true := (tau_profile(event_time) + p$cohort_boost[match(g, p$cohort_g)]) * tau_mult]
  dt[, trend_extra := ifelse(g == 0, 0, slopes[match(g, p$cohort_g)]) * month]
  dt[, lgmv := 8 + city_fe + month_fe + tau_true + eps + trend_extra]
  dt[]
}

cohort_slopes <- function(s) s * c(3, 2, 1)

## ---- the equivalence margin, from the DGP constants only ---------------------------------------
## Reads nothing: its one argument is the list stored in dgp_params.rds (DGP constants, no data).
## tau_it = (tau_profile(e) + boost_g) * m_i with m_i = max(N(1, mult_sd^2), 0.5), so
##   E[ATT(g)] = E[m] * ( mean_{e = 0}^{T - g} tau_profile(e) + boost_g ),
##   E[max(X, c)] = c * Phi(a) + mu * (1 - Phi(a)) + sd * phi(a),  a = (c - mu) / sd, X ~ N(mu, sd^2).
expected_cohort_att <- function(p) {
  tau_profile <- function(e) {
    ifelse(e <= 5, p$tau0 + (p$tau5 - p$tau0) * e / 5,
    ifelse(e <= 12, p$tau5 + (p$plateau - p$tau5) * (e - 5) / 7,
           p$plateau + p$slope_late * (e - 12)))
  }
  a <- (0.5 - 1) / p$mult_sd
  e_mult <- 0.5 * pnorm(a) + 1 * (1 - pnorm(a)) + p$mult_sd * dnorm(a)
  att <- vapply(seq_along(p$cohort_g), function(k) {
    e <- 0:(p$T_months - p$cohort_g[k])
    e_mult * (mean(tau_profile(e)) + p$cohort_boost[k])
  }, numeric(1))
  setNames(att, paste0("g", p$cohort_g))
}
eq_margin <- function(p) 0.5 * min(expected_cohort_att(p))
## stricter reading of "the smallest true post-treatment ATT": the smallest expected effect at a
## single event time (e = 0 of cohort 13); reported for comparison only
eq_margin_alt <- function(p) {
  a <- (0.5 - 1) / p$mult_sd
  e_mult <- 0.5 * pnorm(a) + 1 * (1 - pnorm(a)) + p$mult_sd * dnorm(a)
  0.5 * e_mult * (p$tau0 + min(p$cohort_boost))
}

## ---- long and short differences ----------------------------------------------------------------
## short: the varying-base pre-period coefficients of one cohort g for t = 2, ..., g - 1 (did reports
## none for t = 1, which has no t - 1), short_t = [Y_t - Y_{t-1}]_g - [Y_t - Y_{t-1}]_C.
## Returns the long (universal-base) coefficients for t = 1, ..., g - 1 (one more than the input):
## long_t = [Y_t - Y_{g-1}]_g - [Y_t - Y_{g-1}]_C = -(short_{t+1} + ... + short_{g-1}), long_{g-1} = 0.
## The identity is exact when every short difference uses the same control set C (never-treated
## controls); with not-yet-treated controls the set changes with t and the identity fails.
long_from_short <- function(short) {
  short <- as.numeric(short)
  c(-rev(cumsum(rev(short))), 0)
}

## ---- equivalence tests for max_k |beta_k| < margin -----------------------------------------------
## equiv_tost: H0: max_k |beta_k| >= margin against H1: max_k |beta_k| < margin. H1 is the
## intersection of the K sets {|beta_k| < margin}, so H0 is the union of the K nulls
## {|beta_k| >= margin}; by the intersection-union principle (Berger and Hsu 1996) the test that
## rejects H0 when every one of the K level-alpha tests rejects its own null has level alpha,
## without any adjustment for multiplicity and whatever the correlation of the estimates. For
## coefficient k the level-alpha test of |beta_k| >= margin used here is TOST: two one-sided z tests,
##   p_upper_k = Phi((b_k - margin) / se_k)      (H0: beta_k >= margin),
##   p_lower_k = Phi((-margin - b_k) / se_k)     (H0: beta_k <= -margin),
## p_k = max(p_upper_k, p_lower_k); the IU p-value is p = max_k p_k and H0 is rejected when p < alpha.
## Only the diagonal of V enters (the IU principle needs no joint distribution).
## Difference from Dette and Schumann (2024): their IU test for the maximum (p. 1293, eq. 4.4) uses
## for each coefficient the alpha-quantile of the folded normal |N(margin, se_k^2)| as critical
## value, which is uniformly more powerful than TOST for one coefficient (their eq. 4.3); they also
## give a constrained bootstrap test (eq. 4.7) that is more powerful still for the TWFE placebo
## coefficients of their model (2.5). Here: TOST per coefficient (more conservative than both), and
## the coefficients are Callaway-Sant'Anna event-study coefficients with influence-function
## standard errors, not TWFE placebo coefficients. equiv_iu_folded below gives eq. 4.4.
## In chapter 21's design the two coincide numerically (p = 0.0979 both; equal Monte Carlo rates):
## with se/margin about 0.3 the folded normal's lower tail is negligible, so 'more conservative' costs nothing here.
equiv_tost <- function(beta, V, margin, alpha = 0.05) {
  beta <- as.numeric(beta); V <- as.matrix(V)
  stopifnot(length(beta) >= 1L, nrow(V) == length(beta), ncol(V) == length(beta),
            is.numeric(margin), length(margin) == 1L, margin >= 0)
  se <- sqrt(diag(V))
  p_upper <- pnorm((beta - margin) / se)
  p_lower <- pnorm((-margin - beta) / se)
  p_k <- pmax(p_upper, p_lower)
  p <- max(p_upper, p_lower)
  list(p = p, reject_nonequiv = p < alpha, p_upper = p_upper, p_lower = p_lower, p_k = p_k,
       se = se, max_abs = max(abs(beta)), which_max_abs = which.max(abs(beta)),
       which_p = which.max(p_k), margin = margin, alpha = alpha)
}
## per-coefficient p-value of eq. 4.3: P(|N(margin, se^2)| <= |b|); IU over k as in eq. 4.4
equiv_iu_folded <- function(beta, V, margin, alpha = 0.05) {
  beta <- as.numeric(beta); se <- sqrt(diag(as.matrix(V)))
  p_k <- pnorm((abs(beta) - margin) / se) - pnorm((-abs(beta) - margin) / se)
  list(p = max(p_k), reject_nonequiv = max(p_k) < alpha, p_k = p_k)
}

## ---- Callaway-Sant'Anna with this chapter's call ---------------------------------------------------
## The call of 04_modern.R (doubly robust default, clustered by city, multiplier bootstrap with
## 1,000 draws), with the control group, outcome and weights as arguments. When `seed` is given, the
## bootstrap draws start from set.seed(seed) immediately before att_gt (aggte draws again from the
## same stream). Returns the simple aggregate with its bootstrap SE and 95% interval, the analytic
## (influence-function) SE, and the influence function itself (for SEs of differences).
cs_fit <- function(data, yname, control_group, seed = NULL, weightsname = NULL, bstrap = TRUE) {
  if (!is.null(seed)) set.seed(seed)
  cs <- att_gt(yname = yname, tname = "month", idname = "city_id", gname = "g", data = data,
               control_group = control_group, clustervars = "city_id", weightsname = weightsname,
               bstrap = bstrap, biters = 1000)
  a <- aggte(cs, type = "simple")
  inf <- as.numeric(a$inf.function$simple.att)
  n <- length(inf)
  se_an <- sqrt(sum(inf^2)) / n
  list(est = a$overall.att, se = a$overall.se, lo = a$overall.att - qnorm(0.975) * a$overall.se,
       hi = a$overall.att + qnorm(0.975) * a$overall.se, se_an = se_an, inf = inf, n = n)
}

## CS dynamic aggregation without bootstrap, with the influence-function covariance of the
## event-time coefficients: V = IF' IF / n^2 (n = number of cities).
cs_pre_dynamic <- function(data, yname, control_group, base_period) {
  cs <- att_gt(yname = yname, tname = "month", idname = "city_id", gname = "g", data = data,
               control_group = control_group, clustervars = "city_id", bstrap = FALSE, cband = FALSE,
               base_period = base_period)
  d <- aggte(cs, type = "dynamic", bstrap = FALSE)
  IF <- as.matrix(d$inf.function$dynamic.inf.func.e)
  n <- nrow(IF)
  V <- crossprod(IF) / n^2
  list(e = d$egt, est = d$att.egt, se = d$se.egt, V = V, IF = IF, att_gt = cs)
}

## ---- population values on a noise-free panel -----------------------------------------------------
## CS (did::att_gt, no covariates) is linear in the outcome with weights fixed by the cohort sizes;
## applied to an outcome that is a deterministic trend, it returns the population value of the
## estimator under that trend (city and month effects difference out). No data file is read.
skeleton <- function(p) {
  CJ(city_id = 1:p$n_cities, month = 1:p$T_months)[
    , g := c(rep(p$cohort_g, times = p$cohort_size), rep(0L, p$n_never))[city_id]][]
}
cs_noise_free <- function(p, slopes, control_group, base_period, type = c("dynamic", "simple")) {
  type <- match.arg(type)
  sk <- skeleton(p)
  sk[, y := ifelse(g == 0, 0, slopes[match(g, p$cohort_g)]) * month]
  cs <- suppressWarnings(att_gt(yname = "y", tname = "month", idname = "city_id", gname = "g", data = sk,
                                control_group = control_group, bstrap = FALSE, cband = FALSE,
                                base_period = base_period))
  a <- suppressWarnings(aggte(cs, type = type, bstrap = FALSE))
  if (type == "simple") return(a$overall.att)
  data.table(e = a$egt, value = a$att.egt)
}
trend_scale_at_margin <- function(p, margin, window = -12:-2, control_group = "notyettreated",
                                  base_period = "universal") {
  b1 <- cs_noise_free(p, cohort_slopes(1), control_group, base_period, "dynamic")
  margin / max(abs(b1[e %in% window, value]))
}

## ==================================================================================================
## Placebo generator, PanelMatch estimator with its standard errors, smallest equivalence margin
## ==================================================================================================

## ---- the generator of 10_placebo_controls.R as a function --------------------------------------------
## Same statements and the same order of draws as 10 (u, v, then the AR(1) placebo noise city by city),
## taking the RNG where the caller left it. After set.seed(193001) applied to kestrel_panel.rds it
## reproduces kestrel_added.rds (tested). Used by the Monte Carlo in 12.
add_placebo_pop <- function(kp, p, slopes) {
  cty <- unique(kp[, .(city_id, g, city_fe, tau_mult)])[order(city_id)]
  cty[, u_pl := rnorm(.N, 0, 0.2)]
  cty[, v_pop := rnorm(.N, 0, 0.3)]
  cty[, pop := exp(log(1500) + 2 * (city_fe - mean(city_fe)) + 0.8 * (tau_mult - 1) / p$mult_sd + v_pop)]
  ka <- merge(copy(kp), cty[, .(city_id, u_pl, pop)], by = "city_id")
  setkey(ka, city_id, month)
  ka[, eps_pl := {
    e <- numeric(.N)
    e[1] <- rnorm(1, 0, 0.03 / sqrt(1 - 0.35^2))
    for (s in 2:.N) e[s] <- 0.35 * e[s - 1] + rnorm(1, 0, 0.03)
    e
  }, by = city_id]
  ka[, y_pl := 7 + 0.8 * city_fe + u_pl + 0.008 * month + 0.04 * sin(2 * pi * month / 12) + eps_pl]
  ka[, y_pl_viol := y_pl + ifelse(g == 0, 0, slopes[match(g, p$cohort_g)]) * month]
  ka[, c("u_pl", "eps_pl") := NULL]
  ka[]
}

## ---- PanelMatch's point estimator, written out, with city multiplicities ------------------------------
## Design: absorbing adoption, so every treated city i has one treated observation (i, g_i), and its
## matched set under refinement "none" (any lag window inside the panel) is every city not yet treated at
## g_i (g_j > g_i or never treated), equal weights. Estimator at lead f:
##   (1 / sum_i m_i) sum_cohorts [ sum_{i in c} m_i dY_i - (sum_{i in c} m_i) * sum_{j in C_c} m_j dY_j / sum_{j in C_c} m_j ],
##   dY_k = Y_{k, c+f} - Y_{k, c-1},
## where m are city multiplicities (1 for the sample; resample counts in the cluster bootstrap, so that
## within every matched set the control weights again sum to one). A cohort whose matched set is empty
## in a resample drops out (PanelMatch drops treated observations with empty sets). Pooled = mean over leads.
## M may be a matrix of multiplicities (one row per resample).
pm_point_mat <- function(d, leads = 0:5, M = NULL) {
  ids <- sort(unique(d$city_id)); n <- length(ids)
  Y <- matrix(d[order(city_id, month), lgmv], nrow = n, byrow = TRUE)
  gv <- d[order(city_id, month)][, .(g = g[1]), by = city_id]$g
  if (is.null(M)) M <- matrix(1, 1, n)
  M <- as.matrix(M); if (ncol(M) != n) stop("pm_point: M needs one column per city")
  cohorts <- sort(unique(gv[gv > 0]))
  out <- matrix(NA_real_, nrow(M), length(leads))
  for (k in seq_along(leads)) {
    f <- leads[k]; num <- numeric(nrow(M)); den <- numeric(nrow(M))
    for (cc in cohorts) {
      if (cc + f > ncol(Y)) next
      tr <- gv == cc; ct <- gv == 0 | gv > cc
      dY <- Y[, cc + f] - Y[, cc - 1]
      mt <- rowSums(M[, tr, drop = FALSE]); mc <- rowSums(M[, ct, drop = FALSE])
      A <- drop(M[, tr, drop = FALSE] %*% dY[tr]); C <- drop(M[, ct, drop = FALSE] %*% dY[ct])
      ok <- mc > 0
      num <- num + ifelse(ok, A - mt * C / ifelse(ok, mc, 1), 0)
      den <- den + ifelse(ok, mt, 0)
    }
    out[, k] <- num / den
  }
  out
}
pm_point <- function(d, leads = 0:5, m = NULL) {
  est <- pm_point_mat(d, leads, if (is.null(m)) NULL else matrix(m, 1))
  list(leads = drop(est), pooled = mean(est))
}
## City-cluster bootstrap of pm_point: B resamples of the cities with replacement (multiplicities drawn as
## tabulate(sample.int(n, n, replace = TRUE))), matched sets re-formed in each resample (above). Draws come
## from R's stream; set.seed(seed) first when seed is given. SE = sd of the B estimates; interval
## est +/- 1.959964 SE (normal).
pm_cluster_boot <- function(d, B = 1000L, seed = NULL, leads = 0:5) {
  if (!is.null(seed)) set.seed(seed)
  n <- length(unique(d$city_id))
  M <- t(vapply(seq_len(B), function(b) tabulate(sample.int(n, n, replace = TRUE), n), numeric(n)))
  draws <- pm_point_mat(d, leads, M)
  pooled_draws <- rowMeans(draws)
  pt <- pm_point(d, leads)
  z <- qnorm(0.975)
  se <- sd(pooled_draws); se_l <- apply(draws, 2, sd)
  list(est = pt$pooled, se = se, lo = pt$pooled - z * se, hi = pt$pooled + z * se,
       leads = data.table(f = leads, est = pt$leads, se = se_l, lo = pt$leads - z * se_l, hi = pt$leads + z * se_l))
}
## Influence-function SE of the CS not-yet-treated event study averaged over e in `leads` (varying base),
## the estimate PanelMatch "none" reproduces: SE = sqrt(sum_i psi_i^2) / n, psi_i = city i's mean influence
## over those event times.
cs_if_mean <- function(d, leads = 0:5) {
  u <- cs_pre_dynamic(d, "lgmv", "notyettreated", "varying")
  k <- match(leads, u$e)
  psi <- rowMeans(u$IF[, k, drop = FALSE]); n <- length(psi)
  est <- mean(u$est[k]); se <- sqrt(sum(psi^2)) / n
  z <- qnorm(0.975)
  psi0 <- u$IF[, k[1]]; se0 <- sqrt(sum(psi0^2)) / n
  list(est = est, se = se, lo = est - z * se, hi = est + z * se,
       lead0 = list(est = u$est[k[1]], se = se0, lo = u$est[k[1]] - z * se0, hi = u$est[k[1]] + z * se0))
}

## ---- smallest equivalence margin that equiv_tost would declare on given estimates ----------------------
## Coefficient k passes both one-sided tests iff margin > |b_k| + z_{1-alpha} se_k; the IU test declares
## equivalence iff every coefficient passes: margin > max_k (|b_k| + z_{1-alpha} se_k).
eq_min_margin <- function(beta, V, alpha = 0.05) max(abs(as.numeric(beta)) + qnorm(1 - alpha) * sqrt(diag(as.matrix(V))))
