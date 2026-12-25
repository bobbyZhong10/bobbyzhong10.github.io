# ------------------------------------------------------------------
# numbers_def.R -- the number registry of Chapter 35.
#
# collect_numbers35(dir = ".") returns a flat named list of finite numbers,
# read from truth.rds and lumen_log.rds (01_dgp.R), res_estimate.rds
# (02_estimate.R), and the seeds and the starting box of the optimizer in
# the scripts themselves. Nothing is estimated here and no random numbers are
# drawn. 04_summary.R writes the list to numbers.json;
# tests/test_numbers_fresh.R recomputes it.
#
# Keys
#   truth_*          parameters of the simulation; truth_c_alpha = c / alpha,
#                    the search cost in dollars; z_star the reservation value
#   log_*            the log: consumers, products, buy rate, mean depth,
#                    depth_share_k (share of consumers who inspect k products)
#   naive_*, insp_*  the two logits: alpha, its standard error (se), 95%
#                    interval (lo, hi), gap from the truth in percent in the
#                    log (gap_pct) and in the simulated population
#                    (pop_alpha, pop_gap_pct); pop_n its number of consumers
#   smm_*            the simulated method of moments: estimates, standard
#                    errors, 95% intervals, gap of alpha; end_* the range of
#                    the end points of the optimizer over the starting points;
#                    start_* the box from which starting points are drawn
#   mom_data_*, mom_sim_*  the four moments in the log and at the estimate
#   pos_*_k          by display position k: buy (purchase probability), insp
#                    (probability of inspection), n (number of inspections),
#                    rate (purchase rate given inspection), price (mean price
#                    of the inspected products); pos_buy_ratio position 1 over 8
#   seed_*           random seeds
# ------------------------------------------------------------------
collect_numbers35 <- function(dir = ".") {
  rd <- function(f) {
    p <- file.path(dir, f)
    if (!file.exists(p)) stop("collect_numbers35: ", f, " is missing (run 01_dgp.R and 02_estimate.R first)", call. = FALSE)
    readRDS(p)
  }
  ## numbers in the one line of a script that matches the pattern
  code <- function(file, pattern) {
    hit <- Filter(length, regmatches(src <- readLines(file.path(dir, file), warn = FALSE), regexec(pattern, src)))
    if (length(hit) != 1L) stop("collect_numbers35: ", file, " has ", length(hit), " lines matching ", pattern, call. = FALSE)
    as.numeric(hit[[1]][-1])
  }
  out <- list()
  put <- function(k, v) {
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v)) stop("collect_numbers35: ", k, " is not one finite number", call. = FALSE)
    if (!is.null(out[[k]])) stop("collect_numbers35: duplicate key ", k, call. = FALSE)
    out[[k]] <<- unname(as.numeric(v))
  }
  tr <- rd("truth.rds"); d <- rd("lumen_log.rds"); r <- rd("res_estimate.rds"); L <- as.data.frame(d$log)
  J <- length(d$prices)

  ## ---- truth and log ----
  for (k in c("gamma", "alpha", "c", "o0")) put(paste0("truth_", k), tr[[k]])
  put("truth_c_alpha", tr$c / tr$alpha); put("z_star", tr$z_star)
  put("log_consumers", length(d$n_insp)); put("log_products", J)
  put("log_buy_rate", tr$buy_rate); put("log_mean_depth", tr$mean_depth)
  for (k in 1:J) put(paste0("log_depth_share_", k), mean(d$n_insp == k))

  ## ---- the two logits ----
  gap <- function(a) 100 * (a / tr$alpha - 1)
  for (m in c("naive", "insp")) {
    a <- r[[paste0("a_", m)]]; se <- r[[paste0("se_", m)]]; ap <- r[[paste0("a_", m, "_pop")]]
    put(paste0(m, "_alpha"), a); put(paste0(m, "_se"), se)
    put(paste0(m, "_lo"), a - 1.96 * se); put(paste0(m, "_hi"), a + 1.96 * se)
    put(paste0(m, "_gap_pct"), gap(a))
    put(paste0(m, "_pop_alpha"), ap); put(paste0(m, "_pop_gap_pct"), gap(ap))
  }
  put("pop_n", r$n_pop)

  ## ---- SMM ----
  est <- c(alpha = r$a_hat, c = r$c_hat, gamma = r$g_hat, c_alpha = r$sc_dollars)
  stopifnot(identical(names(est), names(r$se_smm)))
  for (k in names(est)) {
    put(paste0("smm_", k), est[[k]]); put(paste0("smm_", k, "_se"), r$se_smm[[k]])
    put(paste0("smm_", k, "_lo"), est[[k]] - 1.96 * r$se_smm[[k]])
    put(paste0("smm_", k, "_hi"), est[[k]] + 1.96 * r$se_smm[[k]])
  }
  put("smm_gap_pct", gap(r$a_hat)); put("smm_objective", min(r$smm_search$obj)); put("smm_consumers", r$n_sim)
  put("smm_starts", nrow(r$smm_search))
  for (k in c("alpha", "c", "gamma")) {
    put(paste0("smm_end_", k, "_min"), min(r$smm_search[[k]])); put(paste0("smm_end_", k, "_max"), max(r$smm_search[[k]]))
  }
  box <- code("02_estimate.R", "cbind\\(runif\\(8, ([0-9.]+), ([0-9.]+)\\), runif\\(8, ([0-9.]+), ([0-9.]+)\\), runif\\(8, ([0-9.]+), ([0-9.]+)\\)\\)")
  for (i in 1:3) for (b in 1:2) put(paste0("smm_start_", c("gamma", "alpha", "c")[i], c("_min", "_max")[b]), box[2 * (i - 1) + b])
  for (k in names(r$m_data)) { put(paste0("mom_data_", k), r$m_data[[k]]); put(paste0("mom_sim_", k), r$m_sim[[k]]) }

  ## ---- by display position ----
  for (k in 1:J) {
    P <- L[L$position == k, ]; seen <- P$inspected == 1
    put(paste0("pos_buy_", k), mean(P$bought)); put(paste0("pos_insp_", k), mean(P$inspected))
    put(paste0("pos_n_", k), sum(P$inspected)); put(paste0("pos_rate_", k), mean(P$bought[seen]))
    put(paste0("pos_price_", k), mean(P$price[seen]))
  }
  put("pos_buy_ratio", out$pos_buy_1 / out[[paste0("pos_buy_", J)]])

  ## ---- seeds ----
  put("seed_log", code("01_dgp.R", "^set\\.seed\\(([0-9]+)\\)$"))
  for (s in c(2100, 35, 2101)) put(paste0("seed_", c("2100" = "smm_consumers", "35" = "smm_starts", "2101" = "population")[[as.character(s)]]),
                                  code("02_estimate.R", sprintf("^set\\.seed\\((%d)\\)$", s)))
  out
}
