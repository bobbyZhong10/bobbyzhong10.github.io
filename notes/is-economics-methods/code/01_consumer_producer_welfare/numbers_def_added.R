# ------------------------------------------------------------------
# numbers_def_added.R -- collect_numbers01_added(dir = "."): every quotable number of block W4 (chapter 1,
# section 4.5) as a flat named list of finite numeric scalars. 08_summary_added.R writes it to numbers_added.json
# with chapter_kit.R's write_numbers_json(..., file = "numbers_added.json"); tests/test_numbers_added_fresh.R
# checks the file against it. The chapter's numbers.json (collect_numbers01, numbers_def.R) is not touched.
#
# Reads res_w4.rds in `dir` (07_behavioral.R).
#
# Name scheme: w4_<item>_<field>. Items: pb (present bias), attn (limited attention and salience), ri (rational
# inattention), ref (reference dependence and loss aversion). Conventions:
#   USD                   costs, prices, values and fees are in USD; attention responses in premium hours a month per
#                         USD an hour; ref responses in percentage points of subscribers keeping the plan
#   _1, _2, ...           week t (pb) -- naive_now_t = c_t, naive_wait_t = beta * cheapest later cost,
#                         soph_wait_t = beta * delta^(tau - t) * c_tau (tau = soph_tau_t, when later selves move)
#   <state>_<plan>        ri payoffs v_j(s): states light, regular, heavy; plans basic, standard, premium
#   prob_cheap_<plan>, prob_costly_<plan>     P_j in the heavy state at lambda_info = info_cost_cheap / _costly
#   p0_cheap_<plan>, p0_costly_<plan>         the unconditional P^0_j solved at each information cost
#   theta                 the attention weight m, measured as the ratio of the two responses (Chetty, Looney and Kroft's
#                         theta); m is the primitive
# A non-finite value is an error (put() stops), as in chapter_kit.R's write_numbers_json.
# ------------------------------------------------------------------
collect_numbers01_added <- function(dir = ".") {
  p <- file.path(dir, "res_w4.rds")
  if (!file.exists(p)) stop("res_w4.rds is missing: run 07_behavioral.R first")
  w4 <- readRDS(p)
  P <- w4$params

  nums <- list()
  put <- function(name, value) {
    name <- paste0("w4_", name)
    if (name %in% names(nums)) stop("collect_numbers01_added: duplicate key ", name)
    value <- as.numeric(value)
    if (length(value) != 1L) stop("collect_numbers01_added: ", name, " is not a scalar")
    if (!is.finite(value)) stop("collect_numbers01_added: ", name, " is not finite (", value, ")")
    nums[[name]] <<- value
    invisible(NULL)
  }

  ## ---- pb: present bias (O'Donoghue and Rabin 1999) -----------------------------------------------------
  put("pb_T", length(P$pb$cost))
  for (t in seq_along(P$pb$cost)) put(paste0("pb_cost_", t), P$pb$cost[t])
  put("pb_beta", P$pb$beta); put("pb_delta", P$pb$delta)
  for (k in c("period_exponential", "period_naive", "period_sophisticated", "cost_exponential", "cost_naive",
              "cost_sophisticated", "loss_naive", "loss_sophisticated")) put(paste0("pb_", k), w4$pb[[k]])
  for (t in seq_along(w4$pb$naive_now)) {
    put(paste0("pb_naive_now_", t), w4$pb$naive_now[t]); put(paste0("pb_naive_wait_", t), w4$pb$naive_wait[t])
    put(paste0("pb_soph_tau_", t), w4$pb$soph_tau[t]); put(paste0("pb_soph_wait_", t), w4$pb$soph_wait[t])
  }

  ## ---- attn: limited attention and salience (Chetty, Looney and Kroft 2009) -----------------------------
  for (k in c("a", "w", "p", "p_hid", "m")) put(paste0("attn_", k), P$attn[[k]])
  for (k in c("theta", "response_posted_price", "response_hidden_fee", "price_perceived", "price_paid", "hours",
              "hours_full_attention", "spend_premium", "spend_premium_planned", "spend_surprise"))
    put(paste0("attn_", k), w4$attn[[k]])

  ## ---- ri: rational inattention (Matejka and McKay 2015) ------------------------------------------------
  V <- P$ri$V
  for (s in rownames(V)) for (j in colnames(V)) put(paste0("ri_v_", s, "_", j), V[s, j])
  for (s in names(P$ri$prior)) put(paste0("ri_prior_", s), P$ri$prior[[s]])
  for (j in colnames(V)) put(paste0("ri_prior_mean_", j), w4$ri$prior_mean[[j]])
  put("ri_info_cost_cheap", P$ri$info_cost_cheap); put("ri_info_cost_costly", P$ri$info_cost_costly)
  for (j in colnames(V)) {
    put(paste0("ri_prob_cheap_", j), w4$ri$prob_cheap[[j]])
    put(paste0("ri_prob_costly_", j), w4$ri$prob[[j]])
    put(paste0("ri_p0_cheap_", j), w4$ri$cheap$p0[[j]])
    put(paste0("ri_p0_costly_", j), w4$ri$costly$p0[[j]])
    put(paste0("ri_prob_costly_uniform_p0_", j), w4$ri$prob_costly_uniform_p0[match(j, colnames(V))])
  }
  put("ri_prob_best_cheap_info", w4$ri$prob_best_cheap_info)
  put("ri_prob_best_costly_info", w4$ri$prob_best_costly_info)

  ## ---- ref: reference dependence and loss aversion (Tversky and Kahneman 1991, 1992) ---------------------
  for (k in c("p_ref", "dp", "v_lo", "v_hi", "loss_weight")) put(paste0("ref_", k), P$ref[[k]])
  for (k in c("share_base", "share_rise", "share_cut", "response_price_rise", "response_price_cut", "ratio",
              "response_no_loss_aversion")) put(paste0("ref_", k), w4$ref[[k]])

  nums
}
