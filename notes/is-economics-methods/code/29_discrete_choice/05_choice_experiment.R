# ------------------------------------------------------------------
# 05_choice_experiment.R -- the Selva choice experiment of chapter 29 (section 6.7).
#
# A block of its own: 500 respondents answer 8 tasks, each with two profiles and "neither"; every truth is known.
# The utility uses the rating and price coefficients of 01_dgp_logit_cf.R (0.90 and 0.30) and adds a 30-minute
# delivery guarantee that no order of the market data has. The market sample of part 6 uses the product data
# of 01 (300 markets, 4 brands) and the brand intercepts of 01.
#
# Reads choice_data.rds (01) and choice_estimates.rds (02). Writes experiment_data.rds (the single samples) and
# experiment_results.rds (everything the page prints). Nothing of 01 to 04 is changed.
# Seeds: 296701 to 296705 for the single samples; 296711 to 296717 for the simulations, plus 1000 times the number
# of the chunk (and an offset per case in parts 4 and 6), so that the results do not depend on the number of workers.
# Run time: about an hour with three workers, most of it the 1,000 mixed logits of part 3. Usage: Rscript 05_choice_experiment.R
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("experiment_fns.R")
SEED <- c(one_I = 296701, one_II = 296702, one_hetero = 296703, one_pool = 296704, one_pool_price = 296705,
          mc_I = 296711, mc_II = 296712, mc_hetero = 296713, mc_mixed = 296714,
          mc_pool = 296715, mc_ratio = 296716, mc_control = 296717)
WORKERS <- 3L; N <- 500L; TASKS <- 8L; ORDERS <- 9600L
PRICES <- list(I = c(10, 13, 16, 19), II = c(16, 19, 22, 25))
truth <- setNames(c(0.45, 0.20, 0.90, 0.60, -0.30), K_NAMES)
SD_WESTERN <- 0.90; SD_ALPHA <- 0.12                                  # heterogeneous tastes: the values of 01
z975 <- qnorm(0.975)

# reps replications in 50 chunks, each with its own seed; one row per replication
run_mc <- function(reps, seed, one) {
  do.call(rbind, parallel::mclapply(1:50, function(chunk) {
    set.seed(seed + 1000 * chunk); t(replicate(reps / 50, one()))
  }, mc.cores = WORKERS, mc.preschedule = FALSE))
}
res <- list(design = list(N = N, tasks = TASKS, orders = ORDERS, prices = PRICES, truth = truth, seeds = SEED,
                          sd_western = SD_WESTERN, sd_alpha = SD_ALPHA,
                          profiles = nrow(all_profiles(PRICES$I)), pairs = choose(nrow(all_profiles(PRICES$I)), 2)))
data <- list()

## ---- 1. common tastes: one sample in each design ---------------------
for (k in c("I", "II")) {
  set.seed(SEED[[paste0("one_", k)]])
  d <- draw_experiment(N, TASKS, PRICES[[k]], truth); f <- fit_experiment(d); data[[k]] <- d
  res$common[[k]] <- list(b = f$b, se = sqrt(diag(f$V)), wtp_g = wtp(f, "guarantee"), wtp_r = wtp(f, "rating"),
                          amce = amce_experiment(d), exact = amce_exact(PRICES[[k]], truth),
                          share_neither = mean(d$choice == 0L))
}

## ---- 2. common tastes: 100,000 experiments per design ----------------
REPS <- 100000L
for (k in c("I", "II")) {
  exact <- res$common[[k]]$exact[["amce"]]; exact_w <- amce_exact(PRICES[[k]], truth, "W")[["amce"]]
  mc <- run_mc(REPS, SEED[[paste0("mc_", k)]], function() {
    d <- draw_experiment(N, TASKS, PRICES[[k]], truth); f <- fit_experiment(d, start = truth)
    g <- wtp(f, "guarantee"); r <- wtp(f, "rating"); a <- amce_experiment(d); w <- amce_experiment(d, "W")
    c(wtp_g = g[[1]], wtp_g_se = g[[2]], wtp_g_in = abs(g[[1]] - 2) < z975 * g[[2]], wtp_r_in = abs(r[[1]] - 3) < z975 * r[[2]],
      amce = a[[1]], amce_se = a[[2]], amce_in = abs(a[[1]] - exact) < z975 * a[[2]], amce_in_iid = abs(a[[1]] - exact) < z975 * a[[3]],
      amcew_in_iid = abs(w[[1]] - exact_w) < z975 * w[[3]])           # no taste variation: compare part 3
  })
  res$common_mc[[k]] <- list(reps = REPS, mean = colMeans(mc), sd = apply(mc, 2, sd))
}

## ---- 3. heterogeneous tastes ------------------------------------------
la <- lognormal_par(-truth[["price"]], SD_ALPHA)
tastes <- function(sd_w, sd_a, nd) {                                  # one row per node
  a <- if (sd_a > 0) { l <- lognormal_par(-truth[["price"]], sd_a); exp(l[["m"]] + l[["s"]] * nd$za) } else rep(-truth[["price"]], length(nd$w))
  cbind(truth[[1]], truth[[2]] + sd_w * nd$zb, truth[[3]], truth[[4]], -a)
}
nd31 <- taste_nodes(31); nd15 <- taste_nodes(15)
limit <- list()
for (k in c("I", "II")) for (v in list(c("both", SD_WESTERN, SD_ALPHA), c("western", SD_WESTERN, 0), c("price", 0, SD_ALPHA))) {
  b <- clogit_limit(PRICES[[k]], tastes(as.numeric(v[2]), as.numeric(v[3]), nd31), nd31$w)
  limit[[paste(v[1], k, sep = "_")]] <- c(b, wtp_g = -b[["guarantee"]] / b[["price"]])
}
het <- tastes(SD_WESTERN, SD_ALPHA, nd31)
draw_tastes <- function() cbind(truth[[1]], rnorm(N, truth[[2]], SD_WESTERN), truth[[3]], truth[[4]], -exp(rnorm(N, la[["m"]], la[["s"]])))
start_mixed <- c(truth[1:4], log(SD_WESTERN), la[["m"]], log(la[["s"]])); names(start_mixed) <- NULL
set.seed(SEED[["one_hetero"]])
co <- draw_tastes(); d <- draw_experiment(N, TASKS, PRICES$I, co); data$hetero <- d; data$tastes <- co
cl <- fit_experiment(d); mx <- fit_mixed(d, start_mixed, nd31); po <- mixed_eval(mx$par, d, nd31, posterior = TRUE)
res$hetero <- list(limit = limit, truth = c(ratio_of_means = truth[["guarantee"]] / exp(la[["m"]] + la[["s"]]^2 / 2),
                                            mean_of_ratios = truth[["guarantee"]] * exp(-la[["m"]] + la[["s"]]^2 / 2),
                                            median = truth[["guarantee"]] / exp(la[["m"]])),
                   clogit_b = cl$b, clogit_wtp_g = wtp(cl, "guarantee"), mixed_par = mx$par, mixed_se = sqrt(diag(mx$V)),
                   mixed_wtp = mixed_wtp(mx), posterior_sd = sd(po$alpha), posterior_cor = cor(po$alpha, -co[, 5]),
                   amce_w = amce_experiment(d, "W"), amce_w_exact = amce_exact(PRICES$I, het, "W", nd31$w))
exact <- res$hetero$amce_w_exact[["amce"]]
mc <- run_mc(REPS, SEED[["mc_hetero"]], function() {
  a <- amce_experiment(draw_experiment(N, TASKS, PRICES$I, draw_tastes()), "W")
  c(amce = a[[1]], se = a[[2]], se_iid = a[[3]], cover = abs(a[[1]] - exact) < z975 * a[[2]], cover_iid = abs(a[[1]] - exact) < z975 * a[[3]])
})
res$hetero_mc <- list(reps = REPS, mean = colMeans(mc), sd = apply(mc, 2, sd))
# control case: only the price coefficient varies, the part-worth of Western is the same for everyone
exact_c <- amce_exact(PRICES$I, tastes(0, SD_ALPHA, nd31), "W", nd31$w)[["amce"]]
mc <- run_mc(REPS, SEED[["mc_control"]], function() {
  co <- cbind(truth[[1]], truth[[2]], truth[[3]], truth[[4]], -exp(rnorm(N, la[["m"]], la[["s"]])))
  a <- amce_experiment(draw_experiment(N, TASKS, PRICES$I, co), "W")
  c(cover = abs(a[[1]] - exact_c) < z975 * a[[2]], cover_iid = abs(a[[1]] - exact_c) < z975 * a[[3]])
})
res$control <- list(reps = REPS, exact = exact_c, mean = colMeans(mc))
REPS_MIXED <- 1000L
mc <- run_mc(REPS_MIXED, SEED[["mc_mixed"]], function() {
  co <- draw_tastes(); d <- draw_experiment(N, TASKS, PRICES$I, co); f <- fit_mixed(d, start_mixed, nd15); w <- mixed_wtp(f)
  po <- mixed_eval(f$par, d, nd15, posterior = TRUE)$alpha
  c(ratio = w[1, 1], ratio_se = w[1, 2], mean = w[2, 1], mean_se = w[2, 2], ratio_in = abs(w[1, 1] - 2) < z975 * w[1, 2],
    mean_in = abs(w[2, 1] - res$hetero$truth[["mean_of_ratios"]]) < z975 * w[2, 2], post_sd = sd(po), post_cor = cor(po, -co[, 5]),
    conv = f$convergence, grad = f$grad)
})
res$mixed_mc <- list(reps = REPS_MIXED, mean = colMeans(mc), sd = apply(mc, 2, sd))

## ---- 4. a normal price coefficient, as in 01: the average of the individual ratios does not settle ----
f0 <- dnorm(0, -truth[["price"]], SD_ALPHA)
res$normal <- list(share_negative = pnorm(0, -truth[["price"]], SD_ALPHA), density_at_zero = f0, iqr_limit = 2 * pi * truth[["guarantee"]] * f0)
for (n in c(1000L, 100000L)) {
  reps <- if (n == 1000L) 20000L else 5000L
  m <- run_mc(reps, SEED[["mc_ratio"]] + n, function() mean(truth[["guarantee"]] / rnorm(n, -truth[["price"]], SD_ALPHA)))
  res$normal[[paste0("n", n)]] <- c(reps = reps, iqr = IQR(m))
}

## ---- 5. stated choices that differ from market choices (exact limits) ----
offer <- c(1, 1, 4.2, 1, 16)                                          # Western, 4.2 stars, guarantee, 16 dollars, against no order
stated <- function(scale = 1, location = 0, alpha = -truth[["price"]]) {
  b <- truth; b[["price"]] <- -alpha; b <- scale * b; b[["const"]] <- b[["const"]] + location; b
}
SCALE <- 0.7; LOCATION <- 1; ALPHA_STATED <- 0.18
surveys <- list(truthful = stated(), scale = stated(scale = SCALE), location = stated(location = LOCATION), price = stated(alpha = ALPHA_STATED))
res$stated <- list(par = c(scale = SCALE, location = LOCATION, alpha = ALPHA_STATED),
                   table = t(vapply(surveys, function(b) c(wtp_g = -b[["guarantee"]] / b[["price"]], wtp_r = -b[["rating"]] / b[["price"]],
                                                           share = plogis(sum(offer * b))), numeric(3))))

## ---- 6. pooling with market choices -----------------------------------
D <- readRDS("choice_data.rds"); E <- readRDS("choice_estimates.rds")
grid <- as.data.frame(D$grid); XR <- market_X(grid); xi <- matrix(grid$xi[order(grid$m, grid$j)], ncol = 4, byrow = TRUE)
market_coef <- c(D$truth$delta, D$truth$beta_r, -D$truth$alpha_bar)
stopifnot(isTRUE(all.equal(unname(market_coef[5:6]), unname(truth[c("rating", "price")]))))
share_A <- function(b, g) { v <- b[1:4] + b[5] * E$rbar + b[6] * E$pbar; v[1] <- v[1] + g; (exp(v) / (1 + sum(exp(v))))[[1]] }
gain_A <- function(b, g) share_A(b, g) - share_A(b, 0)                # brand A adds the guarantee at an unchanged price
one_pool <- function(survey, shift, seed) {
  set.seed(seed)
  mk <- draw_market(XR, market_coef, ORDERS, shift); d <- draw_experiment(N, TASKS, PRICES$I, survey)
  list(mk = mk, d = d, fit = pool_both(XR, mk, d, market_coef, survey))
}
survey_a <- stated(scale = SCALE, location = LOCATION); survey_b <- stated(scale = SCALE, location = LOCATION, alpha = ALPHA_STATED)
s <- one_pool(survey_a, 0, SEED[["one_pool"]]); data$pool <- s[c("mk", "d")]; f <- s$fit; p <- f$pooled
gfun <- function(b) gain_A(b[1:6], b[["guarantee"]])
grad <- vapply(1:10, function(k) { e <- replace(numeric(10), k, 1e-5); (gfun(p$b + e) - gfun(p$b - e)) / 2e-5 }, numeric(1))
res$pool <- list(market_b = f$market$b, market_se = sqrt(diag(f$market$V)), survey_b = f$survey$b, survey_se = sqrt(diag(f$survey$V)),
                 pooled_b = p$b, pooled_se = sqrt(diag(p$V)), lr = f$lr, p = pchisq(f$lr, 1, lower.tail = FALSE),
                 wtp_r = rbind(market = wtp(f$market, "rating"), survey = wtp(f$survey, "rating"), pooled = wtp(p, "rating")),
                 wtp_g = rbind(survey = wtp(f$survey, "guarantee"), pooled = wtp(p, "guarantee")),
                 gain = c(truth = gain_A(market_coef, truth[["guarantee"]]), pooled = gfun(p$b), pooled_se = sqrt(drop(grad %*% p$V %*% grad)),
                          unscaled = gain_A(f$market$b, f$survey$b[["guarantee"]]), unscaled_limit = gain_A(market_coef, survey_a[["guarantee"]])))
# survey with a distorted price coefficient: only the rating is shared, so WTP = (guarantee / rating in the survey) x (rating WTP in the market)
s <- one_pool(survey_b, 0, SEED[["one_pool_price"]]); data$pool_price <- s[c("mk", "d")]; f <- s$fit
rat <- f$survey$b[["guarantee"]] / f$survey$b[["rating"]]
gr <- c(1 / f$survey$b[["rating"]], -rat / f$survey$b[["rating"]])
rat_se <- sqrt(drop(gr %*% f$survey$V[c("guarantee", "rating"), c("guarantee", "rating")] %*% gr)); wm <- wtp(f$market, "rating")
res$pool_price <- list(survey = wtp(f$survey, "guarantee"), pooled = wtp(f$pooled, "guarantee"), lr = f$lr, p = pchisq(f$lr, 1, lower.tail = FALSE),
                       rating_only = c(est = rat * wm[["est"]], se = sqrt((rat_se * wm[["est"]])^2 + (rat * wm[["se"]])^2)))
REPS_POOL <- 50000L
cases <- list(a = list(survey_a, 0), b = list(survey_b, 0), c = list(survey_a, xi))
for (k in names(cases)) {
  sv <- cases[[k]][[1]]; sh <- cases[[k]][[2]]
  mc <- run_mc(REPS_POOL, SEED[["mc_pool"]] + 100000 * match(k, names(cases)), function() {
    f <- pool_both(XR, draw_market(XR, market_coef, ORDERS, sh), draw_experiment(N, TASKS, PRICES$I, sv), market_coef, sv)
    c(reject = f$lr > qchisq(0.95, 1), kappa = f$pooled$b[["kappa"]], wtp_g = wtp(f$pooled, "guarantee")[[1]],
      wtp_g_in = unname(abs(wtp(f$pooled, "guarantee")[[1]] - 2) < z975 * wtp(f$pooled, "guarantee")[[2]]),
      wtp_r_market = wtp(f$market, "rating")[[1]], gain = gain_A(f$pooled$b[1:6], f$pooled$b[["guarantee"]]))
  })
  res$pool_mc[[k]] <- list(reps = REPS_POOL, mean = colMeans(mc), sd = apply(mc, 2, sd))
}

saveRDS(data, "experiment_data.rds", compress = "xz"); saveRDS(res, "experiment_results.rds")
cat("saved experiment_data.rds and experiment_results.rds\n")
