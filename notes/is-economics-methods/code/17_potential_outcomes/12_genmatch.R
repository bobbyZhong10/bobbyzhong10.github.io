# ============================================================================
# 12_genmatch.R  —  Study B (observational, CIA arm): genetic matching (section 4.7), the
#   fourth balance-targeting method, on the data, treatment indicator and covariates of
#   07_balance.R (obs$D_cia, obs$Y_cia; size, dig, eff, ind).
#
#   Distance (section 4.7): d_W(x, y) = sqrt((x - y)' (L^-1)' W L^-1 (x - y)), S = L L' the
#   Cholesky factor of the sample covariance of the matching variables, W diagonal >= 0.
#   Matching::GenMatch itself only rescales each variable by its standard deviation (its
#   MatchGenoudStage1), so the script hands it Z = X (L^-1)', the matching variables after
#   the Cholesky transform: Z has identity sample covariance, GenMatch's rescaling divides
#   by 1, and GenMatch's diagonal W then acts exactly as in 4.7. W = I is Mahalanobis.
#   Matching variables, in this order: ps (the estimated propensity score, the logit of
#   04/07 on size + dig + eff + ind, probability scale), size, dig, eff, indB, indC, indD
#   (indA is implied). The propensity score is included as Diamond and Sekhon's default
#   does. It comes first, so that its transformed coordinate is the standardized score
#   itself and W = (w, 0, ..., 0) is matching on the propensity score alone; the k-th
#   coordinate of a later variable is the part of it not linearly explained by the
#   variables before it. (The probability scale, not the logit: the logit index is an
#   exact linear function of the covariates and would make S singular.)
#   Balance matrix: the seven covariates 07_balance.R balances (size, dig, eff, indA to
#   indD). Loss: GenMatch's default (fit.func = "pvals", loss = 1): paired t-test p-values
#   on every column, KS p-values on the non-binary columns, sorted and maximised
#   lexically, so the first entry, the smallest p-value, is what the search pushes up.
#   Matching settings of the chapter's existing matching (04_matching_ipw_aipw.R): ATT,
#   M = 1, with replacement, ties = TRUE, distance.tolerance = 0, BiasAdjust = FALSE.
#   No caliper, no exact matching, no parallel cluster.
#   Search: rgenoud through GenMatch. Starting population includes two given weight
#   vectors: rep(1, 7) (GenMatch's default, here Mahalanobis) and (1000, 0, ..., 0)
#   (propensity score alone). The search cannot end below the second row as GenMatch
#   evaluates it: GenMatch adds a ridge of 1.49e-8 (sqrt of machine epsilon) to every
#   diagonal entry when one is below it, which breaks one tie in the score, so that row's
#   loss (loss$start_row) is a hair below the loss of a separate score-only match that
#   keeps the tie (loss$ps_only).
#   Search settings, fixed before the first run with these seeds and chosen by timing
#   throwaway seeds (990001, 990002, 990003): pop.size = 100, max.generations = 25,
#   wait.generations = 5, hard.generation.limit = TRUE.
#   Estimate: Matching::Match with the weight matrix found, same settings, Var.calc = 1;
#   the standard error is the Abadie-Imbens heteroskedasticity-robust SE that Match
#   reports (as in 04), which treats the weight matrix as fixed (the search is not
#   accounted for).
#   loss$ps_only: the same loss on Match(X = ps alone, same settings); loss$start_row: on
#   the search's score-only starting row with GenMatch's ridge; loss$genmatch: on the
#   genetic-matching sample, recomputed by hand and checked against GenMatch's own value.
#   $ps_only: the score-only match (same Match call, settings and score scale as the
#   genetic match) reported as a pair of balance and estimate from one matching.
#   What the method does by construction: it improves the balance measure it is told to
#   optimise. Whether that lowers the bias of the estimate is a separate matter; this
#   script reports the estimate and does not claim either.
#   Caveats on the search (fix round 1):
#   - the result depends on the search seeds, so the search is repeated with three
#     further seed triples (seed sensitivity, $seed_runs); the main run (seeds below,
#     fixed first) stays the headline;
#   - all four searches stopped because the loss had not improved for wait.generations = 5
#     generations (none reached the limit of 25); this does not guarantee a global optimum;
#   - individual weight-matrix entries are not stable across seeds; only their ratios
#     matter, and two entries of the main run (size, eff) equal the package's numerical
#     floor 1.49e-8 (the ridge), not estimates.
#   Run time: about 12 minutes (697.6 s measured on 2026-12-14 on the author's Mac: four
#   searches of roughly 2 to 4.5 minutes each; the main search alone took 253 s).
# Seeds: main run set.seed(151201); rgenoud unif.seed = 151202, int.seed = 151203. Seed
#   sensitivity (fixed by the controller before any of them was run): (151211, 151212,
#   151213), (151221, 151222, 151223), (151231, 151232, 151233), each as (set.seed,
#   unif.seed, int.seed). None is one of the chapter's existing seeds (20260711, 101, 202,
#   150601, 150701, 150901, 150902).
# Writes res_genmatch.rds: $smd, $vr (named by covariate, matched sample, smd() and
#   var_ratio() of balance_fns.R with the match weights), $att = list(est, se), $W
#   (diagonal of the weight matrix, named by matching variable), $loss = list(ps_only,
#   genmatch, start_row), $n_treated, $n_matched_controls (distinct controls used),
#   $settings, $ps_only = list(max_abs_smd, est, se, n_matched_controls, bias_in_se),
#   $seed_runs (data.frame, one row per search, main run first: seeds, generations,
#   limit_reached, max_abs_smd, loss, est, se, bias_in_se, n_matched_controls). No
#   wall-clock field (times are printed only), so the file is identical between runs.
# ============================================================================
suppressMessages(library(Matching))           # attaches MASS; GenMatch calls rgenoud::genoud
source("balance_fns.R")

SETTINGS <- list(pop.size = 100L, max.generations = 25L, wait.generations = 5L,
                 hard.generation.limit = TRUE,
                 set.seed = 151201L, unif.seed = 151202L, int.seed = 151203L)

d   <- readRDS("northwind.rds")
obs <- d$obs
obs$D <- obs$D_cia
obs$Y <- obs$Y_cia
Xrhs <- ~ size + dig + eff + ind

# covariates balanced (as 07_balance.R)
Xall <- cbind(size = obs$size, dig = obs$dig, eff = obs$eff,
              sapply(levels(obs$ind), function(l) as.numeric(obs$ind == l)))
colnames(Xall)[4:7] <- paste0("ind", levels(obs$ind))
covs <- colnames(Xall)

# propensity score, as in 04 and 07
ps_fit <- glm(update(Xrhs, D ~ .), data = obs, family = binomial)
e <- unname(predict(ps_fit, type = "response"))

# matching variables and the Cholesky transform of section 4.7
Xm <- cbind(ps = e, Xall[, c("size", "dig", "eff", "indB", "indC", "indD")])
S  <- cov(Xm)
L  <- t(chol(S))                               # S = L L', L lower triangular
Z  <- Xm %*% t(solve(L))                       # row i: (L^-1 x_i)'
colnames(Z) <- colnames(Xm)
stopifnot(max(abs(cov(Z) - diag(ncol(Z)))) < 1e-8)

# ---- balance loss by hand (GenMatch's default, GenBalance.internal) --------------------
# paired t test p-value on treated minus matched-control values with the match weights;
# KS p-value (two-sample ks.test on the matched values) on non-binary columns, the t
# p-value standing in for binary ones; all 2k values sorted ascending.
balance_pvals <- function(it, ic, w, B) {
  tp <- kp <- numeric(ncol(B))
  for (k in seq_len(ncol(B))) {
    v  <- B[it, k] - B[ic, k]
    m  <- sum(v * w) / sum(w)
    vv <- sum((v - m)^2 * w) / (sum(w) * sum(w))
    tp[k] <- if (m == 0 && vv == 0) 1 else 2 * (1 - pt(abs(m / sqrt(vv)), df = sum(w) - 1))
    kp[k] <- if (length(unique(B[, k])) < 3) tp[k] else
      suppressWarnings(ks.test(B[it, k], B[ic, k])$p.value)
  }
  sort(c(tp, kp))
}
match_args <- list(Y = obs$Y, Tr = obs$D, estimand = "ATT", M = 1, replace = TRUE, ties = TRUE,
                   BiasAdjust = FALSE, Var.calc = 1, distance.tolerance = 0)

# ---- propensity score alone, same settings ---------------------------------------------
m_ps <- do.call(Match, c(match_args, list(X = e)))
loss_ps <- balance_pvals(m_ps$index.treated, m_ps$index.control, m_ps$weights, Xall)[1]
unit_weights <- function(m) {                  # per-unit weight on the matched sample
  f <- function(ix) tapply(m$weights, factor(ix, levels = seq_len(nrow(obs))), sum, default = 0)
  w <- as.numeric(f(m$index.treated) + f(m$index.control))
  stopifnot(all(w[obs$D == 1] == 1))           # every adopter matched once (weight 1)
  w
}
smd_of <- function(m) { w <- unit_weights(m); sapply(covs, function(v) smd(Xall[, v], obs$D, w)) }
true_att <- d$truths$true_ATT_cia
ps_only <- list(max_abs_smd = max(abs(smd_of(m_ps))), est = unname(m_ps$est[1]), se = unname(m_ps$se[1]),
                n_matched_controls = length(unique(m_ps$index.control)))
ps_only$bias_in_se <- (ps_only$est - true_att) / ps_only$se

# ---- the search's score-only starting row, as GenMatch evaluates it --------------------
# GenMatch adds tolerance = sqrt(.Machine$double.eps) to every diagonal entry when one is
# below it (its genoudfunc); with that ridge the row is not exactly the score alone.
start_vals <- rbind(rep(1, ncol(Z)), c(1000, rep(0, ncol(Z) - 1)))
ridge <- sqrt(.Machine$double.eps)
W_start <- diag(start_vals[2, ], nrow = ncol(Z)) + diag(ncol(Z)) * ridge
m_start <- do.call(Match, c(match_args, list(X = Z, Weight.matrix = W_start)))
loss_start <- balance_pvals(m_start$index.treated, m_start$index.control, m_start$weights, Xall)[1]

# ---- genetic search (one seed triple) ----------------------------------------------------
# GenMatch does not return the number of generations; it is read from rgenoud's printout
# ("Number of Generations Run"), and the hard-limit warning is recorded, not shown as an error.
run_search <- function(seeds) {
  limit_hit <- FALSE
  set.seed(seeds[["set.seed"]])
  t0 <- proc.time()[["elapsed"]]
  out <- withCallingHandlers(
    capture.output(gen <- GenMatch(Tr = obs$D, X = Z, BalanceMatrix = Xall, estimand = "ATT", M = 1,
                                   replace = TRUE, ties = TRUE, distance.tolerance = 0,
                                   pop.size = SETTINGS$pop.size, max.generations = SETTINGS$max.generations,
                                   wait.generations = SETTINGS$wait.generations,
                                   hard.generation.limit = SETTINGS$hard.generation.limit,
                                   starting.values = start_vals, print.level = 1,
                                   unif.seed = seeds[["unif.seed"]], int.seed = seeds[["int.seed"]])),
    warning = function(w) if (grepl("hard maximum generation limit", conditionMessage(w))) {
      limit_hit <<- TRUE; invokeRestart("muffleWarning") })
  secs <- proc.time()[["elapsed"]] - t0
  cat(out, sep = "\n")
  gl <- grep("Number of Generations Run", out, value = TRUE)
  stopifnot(length(gl) == 1L)
  generations <- as.integer(sub(".*Run[[:space:]]+([0-9]+).*", "\\1", gl))
  limit_hit <- limit_hit || any(grepl("HARD MAXIMUM GENERATION LIMIT HIT", out))
  m <- do.call(Match, c(match_args, list(X = Z, Weight.matrix = gen)))
  # Match with the weight matrix reproduces GenMatch's own final matching
  stopifnot(nrow(gen$matches) == length(m$index.treated),
            all(gen$matches[, 1] == m$index.treated), all(gen$matches[, 2] == m$index.control),
            max(abs(gen$matches[, 3] - m$weights)) < 1e-12)
  pv <- balance_pvals(m$index.treated, m$index.control, m$weights, Xall)
  # the hand loss equals GenMatch's reported fitness vector
  stopifnot(length(pv) == length(gen$value), max(abs(pv - gen$value)) < 1e-12)
  list(gen = gen, m = m, loss = pv[1], generations = generations, limit_hit = limit_hit, seconds = secs)
}
seed_row <- function(seeds, r) {
  est <- unname(r$m$est[1]); se <- unname(r$m$se[1])
  data.frame(set_seed = seeds[["set.seed"]], unif_seed = seeds[["unif.seed"]], int_seed = seeds[["int.seed"]],
             generations = r$generations, limit_reached = r$limit_hit,
             max_abs_smd = max(abs(smd_of(r$m))), loss = r$loss, est = est, se = se,
             bias_in_se = (est - true_att) / se, n_matched_controls = length(unique(r$m$index.control)))
}

t_all <- proc.time()[["elapsed"]]
main_seeds <- SETTINGS[c("set.seed", "unif.seed", "int.seed")]
main <- run_search(main_seeds)
gen <- main$gen; m_gm <- main$m; loss_gm <- main$loss

# ---- balance on the matched sample (main run) --------------------------------------------
w_unit <- unit_weights(m_gm)
smd_gm <- sapply(covs, function(v) smd(Xall[, v], obs$D, w_unit))
vr_gm  <- sapply(covs, function(v) var_ratio(Xall[, v], obs$D, w_unit))

W <- setNames(diag(gen$Weight.matrix), colnames(Z))
att <- list(est = unname(m_gm$est[1]), se = unname(m_gm$se[1]))
n_ctrl <- length(unique(m_gm$index.control))

# ---- seed sensitivity (fix round 1): three further seed triples, same data and settings ----
SENS_SEEDS <- list(c(set.seed = 151211L, unif.seed = 151212L, int.seed = 151213L),
                   c(set.seed = 151221L, unif.seed = 151222L, int.seed = 151223L),
                   c(set.seed = 151231L, unif.seed = 151232L, int.seed = 151233L))
seed_runs <- seed_row(unlist(main_seeds), main)
for (sd3 in SENS_SEEDS) {
  cat(sprintf("\n---- seed-sensitivity search, seeds %d / %d / %d ----\n", sd3[[1]], sd3[[2]], sd3[[3]]))
  r <- run_search(sd3)
  seed_runs <- rbind(seed_runs, seed_row(sd3, r))
}
rownames(seed_runs) <- NULL
total_seconds <- proc.time()[["elapsed"]] - t_all

cat("\n==== Study B (CIA arm): genetic matching ====\n")
cat("standardized differences (matched):\n"); print(round(smd_gm, 4))
cat("variance ratios (matched):\n");          print(round(vr_gm, 4))
cat(sprintf("max |SMD|                 : %.4f\n", max(abs(smd_gm))))
cat("weight matrix diagonal    :\n"); print(signif(W, 4))
cat(sprintf("loss (smallest p-value)   : PS alone %.6f   search start row %.6f   genetic matching %.6f\n",
            loss_ps, loss_start, loss_gm))
cat(sprintf("adopters %d, distinct controls used %d\n", sum(obs$D), n_ctrl))
cat(sprintf("ATT genetic matching      : %.4f  Abadie-Imbens SE %.4f\n", att$est, att$se))
cat(sprintf("true ATT (CIA)            : %.4f   (estimate - truth) / SE = %.2f\n",
            true_att, (att$est - true_att) / att$se))
cat(sprintf("PS alone (same Match)     : max |SMD| %.4f  ATT %.4f  SE %.4f  (est - truth)/SE %.2f  controls %d\n",
            ps_only$max_abs_smd, ps_only$est, ps_only$se, ps_only$bias_in_se, ps_only$n_matched_controls))
cat("seed runs (first row = main run):\n"); print(seed_runs, digits = 4)
cat(sprintf("GenMatch search, main run : %.1f s;  all four searches and matching: %.1f s\n",
            main$seconds, total_seconds))

saveRDS(list(smd = smd_gm, vr = vr_gm, att = att, W = W,
             loss = list(ps_only = loss_ps, genmatch = loss_gm, start_row = loss_start),
             n_treated = sum(obs$D), n_matched_controls = n_ctrl,
             settings = SETTINGS, ps_only = ps_only, seed_runs = seed_runs),
        "res_genmatch.rds")
