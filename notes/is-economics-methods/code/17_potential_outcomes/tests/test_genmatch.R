# tests/test_genmatch.R
# Genetic matching on the CIA arm (12_genmatch.R -> res_genmatch.rds) and its gm_ keys in
# numbers_added.json. Run from the code directory:  Rscript tests/test_genmatch.R
#
# Part 1 is the Task 14b brief's test. Thresholds and directions were fixed before the first
# run of 12_genmatch.R and are never changed after a run. Where they come from:
#   (a) max |standardized difference| after genetic matching < 0.1. The 0.1 line is the
#       chapter's balance reference (section 4.6, the dashed line of the Love plot). Why the
#       method should clear it: its loss is the smallest p-value of paired t and KS tests on
#       the seven covariates over about 2,800 matched pairs; a paired t test with that many
#       pairs gives p < 0.05 once a mean gap reaches roughly 0.05 to 0.1 of a standard
#       deviation, so a search that pushes the smallest p-value up pushes every mean gap well
#       inside 0.1. Both of its starting points (Mahalanobis, W = I; propensity score alone)
#       are 1:1 matchings of the kind that already reach max |SMD| 0.037 in 07_balance.R.
#   (b) loss after genetic matching >= loss of propensity-score-only matching (the brief's
#       assertion, kept unchanged). What the search guarantees by construction is (b'):
#   (b') loss after genetic matching >= loss of the search's score-only starting row. The
#       search maximises this loss (lexically, smallest p-value first), rgenoud keeps the best
#       individual of every generation, and the row (1000, 0, ..., 0) is put into the first
#       generation through starting.values, so the search can only end at or above the loss
#       of that row as GenMatch evaluates it. That evaluation adds the package's ridge
#       (1.49e-8 on every diagonal entry), which breaks one tie in the score: the row's loss
#       (loss$start_row, 0.091294) is a hair below the loss of a separate score-only match
#       that keeps the tie (loss$ps_only, 0.091394). (b) therefore holds here but is not
#       guaranteed by construction; (b') is. No tolerance in either.
#   (c) the estimate and its standard error are single finite numbers (se > 0).
#   (d) every gm_ key of numbers_added.json equals the value in res_genmatch.rds to 1e-12.
#   (e) Fix round 1 (controller ruling, fixed before any of these runs): the search is
#       repeated with three further seed triples (151211-3, 151221-3, 151231-3), same data
#       and settings; in every one of the four runs max |SMD| < 0.1 (as (a)) and the loss
#       >= loss$start_row (as (b'), the same starting row in every run). No assertion on the
#       estimates of the seed runs.
# Deliberately no assertion about the distance of the estimate from the true ATT 0.254:
# genetic matching improves the balance measure it is told to optimise; whether that
# lowers bias is a separate question, reported (in standard errors), not tested.
#
# Part 2 adds guards that keep Part 1 from passing vacuously.

## ---- Part 1: the brief ------------------------------------------------------------------
g <- readRDS("res_genmatch.rds")
stopifnot(max(abs(g$smd)) < 0.1)                                                   # (a)
stopifnot(g$loss$genmatch >= g$loss$ps_only)                                       # (b)
stopifnot(length(g$loss$start_row) == 1L, g$loss$genmatch >= g$loss$start_row)    # (b')
stopifnot(is.numeric(g$att$est), length(g$att$est) == 1L, is.finite(g$att$est),
          is.numeric(g$att$se),  length(g$att$se)  == 1L, is.finite(g$att$se), g$att$se > 0)   # (c)
sr <- g$seed_runs
stopifnot(is.data.frame(sr), nrow(sr) == 4L, all(sr$max_abs_smd < 0.1),
          all(sr$loss >= g$loss$start_row))                                        # (e)
j <- jsonlite::read_json("numbers_added.json")
gm <- c(setNames(as.list(g$smd), paste0("gm_smd_", names(g$smd))),
        list(gm_max_abs_smd = max(abs(g$smd))),
        setNames(as.list(g$vr[c("size", "dig", "eff")]), paste0("gm_vr_", c("size", "dig", "eff"))),
        list(gm_att_est = g$att$est, gm_att_se = g$att$se,
             gm_loss_ps_only = g$loss$ps_only, gm_loss_genmatch = g$loss$genmatch,
             gm_n_treated = g$n_treated, gm_n_matched_controls = g$n_matched_controls),
        setNames(as.list(g$W), paste0("gm_w_", names(g$W))),
        list(gm_loss_start_row = g$loss$start_row,
             gm_ps_max_abs_smd = g$ps_only$max_abs_smd, gm_ps_att_est = g$ps_only$est,
             gm_ps_att_se = g$ps_only$se, gm_ps_n_matched_controls = g$ps_only$n_matched_controls,
             gm_seeds_n = nrow(sr), gm_seeds_n_limit_reached = sum(sr$limit_reached),
             gm_seeds_max_abs_smd_min = min(sr$max_abs_smd), gm_seeds_max_abs_smd_max = max(sr$max_abs_smd),
             gm_seeds_loss_min = min(sr$loss), gm_seeds_loss_max = max(sr$loss),
             gm_seeds_att_est_min = min(sr$est), gm_seeds_att_est_max = max(sr$est),
             gm_seeds_bias_in_se_min = min(sr$bias_in_se), gm_seeds_bias_in_se_max = max(sr$bias_in_se)))
stopifnot(all(names(gm) %in% names(j)))
stopifnot(all(abs(unlist(j[names(gm)]) - unlist(gm)) < 1e-12))                   # (d)
# the bias keys are the estimate minus the true ATT of the CIA arm, and that over the SE
att <- readRDS("northwind.rds")$truths$true_ATT_cia
stopifnot(abs(j$gm_bias - (g$att$est - att)) < 1e-12,
          abs(j$gm_bias_in_se - (g$att$est - att) / g$att$se) < 1e-12,
          abs(j$gm_ps_bias_in_se - (g$ps_only$est - att) / g$ps_only$se) < 1e-12,
          abs(g$ps_only$bias_in_se - (g$ps_only$est - att) / g$ps_only$se) < 1e-12,
          all(abs(sr$bias_in_se - (sr$est - att) / sr$se) < 1e-12))
# no gm_ key in the file that this test does not check
stopifnot(setequal(grep("^gm_", names(j), value = TRUE), c(names(gm), "gm_bias", "gm_bias_in_se", "gm_ps_bias_in_se")))

## ---- Part 2: guards -----------------------------------------------------------------------
covs <- c("size", "dig", "eff", "indA", "indB", "indC", "indD")
stopifnot(identical(names(g$smd), covs), identical(names(g$vr), covs),
          all(is.finite(g$smd)), all(is.finite(g$vr)), all(g$vr > 0))
stopifnot(identical(names(g$W), c("ps", "size", "dig", "eff", "indB", "indC", "indD")),
          all(is.finite(g$W)), all(g$W >= 0), any(g$W > 0))
for (v in c(g$loss$ps_only, g$loss$genmatch, g$loss$start_row)) stopifnot(is.numeric(v), length(v) == 1L, v >= 0, v <= 1)
d <- readRDS("northwind.rds")
stopifnot(g$n_treated == sum(d$obs$D_cia), g$n_matched_controls >= 1,
          g$n_matched_controls <= sum(d$obs$D_cia == 0))
s <- g$settings
stopifnot(all(c("pop.size", "max.generations", "wait.generations", "hard.generation.limit",
                "set.seed", "unif.seed", "int.seed") %in% names(s)))
used <- c(20260711, 101, 202, 150601, 150701, 150901, 150902, 1010, 161101, 161201, 161301)  # seeds of chapters 17 and 18
stopifnot(!any(c(s$set.seed, s$unif.seed, s$int.seed) %in% used),
          length(unique(c(s$set.seed, s$unif.seed, s$int.seed))) == 3L)
stopifnot(is.null(g$seconds))                                   # no wall-clock field (fix round 1)
# the main run is the first seed run; the four seed triples are the fixed ones, all distinct
stopifnot(identical(names(sr), c("set_seed", "unif_seed", "int_seed", "generations", "limit_reached",
                                 "max_abs_smd", "loss", "est", "se", "bias_in_se", "n_matched_controls")),
          sr$set_seed == c(151201, 151211, 151221, 151231), sr$unif_seed == sr$set_seed + 1,
          sr$int_seed == sr$set_seed + 2, !any(unlist(sr[, 1:3]) %in% used),
          abs(sr$max_abs_smd[1] - max(abs(g$smd))) < 1e-15, sr$loss[1] == g$loss$genmatch,
          sr$est[1] == g$att$est, sr$se[1] == g$att$se, sr$n_matched_controls[1] == g$n_matched_controls,
          is.logical(sr$limit_reached), all(sr$generations >= 1), all(sr$generations <= s$max.generations + 1))
stopifnot(g$ps_only$max_abs_smd >= 0, is.finite(g$ps_only$est), g$ps_only$se > 0,
          g$ps_only$n_matched_controls >= 1)

cat("test_genmatch: OK\n")
