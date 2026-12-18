# tests/test_added_fns.R
# Helpers of the Task 29 additions (added_fns.R). Run from the code directory:
#   Rscript tests/test_added_fns.R
# Seeds: none (gen_kestrel is checked against the chapter's own seed 11 and kestrel_panel.rds).
source("added_fns.R")
p <- readRDS("dgp_params.rds")

## ---- long_from_short on a hand-computed toy (brief) ---------------------------------------------
# cohort g = 4, periods 1..3 before treatment; group means of Y:
#   treated: 1, 3, 4      control: 0, 1, 1
# short (varying base) t = 2: (3 - 1) - (1 - 0) = 1;  t = 3: (4 - 3) - (1 - 1) = 1
# long (base g - 1 = 3)  t = 1: (1 - 4) - (0 - 1) = -2;  t = 2: (3 - 4) - (1 - 1) = -1;  t = 3: 0
stopifnot(isTRUE(all.equal(long_from_short(c(1, 1)), c(-2, -1, 0), tolerance = 0)))
stopifnot(isTRUE(all.equal(long_from_short(c(0.5, -2, 3)), c(-1.5, -1, -3, 0), tolerance = 0)))
stopifnot(identical(long_from_short(numeric(0)), 0))

## ---- equiv_tost (brief) ----------------------------------------------------------------------------
b <- c(0.010, -0.004, 0.002); V <- diag(c(0.005, 0.006, 0.004)^2)
big <- equiv_tost(b, V, margin = 1e6); zero <- equiv_tost(b, V, margin = 0)
stopifnot(isTRUE(big$reject_nonequiv), isFALSE(zero$reject_nonequiv), zero$p >= 0.5)
# the IU p-value is the largest one-sided p-value
mid <- equiv_tost(b, V, margin = 0.02)
stopifnot(abs(mid$p - max(c(mid$p_upper, mid$p_lower))) < 1e-15, mid$reject_nonequiv == (mid$p < 0.05))
# by hand, coefficient 1: p_upper = Phi((0.010 - 0.02)/0.005) = Phi(-2); p_lower = Phi((-0.02 - 0.010)/0.005)
stopifnot(abs(mid$p_upper[1] - pnorm(-2)) < 1e-15, abs(mid$p_lower[1] - pnorm(-6)) < 1e-15)
# the folded-normal version (Dette and Schumann 2024, eq. 4.4) is never more conservative than TOST
fo <- equiv_iu_folded(b, V, margin = 0.02)
stopifnot(all(fo$p_k <= mid$p_k + 1e-15))

## ---- gen_kestrel is the chapter's DGP --------------------------------------------------------------
kp <- readRDS("kestrel_panel.rds"); g11 <- gen_kestrel(p, 11)
stopifnot(identical(dim(g11)[1], nrow(kp)), max(abs(g11$lgmv - kp$lgmv)) < 1e-12,
          max(abs(g11$tau_true - kp$tau_true)) < 1e-12, identical(g11$D, kp$D), identical(g11$g, kp$g))
# the extra trend enters only the ever-treated cities' Y(0)
g11t <- gen_kestrel(p, 11, slopes = cohort_slopes(0.001))
dd <- g11t$lgmv - g11$lgmv
stopifnot(all(abs(dd[g11$g == 0]) < 1e-15), abs(max(dd[g11$g == 13]) - 0.003 * 36) < 1e-12)

## ---- the margin is a function of the DGP constants only (G24) ---------------------------------------
for (f in list(eq_margin, eq_margin_alt, expected_cohort_att)) {
  body_txt <- paste(deparse(f), collapse = "\n")
  stopifnot(identical(names(formals(f)), "p"),
            !grepl("readRDS|readLines|read\\.|read_|\\bload\\(|\\bfile\\(|\\bscan\\(|\\.rds|\\.csv|kestrel|fread", body_txt))
}
ea <- expected_cohort_att(p)
stopifnot(length(ea) == 3, all(diff(ea) < 0), abs(eq_margin(p) - 0.5 * min(ea)) < 1e-15)
# the expected multiplier is 1 up to the truncation at 0.5 (five sd below the mean)
stopifnot(abs(ea[["g25"]] / (mean(c(seq(0.015, 0.020, length.out = 6),
                                     0.020 + 0.12 * (1:6) / 7)) + 0.008) - 1) < 1e-6)

## ---- cs_pre_dynamic: the covariance diagonal is did's own SE ------------------------------------------
u <- cs_pre_dynamic(kp, "lgmv", "notyettreated", "universal")
ok <- !is.na(u$se)
stopifnot(max(abs(u$se[ok] - sqrt(diag(u$V))[ok])) < 1e-12)


## ---- fix round 1: pm_point, its multiplicity weights, eq_min_margin -------------------------------------
# toy: 2 treated cities adopting at t = 3 (cohort 3), 1 adopting at t = 4, 1 never; lead 0 only, lag window
# irrelevant (all histories zero before adoption). Y by city (rows) and t = 1..4 (columns):
toy <- data.table(city_id = rep(1:4, each = 4), month = rep(1:4, 4), g = rep(c(3, 3, 4, 0), each = 4),
                  lgmv = c(0, 1, 3, 3,   0, 1, 4, 4,   0, 2, 2, 5,   0, 1, 1, 2))
toy[, D := as.integer(g > 0 & month >= g)]
# cohort 3, lead 0: treated diffs Y3 - Y2 = 2, 3; controls (cities 3, 4, untreated at 3): 0, 0 -> 2.5 each
# cohort 4, lead 0: treated diff Y4 - Y3 = 3; control city 4: 1 -> 2. Mean over 3 treated: (2 + 3 + 2) / 3
stopifnot(abs(pm_point(toy, leads = 0)$leads - 7 / 3) < 1e-15)
# multiplicity 2 on city 1 = city 1 counted twice as treated: (2 + 2 + 3 + 2) / 4
stopifnot(abs(pm_point(toy, leads = 0, m = c(2, 1, 1, 1))$leads - 9 / 4) < 1e-15)
# multiplicity 2 on control city 4: cohort 3 control mean (0 + 2 * 0) / 3 = 0 (unchanged); cohort 4: 1
stopifnot(abs(pm_point(toy, leads = 0, m = c(1, 1, 1, 2))$leads - 7 / 3) < 1e-15)
# a cohort whose matched set is empty in a resample drops out
stopifnot(abs(pm_point(toy, leads = 0, m = c(1, 1, 1, 0))$leads - 2.5) < 1e-15)
# eq_min_margin: max_k |b_k| + z_0.95 se_k
stopifnot(abs(eq_min_margin(b, V) - max(abs(b) + qnorm(0.95) * sqrt(diag(V)))) < 1e-15)

cat("test_added_fns: OK\n")
