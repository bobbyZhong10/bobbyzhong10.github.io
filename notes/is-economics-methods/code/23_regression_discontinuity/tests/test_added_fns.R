# tests/test_added_fns.R
# Helpers of the Task 32 additions to chapter 23 (added_fns.R). Run from the code directory:
#   Rscript tests/test_added_fns.R
# Seeds: none new. The generators are checked against the chapter's own stored draws (aster_R1.rds,
# seed 101; aster_R1c.rds, seed 2101), which they must reproduce exactly.
source("added_fns.R")

## ---- placebo_cutoffs: brief toy (uniform data) ---------------------------------------------------
# x uniform on a fine grid over [0, 100], true cutoff 50: each side's 1/6, ..., 5/6 quantiles are
# 8.33, ..., 41.67 and 58.33, ..., 91.67; with h = 5 all ten are at least h from the cutoff
x_toy <- seq(0, 100, length.out = 10001)
pc <- placebo_cutoffs(x_toy, c = 50, h = 5)
stopifnot(is.numeric(pc), length(pc) == 10L, all(abs(pc - 50) >= 5), !is.unsorted(pc),
          sum(pc < 50) == 5L, sum(pc >= 50) == 5L)
stopifnot(max(abs(pc - c(50 * (1:5) / 6, 50 + 50 * (1:5) / 6))) < 0.01)
# a wider h drops the two points closest to the cutoff (41.67 and 58.33 lie 8.33 away)
pc9 <- placebo_cutoffs(x_toy, c = 50, h = 9)
stopifnot(length(pc9) == 8L, all(abs(pc9 - 50) >= 9))
# k sets the number of quantiles per side
stopifnot(length(placebo_cutoffs(x_toy, c = 50, h = 1, k = 3)) == 6L)

## ---- G24: candidate cutoffs come from the running variable's quantiles; the drop rule uses the main bandwidth ------------------------------------
# (a) the selection function has no outcome argument and its body reads no data
stopifnot(identical(names(formals(placebo_cutoffs)), c("x", "c", "h", "k")))
body_pc <- paste(deparse(placebo_cutoffs), collapse = "\n")
stopifnot(!grepl("readRDS|read_json|y_sharp|\\by\\b", body_pc))
# (b) in 09_placebo_cutoffs.R the cutoffs are computed (first call of placebo_cutoffs) before the
#     first code line that reads the outcome column y_sharp
src <- readLines("09_placebo_cutoffs.R", warn = FALSE)
code <- sub("#.*$", "", src)                          # strip comments
i_sel <- grep("placebo_cutoffs\\(", code)[1]
i_y <- grep("y_sharp", code)[1]
stopifnot(!is.na(i_sel), !is.na(i_y), i_sel < i_y)
# and the selection line itself mentions no outcome
stopifnot(!grepl("y_sharp|\\$y\\b", code[i_sel]))

## ---- binned_means ------------------------------------------------------------------------------------
y_toy <- 2 * x_toy + (x_toy >= 50)
b <- binned_means(x_toy, y_toy, c = 50, nbins = 7)
stopifnot(is.data.frame(b), nrow(b) == 14L, sum(b$side == "left") == 7L, sum(b$side == "right") == 7L,
          all(b$hi[b$side == "left"] <= 50), all(b$lo[b$side == "right"] >= 50), sum(b$n) == length(x_toy))
# a bin mean by hand: the first right-hand bin is [50, 50 + 50/7)
in1 <- x_toy >= 50 & x_toy < 50 + 50 / 7
r1 <- b[b$side == "right" & b$bin == 1L, ]
stopifnot(r1$n == sum(in1), abs(r1$y_mean - mean(y_toy[in1])) < 1e-12, abs(r1$x_mean - mean(x_toy[in1])) < 1e-12)
# an empty bin is kept (n = 0, mean NA), so the number of bins always equals the setting
b2 <- binned_means(c(1, 2, 9, 11, 19), c(1, 2, 3, 4, 5), c = 10, nbins = 4)
stopifnot(nrow(b2) == 8L, any(b2$n == 0L), all(is.na(b2$y_mean[b2$n == 0L])))

## ---- generators reproduce the chapter's stored draws ------------------------------------------------
R1 <- readRDS("aster_R1.rds")
g101 <- gen_R1(n = 12000, seed = 101)
stopifnot(identical(g101$x, R1$dat$score), identical(g101$y, R1$dat$y_sharp), identical(g101$d, R1$dat$D_sharp))
C <- readRDS("aster_R1c.rds")
g2101 <- gen_R1c_viol(n = 12000, seed = 2101, sort = FALSE)
stopifnot(identical(g2101$x, C$x), identical(g2101$y, C$y), identical(g2101$gmv_prev, C$gmv_prev),
          identical(g2101$tenure, C$tenure), identical(g2101$d, C$d), sum(g2101$moved_true) == 0L)
# sorting moves only sellers with a true score in [78, 80) and a > 0.2, to (80, 81]; the outcome and the
# covariates follow the true score, so they are identical to the unsorted draw
s2101 <- gen_R1c_viol(n = 12000, seed = 2101, sort = TRUE)
mv <- s2101$moved_true == 1L
stopifnot(any(mv), all(s2101$x_true[mv] >= 78 & s2101$x_true[mv] < 80), all(s2101$x[mv] > 80 & s2101$x[mv] <= 81),
          identical(s2101$x[!mv], C$x[!mv]), identical(s2101$gmv_prev, C$gmv_prev), identical(s2101$tenure, C$tenure),
          all(s2101$d == as.integer(s2101$x >= 80)), identical(s2101$y[!mv], C$y[!mv]),
          max(abs(s2101$y[mv] - C$y[mv] - 0.20)) < 1e-12)   # movers gain the badge (0.20) and nothing else

## ---- violation terms ----------------------------------------------------------------------------------
stopifnot(max(abs(band_steps(c(49.9, 50, 54.99, 55, 80, 95, 100), 0.2) - c(0, 0.2, 0.2, 0.4, 1.4, 2.0, 2.0))) < 1e-12,
          identical(colocated_step(c(79.99, 80, 90), 0.1), c(0, 0.1, 0.1)))

## ---- multiplicity: any rejection, raw and Holm ------------------------------------------------------
p <- c(0.004, 0.03, 0.2, 0.5)
stopifnot(isTRUE(any_reject(p, 0.05, "none")), isTRUE(any_reject(p, 0.05, "holm")),
          isFALSE(any_reject(c(0.02, 0.03, 0.2, 0.5), 0.05, "holm")), isTRUE(any_reject(c(0.02, 0.03, 0.2, 0.5), 0.05, "none")))

## ---- global polynomial jump equals the coefficient on D of the interacted regression -----------------
xt <- seq(0.01, 10, length.out = 500); yt <- sin(xt) + 0.5 * (xt >= 5) + 0.1 * cos(37 * xt)   # no random numbers
s <- (xt - 5) / max(abs(xt - 5))
ref <- unname(coef(lm(yt ~ I(xt >= 5) * poly(s, 4, raw = TRUE)))[2])
stopifnot(abs(poly_jump(xt, yt, c = 5, p = 4)$jump - ref) < 1e-10)

cat("test_added_fns: OK\n")
