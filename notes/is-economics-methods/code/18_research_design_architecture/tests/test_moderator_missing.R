# tests/test_moderator_missing.R
# Blocks X (interaction terms) and R (missing data) of chapter 18: the functions of
# moderator_missing_fns.R against lm(), brute force and closed forms; the statements of Theorems 5 to 8
# on numbers; and the conclusions the text draws from res_interaction.rds, res_missing.rds and
# res_missing_mc.rds. Thresholds come from the design (truths, exact limits, standard errors).
# Run from the code directory:  Rscript tests/test_moderator_missing.R   (about 20 seconds)
source("moderator_missing_fns.R")
near <- function(a, b, tol = 1e-8) all(abs(unname(unlist(a)) - unname(unlist(b))) <= tol)
hc2 <- function(f) sandwich::vcovHC(f, type = "HC2")

## ---- block X: functions ----------------------------------------------------------------
set.seed(1)
X <- gen_X(2000); f <- lm(sales ~ tool * tenure, data = X)
stopifnot(sum(X$tool) == 1000, all(X$tenure >= 0 & X$tenure <= 60), near(X$sales - X$y0, X$tool * (1500 - 1.5 * (X$tenure - 20)^2)))
e <- effect_at(f, c(0, 17, 60))
L3 <- cbind(0, 1, 0, c(0, 17, 60))                        # the contrast b1 + b3 x in lm()'s order of terms
stopifnot(near(e$est, L3 %*% coef(f)), near(e$se, sqrt(diag(L3 %*% hc2(f) %*% t(L3)))))
# centring changes the coefficient on the treatment to the effect at the centre, and nothing else
fc <- lm(sales ~ tool * I(tenure - 17), data = X)
stopifnot(near(coef(fc)[["tool"]], e$est[2], 1e-7), near(sqrt(hc2(fc)["tool", "tool"]), e$se[2], 1e-7),
          near(coef(fc)[4], coef(f)[4]), near(fitted(fc), fitted(f), 1e-6))
# without the term tenure the product takes the slope of the treated arm, b2 + b3; without the term tool
# the two lines meet at zero
fn <- lm(sales ~ tool + tool:tenure, data = X)
stopifnot(near(coef(fn)[["tool:tenure"]], coef(f)[["tenure"]] + coef(f)[["tool:tenure"]], 1e-7),
          near(coef(fn)[["(Intercept)"]], mean(X$sales[X$tool == 0]), 1e-6))
# a bin's estimate is the interaction regression inside the bin, evaluated at its midpoint
b <- bin_effects(X$sales, X$tool, X$tenure, c(0, 20, 40, 60)); s <- X$tenure > 20 & X$tenure <= 40
fb <- lm(sales ~ tool * tenure, data = X[s, ])
stopifnot(near(b[2, c("est", "se")], effect_at(fb, 30)[c("est", "se")], 1e-6), b[2, "treated"] == sum(X$tool[s]), sum(b[, 2:3]) == 2000)
d0 <- X$tool * (X$tenure < 40)
stopifnot(is.na(bin_effects(X$y0, d0, X$tenure, c(0, 20, 40, 60))[3, "est"]))
# the variance of a fitted line of one arm: sigma^2 / N (1 + (x - xbar)^2 / s^2)
a1 <- lm(sales ~ tenure, data = X[X$tool == 1, ]); t1 <- X$tenure[X$tool == 1]
stopifnot(near(predict(a1, data.frame(tenure = 50), se.fit = TRUE)$se.fit^2,
               sigma(a1)^2 / 1000 * (1 + (50 - mean(t1))^2 / mean((t1 - mean(t1))^2)), 1e-6))
# the linearity test: 2 (bins - 1) restrictions, right size when the effect is linear
rej <- replicate(400, { n <- 1200; x <- runif(n, 0, 60); d <- sample(rep(0:1, n / 2))
  y <- 0.02 * (x - 25)^2 + d * (3 - 0.1 * x) + rnorm(n, sd = 3); linearity_test(y, d, x, c(0, 20, 40, 60)) })
stopifnot(all(rej["df", ] == 4), mean(rej["p", ] < 0.05) > 0.02, mean(rej["p", ] < 0.05) < 0.09)
# Theorem 5: exact limits against least squares on a fine grid; and the example of a constant effect with the
# baseline x^2 and a covariate that is N(0, 1) in one arm and N(1, 1) in the other: slopes 0 and 2
g <- (seq_len(60000) - 0.5) / 1000; lim <- limits_X()
stopifnot(near(lim$linear, coef(lm(tau_x(g) ~ g)), 1e-4), near(lim$variant, coef(lm(tau_x(g[g < 40]) ~ g[g < 40])), 1e-4),
          near(lim$linear, c(1800, -30)), near(lim$variant, c(1300, 0)), near(lim$bins, c(1300, 1300, 100)), near(lim$ate, 900),
          near(lim$ate, mean(tau_x(g)), 1e-4))
u <- seq(-10, 11, by = 0.001); sl <- function(m) coef(lm(u^2 ~ u, weights = dnorm(u, m)))[["u"]]
stopifnot(near(c(sl(0), sl(1)), c(0, 2), 1e-6))

## ---- block X: conclusions of Section 6.8 --------------------------------------------------
r <- readRDS("res_interaction.rds"); M <- r$main; V <- r$variant; z <- qnorm(0.975)
at <- function(t, x) t[t$x == x, ]
lin <- function(x, l) l[["at0"]] + l[["slope"]] * x
stopifnot(all(abs(M$effects$est - lin(M$effects$x, r$limits$linear)) < 4 * M$effects$se),
          all(abs(V$effects$est - lin(V$effects$x, r$limits$variant)) < 4 * V$effects$se))
# the product term is significant and negative; the linear model misses the truth at both ends
stopifnot(M$coef["tool:tenure", "est"] / M$coef["tool:tenure", "se"] < -z, at(M$effects, 0)$lo > 900, at(M$effects, 60)$lo > -900,
          at(M$effects, 0)$truth == 900, at(M$effects, 60)$truth == -900)
# the bins are within four standard errors of the truth and the linear effect is rejected
stopifnot(all(abs(M$bins[, "est"] - M$bins[, "truth"]) < 4 * M$bins[, "se"]), M$test[["df"]] == 4, M$test[["p"]] < 0.05)
# leaving out the term tenure turns the sign of the product
stopifnot(r$no_tenure["tool:tenure", "est"] > z * r$no_tenure["tool:tenure", "se"])
# variant: no treated merchant from 40 months on, so no estimate there, while the linear model reports a
# positive and significant effect at 60 months, where the truth is negative; the product is insignificant
stopifnot(V$bins[3, "treated"] == 0, is.na(V$bins[3, "est"]), at(V$effects, 60)$lo > 0, max(r$data$tenure[r$data$tool_v == 1]) < 40,
          abs(V$coef["tool:tenure", "est"]) < z * V$coef["tool:tenure", "se"], near(V$bins[1:2, "est"], M$bins[1:2, "est"]))

## ---- block R: functions ----------------------------------------------------------------
set.seed(2)
d <- gen_R(3000, miss$mar); k <- d$r == 1
stopifnot(all(is.na(d$x) == !k), all(d$x[k] == d$x_full[k]))
fcc <- lm(y ~ d + x, data = d); a <- simple_fits(d); xm <- ifelse(k, d$x, mean(d$x, na.rm = TRUE))
cmp <- function(row, f) near(row, c(coef(f)[2], sqrt(hc2(f)[2, 2])), 1e-7)
stopifnot(cmp(a["cc", ], fcc), cmp(a["full", ], lm(y ~ d + x_full, data = d)), cmp(a["no_x", ], lm(y ~ d, data = d)),
          cmp(a["mean", ], lm(y ~ d + xm, data = d)), cmp(a["indicator", ], lm(y ~ d + xm + is.na(x), data = d)))
# weighting: glm() and lm() give the same estimate; the standard error agrees with the sandwich of the stacked
# estimating equations (they differ only in how the information of the logit is estimated), and the
# derivative of the weighted equations with respect to the logit coefficients is minus their product with the score
w <- ipw(d); gl <- glm(r ~ y + d, binomial, data = d); ph <- fitted(gl); fw <- lm(y ~ d + x, data = d, weights = ifelse(k, 1 / ph, 0))
stopifnot(near(w[["est"]], coef(fw)[["d"]], 1e-6))
Q <- cbind(1, d$y, d$d); W3 <- cbind(1, d$d, ifelse(k, d$x, 0)); ee <- ifelse(k, d$y - W3 %*% coef(fw), 0)
s <- W3 * drop(ee * d$r / ph); S <- Q * (d$r - ph)
D21 <- -crossprod(W3 * drop(ee * d$r / ph * (1 - ph)), Q); stopifnot(near(D21, -crossprod(s, S), 1e-6))
A1 <- rbind(cbind(-crossprod(W3 * (d$r / ph), W3), D21), cbind(matrix(0, 3, 3), -crossprod(Q * (ph * (1 - ph)), Q)))
Vs <- solve(A1) %*% crossprod(cbind(s, S)) %*% t(solve(A1))
stopifnot(abs(w[["se"]] / sqrt(Vs[2, 2]) - 1) < 0.03, w[["se"]] <= w[["se_known"]])
# multiple imputation: the combining rule, and a normal posterior by simulation as a check of Theorem 8:
# theta | data ~ N(E, W + B) when theta | mis ~ N(mis, W) and mis | data ~ N(E, B)
m <- mi(d, 20); stopifnot(near(m[["se"]]^2, m[["within"]] + 1.05 * m[["between"]], 1e-12), m[["single_se"]] < m[["se"]])
mis <- rnorm(2e5, 3, 0.5); th <- rnorm(2e5, mis, 1.2); stopifnot(abs(var(th) - (1.2^2 + 0.5^2)) < 0.03)
# exact limits against one large sample per rule (400,000 merchants)
g <- grid_R(0.1); stopifnot(abs(sum(g$p) - 1) < 1e-10)
set.seed(3)
for (nm in names(miss)) {
  z4 <- gen_R(4e5, miss[[nm]]); l <- limits_R(miss[[nm]], g)
  est <- rbind(simple_fits(z4), ipw = ipw(z4)[1:2], mi_no_y = mi(z4, 5, FALSE)[1:2], mi = mi(z4, 5)[1:2])
  stopifnot(all(abs(est[, "est"] - l[rownames(est)]) < 4.5 * est[, "se"]), abs(mean(z4$r) - l[["share"]]) < 0.004)
}
# Theorem 7: the closed forms equal the limits under mcar; no bias when the treatment is randomized and
# the recording depends only on the covariate
t7 <- theorem7(0.6); l <- limits_R(miss$mcar, g)
stopifnot(near(c(l[["mean"]], l[["indicator"]], l[["mi_no_y"]]), c(t7[["mean"]], t7[["mean"]], t7[["mi_no_y"]]), 1e-7), t7[["mean"]] > t7[["mi_no_y"]])
n <- 4e5; dr <- rbinom(n, 1, 0.5); xr <- rnorm(n); yr <- 20 + dr + 2 * xr + rnorm(n, sd = 3); rr <- rbinom(n, 1, plogis(0.5 + xr)) == 1
fr <- lm(yr ~ dr + ifelse(rr, xr, mean(xr[rr])) + rr); stopifnot(abs(coef(fr)[[2]] - 1) < 4 * sqrt(diag(vcov(fr)))[[2]])

## ---- block R: conclusions of Section 6.9 ----------------------------------------------------
o <- readRDS("res_missing.rds"); Lm <- o$limits; mc <- readRDS("res_missing_mc.rds"); tb <- mc$table
stopifnot(near(Lm, t(sapply(miss, limits_R, g = g)), 1e-8), mc$R == 20000)
ok <- function(a, b) abs(a - b) < 1e-6
stopifnot(ok(Lm[, "full"], 1), ok(Lm[, "no_x"], 2.6), ok(Lm[c("mcar", "on_x"), "cc"], 1), ok(Lm[c("mcar", "mar"), c("ipw", "mi")], 1),
          Lm[c("mar", "both"), "cc"] < 0.95, Lm[c("on_x", "both"), c("ipw", "mi")] > 1.05,       # each method outside its assumption
          Lm[, c("mean", "indicator", "mi_no_y")] > 1.05)                                       # the three repairs, every rule
for (nm in names(tb)) {
  a <- tb[[nm]]; e <- setdiff(rownames(a), c("ipw_known", "single")); off <- Lm[nm, e] - 1
  stopifnot(all(abs(a[e, "mean"] - Lm[nm, e]) < ifelse(e == "ipw", 0.05, 0.02)))
  good <- e[abs(off) < 1e-6]; bad <- e[abs(off) > 0.3]
  stopifnot(all(a[good, "coverage"] > 0.93 & a[good, "coverage"] < 0.97), all(a[bad, "coverage"] < 0.90),
            a["single", "coverage"] < a["mi", "coverage"], abs(a["ipw_known", "mean_se"]) >= a["ipw", "mean_se"])
}
# under mar, imputation with the outcome is more precise than weighting
stopifnot(tb$mar["mi", "sd"] < tb$mar["ipw", "sd"])

cat("test_moderator_missing: OK\n")
