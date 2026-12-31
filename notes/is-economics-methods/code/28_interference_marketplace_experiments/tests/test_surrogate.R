# tests/test_surrogate.R
# The conclusions of Section 6.8 (block "surrogate"), checked against the files 09_surrogate.R writes.
# Run from the code directory:  Rscript tests/test_surrogate.R
#
# Every threshold below was fixed from the design (closed forms of surrogate_fns.R) before the first run of 09:
#   BAND      0.002: nominal 95% intervals with at least 1,000 users per group; the t against normal critical value
#             costs about 0.0003, the Monte Carlo error is 0.0002
#   Z         4.5 Monte Carlo or sampling standard errors for a comparison with an exact value
#   BOOT_TOL  0.02: relative distance of the bootstrap from the analytic standard error, the distance the page states (Monte
#             Carlo error 0.004; set to 0.05 before the first run and tightened afterwards to agree with the page)
source("surrogate_fns.R")
BAND <- 0.002; Z <- 4.5; BOOT_TOL <- 0.02
r <- readRDS("res_surrogate.rds"); base <- readRDS("vela_surrogate.rds"); ex <- r$exact; mc <- r$mc
near <- function(a, b, tol = 1e-9) all(abs(unlist(a) - unlist(b)) <= tol * pmax(1, abs(unlist(b))))
x <- function(k, v) ex[[paste0("case", k, "_", v)]]
stopifnot(r$par$R == 1000000L, nrow(base$E) == 20000L, sum(base$E$d) == 10000L, sum(base$E$lab) == 2000L, nrow(base$H) == 5000L)

## registered estimates regenerate from the stored draws
for (k in 1:4) {
  s <- surrogate_case(base, k); ix <- index_est(s$E, s$H, c("x", "w1"))
  stopifnot(near(ix[c("est", "se", "se_fixed")], r$reg[[k]]$index_w1[c("est", "se", "se_fixed")]),
            near(corrected_est(s$E, drop(as.matrix(s$E[, c("x", "w1")]) %*% ix$psi)), r$reg[[k]]$corrected_w1))
  for (e in c("direct", "corrected_w1", "corrected_w12", "followed")) stopifnot(abs(r$reg[[k]][[e]]$est - x(k, "w1")$tau) < Z * r$reg[[k]][[e]]$se)
  for (v in c("w1", "w12")) stopifnot(abs(r$reg[[k]][[paste0("index_", v)]]$est - x(k, v)$limit) < Z * r$reg[[k]][[paste0("index_", v)]]$se)
}

## surrogacy holds (case 1): the index is unbiased and more precise than the twelve-week experiment of the same size,
## and its precision needs a history above the break-even size
stopifnot(near(x(1, "w1")$bias, 0), x(1, "w1")$sd < x(1, "w1")$sd_direct, x(1, "w12")$sd < x(1, "w1")$sd_direct, r$par$n_his > x(1, "w1")$n_break_even,
          near(r$history$inf$sd / x(1, "w1")$sd_direct, sqrt(x(1, "w1")$r2)))       # known index: the ratio is the root of R squared
## a channel or a cause outside the surrogates: the bias of the closed form; the second surrogate removes it in cases 2 and 4, not in 3
stopifnot(near(sapply(1:4, function(k) x(k, "w1")$bias), c(0, 3, 3.6, 10)), near(sapply(1:4, function(k) x(k, "w12")$bias), c(0, 0, 3.6, 0)))
## paradox (case 4): the pass raises the surrogate, surrogate and outcome are positively related in the history and in each arm, the long-run effect is negative
s <- surrogate_case(base, 4)
stopifnot(r$reg[[4]]$effect_w1$est > 0, r$reg[[4]]$index_w1$psi[["w1"]] > 0, cor(s$H$w1, s$H$y) > 0,
          all(sapply(0:1, function(a) cor(s$E$w1[s$E$d == a], s$E$y[s$E$d == a])) > 0), x(4, "w1")$tau < 0, x(4, "w1")$limit > 0)
## twelve-week data: the coefficient on d given the surrogates estimates minus the bias of the index
for (k in 1:4) for (v in c("w1", "w12")) { ck <- r$check[[paste0("case", k, "_", v)]]; stopifnot(abs(ck$est + x(k, v)$bias) < Z * ck$se) }

## Monte Carlo: bias and standard deviation agree with the closed forms
for (k in 1:4) {
  m <- mc[[k]]; sd_of <- c(index_w1 = x(k, "w1")$sd, index_w12 = x(k, "w12")$sd, direct = x(k, "w1")$sd_direct, followed = x(k, "w1")$sd_followed,
                           corrected_w1 = x(k, "w1")$sd_corrected, corrected_w12 = x(k, "w12")$sd_corrected)
  b_of <- c(x(k, "w1")$bias, x(k, "w12")$bias, 0, 0, 0, 0)
  stopifnot(all(abs(m[names(sd_of), "bias"] - b_of) < Z * m[names(sd_of), "bias_mcse"]), all(abs(m[names(sd_of), "sd"] - sd_of) < Z * m[names(sd_of), "sd_mcse"]))
  ## coverage of the long-run effect: every unbiased estimator with the right standard error, in every case
  ok <- c("direct", "followed", "corrected_w1", "corrected_w12", if (k == 1) "index_w1", if (k != 3) "index_w12")
  stopifnot(all(abs(m[ok, "cover"] - 0.95) < BAND))
  ## the biased indexes almost never cover it
  bad <- c(if (k != 1) "index_w1", if (k == 3) "index_w12"); stopifnot(all(m[bad, "cover"] < 0.01))
  ## the standard error that treats the index as known is too small by the predicted amount, and the reason is the estimated index:
  ## with the index known the same formula covers its limit at the nominal rate
  for (v in c("w1", "w12")) {
    pred <- 2 * pnorm(qnorm(0.975) * x(k, v)$sd_fixed / x(k, v)$sd) - 1
    stopifnot(abs(m[paste0("index_naive_", v), "cover_limit"] - pred) < 0.003, pred < 0.93,
              abs(m[paste0("known_", v), "cover_limit"] - 0.95) < BAND, abs(m[paste0("index_", v), "cover_limit"] - 0.95) < BAND)
  }
}
## the corrected estimate is more precise than the followed users alone and less precise than following everyone
for (k in 1:4) stopifnot(x(k, "w1")$sd_corrected < x(k, "w1")$sd_followed, x(k, "w1")$sd_corrected > x(k, "w1")$sd_direct)
## index minus corrected estimate: the two ratios the page prints (case 4 and case 2, index on spend; added after the first run)
gap <- function(k) x(k, "w1")$bias / x(k, "w1")$sd_gap
stopifnot(round(gap(4), 1) == 5.2, round(gap(2), 1) == 1.6, pnorm(gap(2) - qnorm(0.975)) < 0.5, pnorm(gap(4) - qnorm(0.975)) > 0.99)
## resampling both samples reproduces the analytic standard error
stopifnot(abs(r$boot[["se"]] / r$reg[[1]]$index_w1$se - 1) < BOOT_TOL, r$boot[["se"]] > r$reg[[1]]$index_w1$se_fixed * (1 + BOOT_TOL))

## the code printed in Section 6.8 (10_surrogate_page.R) gives the registered numbers of case 2
page <- new.env(); invisible(capture.output(sys.source("10_surrogate_page.R", envir = page)))
stopifnot(near(page$est, r$reg[[2]]$index_w1$est), near(page$se, r$reg[[2]]$index_w1$se), near(page$se_fixed, r$reg[[2]]$index_w1$se_fixed),
          near(page$corrected, c(r$reg[[2]]$corrected_w1$est, r$reg[[2]]$corrected_w1$se)))
cat("test_surrogate: OK\n")
