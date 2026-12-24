# ------------------------------------------------------------------
# tests/test_state_dependence.R -- the state-dependence example of sections 1 and 6 (01_dgp.R, 02_estimate.R):
# the registered values against computations that use neither script. The panel facts are recounted; the stay
# rates and the likelihood of the two random-intercept logits are summed over the 1,024 choice patterns of ten
# months on a fine normal grid (the fee path is common to all merchants); the clustered standard error of the
# naive logit is built from the scores. Then the conclusions the text draws, and the printed digits.
# Run from the chapter code directory (tests/run_tests.R does this). A few seconds.
# ------------------------------------------------------------------
D <- readRDS("truth24.rds"); E <- readRDS("res24_estimate.rds")
source("numbers_def_added.R"); n <- collect_numbers32_added()
P <- as.data.frame(readRDS("cadence_panel.rds")); P <- P[order(P$merchant, P$month), ]
TT <- max(P$month); N <- max(P$merchant)
Y <- matrix(P$choiceA, N, TT, byrow = TRUE)
stopifnot(N == 5000, TT == 10, identical(P$dfee[1:TT], D$dfee))

## ---- panel facts: observed stay rate and share on A, months 2 to 10 ----
stopifnot(abs(mean(Y[, 2:TT] == Y[, 1:(TT - 1)]) - n$sd34_stay_rate) < 1e-15,
          abs(mean(Y[, 2:TT]) - n$sd34_share_A) < 1e-15, abs(n$sd34_stay_rate + n$sd34_switch_rate - 1) < 1e-15)

## ---- all choice patterns, and the log probability of the choices in `months` at each grid point of theta ----
pat <- as.matrix(expand.grid(rep(list(0:1), TT))); L <- 2 * pat - 1
z <- seq(-8, 8, length.out = 161); w <- dnorm(z); w <- w / sum(w)
logp <- function(k, months, base, beta, delta, sigma) {       # rows = patterns k, columns = grid points z
  lp <- matrix(0, length(k), length(z))
  for (t in months) {
    index <- base + beta * D$dfee[t] + if (t > 1) delta * L[k, t - 1] else 0
    lp <- lp + plogis((2 * pat[k, t] - 1) * outer(index, sigma * z, "+"), log.p = TRUE)
  }
  lp
}

## ---- exact stay rates of the four worlds (integrate() in 01_dgp.R, enumeration here) ----
stay <- rowMeans(pat[, 2:TT] == pat[, 1:(TT - 1)]); all_k <- seq_len(nrow(pat))
p_enum <- function(delta, sigma) as.vector(exp(logp(all_k, 1:TT, rep(0, length(all_k)), D$beta, delta, sigma)) %*% w)
stay_enum <- function(delta, sigma) sum(p_enum(delta, sigma) * stay)
stopifnot(abs(stay_enum(0, 0) - n$sd34_stay_none) < 1e-10, abs(stay_enum(0, D$sigma_theta) - n$sd34_stay_het) < 1e-10,
          abs(stay_enum(D$delta, 0) - n$sd34_stay_sd) < 1e-10,
          abs(stay_enum(D$delta, D$sigma_theta) - n$sd34_stay_both) < 1e-10)
# the observed stay rate is within two standard deviations (over panels of 5,000 merchants) of the exact rate with
# both channels on
sd_stay <- sqrt((sum(p_enum(D$delta, D$sigma_theta) * stay^2) - n$sd34_stay_both^2) / N)
stopifnot(abs(n$sd34_stay_rate - n$sd34_stay_both) < 2 * sd_stay)
stopifnot(n$sd34_stay_none < n$sd34_stay_het, n$sd34_stay_het < n$sd34_stay_sd, n$sd34_stay_sd < n$sd34_stay_both)

## ---- RE and CRE logit: maximum of the exactly integrated likelihood, and the SE from its full Hessian ----
cnt <- tabulate(as.vector(Y %*% 2^(0:(TT - 1))) + 1, nrow(pat)); k_obs <- which(cnt > 0)
nll <- function(par, cre) {
  base <- par[1] + if (cre) par[5] * pat[k_obs, 1] else rep(0, length(k_obs))
  -sum(cnt[k_obs] * log(exp(logp(k_obs, 2:TT, base, par[2], par[3], par[4])) %*% w))
}
for (m in c("re", "cre")) {
  cre <- m == "cre"; b <- E[[m]]$b; key <- function(x) n[[paste0("sd34_", m, "_", x)]]
  start <- unname(c(b[["(Intercept)"]], b[["dfee"]], b[["Lprev"]], key("sigma"), if (cre) b[["initA"]]))
  o <- optim(start * 0.9, nll, cre = cre, method = "BFGS", control = list(reltol = 1e-13), hessian = TRUE)
  se <- sqrt(diag(solve(o$hessian)))
  stopifnot(o$convergence == 0, abs(o$par[3] - key("delta")) < 2e-5, abs(o$par[2] - key("beta")) < 2e-5,
            abs(o$par[4] - key("sigma")) < 5e-5, abs(se[3] / key("se") - 1) < 1e-3)
}

## ---- naive logit: coefficients from glm.fit, SE clustered by merchant from the scores ----
e <- P[P$month >= 2, ]; X <- cbind(1, e$dfee, e$Lprev)
g <- glm.fit(X, e$choiceA, family = binomial()); mu <- g$fitted.values
A <- solve(crossprod(X, X * (mu * (1 - mu)))); U <- rowsum(X * (e$choiceA - mu), e$merchant)
stopifnot(abs(g$coefficients[3] - n$sd34_naive_delta) < 1e-8, abs(g$coefficients[2] - n$sd34_naive_beta) < 1e-8,
          abs(sqrt((A %*% crossprod(U) %*% A)[3, 3]) / n$sd34_naive_se - 1) < 1e-6)

## ---- derived numbers ----
for (m in c("naive", "re", "cre")) {
  key <- function(x) n[[paste0("sd34_", m, "_", x)]]
  stopifnot(abs(key("sc") - key("delta") / abs(key("beta"))) < 1e-12,
            abs(key("rel_pct") - 100 * (key("delta") / 0.9 - 1)) < 1e-10,
            abs(key("hi") - key("lo") - 2 * 1.96 * key("se")) < 1e-12)
}
stopifnot(n$sd34_true_delta == 0.9, n$sd34_true_beta == -0.55, n$sd34_true_sigma_theta == 1.4,
          abs(n$sd34_true_sc - 0.9 / 0.55) < 1e-12)

## ---- conclusions of 6.6: order of the estimates; only the CRE interval covers the true 0.90 ----
stopifnot(n$sd34_naive_delta > n$sd34_re_delta, n$sd34_re_delta > n$sd34_cre_delta)
stopifnot(n$sd34_naive_lo > 0.9, n$sd34_re_lo > 0.9, n$sd34_cre_lo < 0.9, n$sd34_cre_hi > 0.9)
stopifnot(n$sd34_naive_rel_pct > 50, n$sd34_re_rel_pct > 0, abs(n$sd34_cre_rel_pct) < n$sd34_re_rel_pct)

## ---- the printed digits, and the rows of the table in 6.6 when the page source is there ----
printed <- read.table(text = "
key            digits text
true_sc        2      1.64
stay_rate      3      0.792
switch_rate    3      0.208
share_A        3      0.466
stay_none      3      0.511
stay_het       3      0.634
stay_sd        3      0.710
stay_both      3      0.794
naive_delta    3      1.357
naive_se       3      0.015
naive_beta     3      -0.424
naive_sc       2      3.20
naive_rel_pct  0      51
re_delta       3      0.950
re_se          3      0.017
re_sigma       3      1.327
re_sc          2      1.79
re_rel_pct     0      6
cre_delta      3      0.873
cre_se         3      0.016
cre_beta       3      -0.542
cre_sigma      3      1.230
cre_sc         2      1.61
cre_rel_pct    0      -3
cre_lo         3      0.841
cre_hi         3      0.904
", header = TRUE, colClasses = c("character", "integer", "character"))
for (i in seq_len(nrow(printed)))
  stopifnot(sprintf(paste0("%.", printed$digits[i], "f"), n[[paste0("sd34_", printed$key[i])]]) == printed$text[i])
src <- "../../src/34_platforms_networks.md"
if (file.exists(src)) {
  page <- readLines(src, encoding = "UTF-8")
  row <- function(m, lab) sprintf("| %s | %.3f | %.3f | %.2f | %+.0f%% |", lab, n[[paste0("sd34_", m, "_delta")]],
                                  n[[paste0("sd34_", m, "_se")]], n[[paste0("sd34_", m, "_sc")]],
                                  n[[paste0("sd34_", m, "_rel_pct")]])
  stopifnot(sum(page == row("naive", "Naive pooled logit")) == 1, sum(page == row("re", "RE logit (no IC fix)")) == 1,
            sum(page == row("cre", "Wooldridge CRE logit")) == 1)
}
