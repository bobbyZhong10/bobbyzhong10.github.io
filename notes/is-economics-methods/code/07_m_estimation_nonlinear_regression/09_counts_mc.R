# ------------------------------------------------------------------
# 09_counts_mc.R -- block M5: coverage of the count estimators in finite samples (needs res_counts.rds from 08_counts.R).
#
# R = 50,000 replications of every design, each design with its own seed (5146, 5156, 5166, 5176):
#   M5a to M5c  Poisson PML and NB2: slope of x (truth 0.45), default and sandwich standard errors
#   M5d         five estimators: effect of Quick Open on the log mean (truth from 08_counts.R), robust standard errors;
#               for the zero-inflated Poisson, zero-inflated NB2 and hurdle models also the coefficients of D in the two parts
# The likelihood iterations start at the probability limits and use the population Hessian (fit_q with H); the solution is
# the same as from the starting values of 08_counts.R (tests/test_counts.R).
# About an hour. With arguments (design names), only those designs are run and the others are kept from res_counts_mc.rds.
#
# Output: res_counts_mc.rds
# ------------------------------------------------------------------
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1L) setwd(dirname(normalizePath(gsub("~+~", " ", f, fixed = TRUE))))
})
source("m_fns.R"); source("count_fns.R")
rc <- readRDS("res_counts.rds"); z <- qnorm(0.975); R <- 50000
glm_b <- function(y, X, start) glm.fit(X, y, family = poisson(), start = start, control = list(epsilon = 1e-10, maxit = 50))$coefficients

rep_abc <- function(p, pop) {
  dat <- gen_M5(p); y <- dat$y; X <- cbind(1, dat$x); n <- p$n
  b <- glm_b(y, X, pop$pois$limit); q <- poisson_parts(y, X, b); Ai <- solve(q$A)
  f <- fit_q(function(t) nb2_parts(t, y, X), c(pop$nb2$limit, log(pop$nb2$eta2)), rep(1 / n, n), pop$nb2$A); s <- nb2_se(y, X, f$est)
  c(pois = b[[2]], pois_def = sqrt(Ai[2, 2] / n), pois_rob = sqrt(m_vcov(q$S, q$A)[2, 2]),
    nb2 = f$est[2], nb2_def = s$default[2], nb2_rob = s$robust[2], ok = f$converged)
}
rep_d <- function(p, pop) {
  dat <- gen_M5d(p); y <- dat$y; X <- cbind(1, dat$D, dat$x); n <- p$n; w <- rep(1 / n, n)
  b <- glm_b(y, X, pop$ppml$est); q <- poisson_parts(y, X, b)
  f <- fit_q(function(t) nb2_parts(t, y, X), pop$nb2$est, w, pop$nb2$A)
  out <- c(ppml = b[[2]], ppml_se = sqrt(m_vcov(q$S, q$A)[2, 2]), nb2 = f$est[2], nb2_se = sqrt(vcov_q(f, n)[2, 2]), ok = f$converged)
  for (m in c("zip", "zinb", "hurdle")) {
    parts <- switch(m, zip = function(t) zi_parts(t, y, X, TRUE), zinb = function(t) zi_parts(t, y, X), hurdle = function(t) hurdle_parts(t, y, X))
    f <- fit_q(parts, pop[[m]]$est, w, pop[[m]]$A); e <- log_ratio(f, X, if (m == "hurdle") "hurdle" else "zi", n)
    se <- sqrt(diag(vcov_q(f, n))); de <- sqrt(diag(solve(f$A)) / n)
    out <- c(out, setNames(c(e$est, e$se, f$est[2], se[2], de[2], f$est[5], se[5], de[5], f$converged),
                           paste0(m, c("", "_se", "_k", "_k_se", "_k_def", "_b", "_b_se", "_b_def", "_ok"))))
  }
  out
}
row <- function(sim, e, s, truth) list(mean = mean(sim[e, ]), sd = sd(sim[e, ]), mean_se = mean(sim[s, ]), cover = mean(abs(sim[e, ] - truth) <= z * sim[s, ]))
run <- function(nm) {
  p <- rc$params[[nm]]; t0 <- proc.time()[["elapsed"]]; set.seed(p$seed_mc)
  if (nm != "M5d") {
    sim <- replicate(R, rep_abc(p, rc$pop[[nm]])); stopifnot(all(sim["ok", ] == 1), all(is.finite(sim)))
    out <- list(R = R, pois_default = row(sim, "pois", "pois_def", p$beta[2]), pois_robust = row(sim, "pois", "pois_rob", p$beta[2]),
                nb2_default = row(sim, "nb2", "nb2_def", p$beta[2]), nb2_robust = row(sim, "nb2", "nb2_rob", p$beta[2]))
  } else {
    sim <- replicate(R, rep_d(p, rc$popd)); stopifnot(all(sim[c("ok", "zip_ok", "zinb_ok", "hurdle_ok"), ] == 1), all(is.finite(sim)))
    ms <- c("ppml", "nb2", "zip", "zinb", "hurdle")
    out <- list(R = R, effect = setNames(lapply(ms, function(m) row(sim, m, paste0(m, "_se"), rc$truth$effect)), ms))
    for (m in c("zip", "zinb", "hurdle")) out[[m]] <- list(
      k = row(sim, paste0(m, "_k"), paste0(m, "_k_se"), p$kappa[2]), k_default = row(sim, paste0(m, "_k"), paste0(m, "_k_def"), p$kappa[2]),
      b = row(sim, paste0(m, "_b"), paste0(m, "_b_se"), p$beta[2]), b_default = row(sim, paste0(m, "_b"), paste0(m, "_b_def"), p$beta[2]))
  }
  cat(sprintf("%s: %d replications, %.0f s\n", nm, R, proc.time()[["elapsed"]] - t0))
  out
}
args <- commandArgs(TRUE); designs <- if (length(args)) args else names(rc$params)
res <- lapply(setNames(designs, designs), run)
old <- if (length(args) && file.exists("res_counts_mc.rds")) readRDS("res_counts_mc.rds") else list()
res <- modifyList(old, res)[names(rc$params)]                         # one order of designs, whatever was run last
saveRDS(res[!vapply(res, is.null, logical(1))], "res_counts_mc.rds")

flat <- function(l, pre = "") for (k in names(l)) if (is.list(l[[k]]) && is.null(l[[k]]$cover)) flat(l[[k]], paste(pre, k)) else if (is.list(l[[k]]))
  cat(sprintf("%s %-14s mean %.4f sd %.4f mean se %.4f cover %.4f\n", pre, k, l[[k]]$mean, l[[k]]$sd, l[[k]]$mean_se, l[[k]]$cover))
flat(res); cat("Saved res_counts_mc.rds\n")
