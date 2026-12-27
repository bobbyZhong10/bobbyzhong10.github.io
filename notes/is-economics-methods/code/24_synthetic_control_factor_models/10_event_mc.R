# =====================================================================
# 24_synthetic_control_factor_models / 10_event_mc.R
# Monte Carlo of block S5 under the null hypothesis of no effect (Section 6.8): how often do the seven
# tests of Section 4.4 reject at the 5% level? Three worlds on the same draws of the returns:
#   spread     50 firms, event windows that do not overlap
#   variance   the same, the idiosyncratic return of event day 0 multiplied by 2 (the mean effect is zero)
#   shared     the 50 firms share one event day; correlation 0.10 through the unobserved industry shock
# The market series, the firms' idiosyncratic standard deviations and the event days are those of
# aster_S5.rds; the industry shock and the firm-specific shocks are redrawn. R = 2,000,000 replications
# in 400 batches of 5,000; batch b uses set.seed(SEED0 + b).
# Control variate: in the world "shared" the standardized cross-sectional t with the true sigma_i is lam times
# a t with 49 df, so its rejection rate is known exactly (ev_theory, rej_bmp_shared = 0.4363). The rate of the
# feasible statistic is the simulated rate plus (exact minus simulated rate) of that statistic; the two agree
# in about 99 of 100 samples, which cuts the Monte Carlo variance by a factor of about 20.
# Seeds: SEED0 = 24100000, so 24100001 to 24100400, used by this script only. The results do not depend on
#   the number of cores (parallel::mclapply, CORES, default 2; set CORES=1 on Windows).
# Environment (for checks of the Monte Carlo error): EV_SEED0, EV_OUT.
# Reads aster_S5.rds; writes res_event_mc.rds. Run from this directory: Rscript 10_event_mc.R
#   (about 12 minutes on 2 cores)
# =====================================================================
source("event_fns.R")
S5 <- readRDS("aster_S5.rds")
SEED0 <- as.numeric(Sys.getenv("EV_SEED0", "24100000")); OUT <- Sys.getenv("EV_OUT", "res_event_mc.rds")
CORES <- as.integer(Sys.getenv("CORES", "2")); B <- 5000L; NB <- 400L; level <- 0.05
crit <- qt(1 - level / 2, S5$design$n_firms - 1)
brk <- c(-Inf, seq(-10, 10, by = 0.25), Inf)                   # histogram of the cross-sectional t (figure)

one <- function(b) {
  x <- ev_mc_batch(SEED0 + b, B, S5)
  lapply(x, function(w) list(rej = colSums(w$pval < level), rej0 = sum(abs(w$bmp0) > crit),
                             differ = sum((abs(w$bmp0) > crit) != (w$pval[, "bmp"] < level)), s = sum(w$mean_car), q = sum(w$mean_car^2),
                             r = sum(w$rbar), hist = tabulate(findInterval(w$stat[, "cs"], brk), length(brk) - 1L)))
}
t0 <- proc.time()[["elapsed"]]
out <- parallel::mclapply(seq_len(NB), one, mc.cores = CORES)
bad <- vapply(out, inherits, TRUE, "try-error"); if (any(bad)) stop("10_event_mc.R: batches failed: ", paste(which(bad), collapse = ", "))
R <- B * NB
sm <- function(w, nm) Reduce(`+`, lapply(out, function(o) o[[w]][[nm]]))
res <- lapply(setNames(nm = names(out[[1]])), function(w) {
  rej <- sm(w, "rej") / R
  list(reject = rej, mcse = sqrt(rej * (1 - rej) / R), sd_mean_car = sqrt(sm(w, "q") / R - (sm(w, "s") / R)^2),
       mean_car = sm(w, "s") / R, rbar = sm(w, "r") / R, hist = sm(w, "hist"))
})
th <- ev_theory(S5, level)$rej_bmp_shared; raw <- res$shared$reject[["bmp"]]
res$shared$reject[["bmp"]] <- raw - sm("shared", "rej0") / R + th
res$shared$mcse[["bmp"]] <- sqrt(sm("shared", "differ") / R / R)
control <- list(raw = raw, known_sigma = sm("shared", "rej0") / R, exact = th, share_differ = sm("shared", "differ") / R)
saveRDS(list(worlds = res, control = control, batch1 = lapply(out[[1]], `[[`, "rej"), R = R, B = B, n_batches = NB, seed0 = SEED0, level = level, breaks = brk), OUT)
cat(sprintf("%d replications per world, seed0 %d\n", R, SEED0))
print(round(sapply(res, `[[`, "reject"), 4)); print(round(sapply(res, `[[`, "mcse"), 5))
cat("sd of the mean CAR:", sprintf("%.4f", sapply(res, `[[`, "sd_mean_car")), "| mean rbar:", sprintf("%.4f", sapply(res, `[[`, "rbar")), "\n")
cat("control variate:", paste(names(control), sprintf("%.5f", unlist(control)), collapse = "  "), "\n")
cat(sprintf("wall time %.0f s\n", proc.time()[["elapsed"]] - t0))
