# =============================================================================
# simulation_study.R
# Monte Carlo simulation study for the sjtkey manuscript (Behavior Research
# Methods submission).
#
# Research questions
#   RQ1. How well does key_check() detect flawed SJT keys, and how often does it
#        wrongly flag sound items (false positives), across sample sizes, item
#        discrimination levels, and rho_min thresholds?
#   RQ2. How do the four scoring methods (expert, best, consensus, standardized)
#        compare in reliability and in recovery of the true latent trait (theta)
#        when some keys are flawed?
#
# Design (fully crossed)
#   Sample size n            : 100, 300, 1000
#   Item discrimination a    : 0.5 (weak), 1.0 (moderate)
#   Replications per cell    : R (default 500)
#   Every replicate has 12 items, 4 options each:
#     item1-item9  : sound keys (expert key = true response model)
#     item10       : "rare"     - one option is a non-functioning distractor
#     item11       : "reversed" - expert key is the reverse of true behaviour
#     item12       : "swap"     - the two best options are swapped (subtle flaw)
#   Each replicate is evaluated at rho_min = 0.5, 0.7, 0.9 (prop_min = 0.05).
#
# Note: key_check() uses a Spearman rho over 4 options, which can only take
# values in steps of 0.2 (..., 0.4, 0.6, 0.8, 1). So rho_min = 0.5 flags
# rho <= 0.4, 0.7 flags rho <= 0.6, and 0.9 flags anything below a perfect 1.
#
# Usage: put this file next to app.R and load_sjtkey.R, then
#   source("simulation_study.R")
# Base R only. Runtime: a few minutes to ~30 min depending on R and the machine.
# =============================================================================

source("load_sjtkey.R")
load_sjtkey("app.R")

# ---- Settings ------------------------------------------------------------------
R_REPS   <- 500                       # use 20 for a quick test run first
N_VALUES <- c(100, 300, 1000)
A_VALUES <- c(0.5, 1.0)
RHO_MINS <- c(0.5, 0.7, 0.9)
PROP_MIN <- 0.05
K_ITEMS  <- 12
N_OPT    <- 4
FLAWS    <- c(item10 = "rare", item11 = "reversed", item12 = "swap")
METHODS  <- c("expert", "best", "consensus", "standardized")
OUT_DIR  <- "simulation_output"
set.seed(20261201)

dir.create(OUT_DIR, showWarnings = FALSE)

# ---- Data-generating model ---------------------------------------------------
# Multinomial logit (nominal-response style): the propensity of option o for
# person i is  a * theta_i * (w_true[o] - mean(w_true)) + b[o],
# where w_true are the "true" effectiveness weights and b[o] are small option
# attractiveness intercepts. The expert key equals w_true except for the
# flawed items, where the true response behaviour departs from the key.
gen_sjt <- function(n, a, k = K_ITEMS, n_opt = N_OPT, flaws = FLAWS,
                    r_crit = 0.55, b_sd = 0.3, b_pop = 0.4, rare_shift = -2.5) {
  theta <- rnorm(n)
  key <- t(replicate(k, sample(n_opt:1)))
  dimnames(key) <- list(paste0("item", seq_len(k)), paste0("opt", seq_len(n_opt)))
  resp <- matrix(NA_integer_, n, k, dimnames = list(NULL, rownames(key)))

  for (j in seq_len(k)) {
    w_true <- key[j, ]
    # Option popularity: better options are somewhat more popular overall
    # (b_pop), plus random attractiveness (b_sd). b_pop = 0 makes popularity
    # unrelated to effectiveness, which handicaps consensus scoring.
    b <- b_pop * (w_true - mean(w_true)) + rnorm(n_opt, 0, b_sd)
    ft <- flaws[rownames(key)[j]]
    if (!is.na(ft)) {
      b <- rnorm(n_opt, 0, b_sd)   # recomputed below from the flawed w_true
      if (ft == "reversed") w_true <- (n_opt + 1) - w_true
      if (ft == "swap") {
        top <- order(-w_true)[1:2]
        w_true[top] <- w_true[rev(top)]
      }
      b <- b + b_pop * (w_true - mean(w_true))
      if (ft == "rare") b[which(w_true == 2)] <- rare_shift
    }
    lg <- a * outer(theta, w_true - mean(w_true)) +
          matrix(b, n, n_opt, byrow = TRUE)
    p  <- exp(lg); p <- p / rowSums(p)
    cp <- t(apply(p, 1, cumsum))
    resp[, j] <- pmin(rowSums(runif(n) > cp) + 1L, n_opt)
  }

  criterion <- r_crit * theta + sqrt(1 - r_crit^2) * rnorm(n)
  list(resp = resp, key = key, theta = theta, criterion = criterion)
}

item_type <- function(items) {
  ty <- unname(FLAWS[items]); ty[is.na(ty)] <- "sound"; ty
}

# ---- One replicate -------------------------------------------------------------
run_one <- function(n, a, rep_id) {
  d  <- gen_sjt(n, a)
  oa <- option_analysis(d$resp, d$key)

  det <- do.call(rbind, lapply(RHO_MINS, function(rm) {
    kc <- key_check(oa, rho_min = rm, prop_min = PROP_MIN)
    data.frame(n = n, a = a, rep = rep_id, item = kc$item,
               type = item_type(kc$item), rho_min = rm,
               rho = kc$rho, min_prop = kc$min_prop, flag = kc$flag,
               stringsAsFactors = FALSE)
  }))

  ck <- compare_keys(d$resp, d$key, criterion = d$criterion, methods = METHODS)
  sco <- data.frame(n = n, a = a, rep = rep_id, method = METHODS,
                    alpha = ck$summary$alpha,
                    r_criterion = ck$summary$r_criterion,
                    r_theta = unname(apply(ck$scores, 2, cor, y = d$theta)),
                    stringsAsFactors = FALSE)
  list(det = det, sco = sco)
}

# ---- Run -------------------------------------------------------------------------
cells <- expand.grid(n = N_VALUES, a = A_VALUES)
det_all <- vector("list", nrow(cells)); sco_all <- vector("list", nrow(cells))
t0 <- Sys.time()
for (ci in seq_len(nrow(cells))) {
  n <- cells$n[ci]; a <- cells$a[ci]
  message(sprintf("Cell %d/%d: n = %d, a = %.1f", ci, nrow(cells), n, a))
  res <- lapply(seq_len(R_REPS), function(r) run_one(n, a, r))
  det_all[[ci]] <- do.call(rbind, lapply(res, `[[`, "det"))
  sco_all[[ci]] <- do.call(rbind, lapply(res, `[[`, "sco"))
}
det_all <- do.call(rbind, det_all)
sco_all <- do.call(rbind, sco_all)
message("Done in ", format(round(Sys.time() - t0, 1)))

write.csv(det_all, file.path(OUT_DIR, "raw_detection.csv"), row.names = FALSE)
write.csv(sco_all, file.path(OUT_DIR, "raw_scoring.csv"),   row.names = FALSE)

# ---- Summaries -------------------------------------------------------------------
# Table 1: flag rate by item type. For "sound" items this is the false-positive
# rate; for flawed items it is the detection rate (sensitivity).
tab_det <- aggregate(flag ~ type + n + a + rho_min, data = det_all, FUN = mean)
tab_det$flag <- round(tab_det$flag, 3)
tab_det <- tab_det[order(tab_det$type, tab_det$a, tab_det$n, tab_det$rho_min), ]
names(tab_det)[names(tab_det) == "flag"] <- "flag_rate"
write.csv(tab_det, file.path(OUT_DIR, "table1_flag_rates.csv"), row.names = FALSE)

# Table 2: mean (SD) of alpha, r with criterion, r with true theta, by method
agg_ms <- function(v) {
  m <- aggregate(as.formula(paste(v, "~ method + n + a")), sco_all, mean)
  s <- aggregate(as.formula(paste(v, "~ method + n + a")), sco_all, sd)
  m[[v]] <- sprintf("%.3f (%.3f)", m[[v]], s[[v]]); m
}
tab_sco <- Reduce(function(x, y) merge(x, y, by = c("method", "n", "a")),
                  lapply(c("alpha", "r_criterion", "r_theta"), agg_ms))
tab_sco$method <- factor(tab_sco$method, levels = METHODS)
tab_sco <- tab_sco[order(tab_sco$a, tab_sco$n, tab_sco$method), ]
write.csv(tab_sco, file.path(OUT_DIR, "table2_scoring_methods.csv"), row.names = FALSE)

print(tab_det, row.names = FALSE)
print(tab_sco, row.names = FALSE)

# ---- Figure 1: flag rate by threshold, item type, n and a ------------------------
types <- c("sound", "rare", "reversed", "swap")
type_lab <- c(sound = "Sound items (false positives)", rare = "Rare distractor",
              reversed = "Reversed key", swap = "Swapped top options")
cols <- c("#1b9e77", "#d95f02", "#7570b3")

png(file.path(OUT_DIR, "figure1_flag_rates.png"), width = 2400, height = 1300, res = 200)
op <- par(mfrow = c(length(A_VALUES), length(types)), mar = c(4, 4, 3, 1), oma = c(0, 0, 0, 0))
for (a in A_VALUES) for (ty in types) {
  plot(NA, xlim = range(RHO_MINS), ylim = c(0, 1), xaxt = "n",
       xlab = "rho_min", ylab = "Flag rate",
       main = sprintf("%s\n(a = %.1f)", type_lab[ty], a), cex.main = 0.9)
  axis(1, at = RHO_MINS)
  abline(h = c(0.05, 0.80), lty = 3, col = "grey60")
  for (i in seq_along(N_VALUES)) {
    d <- tab_det[tab_det$type == ty & tab_det$a == a & tab_det$n == N_VALUES[i], ]
    d <- d[order(d$rho_min), ]
    lines(d$rho_min, d$flag_rate, type = "b", pch = 19, col = cols[i], lwd = 2)
  }
  if (ty == "sound" && a == A_VALUES[1])
    legend("topleft", legend = paste("n =", N_VALUES), col = cols,
           lwd = 2, pch = 19, bty = "n", cex = 0.8)
}
par(op); dev.off()

writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
message("Results written to ", normalizePath(OUT_DIR))
