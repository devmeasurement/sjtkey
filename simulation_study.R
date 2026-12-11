# =============================================================================
# simulation_study.R  (version 2)
# Monte Carlo simulation study for the sjtkey manuscript (Behavior Research
# Methods submission).
#
# Research questions
#   RQ1. How well does key_check() detect flawed SJT keys, and how often does it
#        wrongly flag sound items, across sample sizes, item discrimination,
#        thresholds, and two data-generating models?
#   RQ2. How does key_check() compare with conventional option-level item
#        analysis based on point-biserial correlations?
#   RQ3. How do the four scoring methods compare in reliability and in recovery
#        of the true latent trait when some keys are flawed?
#
# Design (fully crossed)
#   Data-generating model : "linear"  - multinomial logit, equally spaced option
#                                       effects, common discrimination
#                                       (identical to version 1; same results)
#                           "nominal" - nominal response model with unequally
#                                       spaced option effects, item-specific
#                                       discrimination, random intercepts
#   Sample size n         : 100, 300, 1000
#   Item discrimination a : 0.5 (weak), 1.0 (moderate)
#   Replications per cell : R_REPS (default 500)
#   Every replicate has 12 items, 4 options each:
#     item1-item9  : sound keys (expert key ordering = true ordering)
#     item10       : "rare"     - one option is a non-functioning distractor
#     item11       : "reversed" - expert key is the reverse of true behaviour
#     item12       : "swap"     - the two best options are swapped (subtle flaw)
#
# Flagging methods compared (all share the option-proportion rule, prop < .05)
#   key_check_0.5 / _0.7 / _0.9 : sjtkey key_check() at rho_min = 0.5, 0.7, 0.9
#   cda          : classical distractor analysis - flag if the keyed-best option
#                  has r_pb <= 0 or any other option has r_pb > 0
#   best_check   : flag if the keyed-best option does not have the highest r_pb
#   combined     : key_check at rho_min = 0.5 OR best_check; this is the
#                  default of key_check() in sjtkey (best_check = TRUE)
#
# Note: with 4 options the Spearman rho can only take values in steps of 0.2,
# so rho_min = 0.5 flags rho <= 0.4, 0.7 flags rho <= 0.6, 0.9 flags rho < 1.
#
# The seed and output folder can be set before sourcing (see
# simulation_seed_check.R); defaults are SEED = 20261201 and
# OUT_DIR = "simulation_output_v2".
#
# Usage: put this file next to app.R and load_sjtkey.R, then
#   source("simulation_study.R")
# Base R only. Runtime is about twice that of version 1.
# =============================================================================

source("load_sjtkey.R")
load_sjtkey("app.R")

# ---- Settings ------------------------------------------------------------------
R_REPS   <- 500                       # use 20 for a quick test run first
N_VALUES <- c(100, 300, 1000)
A_VALUES <- c(0.5, 1.0)
MODELS   <- c("linear", "nominal")
RHO_MINS <- c(0.5, 0.7, 0.9)
PROP_MIN <- 0.05
K_ITEMS  <- 12
N_OPT    <- 4
FLAWS    <- c(item10 = "rare", item11 = "reversed", item12 = "swap")
METHODS  <- c("expert", "best", "consensus", "standardized")
FLAG_METHODS <- c("key_check_0.5", "key_check_0.7", "key_check_0.9",
                  "cda", "best_check", "combined")
if (!exists("OUT_DIR")) OUT_DIR <- "simulation_output_v2"
if (!exists("SEED"))    SEED    <- 20261201
set.seed(SEED)

dir.create(OUT_DIR, showWarnings = FALSE)

# Apply a planted flaw to the true weights of an item
flaw_weights <- function(w_true, ft, n_opt) {
  if (is.na(ft)) return(w_true)
  if (ft == "reversed") w_true <- (n_opt + 1) - w_true
  if (ft == "swap") {
    top <- order(-w_true)[1:2]
    w_true[top] <- w_true[rev(top)]
  }
  w_true
}

draw_choices <- function(lg, n, n_opt) {
  p  <- exp(lg); p <- p / rowSums(p)
  cp <- t(apply(p, 1, cumsum))
  pmin(rowSums(runif(n) > cp) + 1L, n_opt)
}

# ---- Model 1: linear multinomial logit (unchanged from version 1) ---------------
gen_linear <- function(n, a, k = K_ITEMS, n_opt = N_OPT, flaws = FLAWS,
                       r_crit = 0.55, b_sd = 0.3, b_pop = 0.4, rare_shift = -2.5) {
  theta <- rnorm(n)
  key <- t(replicate(k, sample(n_opt:1)))
  dimnames(key) <- list(paste0("item", seq_len(k)), paste0("opt", seq_len(n_opt)))
  resp <- matrix(NA_integer_, n, k, dimnames = list(NULL, rownames(key)))

  for (j in seq_len(k)) {
    w_true <- key[j, ]
    b <- b_pop * (w_true - mean(w_true)) + rnorm(n_opt, 0, b_sd)
    ft <- flaws[rownames(key)[j]]
    if (!is.na(ft)) {
      b <- rnorm(n_opt, 0, b_sd)
      w_true <- flaw_weights(w_true, ft, n_opt)
      b <- b + b_pop * (w_true - mean(w_true))
      if (ft == "rare") b[which(w_true == 2)] <- rare_shift
    }
    lg <- a * outer(theta, w_true - mean(w_true)) +
          matrix(b, n, n_opt, byrow = TRUE)
    resp[, j] <- draw_choices(lg, n, n_opt)
  }
  criterion <- r_crit * theta + sqrt(1 - r_crit^2) * rnorm(n)
  list(resp = resp, key = key, theta = theta, criterion = criterion)
}

# ---- Model 2: nominal response model -----------------------------------------------
# Option slopes keep the true ORDER of the weights but with unequal spacing
# (gaps drawn from U(0.3, 1.5)); each item has its own discrimination
# a_j = a * U(0.5, 1.5); intercepts are random N(0, 0.5^2) and unrelated to
# effectiveness. Sound items therefore have the correct key order, but the
# options are not equally effective steps apart.
gen_nominal <- function(n, a, k = K_ITEMS, n_opt = N_OPT, flaws = FLAWS,
                        r_crit = 0.55, b_sd = 0.5, rare_shift = -2.5) {
  theta <- rnorm(n)
  key <- t(replicate(k, sample(n_opt:1)))
  dimnames(key) <- list(paste0("item", seq_len(k)), paste0("opt", seq_len(n_opt)))
  resp <- matrix(NA_integer_, n, k, dimnames = list(NULL, rownames(key)))

  for (j in seq_len(k)) {
    a_j  <- a * runif(1, 0.5, 1.5)
    gaps <- runif(n_opt - 1, 0.3, 1.5)
    s_sorted <- c(0, cumsum(gaps)); s_sorted <- s_sorted - mean(s_sorted)
    ft <- flaws[rownames(key)[j]]
    w_true <- flaw_weights(key[j, ], ft, n_opt)
    slope <- s_sorted[w_true]                 # weight 1 -> lowest slope, ...
    b <- rnorm(n_opt, 0, b_sd)
    if (!is.na(ft) && ft == "rare") b[which(w_true == 2)] <- rare_shift
    lg <- a_j * outer(theta, slope) + matrix(b, n, n_opt, byrow = TRUE)
    resp[, j] <- draw_choices(lg, n, n_opt)
  }
  criterion <- r_crit * theta + sqrt(1 - r_crit^2) * rnorm(n)
  list(resp = resp, key = key, theta = theta, criterion = criterion)
}

item_type <- function(items) {
  ty <- unname(FLAWS[items]); ty[is.na(ty)] <- "sound"; ty
}

# ---- Benchmark flags from point-biserial correlations -------------------------------
bench_flags <- function(oa, prop_min = PROP_MIN) {
  parts <- split(oa, factor(oa$item, levels = unique(oa$item)))
  out <- lapply(parts, function(d) {
    best <- which.max(d$weight)
    rp   <- d$r_pb
    rare <- min(d$prop) < prop_min
    others <- rp[-best]
    if (all(is.na(others))) others <- -Inf
    cda  <- is.na(rp[best]) || rp[best] <= 0 || any(others > 0, na.rm = TRUE)
    bchk <- is.na(rp[best]) || rp[best] < max(others, na.rm = TRUE)
    data.frame(item = d$item[1], cda = cda || rare, best_check = bchk || rare,
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, unname(out)); rownames(out) <- NULL; out
}

# ---- One replicate -------------------------------------------------------------
run_one <- function(model, n, a, rep_id) {
  d  <- if (model == "linear") gen_linear(n, a) else gen_nominal(n, a)
  oa <- option_analysis(d$resp, d$key)

  # rank-order check alone (best_check = FALSE) at each threshold
  kcs <- lapply(RHO_MINS, function(rm)
    key_check(oa, rho_min = rm, prop_min = PROP_MIN, best_check = FALSE))
  bf  <- bench_flags(oa)
  # combined rule = sjtkey default: key_check(rho_min = 0.5, best_check = TRUE)
  kc_comb <- key_check(oa, rho_min = 0.5, prop_min = PROP_MIN, best_check = TRUE)
  stopifnot(identical(kc_comb$flag, kcs[[1]]$flag | bf$best_check))
  flags <- cbind(sapply(kcs, `[[`, "flag"), bf$cda, bf$best_check, kc_comb$flag)
  colnames(flags) <- FLAG_METHODS

  det <- data.frame(model = model, n = n, a = a, rep = rep_id,
                    item = rep(kcs[[1]]$item, times = length(FLAG_METHODS)),
                    type = rep(item_type(kcs[[1]]$item), times = length(FLAG_METHODS)),
                    method = rep(FLAG_METHODS, each = nrow(flags)),
                    rho = rep(kcs[[1]]$rho, times = length(FLAG_METHODS)),
                    flag = as.vector(flags), stringsAsFactors = FALSE)

  ck <- compare_keys(d$resp, d$key, criterion = d$criterion, methods = METHODS)
  sco <- data.frame(model = model, n = n, a = a, rep = rep_id, method = METHODS,
                    alpha = ck$summary$alpha,
                    r_criterion = ck$summary$r_criterion,
                    r_theta = unname(apply(ck$scores, 2, cor, y = d$theta)),
                    stringsAsFactors = FALSE)
  list(det = det, sco = sco)
}

# ---- Run (linear cells first, in the same order as version 1) --------------------
cells <- expand.grid(n = N_VALUES, a = A_VALUES, model = MODELS,
                     stringsAsFactors = FALSE)
det_all <- vector("list", nrow(cells)); sco_all <- vector("list", nrow(cells))
t0 <- Sys.time()
for (ci in seq_len(nrow(cells))) {
  m <- cells$model[ci]; n <- cells$n[ci]; a <- cells$a[ci]
  message(sprintf("Cell %d/%d: model = %s, n = %d, a = %.1f", ci, nrow(cells), m, n, a))
  res <- lapply(seq_len(R_REPS), function(r) run_one(m, n, a, r))
  det_all[[ci]] <- do.call(rbind, lapply(res, `[[`, "det"))
  sco_all[[ci]] <- do.call(rbind, lapply(res, `[[`, "sco"))
}
det_all <- do.call(rbind, det_all)
sco_all <- do.call(rbind, sco_all)
message("Done in ", format(round(Sys.time() - t0, 1)))

write.csv(det_all, file.path(OUT_DIR, "raw_detection.csv"), row.names = FALSE)
write.csv(sco_all, file.path(OUT_DIR, "raw_scoring.csv"),   row.names = FALSE)

# ---- Summaries -------------------------------------------------------------------
# Flag rate by model, method, item type, n, a. For "sound" items this is the
# false-positive rate; for flawed items it is the detection rate.
tab <- aggregate(flag ~ model + method + type + a + n, data = det_all, FUN = mean)
tab$flag <- round(tab$flag, 3)
names(tab)[names(tab) == "flag"] <- "flag_rate"
tab$method <- factor(tab$method, levels = FLAG_METHODS)
tab$type   <- factor(tab$type, levels = c("sound", "rare", "reversed", "swap"))
tab <- tab[order(tab$model, tab$type, tab$a, tab$n, tab$method), ]
write.csv(tab, file.path(OUT_DIR, "table_flag_rates_long.csv"), row.names = FALSE)

# Wide version: one row per model x type x a x n, one column per method
wide <- reshape(tab, idvar = c("model", "type", "a", "n"), timevar = "method",
                direction = "wide")
names(wide) <- sub("^flag_rate\\.", "", names(wide))
wide <- wide[order(wide$model, wide$type, wide$a, wide$n), ]
write.csv(wide, file.path(OUT_DIR, "table3_method_comparison.csv"), row.names = FALSE)

# Scoring rules by model
agg_ms <- function(v) {
  m <- aggregate(as.formula(paste(v, "~ model + method + n + a")), sco_all, mean)
  s <- aggregate(as.formula(paste(v, "~ model + method + n + a")), sco_all, sd)
  m[[v]] <- sprintf("%.3f (%.3f)", m[[v]], s[[v]]); m
}
tab_sco <- Reduce(function(x, y) merge(x, y, by = c("model", "method", "n", "a")),
                  lapply(c("alpha", "r_criterion", "r_theta"), agg_ms))
tab_sco$method <- factor(tab_sco$method, levels = METHODS)
tab_sco <- tab_sco[order(tab_sco$model, tab_sco$a, tab_sco$n, tab_sco$method), ]
write.csv(tab_sco, file.path(OUT_DIR, "table2_scoring_methods.csv"), row.names = FALSE)

print(wide, row.names = FALSE)

# ---- Figure 2: methods compared, by model and item type ---------------------------
types    <- c("sound", "rare", "reversed", "swap")
type_lab <- c(sound = "Sound items (false positives)", rare = "Rare distractor",
              reversed = "Reversed key", swap = "Swapped top options")
meth_lab <- c("key_check_0.5" = "key_check (0.5)", "key_check_0.7" = "key_check (0.7)",
              "key_check_0.9" = "key_check (0.9)", cda = "Classical distractor",
              best_check = "Best-option r_pb", combined = "key_check (0.5) + best-option")
cols <- c("#1b9e77", "#66a61e", "#7570b3", "#d95f02", "#e7298a", "#000000")
ltys <- c(1, 1, 1, 2, 2, 1)
cond <- expand.grid(n = N_VALUES, a = A_VALUES)
xlab <- sprintf("n=%d\na=%.1f", cond$n, cond$a)

png(file.path(OUT_DIR, "figure2_method_comparison.png"), width = 2600, height = 1500, res = 200)
op <- par(mfrow = c(length(MODELS), length(types)), mar = c(5, 4, 3, 1))
for (m in MODELS) for (ty in types) {
  plot(NA, xlim = c(1, nrow(cond)), ylim = c(0, 1), xaxt = "n", xlab = "",
       ylab = "Flag rate", main = sprintf("%s\n(%s model)", type_lab[ty], m),
       cex.main = 0.9)
  axis(1, at = seq_len(nrow(cond)), labels = xlab, cex.axis = 0.6, padj = 0.5)
  abline(h = c(0.05, 0.80), lty = 3, col = "grey60")
  for (k in seq_along(FLAG_METHODS)) {
    d <- tab[tab$model == m & tab$type == ty & tab$method == FLAG_METHODS[k], ]
    d <- d[match(paste(cond$n, cond$a), paste(d$n, d$a)), ]
    lines(seq_len(nrow(cond)), d$flag_rate, type = "b", pch = 19, cex = 0.6,
          col = cols[k], lty = ltys[k], lwd = 1.5)
  }
  if (m == MODELS[1] && ty == "sound")
    legend("topright", legend = meth_lab[FLAG_METHODS], col = cols, lty = ltys,
           lwd = 1.5, pch = 19, cex = 0.6, bty = "n")
}
par(op); dev.off()

writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
message("Results written to ", normalizePath(OUT_DIR))
