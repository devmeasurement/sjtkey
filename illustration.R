# =============================================================================
# illustration.R
# Worked example for the sjtkey manuscript, using the example dataset shipped
# with the app (example_data/). The data are SIMULATED (300 respondents,
# 12 items, 7 experts) with three deliberately planted problem items:
#   item9  - one option almost never chosen (about 3%)
#   item11 - expert key does not match response behaviour (negative rho)
#   item12 - the top two options behave as if swapped relative to the key
#            (subtle; rho = 0.8, caught by the best-option check)
# Because the data are simulated, the true latent trait is known
# (true_theta_simulation_only.csv). That file exists only for this
# illustration; real data never include it.
#
# Usage: put this file next to app.R, load_sjtkey.R and example_data/, then
#   source("illustration.R")
# =============================================================================

source("load_sjtkey.R")
load_sjtkey("app.R")

resp  <- read.csv("example_data/responses.csv", stringsAsFactors = FALSE)
key   <- as.matrix(read.csv("example_data/key.csv", row.names = 1))
theta <- read.csv("example_data/true_theta_simulation_only.csv")
stopifnot(identical(resp$id, theta$id))
items <- grep("^item", names(resp), value = TRUE)

# ---- Step 1. Expert ratings -> key, and expert agreement ------------------------
rt <- read.csv("example_data/expert_ratings.csv", stringsAsFactors = FALSE)
ex <- factor(rt$expert, levels = unique(rt$expert))
it <- factor(rt$item,   levels = unique(rt$item))
ratings <- array(NA_real_, dim = c(nlevels(ex), nlevels(it), max(rt$option)),
                 dimnames = list(levels(ex), levels(it), paste0("opt", 1:max(rt$option))))
ratings[cbind(as.integer(ex), as.integer(it), rt$option)] <- rt$rating

key_from_ratings <- build_key(ratings, "rank")   # expert x item x option -> item x option
cat("\nKey built from expert ratings (rank method):\n"); print(key_from_ratings)
cat("\nMatches key.csv:", isTRUE(all.equal(unname(key_from_ratings), unname(key))), "\n")

W <- expert_agreement(ratings)
cat("\nKendall's W per item:\n"); print(round(setNames(W, levels(it)), 2))

# ---- Step 2. Compare the four scoring methods ------------------------------------
res <- compare_keys(resp[, items], key, criterion = resp$criterion_score)
cat("\nReliability and criterion validity by scoring method:\n")
print(res$summary, row.names = FALSE)

cat("\nCorrelation of each method's total score with the TRUE theta",
    "(available only because the data are simulated):\n")
print(round(apply(res$scores, 2, cor, y = theta$theta_true), 3))

cat("\nCorrelations among scoring methods:\n"); print(res$score_cor)

# ---- Step 3. Option analysis and key check ---------------------------------------
oa <- option_analysis(resp[, items], key)
cat("\nKey check, sjtkey default (rank order + rare option + best option):\n")
kc_default <- key_check(oa)                       # rho_min = 0.5, prop_min = 0.05, best_check = TRUE
print(kc_default, row.names = FALSE)

cat("\nRank-order check only (best_check = FALSE), for comparison:\n")
kc_rho <- key_check(oa, best_check = FALSE)
print(kc_rho[kc_rho$flag, ], row.names = FALSE)

cat("\nOption-level detail for the planted problem items:\n")
print(oa[oa$item %in% c("item9", "item11", "item12"), ], row.names = FALSE, digits = 3)

# ---- Step 4. Re-score after removing flagged items --------------------------------
keep <- setdiff(items, kc_default$item[kc_default$flag])
res2 <- compare_keys(resp[, keep], key[keep, ], criterion = resp$criterion_score)
cat("\nAfter removing items flagged at default thresholds:\n")
print(res2$summary, row.names = FALSE)
print(round(apply(res2$scores, 2, cor, y = theta$theta_true), 3))

# ---- Step 4b. Revise instead of remove ---------------------------------------------
# item9: key is correct, only one distractor is rarely chosen -> keep the item
# item12: experts' two best options appear swapped -> revise the key
# item11: key does not match responses at all -> drop pending expert review
key_rev <- key
top2 <- order(-key_rev["item12", ])[1:2]
key_rev["item12", top2] <- key_rev["item12", rev(top2)]
keep_rev <- setdiff(items, "item11")
res3 <- compare_keys(resp[, keep_rev], key_rev[keep_rev, ], criterion = resp$criterion_score)
cat("\nAfter revising the item12 key and dropping item11:\n")
print(res3$summary, row.names = FALSE)
print(round(apply(res3$scores, 2, cor, y = theta$theta_true), 3))

# ---- Step 5. Figures (saved as PNG in illustration_output/) ---------------------
# Uses the plotting functions already in app.R.
load_sjtkey("app.R", fns = c("pal_rank", "plot_methods", "plot_cor_heat",
                             "plot_option_props", "plot_key_check",
                             "plot_option_curves", "plot_w_expert"))
out_dir <- "illustration_output"
dir.create(out_dir, showWarnings = FALSE)
save_png <- function(file, expr, width = 2000, height = 1400) {
  png(file.path(out_dir, file), width = width, height = height, res = 200)
  on.exit(dev.off())
  expr
}

# Fig. 2: option characteristic curves - one sound item vs the three problem items
save_png("fig2_option_curves.png",
         plot_option_curves(resp[, items], key, c("item1", "item9", "item11", "item12")),
         width = 2400, height = 1600)

# Fig. 3: key check per item, sjtkey default vs rank-order check only
save_png("fig3_key_check_default.png", plot_key_check(kc_default, rho_min = 0.5))
save_png("fig3b_key_check_rho_only.png", plot_key_check(kc_rho, rho_min = 0.5))

# Fig. 4: option choice proportions per item
save_png("fig4_option_proportions.png", plot_option_props(oa), width = 2400)

# Fig. 5: scoring methods (alpha and criterion r) and their intercorrelations
save_png("fig5_scoring_methods.png", plot_methods(res$summary))
save_png("fig5b_method_correlations.png", plot_cor_heat(res$score_cor), width = 1600, height = 1600)

# Fig. 6: expert agreement (Kendall's W) per item
save_png("fig6_expert_agreement.png", plot_w_expert(W, levels(it)))

# Fig. 7: recovery of the true theta by each scoring method (simulation only)
save_png("fig7_theta_recovery.png", {
  op <- par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
  for (m in colnames(res$scores)) {
    r <- cor(res$scores[, m], theta$theta_true)
    plot(theta$theta_true, res$scores[, m], pch = 19, col = "#2c7bb660",
         xlab = "True theta", ylab = "Total score",
         main = sprintf("%s (r = %.2f)", m, r))
    abline(lm(res$scores[, m] ~ theta$theta_true), col = "#d7191c", lwd = 2)
  }
  par(op)
}, width = 2000, height = 1800)

message("Figures saved to ", normalizePath(out_dir))
