# scripts/1_simulation/01_tab_simulation.R
# Simulation summary table of the article.
# Computes Bias / SD / RMSE / min / max over 1,000 simulation batches for every
# estimator column in all_results_221005.csv (the simulation run used in the
# article), and cross-checks the distiller columns against the earlier run
# all_results_211230.csv.
#
# Inputs : data/simulation/all_results_221005.csv
#          data/simulation/all_results_211230.csv
# Outputs: output/tables/tab_simulation.csv              (feeds 02_fig_sim_biasvar.R and 03_fig_sim_biasvar_article.R)
#          output/tables/crosscheck_221005_vs_211230.csv
#          output/tables/sim_stats_full.json             (all numbers, full precision)
# Run tier: Tier A: runs from the shipped files.
#
# Conventions follow the authors' original bias-variance script for the simulation
# (not part of this package; the "meaning" column of tab_simulation.csv gives its
# labels as "original label"):
#   * True simulated ATE = 5
#   * RMSE = sqrt(bias^2 + variance), SD = sqrt(var)
#   * Estimator -> distiller mapping and the reference-estimator meanings.

source(file.path(Sys.getenv("TL_ROOT", unset = getwd()), "R", "paths.R"))

suppressMessages({
  library(data.table)
  library(jsonlite)
})

TRUE_ATE <- 5

f_new <- file.path(DIR_DATA_SIM, "all_results_221005.csv")  # run used in the article
f_old <- file.path(DIR_DATA_SIM, "all_results_211230.csv")  # earlier run, cross-check

new <- fread(f_new, check.names = FALSE)
old <- fread(f_old, check.names = FALSE)

stopifnot(nrow(new) == 1000L, nrow(old) == 1000L)
cat(sprintf("221005: %d rows x %d cols\n", nrow(new), ncol(new)))
cat(sprintf("211230: %d rows x %d cols\n", nrow(old), ncol(old)))
cat("221005 columns:", paste(names(new), collapse = ", "), "\n")
cat("211230 columns:", paste(names(old), collapse = ", "), "\n\n")

# ---- per-column summary ------------------------------------------------------
col_stats <- function(x, col) {
  v <- x[[col]]
  stopifnot(is.numeric(v), !anyNA(v))
  m  <- mean(v)
  s  <- sd(v)                      # n-1 denominator, same as var() in the original script
  b  <- m - TRUE_ATE
  data.table(estimator = col, n = length(v), mean = m, bias = b, sd = s,
             rmse = sqrt(b^2 + s^2), min = min(v), max = max(v))
}
stats_for <- function(dt) rbindlist(lapply(names(dt), col_stats, x = dt))

S_new <- stats_for(new)
S_old <- stats_for(old)

# ---- row metadata (labels taken from the original bias-variance script) ------
# The "meaning" strings are written to tab_simulation.csv unchanged.
meta <- rbindlist(list(
  # block, order, estimator, family_code, family_label, stringency, meaning
  list("Reference", 1L, "group_diff",   "",     "Raw sample difference",        "", "Naive treated-vs-control difference in the outcome; no adjustment at all (original label: 'Raw sample difference', comment: 'raw difference between groups (sample difference)')."),
  list("Reference", 2L, "not_adjusted", "",     "No adjustment for U",          "", "Estimator that does not adjust for the unseen confounder U (original label: 'Unadjust for U directly'); adjustment uses only what is left after dropping U, i.e. the tabular side."),
  list("Reference", 3L, "no_clean",     "",     "Non-distilled text",           "", "Propensity adjustment using the raw, uncleaned text as proxy for U -- full treatment leakage (original label: 'Adjust for U with non-distilled text')."),
  list("Reference", 4L, "over_clean",   "",     "Over-distilled text",          "", "Propensity adjustment using text distilled too aggressively, removing confounding signal along with leakage (original label: 'Adjust for U with over-distilled text')."),
  list("Reference", 5L, "oracle_clean", "",     "Oracle-distilled text",        "", "Propensity adjustment using perfectly distilled text -- leakage removed, confounding signal kept (original label: 'Adjust for U with distilled text')."),
  list("Reference", 6L, "trueprop",     "",     "True propensity",              "", "Adjustment with the true propensity score used to generate the data (original label: 'Adjust for U with true propensity')."),
  list("Reference", 7L, "observed",     "",     "U observed (direct adjustment)","", "Infeasible benchmark: adjust for the unseen confounder U directly, as if observed (original label: 'Adjust for U directly')."),
  list("Distiller", 11L, "inlp_1",           "INLP", "Null-space projector",       "Lax",       "INLP with 1 projection iteration (original label: INLP_lax)."),
  list("Distiller", 12L, "inlp_2",           "INLP", "Null-space projector",       "Moderate",  "INLP with 2 projection iterations (original label: INLP_moderate)."),
  list("Distiller", 13L, "inlp_3",           "INLP", "Null-space projector",       "Stringent", "INLP with 3 projection iterations (original label: INLP_stringent)."),
  list("Distiller", 21L, "overlap_0.7",      "SPR",  "Passage-treatment matcher",  "Lax",       "Similarity/overlap threshold 0.7 -- removes little (original label: SPR_lax)."),
  list("Distiller", 22L, "overlap_0.3",      "SPR",  "Passage-treatment matcher",  "Moderate",  "Similarity/overlap threshold 0.3 (original label: SPR_moderate)."),
  list("Distiller", 23L, "overlap_0.1",      "SPR",  "Passage-treatment matcher",  "Stringent", "Similarity/overlap threshold 0.1 -- removes most (original label: SPR_stringent)."),
  list("Distiller", 31L, "dspara_1000_0.25", "DSPC", "Passage classifier",         "Lax",       "Classifier confidence threshold 0.25 (original label: DSPC_lax)."),
  list("Distiller", 32L, "dspara_1000_0.5",  "DSPC", "Passage classifier",         "Moderate",  "Classifier confidence threshold 0.5 (original label: DSPC_moderate)."),
  list("Distiller", 33L, "dspara_1000_0.75", "DSPC", "Passage classifier",         "Stringent", "Classifier confidence threshold 0.75 (original label: DSPC_stringent)."),
  list("Distiller", 41L, "malletlda_2s",     "SFR",  "Topic finder",               "Lax",       "Mallet LDA removing treatment-linked topics, 2-topic setting (original label: SFR_lax)."),
  list("Distiller", 42L, "malletlda_4s",     "SFR",  "Topic finder",               "Moderate",  "Mallet LDA, 4-topic setting (original label: SFR_moderate)."),
  list("Distiller", 43L, "malletlda_8s",     "SFR",  "Topic finder",               "Stringent", "Mallet LDA, 8-topic setting (original label: SFR_stringent).")
))
setnames(meta, c("block", "ord", "estimator", "family_code", "family_label", "stringency", "meaning"))

stopifnot(setequal(meta$estimator, names(new)))  # every column covered, none invented

tab <- merge(meta, S_new, by = "estimator")
setorder(tab, ord)
tab[, ord := NULL]
setcolorder(tab, c("block", "family_code", "family_label", "stringency", "estimator",
                   "n", "mean", "bias", "sd", "rmse", "min", "max", "meaning"))

num_cols <- c("mean", "bias", "sd", "rmse", "min", "max")
tab_rounded <- copy(tab)
tab_rounded[, (num_cols) := lapply(.SD, function(z) round(z, 6)), .SDcols = num_cols]
fwrite(tab_rounded, tab_out("tab_simulation.csv"))

# ---- cross-check 221005 vs 211230 -------------------------------------------
shared <- intersect(names(new), names(old))
cc <- rbindlist(lapply(shared, function(col) {
  data.table(estimator = col,
             max_abs_row_diff = max(abs(new[[col]] - old[[col]])),
             bias_221005 = mean(new[[col]]) - TRUE_ATE,
             bias_211230 = mean(old[[col]]) - TRUE_ATE,
             sd_221005 = sd(new[[col]]),
             sd_211230 = sd(old[[col]]))
}))
cc[, `:=`(bias_diff = bias_221005 - bias_211230, sd_diff = sd_221005 - sd_211230)]
cc[, material := abs(bias_diff) > 0.01 | abs(sd_diff) > 0.01 | max_abs_row_diff > 1e-9]

only_new <- setdiff(names(new), names(old))
only_old <- setdiff(names(old), names(new))
cc_out <- copy(cc)
cc_num <- c("max_abs_row_diff", "bias_221005", "bias_211230", "sd_221005", "sd_211230", "bias_diff", "sd_diff")
cc_out[, (cc_num) := lapply(.SD, function(z) round(z, 6)), .SDcols = cc_num]
fwrite(cc_out, tab_out("crosscheck_221005_vs_211230.csv"))

# LDA stats of the earlier run (the topic-finder variant used before run 221005)
S_old_lda <- S_old[grepl("^lda_", estimator)]

# ---- console summary -----------------------------------------------------------
fmt <- function(d, k = 3) {
  d2 <- copy(d)
  nc <- names(d2)[vapply(d2, is.numeric, TRUE)]
  d2[, (setdiff(nc, "n")) := lapply(.SD, function(z) round(z, k)), .SDcols = setdiff(nc, "n")]
  d2
}
cat("==== SUMMARY (all_results_221005.csv, run used in the article) ====\n")
print(fmt(tab[, !"meaning"]), nrows = 100)
cat("\n==== CROSS-CHECK shared columns (221005 vs 211230) ====\n")
print(fmt(cc), nrows = 100)
cat("\nColumns only in 221005:", paste(only_new, collapse = ", "), "\n")
cat("Columns only in 211230:", paste(only_old, collapse = ", "), "\n")
cat("\n==== 211230 lda_* stats (old topic-finder variant) ====\n")
print(fmt(S_old_lda), nrows = 100)

# ---- quantities quoted in the text of the article ----------------------------
g <- function(col, stat) tab[estimator == col][[stat]]
claims <- list(
  moderate_bias = tab[stringency == "Moderate", .(family_label, estimator, bias, sd, rmse)],
  sfr_sd_lax_stringent_diff_221005 = g("malletlda_2s", "sd") - g("malletlda_8s", "sd"),
  sd_range_by_family = tab[block == "Distiller",
                           .(sd_min = min(sd), sd_max = max(sd), sd_spread = max(sd) - min(sd)),
                           by = family_label],
  lowest_sd_distiller = tab[block == "Distiller"][which.min(sd),
                            .(family_label, stringency, estimator, sd)],
  distiller_sd_sorted = tab[block == "Distiller", .(family_label, stringency, sd)][order(sd)],
  old_lda_sd_spread_211230 = list(min = min(S_old_lda$sd), max = max(S_old_lda$sd),
                                  spread = max(S_old_lda$sd) - min(S_old_lda$sd))
)
cat("\n==== NUMBERS QUOTED IN THE ARTICLE (221005) ====\n")
cat("Moderate row (bias / sd / rmse):\n"); print(fmt(claims$moderate_bias))
cat(sprintf("\nSFR SD lax - stringent (221005): %.4f\n", claims$sfr_sd_lax_stringent_diff_221005))
cat("SD spread within family:\n"); print(fmt(claims$sd_range_by_family))
cat("Lowest-SD distiller cell:\n"); print(fmt(claims$lowest_sd_distiller))
cat("All 12 distiller cells by SD (ascending):\n"); print(fmt(claims$distiller_sd_sorted))
cat(sprintf("\n211230 lda_* SD min/max/spread: %.3f / %.3f / %.3f\n",
            claims$old_lda_sd_spread_211230$min, claims$old_lda_sd_spread_211230$max,
            claims$old_lda_sd_spread_211230$spread))

# ---- all numbers at full precision ---------------------------------------------
# (the file_* entries record the original relative paths of the two input files)
write_json(
  list(true_ate = TRUE_ATE,
       file_canonical = "data/simulation/all_results_221005.csv",
       file_crosscheck = "data/simulation/all_results_211230.csv",
       tab_221005 = tab,
       stats_211230 = S_old,
       crosscheck_shared = cc,
       columns_only_in_221005 = only_new,
       columns_only_in_211230 = only_old),
  path = tab_out("sim_stats_full.json"),
  digits = 10, pretty = TRUE)

cat("\nWrote:\n  ", tab_out("tab_simulation.csv"), "\n  ",
    tab_out("crosscheck_221005_vs_211230.csv"), "\n  ",
    tab_out("sim_stats_full.json"), "\n", sep = "")
