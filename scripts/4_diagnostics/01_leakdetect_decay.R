# scripts/4_diagnostics/01_leakdetect_decay.R
# Treatment predictability of the text as distillation removes more of it
# (leakage-detection decay), from the stored classifier accuracies in all_stats.json.
# Panel A: T-classification accuracy of RETAINED text vs proportion of text removed.
# Panel B: T-classification accuracy of the REMOVED text vs proportion of text removed
#          (leakage forensics: removed text predicting T above chance = distiller is
#           removing T-informative content).
# Both panels use the realized proportion of text removed (1 - prop_retained) on the
# x-axis, because raw thresholds are not comparable across distiller families
# (cosine threshold vs keep-fraction); the raw thresholds are in the CSV.
#
# Input  : data/application/all_stats.json
# Outputs: output/tables/tab_leakdetect.csv, output/figures/fig_leakdetect_decay.pdf
# Run tier: Tier A: runs from the shipped files.

source(file.path(Sys.getenv("TL_ROOT", unset = getwd()), "R", "paths.R"))
source(file.path(ROOT, "R", "diag_helpers.R"))

suppressPackageStartupMessages({
  library(patchwork)
  library(scales)
  library(jsonlite)
})

js <- fromJSON(file.path(DIR_DATA_APP, "all_stats.json"))
cat("JSON top-level keys (", length(js), "):\n", paste(names(js), collapse = ", "), "\n\n")

DUMMY <- js$dummy[["0"]]                       # majority-class rate
nd <- sapply(js[grep("^no_distill_v", names(js))], function(b) b[["0"]])
nd_idx <- as.integer(sub("no_distill_v", "", names(nd)))
nd <- nd[order(nd_idx)]
cat(sprintf("dummy (majority class): %.7f\n", DUMMY))
cat(sprintf("no_distill v1..v15 range: %.4f - %.4f\n", min(nd), max(nd)))
cat(sprintf("no_distill_v14 == v16384 no-removal value? %s\n",
            isTRUE(all.equal(nd[["no_distill_v14"]], js$overlap_v16384[["1.0"]], tolerance = 1e-12))))

# ---- tidy the five deletion-family blocks (vocab 16384) ----------------------
fams <- c("overlap", "dspara", "random", "prefix", "suffix")
fam_lab <- c(overlap = "Passage-treatment matcher (cosine similarity)",
             dspara  = "Passage classifier (distant supervision)",
             random  = "Random deletion baseline",
             prefix  = "Prefix-retention baseline",
             suffix  = "Suffix-retention baseline")
param_type <- c(overlap = "cosine_threshold", dspara = "classifier_score_threshold",
                random = "target_keep_fraction", prefix = "target_keep_fraction",
                suffix = "target_keep_fraction")

tidy_fam <- function(f) {
  acc  <- js[[paste0(f, "_v16384")]]
  prop <- js[[paste0(f, "_v16384_prop")]]
  rem  <- js[[paste0(f, "_v16384_removed")]]
  keys <- names(acc)
  stopifnot(all(keys %in% names(prop)), all(keys %in% names(rem)))
  data.frame(block = paste0(f, "_v16384"), family = f, vocab = 16384L,
             param_type = param_type[[f]], param = as.numeric(keys),
             prop_retained = as.numeric(prop[keys]),
             prop_removed  = 1 - as.numeric(prop[keys]),
             acc_retained  = as.numeric(acc[keys]),
             acc_removed   = as.numeric(rem[keys]))
}
del <- do.call(rbind, lapply(fams, tidy_fam))
del <- del[order(del$family, del$prop_removed), ]

# ---- other blocks (no text-proportion axis; table only) ----------------------
oth <- list()
oth$no_distill <- data.frame(
  block = names(nd), family = "no_distill", vocab = 2L^nd_idx[order(nd_idx)],
  param_type = "vocab_index_2^k (index 14 = 16,384 terms; its values equal the no-removal values of the other families)",
  param = sort(nd_idx), prop_retained = 1, prop_removed = 0,
  acc_retained = as.numeric(nd), acc_removed = NA)
oth$dummy <- data.frame(block = "dummy", family = "dummy", vocab = NA_integer_,
                        param_type = "majority_class", param = NA,
                        prop_retained = NA, prop_removed = NA,
                        acc_retained = DUMMY, acc_removed = NA)
for (v in c(256, 1024, 4096, 16384)) {
  b <- js[[paste0("inlp_v", v)]]
  oth[[paste0("inlp", v)]] <- data.frame(
    block = paste0("inlp_v", v), family = "inlp", vocab = v,
    param_type = "inlp_iteration", param = as.numeric(names(b)),
    prop_retained = NA, prop_removed = NA,
    acc_retained = as.numeric(unlist(b)), acc_removed = NA)
}
b <- js$malletlda_t32
oth$lda <- data.frame(block = "malletlda_t32", family = "malletlda", vocab = NA_integer_,
                      param_type = "topic_index_0_31 (the source file does not document the index; accuracy declines with it)",
                      param = as.numeric(names(b)),
                      prop_retained = NA, prop_removed = NA,
                      acc_retained = as.numeric(unlist(b)), acc_removed = NA)

tab <- rbind(del, do.call(rbind, oth))
write.csv(tab, tab_out("tab_leakdetect.csv"), row.names = FALSE)
cat("wrote", tab_out("tab_leakdetect.csv"), "-", nrow(tab), "rows\n")

# ---- headline numbers (console) ----------------------------------------------
ov <- del[del$family == "overlap", ]
cat("\n-- overlap (cosine) headline --\n")
cat(sprintf("max prop removed: %.4f (thr %.4g) with retained acc %.4f\n",
            max(ov$prop_removed), ov$param[which.max(ov$prop_removed)],
            ov$acc_retained[which.max(ov$prop_removed)]))
cat(sprintf("retained-acc range over thresholds: %.4f - %.4f\n", min(ov$acc_retained), max(ov$acc_retained)))
sub <- ov[ov$prop_removed > 0.5, ]
cat(sprintf("retained-acc range when >50%% removed: %.4f - %.4f\n", min(sub$acc_retained), max(sub$acc_retained)))
cat(sprintf("removed-text acc at max removal: %.4f\n", ov$acc_removed[which.max(ov$prop_removed)]))
cat(sprintf("removed-text acc first exceeds 0.75 at prop_removed = %.4f (thr %.4g)\n",
            min(ov$prop_removed[ov$acc_removed > 0.75 & ov$prop_removed > 0]),
            ov$param[ov$prop_removed == min(ov$prop_removed[ov$acc_removed > 0.75 & ov$prop_removed > 0])][1]))
rd <- del[del$family == "random", ]
cat("\n-- random deletion --\n")
r5 <- rd[abs(rd$prop_retained - 0.05) < 0.01 & !is.na(rd$prop_retained), ]
cat(sprintf("acc with ~5%% of text retained: %.4f\n", r5$acc_retained[1]))
r25 <- rd[abs(rd$prop_retained - 0.025) < 0.005, ]
cat(sprintf("acc with ~2.5%% retained: %.4f\n", r25$acc_retained[1]))
dp <- del[del$family == "dspara", ]
cat("\n-- dspara --\n")
cat(sprintf("max removed-text acc: %.4f at prop_removed %.4f (thr %.3g)\n",
            max(dp$acc_removed), dp$prop_removed[which.max(dp$acc_removed)],
            dp$param[which.max(dp$acc_removed)]))
cat("\n-- inlp v16384 --\n")
print(round(subset(tab, block == "inlp_v16384")[, c("param", "acc_retained")], 4))

# ---- figure -------------------------------------------------------------------
fam_cols <- c(overlap = PAL$blue, dspara = PAL$aqua, random = PAL$yellow,
              prefix = PAL$green, suffix = PAL$violet)
del$family <- factor(del$family, levels = fams)   # fixed slot order

band <- data.frame(ymin = min(nd), ymax = max(nd))
mk_panel <- function(dat, yvar, ylab, tag, show_band = TRUE) {
  p <- ggplot(dat, aes(x = prop_removed, y = .data[[yvar]], colour = family))
  if (show_band)
    p <- p + geom_rect(data = band, aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
                       inherit.aes = FALSE, fill = PAL$grid, alpha = 0.45)
  p +
    geom_hline(yintercept = DUMMY, linetype = "22", colour = PAL$secondary, linewidth = 0.4) +
    # baselines: thin lines; the two actual distillers: line + point (emphasis)
    geom_line(data = subset(dat, family %in% c("random", "prefix", "suffix")),
              linewidth = 0.45, alpha = 0.9) +
    geom_line(data = subset(dat, family %in% c("overlap", "dspara")), linewidth = 0.6) +
    geom_point(data = subset(dat, family %in% c("overlap", "dspara")), size = 1.1) +
    scale_colour_manual(values = fam_cols, labels = fam_lab, drop = FALSE) +
    scale_x_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1),
                       expand = expansion(mult = c(0.01, 0.02))) +
    scale_y_continuous(limits = c(0.45, 0.90), breaks = seq(0.5, 0.9, 0.1)) +
    labs(x = "Proportion of text removed", y = ylab, tag = tag) +
    theme_leak()
}

pA <- mk_panel(del, "acc_retained",
               "Treatment-classification accuracy (retained text)", "A") +
  annotate("text", x = 0.02, y = min(nd) + 0.012, hjust = 0, size = 2.5,
           colour = PAL$secondary,
           label = "No-distillation accuracy across probe vocabularies (0.63–0.81)") +
  annotate("text", x = 0.02, y = DUMMY + 0.012, hjust = 0, size = 2.5,
           colour = PAL$secondary, label = "Majority class (0.511)")

pB <- mk_panel(del, "acc_removed",
               "Treatment-classification accuracy (removed text)", "B") +
  annotate("text", x = 0.98, y = DUMMY - 0.02, hjust = 1, size = 2.5,
           colour = PAL$secondary, label = "Majority class (0.511)")

fig <- pA + pB + plot_layout(guides = "collect") &
  theme(legend.position = "bottom") &
  guides(colour = guide_legend(nrow = 2, byrow = TRUE))

save_pdf(fig, "fig_leakdetect_decay.pdf", width = 7.2, height = 3.9)
cat("done 01_leakdetect_decay\n")
