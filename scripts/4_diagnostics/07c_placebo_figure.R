# scripts/4_diagnostics/07c_placebo_figure.R
# Draws the placebo-injection figure (fig_injection_placebo.pdf) from
# tab_injection_placebo.csv, without refitting any model. Annotation positions
# keep every label inside its panel (Panel C: delta = 0 and tabular-only lines;
# Panel A: chance line placed clear of the curves).
# This replaces the first version of the figure written by 07_placebo_injection.R.
#
# Input  : tab_injection_placebo.csv (written by 07_placebo_injection.R; read from
#          output/tables/ if regenerated, otherwise from results/reference-tables/)
# Output : output/figures/fig_injection_placebo.pdf
# Run tier: Tier A: runs from the shipped files.

source(file.path(Sys.getenv("TL_ROOT", unset = getwd()), "R", "paths.R"))
source(file.path(ROOT, "R", "diag_helpers.R"))

suppressPackageStartupMessages({
  library(patchwork)
  library(scales)
})

tab <- read.csv(tab_in("tab_injection_placebo.csv"))
sw  <- tab[!is.na(tab$delta), ]
ate0    <- sw$ate_hajek[sw$delta == 0]
ate_tab <- tab$ate_hajek[tab$condition == "tabular_only"]
deltas  <- sw$delta
maj <- 182 / 349   # sample majority rate (treated share), mcv sample

d1 <- tidyr::pivot_longer(sw[, c("delta", "detector_acc", "detector_auc")],
                          -delta, names_to = "metric", values_to = "val")
d1$metric <- factor(d1$metric, levels = c("detector_acc", "detector_auc"),
                    labels = c("CV accuracy", "CV AUC"))
p1 <- ggplot(d1, aes(delta, val, colour = metric)) +
  geom_hline(yintercept = maj, linetype = "22", colour = PAL$secondary, linewidth = 0.4) +
  annotate("text", x = 0, y = maj, hjust = 0, vjust = -0.8, size = 2.5,
           colour = PAL$secondary,
           label = sprintf("chance accuracy (majority class) = %.3f; chance AUC = 0.5", maj)) +
  geom_line(linewidth = 0.6) + geom_point(size = 1.6) +
  scale_colour_manual(values = c("CV accuracy" = PAL$blue, "CV AUC" = PAL$aqua)) +
  scale_y_continuous(limits = c(0.35, 1)) +
  labs(x = NULL, y = "Detector performance", tag = "A",
       subtitle = "Detector on permuted (leakage-free) text: silent at δ = 0, fires as δ grows") +
  theme_leak()

d2 <- tidyr::pivot_longer(sw[, c("delta", "recall_top20", "recall_top50")],
                          -delta, names_to = "rule", values_to = "val")
d2$rule <- factor(d2$rule, levels = c("recall_top20", "recall_top50"),
                  labels = c("top 20 by F", "top 50 by F"))
p2 <- ggplot(d2, aes(delta, val, colour = rule)) +
  geom_line(linewidth = 0.6) + geom_point(size = 1.6) +
  scale_colour_manual(values = c("top 20 by F" = PAL$blue, "top 50 by F" = PAL$yellow)) +
  scale_y_continuous(limits = c(0, 1), labels = percent_format(accuracy = 1)) +
  labs(x = NULL, y = "Recall of 20 planted terms", tag = "B",
       subtitle = "Univariate-F screening recovers the planted terms") +
  theme_leak()

p3 <- ggplot(sw, aes(delta, ate_hajek)) +
  geom_hline(yintercept = ate0, linetype = "22", colour = PAL$secondary, linewidth = 0.4) +
  geom_hline(yintercept = ate_tab, linetype = "13", colour = PAL$violet, linewidth = 0.45) +
  annotate("text", x = 0.02, y = ate0, hjust = 0, vjust = 1.8, size = 2.5,
           colour = PAL$secondary,
           label = sprintf("δ = 0 estimate (%.2f) = unadjusted difference in means (10.65)", ate0)) +
  annotate("text", x = max(deltas), y = ate_tab, hjust = 1, vjust = -0.8, size = 2.5,
           colour = PAL$violet,
           label = sprintf("tabular-only estimate (%.2f; pipeline 5.70)", ate_tab)) +
  geom_line(linewidth = 0.6, colour = PAL$blue) +
  geom_point(size = 1.6, colour = PAL$blue) +
  scale_y_continuous(limits = c(4.3, 11.5), breaks = 5:11) +
  labs(x = expression(paste("Injected leakage strength ", delta,
                            "  (planted-term presence: treated 0.05 + ", delta,
                            ", control 0.05)")),
       y = "Hajek IPW ATE, mcv (pp)", tag = "C",
       subtitle = "Estimate from tabular + permuted text + planted terms") +
  theme_leak()

fig <- p1 / p2 / p3 +
  plot_annotation(
    caption = paste0("Placebo corpus: each unit keeps its tabular data, treatment, and outcome but receives another unit's text\n",
                     "(one fixed permutation, seed 42) — no real text–treatment or text–confounder link survives. 20 planted terms;\n",
                     "ridge propensity (alpha = 0, 5-fold CV, lambda.min); outcome mcv (N = 349). Illustrative point estimates (no bootstrap)."),
    theme = theme(plot.caption = element_text(size = 7, colour = PAL$muted, hjust = 0)))
save_pdf(fig, "fig_injection_placebo.pdf", width = 5.4, height = 7.6)
cat("done 07c_placebo_figure\n")
