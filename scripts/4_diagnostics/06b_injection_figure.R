# scripts/4_diagnostics/06b_injection_figure.R
# Draws the leakage-injection figure (fig_injection.pdf) from tab_injection.csv,
# without refitting any model. Panels B and C share one y-scale, so that
# differences of about 0.2 pp on a 0-99 pp outcome do not look like slopes; the
# subtitles state the finding (the ATE is nearly flat because the real text
# already saturates the propensity); the caption reports planted-term recall.
# This replaces the first version of the figure written by 06_injection.R.
#
# Input  : tab_injection.csv (written by 06_injection.R; read from output/tables/
#          if regenerated, otherwise from results/reference-tables/)
# Output : output/figures/fig_injection.pdf
# Run tier: Tier A: runs from the shipped files.

source(file.path(Sys.getenv("TL_ROOT", unset = getwd()), "R", "paths.R"))
source(file.path(ROOT, "R", "diag_helpers.R"))

suppressPackageStartupMessages({
  library(patchwork)
})

tab <- read.csv(tab_in("tab_injection.csv"))
ref_ate <- tab$ate_full[tab$delta == 0]
deltas <- tab$delta
ylimBC <- c(9.4, 10.4)

d1 <- tidyr::pivot_longer(tab[, c("delta", "detector_acc", "detector_auc")],
                          -delta, names_to = "metric", values_to = "val")
d1$metric <- factor(d1$metric, levels = c("detector_acc", "detector_auc"),
                    labels = c("CV accuracy", "CV AUC"))
p1 <- ggplot(d1, aes(delta, val, colour = metric)) +
  geom_line(linewidth = 0.6) + geom_point(size = 1.6) +
  scale_colour_manual(values = c("CV accuracy" = PAL$blue, "CV AUC" = PAL$aqua)) +
  scale_y_continuous(limits = c(0.9, 1.0)) +
  labs(x = NULL, y = "Detector performance", tag = "A",
       subtitle = "The text-only classifier flags injected leakage before estimation") +
  theme_leak() + theme(legend.position = c(0.85, 0.25),
                       legend.background = element_rect(fill = "white", colour = NA))

p2 <- ggplot(tab, aes(delta, ate_full)) +
  geom_hline(yintercept = ref_ate, linetype = "22", colour = PAL$secondary, linewidth = 0.4) +
  geom_line(linewidth = 0.6, colour = PAL$blue) + geom_point(size = 1.6, colour = PAL$blue) +
  annotate("text", x = max(deltas), y = ref_ate, hjust = 1, vjust = -0.7, size = 2.5,
           colour = PAL$secondary, label = sprintf("no-injection estimate (%.2f)", ref_ate)) +
  scale_y_continuous(limits = ylimBC) +
  labs(x = NULL, y = "Hajek IPW ATE, mcv (pp)", tag = "B",
       subtitle = "The full-model ATE barely moves: the real text already saturates the propensity") +
  theme_leak()

d3 <- tidyr::pivot_longer(tab[, c("delta", "ate_rescue_K20", "ate_rescue_K50")],
                          -delta, names_to = "rule", values_to = "val")
d3$rule <- factor(d3$rule, levels = c("ate_rescue_K20", "ate_rescue_K50"),
                  labels = c("drop top 20 by F", "drop top 50 by F"))
p3 <- ggplot(d3, aes(delta, val, colour = rule)) +
  geom_hline(yintercept = ref_ate, linetype = "22", colour = PAL$secondary, linewidth = 0.4) +
  geom_line(linewidth = 0.6) + geom_point(size = 1.6) +
  scale_colour_manual(values = setNames(c(PAL$blue, PAL$yellow), levels(d3$rule))) +
  scale_y_continuous(limits = ylimBC) +
  labs(x = expression(paste("Injected leakage strength ", delta,
                            "   (planted-term presence: treated 0.05 + ", delta, ", control 0.05)")),
       y = "Hajek IPW ATE after rescue (pp)", tag = "C",
       subtitle = "Salient-feature distillation catches the planted terms and restores the estimate") +
  theme_leak() + theme(legend.position = c(0.85, 0.22),
                       legend.background = element_rect(fill = "white", colour = NA))

cap <- paste0("Illustrative point estimates (no bootstrap). 20 planted terms at the median nonzero term frequency; ridge propensity\n",
              "(alpha = 0, 5-fold CV, lambda.min); outcome mcv (N = 349).\n",
              "Planted-term recall in top-K by univariate F, at delta = ", paste(deltas, collapse = ", "),
              ":  K = 20: ", paste(tab$planted_in_top20, collapse = ", "),
              " of 20;  K = 50: ", paste(tab$planted_in_top50, collapse = ", "), " of 20.")
fig <- p1 / p2 / p3 +
  plot_annotation(caption = cap,
                  theme = theme(plot.caption = element_text(size = 6.8, colour = PAL$muted, hjust = 0)))
save_pdf(fig, "fig_injection.pdf", width = 5.6, height = 7.8)
cat("done 06b_injection_figure\n")
