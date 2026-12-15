# 04b_term_deletion_figure.R
#
# What the figure shows: the iterative term-deletion test. A text-only classifier
# predicts treatment (a binding labour-market condition or none, among IMF arrangements) from the 16,384-term document-term
# matrix. In each round the most treatment-predictive surviving terms are deleted
# and the classifier is retrained (blue circles); the comparison curve deletes the
# same number of random terms per round (orange squares). The y-axis is the
# out-of-fold classification accuracy; the dashed red line is the accuracy of
# always guessing the majority class. Round 0 is the intact vocabulary and is
# shared by both curves.
#
# Article figure: term deletion (appendix; Figure 8 in the revised article; see the
# README for how the numbering relates to arXiv version 1).
# Input : tab_hydra.csv (read with tab_in(): the regenerated copy from
#         04_term_deletion.R if present, else results/reference-tables/).
# Output: fig_hydra_decay.pdf in the figures output folder (fig_out()).
# Tier A: runs from the shipped files.
#
# The figure in the submitted article was rendered with Matplotlib from the same
# table; this script redraws it with ggplot2, so fonts and spacing differ slightly
# while every plotted number is identical.

source(file.path(Sys.getenv("TL_ROOT", unset = getwd()), "R", "paths.R"))

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

hydra <- read.csv(tab_in("tab_hydra.csv"), stringsAsFactors = FALSE)

# ---- numbers used in the labels, all taken from the table ---------------------
per_round <- unique(diff(sort(unique(hydra$n_terms_removed_cum))))
stopifnot(length(per_round) == 1)               # the same number deleted every round
last_round   <- max(hydra$round)
removed_last <- max(hydra$n_terms_removed_cum)
chance       <- unique(hydra$chance_majority_rate)
stopifnot(length(chance) == 1)

Y_LIMITS <- c(0.45, 1.0)                        # fixed axis range of the submitted figure
stopifnot(all(c(hydra$accuracy, chance) > Y_LIMITS[1] &
              c(hydra$accuracy, chance) <= Y_LIMITS[2]))   # nothing may fall off the axis

KEY_TARGETED <- sprintf("Delete %d most treatment-predictive terms per round", per_round)
KEY_RANDOM   <- sprintf("Delete %d random terms per round", per_round)
KEY_CHANCE   <- "Chance (majority class)"
KEY_LEVELS   <- c(KEY_TARGETED, KEY_RANDOM, KEY_CHANCE)

curves <- hydra %>%
  mutate(key = factor(ifelse(arm == "targeted", KEY_TARGETED, KEY_RANDOM),
                      levels = KEY_LEVELS)) %>%
  arrange(key, round)
chance_line <- data.frame(y = chance, key = factor(KEY_CHANCE, levels = KEY_LEVELS))

cat("Plotted values (from tab_hydra.csv):\n")
print(select(curves, arm, round, n_terms_removed_cum, accuracy), digits = 6)
cat(sprintf("\nChance (majority class) line: %.6f\n", chance))

# ---- figure ---------------------------------------------------------------------
COLOUR   <- setNames(c("#1f77b4", "#ff7f0e", "#c0392b"), KEY_LEVELS)
SHAPE    <- setNames(c(16, 15, NA), KEY_LEVELS)        # circles, squares, no marker
SIZE     <- setNames(c(2.5, 2.85, 1), KEY_LEVELS)        # equal-looking circles and squares
LINETYPE <- setNames(c("solid", "solid", "dashed"), KEY_LEVELS)
LINEWIDTH <- setNames(c(0.94, 0.94, 0.56), KEY_LEVELS)

title_text <- paste0("Iterative term-deletion test: does deleting the most treatment-predictive\n",
                     "terms erase the signal?")
caption_text <- paste0(
  "Each round ranks the surviving terms by their association with treatment (ANOVA F-statistic),\n",
  "deletes the top ", per_round, ", and retrains the text-only ridge classifier; ",
  "the comparison curve deletes at random.")
x_label <- sprintf("Deletion round (round %d = %s terms removed)", last_round,
                   format(removed_last, big.mark = ","))

p <- ggplot(curves, aes(x = round, y = accuracy, colour = key)) +
  geom_hline(data = chance_line, aes(yintercept = y, colour = key, linetype = key,
                                     linewidth = key)) +
  geom_line(aes(linetype = key, linewidth = key)) +
  geom_point(aes(shape = key, size = key)) +
  scale_colour_manual(values = COLOUR, limits = KEY_LEVELS, name = NULL) +
  scale_shape_manual(values = SHAPE, limits = KEY_LEVELS, name = NULL) +
  scale_size_manual(values = SIZE, limits = KEY_LEVELS, name = NULL) +
  scale_linetype_manual(values = LINETYPE, limits = KEY_LEVELS, name = NULL) +
  scale_linewidth_manual(values = LINEWIDTH, limits = KEY_LEVELS, name = NULL) +
  scale_x_continuous(breaks = 0:last_round, expand = expansion(add = 0.5)) +
  scale_y_continuous(limits = Y_LIMITS, breaks = seq(0.5, 1.0, by = 0.1),
                     expand = expansion(0)) +
  labs(x = x_label,
       y = "Out-of-fold classification accuracy\n(treatment vs control)",
       title = title_text, caption = caption_text) +
  coord_cartesian(clip = "off") +
  theme_classic(base_size = 10) +
  theme(axis.text = element_text(colour = "black", size = 10),
        axis.title = element_text(size = 11),
        axis.line = element_line(colour = "black", linewidth = 0.375),
        axis.ticks = element_line(colour = "black", linewidth = 0.375),
        axis.ticks.length = unit(3.5, "pt"),
        plot.title = element_text(face = "bold", size = 12, lineheight = 1),
        plot.title.position = "panel",
        plot.caption = element_text(colour = "#555555", size = 9, hjust = 0,
                                    lineheight = 1.1, margin = margin(t = 10)),
        plot.caption.position = "panel",
        legend.position = "inside",
        legend.position.inside = c(0.99, 0.62),
        legend.justification = c(1, 0.5),
        legend.text = element_text(size = 9.5),
        legend.key.width = unit(26, "pt"),
        legend.background = element_blank(),
        plot.margin = margin(6, 12, 6, 6))

ggsave(fig_out("fig_hydra_decay.pdf"), p, width = 9.4, height = 3.8, device = cairo_pdf)
cat("\nWrote", fig_out("fig_hydra_decay.pdf"), "\n")
