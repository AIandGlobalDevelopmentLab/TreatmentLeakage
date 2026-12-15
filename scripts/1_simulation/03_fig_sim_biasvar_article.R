# 03_fig_sim_biasvar_article.R
#
# What the figure shows: the simulation study. For every estimator it plots the
# bias, the standard deviation and the root mean squared error (RMSE) over 1,000
# simulated batches with a true effect of 5, one pane per metric. Estimator names
# are on the left: first the reference estimators (gray diamonds), then the four
# distiller families at three stringency settings each (colour depth = stringency:
# light = lax, dark = stringent). In each pane the best distiller setting is drawn
# as a larger orange circle and labelled "best" (smallest absolute bias, smallest
# standard deviation, smallest RMSE; reference estimators do not compete).
#
# Article figure: the simulation figure (Figure 3 in the revised article; see the
# README for how the numbering relates to arXiv version 1).
# Input : tab_simulation.csv (read with tab_in(): the regenerated copy from
#         01_tab_simulation.R if present, else results/reference-tables/).
# Output: fig_sim_biasvar_v2.pdf in the figures output folder (fig_out()).
# Tier A: runs from the shipped files.
#
# The figure in the submitted article was rendered with Matplotlib from the same
# table; this script redraws it with ggplot2, so fonts and spacing differ slightly
# while every plotted number is identical.

source(file.path(Sys.getenv("TL_ROOT", unset = getwd()), "R", "paths.R"))

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

sim <- read.csv(tab_in("tab_simulation.csv"), stringsAsFactors = FALSE, na.strings = "")

# ---- rows: reference estimators first, then the distillers --------------------
# Order within each block is the table's order; stringency runs Lax, Moderate, Stringent.
STRINGENCY_LEVELS <- c("Lax", "Moderate", "Stringent")

rows <- sim %>%
  mutate(block = factor(block, levels = c("Reference", "Distiller")),
         family_order = match(family_label, unique(family_label)),
         stringency = factor(stringency, levels = STRINGENCY_LEVELS)) %>%
  arrange(block, family_order, stringency) %>%
  mutate(label = ifelse(block == "Reference", family_label,
                        paste0(family_label, " (", stringency, ")")))

# Vertical position of each row (top row = 0). Rows are one unit apart; a little
# extra space separates the reference block from the distillers (0.6) and one
# distiller family from the next (0.4), as in the submitted figure.
rows <- rows %>%
  mutate(step = case_when(row_number() == 1 ~ 0,
                          block != lag(block) ~ 1.6,
                          family_label != lag(family_label) & block == "Distiller" ~ 1.4,
                          TRUE ~ 1),
         y = cumsum(step))

# ---- long format: one row per estimator and metric ----------------------------
METRIC_LABELS <- c(bias = "Bias", sd = "Standard deviation", rmse = "RMSE")

plot_data <- rows %>%
  select(block, label, stringency, y, bias, sd, rmse) %>%
  pivot_longer(c(bias, sd, rmse), names_to = "metric", values_to = "value") %>%
  mutate(metric = factor(METRIC_LABELS[metric], levels = METRIC_LABELS))

# Best distiller setting in each pane: smallest |bias|, smallest SD, smallest RMSE.
plot_data <- plot_data %>%
  group_by(metric) %>%
  mutate(score = ifelse(metric == "Bias", abs(value), value),
         is_best = block == "Distiller" &
           score == min(score[block == "Distiller"])) %>%
  ungroup()
stopifnot(sum(plot_data$is_best) == length(METRIC_LABELS))   # exactly one per pane

KEY_LEVELS <- c(STRINGENCY_LEVELS, "Best in panel", "Reference estimators")
plot_data <- plot_data %>%
  mutate(key = case_when(is_best ~ "Best in panel",
                         block == "Reference" ~ "Reference estimators",
                         TRUE ~ as.character(stringency)),
         key = factor(key, levels = KEY_LEVELS)) %>%
  arrange(is_best)                       # draw the highlighted point last, on top

best <- filter(plot_data, is_best)
zero_line <- data.frame(metric = factor("Bias", levels = METRIC_LABELS), x = 0)

cat("Plotted values (from tab_simulation.csv), top row first:\n")
print(select(rows, label, estimator, bias, sd, rmse), digits = 6)
cat("\nHighlighted as best:\n")
print(as.data.frame(select(best, metric, label, value)), digits = 6)

# ---- colours (sequential blues stay ordered in grayscale) --------------------
FILL <- c("Lax" = "#9ecae1", "Moderate" = "#3182bd", "Stringent" = "#08519c",
          "Best in panel" = "#d95f02", "Reference estimators" = "#777777")
EDGE <- c(FILL[STRINGENCY_LEVELS], "Best in panel" = "black",
          "Reference estimators" = "#777777")
SHAPE <- c("Lax" = 21, "Moderate" = 21, "Stringent" = 21,
           "Best in panel" = 21, "Reference estimators" = 23)
SIZE <- c("Lax" = 2.05, "Moderate" = 2.05, "Stringent" = 2.05,
          "Best in panel" = 3.7, "Reference estimators" = 2.1)
BEST_TEXT <- "#d95f02"
ZERO_LINE <- "#c0392b"

p <- ggplot(plot_data, aes(x = value, y = y)) +
  geom_vline(data = zero_line, aes(xintercept = x),
             colour = ZERO_LINE, linetype = "dashed", linewidth = 0.47) +
  geom_point(aes(fill = key, colour = key, shape = key, size = key), stroke = 0.75) +
  geom_text(data = best, label = "best", hjust = -0.5, colour = BEST_TEXT,
            fontface = "bold", size = 8, size.unit = "pt") +
  facet_wrap(~ metric, nrow = 1, scales = "free_x",
             axes = "all_y", axis.labels = "margins") +   # y ticks in every pane, names once
  scale_x_continuous(breaks = scales::breaks_extended(n = 7),
                     labels = scales::label_number(style_negative = "minus")) +
  scale_y_reverse(breaks = rows$y, labels = rows$label,
                  expand = expansion(add = 1)) +
  scale_fill_manual(values = FILL, limits = KEY_LEVELS, name = NULL) +
  scale_colour_manual(values = EDGE, limits = KEY_LEVELS, name = NULL) +
  scale_shape_manual(values = SHAPE, limits = KEY_LEVELS, name = NULL) +
  scale_size_manual(values = SIZE, limits = KEY_LEVELS, name = NULL) +
  labs(x = NULL, y = NULL) +
  coord_cartesian(clip = "off") +
  theme_classic(base_size = 8.5) +
  theme(axis.text = element_text(colour = "black", size = 8.5),
        axis.line = element_line(colour = "black", linewidth = 0.375),
        axis.ticks = element_line(colour = "black", linewidth = 0.375),
        axis.ticks.length = unit(3.5, "pt"),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 11, hjust = 0,
                                  margin = margin(b = 4)),
        panel.spacing.x = unit(0.42, "in"),
        legend.position = "bottom",
        legend.text = element_text(size = 9, margin = margin(l = 2, r = 16)),
        legend.margin = margin(t = 8),
        plot.margin = margin(6, 18, 4, 4)) +
  guides(fill = guide_legend(nrow = 1))

ggsave(fig_out("fig_sim_biasvar_v2.pdf"), p, width = 12.9, height = 7.0,
       device = cairo_pdf)
cat("\nWrote", fig_out("fig_sim_biasvar_v2.pdf"), "\n")
