# 04_fig_panel_estimates_ranges.R
#
# What the figure shows: the application (effect of IMF labour conditionality on
# five child-health outcomes), in two panels.
#   (a) Estimates with and without text adjustment: for each outcome, the
#       tabular-only estimate (black) and the estimate that also adjusts for the
#       undistilled 16,384-term text (gray). Points are point estimates; thick
#       bars are 90% and thin bars 95% normal-approximation bootstrap intervals.
#   (b) Sensitivity ranges across all leakage-removal settings: the shaded band
#       runs from the lowest to the highest point estimate across all 16,384-term
#       specifications of the four distillers; the open triangles mark the two
#       specifications that attain the ends of the range, each with its own 90%
#       (thick) and 95% (thin) bootstrap interval; the gray circle repeats the
#       text-adjusted estimate of panel (a).
#
# Article figure: estimates and sensitivity ranges (Figure 5 in the revised article;
# see the README for how the numbering relates to arXiv version 1).
# Inputs: fig4_numbers.csv       (panel a, and the gray circle in panel b)
#         fig6_bounds_table.csv  (panel b; rows distillers == "4 (incl. LDA)",
#                                 variant == "A_all_specs")
#         both read with tab_in(): the regenerated copy from 02_figures.R if
#         present, else results/reference-tables/.
# Output: fig_panel_estimates_ranges.pdf in the figures output folder (fig_out()).
# Tier A: runs from the shipped files.
#
# The figure in the submitted article was rendered with Matplotlib from the same
# tables; this script redraws it with ggplot2, so fonts and spacing differ slightly
# while every plotted number is identical.

source(file.path(Sys.getenv("TL_ROOT", unset = getwd()), "R", "paths.R"))

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(patchwork)
})

estimates <- read.csv(tab_in("fig4_numbers.csv"), stringsAsFactors = FALSE)
bounds    <- read.csv(tab_in("fig6_bounds_table.csv"), stringsAsFactors = FALSE)

# ---- outcomes, top to bottom in the table's order ----------------------------
outcomes <- estimates %>%
  filter(series == "Tabular only") %>%
  distinct(outcome, outcome_label) %>%
  mutate(y = rev(seq_len(n())))          # first outcome (Measles) at the top

SERIES_TABULAR <- "Tabular only"
SERIES_TEXT    <- "Tabular + undistilled text"

KEY_LEVELS <- c("Tabular only", "Tabular + text (undistilled)",
                "Lower end of range", "Upper end of range")

# ---- panel (a): tabular only (above) and tabular + text (below) ---------------
OFFSET_A <- 0.14
panel_a <- estimates %>%
  filter(series %in% c(SERIES_TABULAR, SERIES_TEXT)) %>%
  inner_join(select(outcomes, outcome, y_centre = y), by = "outcome") %>%
  mutate(key = ifelse(series == SERIES_TABULAR, KEY_LEVELS[1], KEY_LEVELS[2]),
         y = ifelse(series == SERIES_TABULAR, y_centre + OFFSET_A, y_centre - OFFSET_A))

# ---- panel (b): lower end (above), band + text estimate (middle), upper end (below)
OFFSET_B <- 0.18
ends <- bounds %>%
  filter(distillers == "4 (incl. LDA)", variant == "A_all_specs") %>%
  inner_join(select(outcomes, outcome, y_centre = y), by = "outcome") %>%
  mutate(key = ifelse(Bound == "Lower", KEY_LEVELS[3], KEY_LEVELS[4]),
         y = ifelse(Bound == "Lower", y_centre + OFFSET_B, y_centre - OFFSET_B))
stopifnot(nrow(ends) == 2 * nrow(outcomes))

band <- ends %>%
  group_by(outcome, y_centre) %>%
  summarise(lowest = point[Bound == "Lower"], highest = point[Bound == "Upper"],
            .groups = "drop")

text_estimate <- panel_a %>%
  filter(series == SERIES_TEXT) %>%
  mutate(y = y_centre)

cat("Panel (a), from fig4_numbers.csv:\n")
print(select(panel_a, outcome_label, series, point, ci90_lo, ci90_hi, ci95_lo, ci95_hi),
      digits = 6)
cat("\nPanel (b) ends of the range, from fig6_bounds_table.csv:\n")
print(select(ends, outcome_label, Bound, spec, point, ci90_lo, ci90_hi, ci95_lo, ci95_hi),
      digits = 6)
cat("\nPanel (b) shaded band (lowest to highest point estimate):\n")
print(as.data.frame(band), digits = 6)

# ---- shared look ---------------------------------------------------------------
BLACK <- "#111111"; GRAY <- "#888888"; BLUE <- "#2c5f8a"
BAND <- "#cbd7e2"; ZERO_LINE <- "#c0392b"
COLOUR <- c(BLACK, GRAY, BLUE, BLUE)
FILL   <- c(BLACK, GRAY, "white", "white")
SHAPE  <- c(21, 21, 25, 24)     # filled circles; open down / up triangles
SIZE   <- c(2.5, 2.5, 2.05, 2.05)
names(COLOUR) <- names(FILL) <- names(SHAPE) <- names(SIZE) <- KEY_LEVELS
STROKE <- 1.1                   # marker outline
THICK <- 1.22; THIN <- 0.52     # line widths of the 90% and 95% intervals
BAND_WIDTH <- 2.58              # thickness of the shaded band
X_LABEL <- "Effect (pp; mortality per 1,000 live births)"

shared_scales <- list(
  scale_colour_manual(values = COLOUR, limits = KEY_LEVELS, name = NULL),
  scale_fill_manual(values = FILL, limits = KEY_LEVELS, name = NULL),
  scale_shape_manual(values = SHAPE, limits = KEY_LEVELS, name = NULL),
  scale_size_manual(values = SIZE, limits = KEY_LEVELS, name = NULL),
  scale_y_continuous(breaks = outcomes$y, labels = outcomes$outcome_label,
                     expand = expansion(add = 0.6))
)
shared_theme <- theme_classic(base_size = 9.5) +
  theme(axis.text = element_text(colour = "black", size = 9.5),
        axis.title.x = element_text(size = 9.5, margin = margin(t = 3)),
        axis.line = element_line(colour = "black", linewidth = 0.375),
        axis.ticks = element_line(colour = "black", linewidth = 0.375),
        axis.ticks.length = unit(3.5, "pt"),
        plot.title = element_text(face = "bold", size = 10.5, hjust = 0),
        plot.title.position = "panel")

p_a <- ggplot(panel_a, aes(y = y, colour = key)) +
  geom_vline(xintercept = 0, colour = ZERO_LINE, linetype = "dashed", linewidth = 0.52) +
  geom_segment(aes(x = ci95_lo, xend = ci95_hi, yend = y), linewidth = THIN) +
  geom_segment(aes(x = ci90_lo, xend = ci90_hi, yend = y), linewidth = THICK) +
  geom_point(aes(x = point, fill = key, shape = key, size = key), stroke = STROKE) +
  shared_scales +
  scale_x_continuous(breaks = scales::breaks_extended(n = 7),      # ticks every 5
                     labels = scales::label_number(style_negative = "minus")) +
  guides(colour = "none", fill = "none", shape = "none", size = "none") +  # legend comes from (b)
  labs(x = X_LABEL, y = NULL, title = "(a) Estimates with and without text adjustment") +
  shared_theme

# Panel (b) draws the legend for the whole figure: show.legend = TRUE makes it list
# all four keys, including "Tabular only", which appears only in panel (a).
p_b <- ggplot(ends, aes(y = y, colour = key)) +
  geom_vline(xintercept = 0, colour = ZERO_LINE, linetype = "dashed", linewidth = 0.52) +
  geom_segment(data = band, inherit.aes = FALSE, colour = BAND, linewidth = BAND_WIDTH,
               aes(x = lowest, xend = highest, y = y_centre, yend = y_centre)) +
  geom_segment(aes(x = ci95_lo, xend = ci95_hi, yend = y), linewidth = THIN,
               show.legend = FALSE) +
  geom_segment(aes(x = ci90_lo, xend = ci90_hi, yend = y), linewidth = THICK,
               show.legend = FALSE) +
  geom_point(data = bind_rows(text_estimate, ends),
             aes(x = point, fill = key, shape = key, size = key), stroke = STROKE,
             show.legend = TRUE) +
  shared_scales +
  scale_x_continuous(labels = scales::label_number(style_negative = "minus")) +  # ticks every 10
  labs(x = X_LABEL, y = NULL,
       title = "(b) Sensitivity ranges across all leakage-removal settings") +
  shared_theme +
  theme(axis.text.y = element_blank())

p <- (p_a | p_b) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom",
        legend.text = element_text(size = 8.6, margin = margin(l = 2, r = 18)),
        legend.margin = margin(t = 4))

ggsave(fig_out("fig_panel_estimates_ranges.pdf"), p, width = 11.4, height = 4.7,
       device = cairo_pdf)
cat("\nWrote", fig_out("fig_panel_estimates_ranges.pdf"), "\n")
