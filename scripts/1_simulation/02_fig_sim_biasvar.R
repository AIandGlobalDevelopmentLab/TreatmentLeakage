# scripts/1_simulation/02_fig_sim_biasvar.R
# Working variant of the simulation figure (the article's version is drawn by
# 03_fig_sim_biasvar_article.R): bias, standard
# deviation and RMSE of each distiller setting and of the reference estimators.
#
# Design:
#   * 3 columns (Bias | Standard deviation | RMSE), free x scales, zero line on Bias.
#   * Row blocks = 4 distiller families (Lax/Moderate/Stringent rows each)
#     + a "Reference estimators" block (no_clean, not_adjusted, oracle_clean, trueprop).
#   * Shapes per family: Null-space projector = circle,
#     Passage-treatment matcher = triangle, Passage classifier = square,
#     Topic finder = cross; references = gray diamonds.
#   * Colour-blind-checked categorical palette on a white background:
#     #2a78d6 / #1baf7a / #c98500 / #008300; identity is never colour alone
#     (shape + strip labels are redundant encodings).
#
# Input : tab_simulation.csv (written by 01_tab_simulation.R; read from
#         output/tables/ if regenerated, otherwise from results/reference-tables/)
# Output: output/figures/fig_sim_biasvar.pdf (vector) + fig_sim_biasvar_preview.png
# Run tier: Tier A: runs from the shipped files.

source(file.path(Sys.getenv("TL_ROOT", unset = getwd()), "R", "paths.R"))

suppressMessages({
  library(data.table)
  library(ggplot2)
})

tab <- fread(tab_in("tab_simulation.csv"))

# ---- rows for the figure -----------------------------------------------------
fam_levels <- c("Null-space projector", "Passage-treatment matcher",
                "Passage classifier", "Topic finder", "Reference estimators")
fam_strips <- c("Null-space projector"      = "Null-space\nprojector",
                "Passage-treatment matcher" = "Passage-treatment\nmatcher",
                "Passage classifier"        = "Passage\nclassifier",
                "Topic finder"              = "Topic finder",
                "Reference estimators"      = "Reference\nestimators")

dist <- tab[block == "Distiller",
            .(family = family_label, estimator, row_label = stringency, bias, sd, rmse)]

ref_map <- data.table(
  estimator = c("no_clean", "not_adjusted", "oracle_clean", "trueprop"),
  row_label = c("Non-distilled text", "No adjustment for U",
                "Oracle-distilled text", "True propensity"))
refs <- merge(ref_map, tab[block == "Reference", .(estimator, bias, sd, rmse)],
              by = "estimator")
refs[, family := "Reference estimators"]

pd <- rbind(dist, refs[, names(dist), with = FALSE])
pd[, family := factor(family, levels = fam_levels)]

# unique row ids so identical labels ("Lax" etc.) can repeat across facet blocks;
# levels listed bottom-to-top within each block (ggplot draws first level lowest)
pd[, row_id := paste(family, row_label, sep = "|")]
row_order <- c()  # bottom-to-top per block
for (f in fam_levels) {
  labs <- if (f == "Reference estimators") {
    c("True propensity", "Oracle-distilled text", "No adjustment for U", "Non-distilled text")
  } else c("Stringent", "Moderate", "Lax")
  row_order <- c(row_order, paste(f, labs, sep = "|"))
}
pd[, row_id := factor(row_id, levels = row_order)]
row_labs <- setNames(sub("^.*\\|", "", row_order), row_order)

# long format over the three metrics
pl <- melt(pd, id.vars = c("family", "row_id"),
           measure.vars = c("bias", "sd", "rmse"),
           variable.name = "metric", value.name = "value")
metric_levels <- c("Bias", "Standard deviation", "RMSE")
pl[, metric := factor(c(bias = "Bias", sd = "Standard deviation", rmse = "RMSE")[as.character(metric)],
                      levels = metric_levels)]

# zero reference line: Bias panel only (all row blocks)
vline_df <- data.table(metric = factor("Bias", levels = metric_levels), xint = 0)

# ---- aesthetics ----------------------------------------------------------------
PAL <- c("Null-space projector"      = "#2a78d6",
         "Passage-treatment matcher" = "#1baf7a",
         "Passage classifier"        = "#c98500",
         "Topic finder"              = "#008300",
         "Reference estimators"      = "#52514e")
SHP <- c("Null-space projector"      = 16,  # circle
         "Passage-treatment matcher" = 17,  # triangle
         "Passage classifier"        = 15,  # square
         "Topic finder"              = 4,   # cross
         "Reference estimators"      = 18)  # diamond
LEGEND_BREAKS <- fam_levels[1:4]

INK    <- "#1a1a19"
MUTED  <- "#52514e"
GRID   <- "#e1e0d9"

p <- ggplot(pl, aes(x = value, y = row_id, colour = family, shape = family)) +
  geom_vline(data = vline_df, aes(xintercept = xint),
             linetype = "dashed", linewidth = 0.35, colour = MUTED) +
  geom_point(size = 2.6, stroke = 1.1) +
  facet_grid(family ~ metric, scales = "free", space = "free_y",
             labeller = labeller(family = fam_strips)) +
  scale_y_discrete(labels = row_labs) +
  scale_colour_manual(values = PAL, breaks = LEGEND_BREAKS, name = "Distiller family") +
  scale_shape_manual(values = SHP, breaks = LEGEND_BREAKS, name = "Distiller family") +
  expand_limits(x = 0) +
  labs(x = NULL, y = "Distiller") +
  theme_minimal(base_size = 9) +
  theme(
    text                = element_text(colour = INK),
    axis.text           = element_text(colour = INK, size = 7.6),
    axis.title.y        = element_text(size = 9, margin = margin(r = 6)),
    strip.text.x        = element_text(face = "bold", size = 8.2, colour = INK),
    strip.text.y.right  = element_text(angle = 0, hjust = 0, size = 7.4,
                                       colour = MUTED, lineheight = 0.95),
    panel.grid.minor    = element_blank(),
    panel.grid.major.x  = element_line(colour = GRID, linewidth = 0.3),
    panel.grid.major.y  = element_line(colour = GRID, linewidth = 0.3),
    panel.spacing.x     = unit(10, "pt"),
    panel.spacing.y     = unit(5, "pt"),
    legend.position     = "bottom",
    legend.title        = element_text(size = 8.2),
    legend.text         = element_text(size = 7.8),
    legend.margin       = margin(t = 0),
    legend.key.height   = unit(10, "pt"),
    plot.margin         = margin(4, 8, 4, 4)
  ) +
  guides(colour = guide_legend(nrow = 1, override.aes = list(size = 3)),
         shape  = guide_legend(nrow = 1))

W <- 7.2; H <- 4.9
ggsave(fig_out("fig_sim_biasvar.pdf"), p, width = W, height = H,
       device = cairo_pdf)
ggsave(fig_out("fig_sim_biasvar_preview.png"), p, width = W, height = H,
       dpi = 200, bg = "white")
cat("Wrote fig_sim_biasvar.pdf and preview PNG to", DIR_FIGURES, "\n")
