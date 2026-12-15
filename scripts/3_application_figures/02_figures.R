# scripts/3_application_figures/02_figures.R
# Application figures and the tables of the numbers behind them. The numbers 4 to 6
# below are the working names used in the file names, not the article's figure
# numbers (the README maps scripts to article figures):
#   Figure 4  (fig4_text_vs_tabular.pdf, fig4_numbers.csv): tabular-only vs
#             tabular + undistilled text, normal-approximation intervals;
#   Figure 4b (fig4b_percentile_variant.pdf, fig4b_numbers.csv): same with
#             percentile bootstrap intervals;
#   Figure 5  (fig5_sensitivity_16384_4distillers.pdf, fig5_data_16384.csv):
#             all four distillers at vocabulary size 16,384;
#   Figure 6  (fig6_bounds_4distillers.pdf, fig6_bounds_table.csv): min/max
#             envelope across specifications;
#   Appendix  (figA_<distiller>_allsizes.pdf): every size for each distiller.
#
# Inputs : data_tabular.csv, data_specs.csv (written by 01_extract_estimates.R;
#          read from output/tables/ if regenerated, otherwise results/reference-tables/)
# Outputs: PDFs in output/figures/, CSV number tables in output/tables/
# Run tier: Tier A: runs from the shipped files.

source(file.path(Sys.getenv("TL_ROOT", unset = getwd()), "R", "paths.R"))

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(patchwork)
})
cat("ggplot2 version:", as.character(packageVersion("ggplot2")), "\n")

df_tab   <- read.csv(tab_in("data_tabular.csv"), stringsAsFactors = FALSE)
df_specs <- read.csv(tab_in("data_specs.csv"),   stringsAsFactors = FALSE)

## ------------------------------------------------------------- vocabulary ----
# outcome labels
OUTCOME_LABELS <- c(mcv  = "Measles", pol3 = "Polio", dtp3 = "DTP3",
                    bcg  = "BCG (tuberculosis)", mr_under5_WDI = "Under-5 mortality")
OUTCOME_ORDER  <- unname(OUTCOME_LABELS[c("mcv","pol3","dtp3","bcg","mr_under5_WDI")])
DIST_LABELS <- c(overlap = "Cosine similarity", dspara = "Distant supervision",
                 inlp = "INLP (nullspace projection)", malletlda = "LDA topic removal")
STRINGENCY_LAB <- c(overlap = "Cosine-similarity\nthreshold", dspara = "Classifier\nthreshold",
                    inlp = "Iterations", malletlda = "Topics removed")
X_LAB <- "Effect (pp; mortality per 1,000 live births)"

theme_imf <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.line  = element_line(color = "black"),
          strip.background = element_rect(fill = "grey92", color = "black"))
}

fmt_num <- function(x) format(x, scientific = FALSE, trim = TRUE, drop0trailing = TRUE)

add_labels <- function(d) {
  d$outcome_label <- factor(OUTCOME_LABELS[d$outcome], levels = OUTCOME_ORDER)
  if ("distiller" %in% names(d)) d$distiller_label <- factor(DIST_LABELS[d$distiller], levels = unname(DIST_LABELS))
  d
}

save_pdf <- function(p, file, width, height) {
  ggsave(fig_out(file), p, device = cairo_pdf, width = width, height = height,
         units = "in", limitsize = FALSE)
  cat("wrote", file, sprintf("(%.1f x %.1f in)\n", width, height))
}

sigfl <- function(point, sd, z) (point - z * sd) > 0 | (point + z * sd) < 0

## ================================================================ FIGURE 4 ====
# Black = tabular-only (observed effect; SD over 1064 tabular bootstrap draws)
# Gray  = tabular + UNDISTILLED text = overlap_16384_10 (point estimate; SD over 1014 bootstrap draws)
# The legacy text benchmark (effects.text.<out>.rds) is kept in the numbers table only.
# The "source" strings record the original relative paths of the stored estimates.
tab_black <- df_tab %>% filter(series == "tabular") %>%
  transmute(outcome, series = "Tabular only", point = observed, sd = boot_sd,
            q025, q05, q95, q975,
            source = source_file)
gray_new <- df_specs %>% filter(spec == "overlap_16384_10") %>%
  transmute(outcome, series = "Tabular + undistilled text", point, sd = boot_sd,
            q025, q05, q95, q975,
            source = "results/reference-estimates/point/effects.overlap_16384_10.rds (point); results/reference-estimates/bootstrap/effects.overlap_16384_10.rds (SD, percentiles)")
old_gray <- df_tab %>% filter(series == "legacy_text") %>%
  transmute(outcome, series = "Earlier text benchmark (not plotted)", point = observed, sd = boot_sd,
            q025, q05, q95, q975, source = source_file)

fig4_df <- bind_rows(tab_black, gray_new) %>% add_labels()
fig4_df$series <- factor(fig4_df$series, levels = c("Tabular only", "Tabular + undistilled text"))
fig4_df$y <- factor(as.character(fig4_df$outcome_label), levels = rev(OUTCOME_ORDER))

dodge <- position_dodge(width = 0.5)
p4 <- ggplot(fig4_df, aes(x = point, y = y, color = series, group = series)) +
  geom_vline(xintercept = 0, color = "red", linetype = "dashed") +
  geom_errorbar(aes(xmin = point - 1.96  * sd, xmax = point + 1.96  * sd),
                width = 0, linewidth = 1.1, position = dodge, orientation = "y") +
  geom_errorbar(aes(xmin = point - 1.645 * sd, xmax = point + 1.645 * sd),
                width = 0, linewidth = 2.2, position = dodge, orientation = "y") +
  geom_point(size = 4.2, position = dodge) +
  scale_color_manual(values = c("Tabular only" = "black", "Tabular + undistilled text" = "grey55"),
                     name = "Controls") +
  labs(x = X_LAB, y = "Outcome") +
  theme_imf(12) +
  theme(legend.position = "bottom", axis.line = element_line(color = "black"),
        panel.border = element_blank())
save_pdf(p4, "fig4_text_vs_tabular.pdf", 9.5, 4.8)

# numbers table (black, gray, legacy gray) with normal-approx CIs + significance
fig4_numbers <- bind_rows(tab_black, gray_new, old_gray) %>%
  mutate(ci90_lo = point - 1.645 * sd, ci90_hi = point + 1.645 * sd,
         ci95_lo = point - 1.96  * sd, ci95_hi = point + 1.96  * sd,
         sig90 = sigfl(point, sd, 1.645), sig95 = sigfl(point, sd, 1.96),
         outcome_label = OUTCOME_LABELS[outcome]) %>%
  select(outcome, outcome_label, series, point, sd, ci90_lo, ci90_hi, ci95_lo, ci95_hi,
         sig90, sig95, q025, q05, q95, q975, source) %>%
  arrange(series, factor(outcome_label, levels = OUTCOME_ORDER))
write.csv(fig4_numbers, tab_out("fig4_numbers.csv"), row.names = FALSE)

## =============================================================== FIGURE 4b ====
# Percentile-CI variant: thin = 2.5-97.5, thick = 5-95 percentiles of stored draws
p4b <- ggplot(fig4_df, aes(x = point, y = y, color = series, group = series)) +
  geom_vline(xintercept = 0, color = "red", linetype = "dashed") +
  geom_errorbar(aes(xmin = q025, xmax = q975), width = 0, linewidth = 1.1,
                position = dodge, orientation = "y") +
  geom_errorbar(aes(xmin = q05, xmax = q95), width = 0, linewidth = 2.2,
                position = dodge, orientation = "y") +
  geom_point(size = 4.2, position = dodge) +
  scale_color_manual(values = c("Tabular only" = "black", "Tabular + undistilled text" = "grey55"),
                     name = "Controls") +
  labs(x = X_LAB, y = "Outcome",
       subtitle = "Percentile bootstrap intervals (thin 95%: 2.5-97.5; thick 90%: 5-95)") +
  theme_imf(12) +
  theme(legend.position = "bottom", panel.border = element_blank())
save_pdf(p4b, "fig4b_percentile_variant.pdf", 9.5, 5.0)

fig4b_numbers <- bind_rows(tab_black, gray_new) %>%
  mutate(outcome_label = OUTCOME_LABELS[outcome],
         norm95_lo = point - 1.96 * sd,  norm95_hi = point + 1.96 * sd,
         norm90_lo = point - 1.645 * sd, norm90_hi = point + 1.645 * sd,
         perc95_lo = q025, perc95_hi = q975, perc90_lo = q05, perc90_hi = q95,
         sig95_norm = sigfl(point, sd, 1.96), sig90_norm = sigfl(point, sd, 1.645),
         sig95_perc = q025 > 0 | q975 < 0,   sig90_perc = q05 > 0 | q95 < 0,
         conclusion_differs_95 = sig95_norm != sig95_perc,
         conclusion_differs_90 = sig90_norm != sig90_perc) %>%
  select(outcome, outcome_label, series, point, sd, starts_with("norm"), starts_with("perc"),
         starts_with("sig"), starts_with("conclusion"))
write.csv(fig4b_numbers, tab_out("fig4b_numbers.csv"), row.names = FALSE)

## ================================================================ FIGURE 5 ====
# Size 16384, all four distillers, y = stringency (factor-spaced), x = effect
d16 <- df_specs %>% filter(size == 16384) %>% add_labels()
write.csv(d16 %>% arrange(distiller, stringency, outcome),
          tab_out("fig5_data_16384.csv"), row.names = FALSE)

XL <- range(c(d16$point - 1.96 * d16$boot_sd, d16$point + 1.96 * d16$boot_sd))
XL <- XL + c(-0.5, 0.5)

row_plot <- function(dist, show_strip, show_xaxis) {
  dd <- d16 %>% filter(distiller == dist)
  lv <- sort(unique(dd$stringency))
  if (dist %in% c("inlp", "malletlda")) lv <- rev(lv)  # least-distilled at TOP for all rows
  dd$y <- factor(fmt_num(dd$stringency), levels = fmt_num(lv))
  p <- ggplot(dd, aes(x = point, y = y)) +
    geom_vline(xintercept = 0, color = "red", linetype = "dashed", linewidth = 0.35) +
    geom_errorbar(aes(xmin = point - 1.96  * boot_sd, xmax = point + 1.96  * boot_sd),
                  width = 0, linewidth = 0.55, orientation = "y") +
    geom_errorbar(aes(xmin = point - 1.645 * boot_sd, xmax = point + 1.645 * boot_sd),
                  width = 0, linewidth = 1.15, orientation = "y") +
    geom_point(size = 1.5) +
    facet_wrap(~outcome_label, nrow = 1) +
    scale_x_continuous(limits = XL) +
    labs(y = STRINGENCY_LAB[dist], x = if (show_xaxis) X_LAB else NULL,
         title = DIST_LABELS[dist]) +
    theme_imf(10) +
    theme(plot.title = element_text(size = 10, face = "bold", margin = margin(b = 2)),
          axis.text.y = element_text(size = 7),
          plot.margin = margin(2, 6, 2, 6))
  if (!show_strip) p <- p + theme(strip.text = element_blank(), strip.background = element_blank())
  if (!show_xaxis) p <- p + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  p
}
p5 <- row_plot("overlap", TRUE, FALSE) /
      row_plot("dspara", FALSE, FALSE) /
      row_plot("inlp", FALSE, FALSE) /
      row_plot("malletlda", FALSE, TRUE) +
  plot_layout(heights = c(25, 25, 10, 19))
save_pdf(p5, "fig5_sensitivity_16384_4distillers.pdf", 10, 13)

## ================================================================ FIGURE 6 ====
# Min/max envelope per outcome across ALL 16384 specs (four distillers), by point estimate.
# Variant A: all specs. Variant B: excluding no-distillation endpoints
#   (overlap thr=1.0, dspara thr=1.0 [keep-all by construction], LDA k=0; INLP has no such endpoint).
NO_DISTILL <- c("overlap_16384_10", "dspara_16384_10", "imf_malletlda_v16384_0")

envelope <- function(d) {
  d %>% group_by(outcome) %>%
    reframe(bind_rows(
      slice_min(pick(everything()), point, n = 1, with_ties = FALSE) %>% mutate(Bound = "Lower"),
      slice_max(pick(everything()), point, n = 1, with_ties = FALSE) %>% mutate(Bound = "Upper"))) %>%
    ungroup()
}
env_all4_A <- envelope(d16)                                    %>% mutate(variant = "A_all_specs",  distillers = "4 (incl. LDA)")
env_all4_B <- envelope(d16 %>% filter(!spec %in% NO_DISTILL))  %>% mutate(variant = "B_excl_nodistill", distillers = "4 (incl. LDA)")
d16_noLDA  <- d16 %>% filter(distiller != "malletlda")
env_old3_A <- envelope(d16_noLDA)                                   %>% mutate(variant = "A_all_specs",  distillers = "3 (without the topic finder)")
env_old3_B <- envelope(d16_noLDA %>% filter(!spec %in% NO_DISTILL)) %>% mutate(variant = "B_excl_nodistill", distillers = "3 (without the topic finder)")

env_table <- bind_rows(env_all4_A, env_all4_B, env_old3_A, env_old3_B) %>%
  mutate(outcome_label = OUTCOME_LABELS[outcome],
         ci95_lo = point - 1.96 * boot_sd, ci95_hi = point + 1.96 * boot_sd,
         ci90_lo = point - 1.645 * boot_sd, ci90_hi = point + 1.645 * boot_sd) %>%
  select(distillers, variant, outcome, outcome_label, Bound, spec, distiller, stringency,
         point, sd = boot_sd, ci90_lo, ci90_hi, ci95_lo, ci95_hi) %>%
  arrange(distillers, variant, factor(outcome_label, levels = OUTCOME_ORDER), Bound)
write.csv(env_table, tab_out("fig6_bounds_table.csv"), row.names = FALSE)

bound_panel <- function(env, title) {
  env <- add_labels(env)
  env$y <- factor(as.character(env$outcome_label), levels = rev(OUTCOME_ORDER))
  env$Bound <- factor(env$Bound, levels = c("Lower", "Upper"))
  ggplot(env, aes(x = point, y = y, shape = Bound, group = Bound)) +
    geom_vline(xintercept = 0, color = "red", linetype = "dashed") +
    geom_errorbar(aes(xmin = point - 1.96  * boot_sd, xmax = point + 1.96  * boot_sd),
                  width = 0, linewidth = 1.0, position = dodge, orientation = "y") +
    geom_errorbar(aes(xmin = point - 1.645 * boot_sd, xmax = point + 1.645 * boot_sd),
                  width = 0, linewidth = 2.0, position = dodge, orientation = "y") +
    geom_point(size = 4.5, position = dodge, fill = "white") +
    scale_shape_manual(values = c(Lower = 6, Upper = 2)) +
    labs(x = X_LAB, y = "Outcome", title = title) +
    theme_imf(11) +
    theme(panel.border = element_blank(), plot.title = element_text(size = 11, face = "bold"))
}
XL6 <- range(c(env_table$ci95_lo[env_table$distillers == "4 (incl. LDA)"],
               env_table$ci95_hi[env_table$distillers == "4 (incl. LDA)"])) + c(-0.5, 0.5)
p6 <- (bound_panel(env_all4_A, "(a) All specifications, size 16,384 (four distillers)") +
         scale_x_continuous(limits = XL6) + theme(axis.title.x = element_blank())) /
      (bound_panel(env_all4_B, "(b) Excluding no-distillation endpoints") +
         scale_x_continuous(limits = XL6)) +
  plot_layout(guides = "collect") & theme(legend.position = "right")
save_pdf(p6, "fig6_bounds_4distillers.pdf", 10, 7.5)

## ============================================================== FIGURES A ====
# Per-distiller appendix: all sizes (facet rows) x outcomes (columns), numeric stringency axis
figA <- function(dist) {
  dd <- df_specs %>% filter(distiller == dist) %>% add_labels()
  size_lab <- if (dist == "malletlda") "Vocabulary: " else "TDM size: "
  dd$size_f <- factor(paste0(size_lab, format(dd$size, big.mark = ",", trim = TRUE)),
                      levels = paste0(size_lab, format(sort(unique(dd$size)), big.mark = ",", trim = TRUE)))
  xl <- range(c(dd$point - 1.96 * dd$boot_sd, dd$point + 1.96 * dd$boot_sd)) + c(-0.5, 0.5)
  p <- ggplot(dd, aes(x = point, y = stringency)) +
    geom_vline(xintercept = 0, color = "red", linetype = "dashed", linewidth = 0.35) +
    geom_errorbar(aes(xmin = point - 1.96  * boot_sd, xmax = point + 1.96  * boot_sd),
                  width = 0, linewidth = 0.45, orientation = "y") +
    geom_errorbar(aes(xmin = point - 1.645 * boot_sd, xmax = point + 1.645 * boot_sd),
                  width = 0, linewidth = 0.95, orientation = "y") +
    geom_point(size = 1.1) +
    facet_grid(size_f ~ outcome_label) +
    scale_x_continuous(limits = xl) +
    labs(x = X_LAB, title = paste0(DIST_LABELS[dist], " - all sizes"),
         y = gsub("\n", " ", STRINGENCY_LAB[dist])) +
    theme_imf(10) +
    theme(plot.title = element_text(face = "bold"), strip.text.y = element_text(size = 8))
  if (dist == "overlap") {
    p <- p + scale_y_log10(breaks = c(1, 0.1, 0.01, 0.001, 0.0001),
                           labels = c("1", "0.1", "0.01", "0.001", "0.0001")) +
      labs(y = "Cosine-similarity threshold (log scale)")
  } else if (dist == "dspara") {
    p <- p + scale_y_continuous(breaks = c(0.05, 0.25, 0.5, 0.75, 1.0))
  } else if (dist == "inlp") {
    p <- p + scale_y_reverse(breaks = 1:7)   # least distilled (iter 1) at top, as in Fig 5
  } else {
    p <- p + scale_y_reverse(breaks = seq(0, 16, 4))  # k = 0 at top, as in Fig 5
  }
  n_sizes <- length(unique(dd$size))
  save_pdf(p, sprintf("figA_%s_allsizes.pdf", dist), 10, 1.35 * n_sizes + 2.2)
}
suppressWarnings(invisible(lapply(c("overlap", "dspara", "inlp", "malletlda"), figA)))

## ====================================================== CONSOLE SUMMARY ====
# Prints the numbers behind the figures; nothing below writes a file.
pr <- function(x, d = 3) formatC(x, format = "f", digits = d)
cat("\n\n################ KEY NUMBERS ################\n")

cat("\n--- FIG 4: black (tabular only), gray (overlap_16384_10), legacy gray (legacy text) ---\n")
for (i in seq_len(nrow(fig4_numbers))) {
  r <- fig4_numbers[i, ]
  cat(sprintf("%-22s | %-42s | point=%8s sd=%6s | 90%%CI [%8s,%8s] | 95%%CI [%8s,%8s] | sig90=%s sig95=%s\n",
              r$outcome_label, r$series, pr(r$point), pr(r$sd), pr(r$ci90_lo), pr(r$ci90_hi),
              pr(r$ci95_lo), pr(r$ci95_hi), r$sig90, r$sig95))
}

cat("\n--- FIG 4 legacy-vs-current gray deltas (new = overlap_16384_10; old = effects.text.<out>) ---\n")
cmp <- gray_new %>% select(outcome, new_point = point, new_sd = sd) %>%
  left_join(old_gray %>% select(outcome, old_point = point, old_sd = sd), by = "outcome") %>%
  mutate(delta = new_point - old_point)
for (i in seq_len(nrow(cmp))) { r <- cmp[i, ]
  cat(sprintf("%-14s old=%8s (sd %6s)  new=%8s (sd %6s)  delta=%8s\n", r$outcome,
              pr(r$old_point), pr(r$old_sd), pr(r$new_point), pr(r$new_sd), pr(r$delta))) }

cat("\n--- FIG 4b: normal vs percentile significance flags ---\n")
for (i in seq_len(nrow(fig4b_numbers))) { r <- fig4b_numbers[i, ]
  cat(sprintf("%-22s | %-28s | perc95 [%8s,%8s] perc90 [%8s,%8s] | sig95 n/p=%s/%s sig90 n/p=%s/%s%s\n",
              r$outcome_label, r$series, pr(r$perc95_lo), pr(r$perc95_hi), pr(r$perc90_lo), pr(r$perc90_hi),
              r$sig95_norm, r$sig95_perc, r$sig90_norm, r$sig90_perc,
              ifelse(r$conclusion_differs_95 | r$conclusion_differs_90, "  <-- CONCLUSION DIFFERS", ""))) }

cat("\n--- FIG 6 envelopes (point [95% CI], attaining spec) ---\n")
for (v in unique(env_table$variant)) for (dl in unique(env_table$distillers)) {
  cat(sprintf("\n[%s | %s]\n", dl, v))
  sub <- env_table %>% filter(variant == v, distillers == dl)
  for (o in OUTCOME_ORDER) {
    lo <- sub %>% filter(outcome_label == o, Bound == "Lower")
    hi <- sub %>% filter(outcome_label == o, Bound == "Upper")
    cat(sprintf("%-22s LOWER %8s [%8s,%8s] %-28s | UPPER %8s [%8s,%8s] %-28s\n", o,
                pr(lo$point), pr(lo$ci95_lo), pr(lo$ci95_hi), lo$spec,
                pr(hi$point), pr(hi$ci95_lo), pr(hi$ci95_hi), hi$spec))
  }
}

cat("\n--- Mortality bound check: does the envelope cross zero? ---\n")
mm <- env_table %>% filter(outcome == "mr_under5_WDI") %>%
  group_by(distillers, variant) %>%
  summarize(env_lo = min(point), env_hi = max(point),
            ci_lo = min(ci95_lo), ci_hi = max(ci95_hi), .groups = "drop") %>%
  mutate(points_cross_zero = env_lo < 0 & env_hi > 0, ci_cross_zero = ci_lo < 0 & ci_hi > 0)
print(as.data.frame(mm))

cat("\n--- INLP 16384 series (see the INLP duplicate-iteration check in 03_checks.R) ---\n")
print(as.data.frame(d16 %>% filter(distiller == "inlp") %>%
  select(stringency, outcome, point, boot_sd) %>%
  pivot_wider(names_from = outcome, values_from = c(point, boot_sd)) %>%
  select(stringency, point_mcv, point_pol3, point_dtp3, point_bcg, point_mr_under5_WDI)), digits = 4)

cat("\n--- dspara_16384_10 vs overlap_16384_10 (keep-all comparison) ---\n")
print(as.data.frame(d16 %>% filter(spec %in% c("overlap_16384_10", "dspara_16384_10")) %>%
  select(spec, outcome, point) %>% pivot_wider(names_from = spec, values_from = point)), digits = 4)

cat("\n--- LDA 16384 series (k = 0..16), point estimates ---\n")
print(as.data.frame(d16 %>% filter(distiller == "malletlda") %>% arrange(stringency) %>%
  select(stringency, outcome, point) %>% pivot_wider(names_from = outcome, values_from = point)), digits = 4)

cat("\nAll figures done.\n")
