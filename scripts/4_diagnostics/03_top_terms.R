# scripts/4_diagnostics/03_top_terms.R
# Two-panel term-forensics figure. The one-panel figure of 02_term_forensics.R
# (fig_top_terms.pdf) shows only standardized ridge coefficients, and bar direction
# does not convey how common a term is. This version pairs Panel A (standardized
# coefficient, diverging bars) with Panel B (document prevalence by arm, dumbbell)
# for the top 15 treatment-leaning + top 15 control-leaning terms by
# |standardized coefficient| from the TEXT-ONLY ridge propensity model.
# Sample/conventions identical to 02_term_forensics.R: mcv complete-case (N=349,
# 182T/167C), ridge cv.glmnet alpha=0, 5-fold foldid seed 42, lambda.min.
#
# Inputs : pipeline intermediates (FILE_TABULAR_NAMES, DIR_MODELING/overlap_16384_10.rds)
# Outputs: output/tables/tab_top_terms_v2.csv, output/figures/fig_top_terms_v2.pdf
# Run tier: Tier B: needs the pipeline intermediates, see data/restricted/README.md

source(file.path(Sys.getenv("TL_ROOT", unset = getwd()), "R", "paths.R"))
source(file.path(ROOT, "R", "diag_helpers.R"))

suppressPackageStartupMessages({
  library(patchwork)
  library(scales)
})

md <- load_modeling()
cc <- cc_index(md$df, "mcv", md$tab45, md$text_cols)
cat(sprintf("mcv complete-case sample: N=%d, treated=%d, control=%d\n",
            sum(cc), sum(md$df$IMF_T[cc] == 1), sum(md$df$IMF_T[cc] == 0)))

Xtxt   <- as.matrix(md$df[cc, md$text_cols])
W      <- md$df$IMF_T[cc]
foldid <- make_foldid(nrow(Xtxt), seed = 42)

t0 <- Sys.time()
fit <- fit_propensity(Xtxt, W, foldid, keep = TRUE)
cat("cv.glmnet (text-only) took", round(difftime(Sys.time(), t0, units = "secs"), 1), "s\n")
m <- preval_metrics(fit, W)
cat(sprintf("text-only detector: prevalidated acc=%.4f, AUC=%.4f\n", m$acc, m$auc))

beta     <- as.numeric(coef(fit, s = "lambda.min"))[-1]
sdx      <- apply(Xtxt, 2, sd)
std_coef <- beta * sdx
uf       <- univariate_F(Xtxt, W)
prev_t   <- colMeans(Xtxt[W == 1, ] > 0)   # share of treated docs containing term
prev_c   <- colMeans(Xtxt[W == 0, ] > 0)   # share of control docs containing term
terms    <- sub("_text$", "", md$text_cols)

# top 15 treatment-leaning (largest positive std coef) and top 15 control-leaning
# (largest |negative| std coef) — dense ridge coefs, so max positive == max |coef|
# among positives, symmetrically for negatives
idx_t <- order(std_coef, decreasing = TRUE)[1:15]
idx_c <- order(std_coef)[1:15]
sel   <- c(idx_t, idx_c)

out <- data.frame(
  lean = rep(c("treatment-leaning", "control-leaning"), each = 15),
  rank = c(1:15, 1:15),
  term = terms[sel],
  std_coef = std_coef[sel],
  prevalence_treated = prev_t[sel],
  prevalence_control = prev_c[sel],
  univariate_F = uf$F[sel])
write.csv(out, tab_out("tab_top_terms_v2.csv"), row.names = FALSE)
cat("wrote tab_top_terms_v2.csv -", nrow(out), "rows\n")
print(out, digits = 3)

# ---- figure ------------------------------------------------------------------
# shared row order: by std coef, most treatment-leaning at TOP, most
# control-leaning at BOTTOM; identical factor levels in both panels
pd <- out
pd$term_f <- factor(pd$term, levels = pd$term[order(pd$std_coef)])
xr <- max(abs(pd$std_coef))

pA <- ggplot(pd, aes(x = std_coef, y = term_f,
                     fill = ifelse(std_coef > 0, "t", "c"))) +
  geom_col(width = 0.72) +
  geom_vline(xintercept = 0, colour = PAL$axisline, linewidth = 0.4) +
  geom_hline(yintercept = 15.5, colour = PAL$grid, linewidth = 0.35) +
  annotate("text", x =  xr * 0.05, y = 1.4,  hjust = 0, size = 2.5, colour = PAL$blue,
           label = "toward treated →") +
  annotate("text", x = -xr * 0.05, y = 29.6, hjust = 1, size = 2.5, colour = PAL$red,
           label = "← toward control") +
  scale_fill_manual(values = c(t = PAL$blue, c = PAL$red), guide = "none") +
  scale_x_continuous(limits = c(-xr, xr) * 1.04,
                     expand = expansion(mult = c(0.02, 0.02))) +
  labs(x = "Standardized ridge coefficient (coef × SD of term frequency)\n← pushes prediction toward control | toward treated →",
       y = NULL, tag = "A",
       subtitle = "Direction of influence in the\ntext-only treatment classifier") +
  theme_leak(base_size = 9) +
  theme(panel.grid.major.y = element_blank(),
        axis.text.y = element_text(size = 7.5, colour = PAL$ink))

pB <- ggplot(pd, aes(y = term_f)) +
  geom_segment(aes(x = prevalence_control, xend = prevalence_treated,
                   y = term_f, yend = term_f),
               colour = PAL$muted, linewidth = 0.45, alpha = 0.7) +
  geom_hline(yintercept = 15.5, colour = PAL$grid, linewidth = 0.35) +
  geom_point(aes(x = prevalence_treated, colour = "Treated documents"), size = 1.7) +
  geom_point(aes(x = prevalence_control, colour = "Control documents"), size = 1.7) +
  scale_colour_manual(values = c("Treated documents" = PAL$blue,
                                 "Control documents" = PAL$red),
                      breaks = c("Treated documents", "Control documents")) +
  scale_x_continuous(labels = percent_format(accuracy = 1),
                     limits = c(0, 1), expand = expansion(mult = c(0.01, 0.02))) +
  labs(x = "Share of documents containing the term",
       y = NULL, tag = "B",
       subtitle = "Document prevalence by arm\n(dumbbell: control → treated)") +
  theme_leak(base_size = 9) +
  theme(panel.grid.major.y = element_blank(),
        axis.text.y = element_blank(),
        legend.position = "bottom")

fig <- pA + pB + plot_layout(widths = c(1, 1)) +
  plot_annotation(
    title = "Which terms drive treatment classification, and how common are they?",
    subtitle = paste0("Top 15 treatment-leaning and top 15 control-leaning terms by |standardized coefficient|,\n",
                      "text-only ridge propensity for labor conditionality (16,384 terms; mcv sample, N = 349: 182 treated / 167 control)."),
    theme = theme(plot.title    = element_text(size = 10, face = "bold", colour = PAL$ink),
                  plot.subtitle = element_text(size = 8, colour = PAL$secondary)))

save_pdf(fig, "fig_top_terms_v2.pdf", width = 7.0, height = 6.8)
cat("done 03_top_terms\n")
