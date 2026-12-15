# scripts/4_diagnostics/07_placebo_injection.R
# Placebo-corpus injection.
# Question: on a corpus KNOWN to contain no leakage, does the detector stay
# silent at delta=0, and does injected leakage move BOTH the detector AND the
# estimate?
# Construction: within the mcv complete-case sample (N=349, 182T/167C), PERMUTE
# the text block across observations (one fixed permutation, seed 42). Each
# observation keeps its tabular data, treatment, and outcome but receives another
# observation's text — severing every real text–treatment and text–confounder
# link; the permuted text is pure noise with realistic marginal structure.
# Injection design replicated from 06_injection.R: 20 synthetic terms,
# present w.p. 0.05 (control) vs 0.05 + delta (treated), value = median nonzero
# real text value; plant seed 42 + 1000*delta; delta in {0, .1, .2, .4}.
# Per delta: (a) detector = CV acc + AUC of ridge on permuted text + plants;
# (b) planted-term recall in top-20/top-50 by univariate F; (c) Hajek IPW ATE for
# mcv from ridge propensity on tabular(45, standardized) + permuted text + plants.
# References: no-plant permuted baseline; tabular-only ATE (pipeline: 5.70);
# unadjusted difference in means. All conventions as the pipeline and R/diag_helpers.R
# (alpha=0, 5-fold foldid seed 42, lambda.min, in-sample p-hat).
#
# Inputs : pipeline intermediates (FILE_TABULAR_NAMES, DIR_MODELING/overlap_16384_10.rds)
# Outputs: output/tables/tab_injection_placebo.csv,
#          output/figures/fig_injection_placebo.pdf (first version; 07c_placebo_figure.R
#          redraws this figure from tab_injection_placebo.csv with the final layout)
# Run tier: Tier B: needs the pipeline intermediates, see data/restricted/README.md

source(file.path(Sys.getenv("TL_ROOT", unset = getwd()), "R", "paths.R"))
source(file.path(ROOT, "R", "diag_helpers.R"))

suppressPackageStartupMessages({
  library(patchwork)
  library(scales)
})

md <- load_modeling()
cc <- cc_index(md$df, "mcv", md$tab45, md$text_cols)
N  <- sum(cc)
W  <- md$df$IMF_T[cc]
Y  <- md$df$mcv[cc]
Xtxt <- as.matrix(md$df[cc, md$text_cols])
Xtab <- as.matrix(md$df_scaled[cc, md$tab45])
maj  <- max(mean(W == 1), mean(W == 0))
cat(sprintf("mcv sample: N=%d treated=%d control=%d | majority rate=%.4f\n",
            N, sum(W == 1), sum(W == 0), maj))

## fixed permutation of the text block (rows), seed 42
set.seed(42)
perm <- sample(N)
Xperm <- Xtxt[perm, , drop = FALSE]
cat(sprintf("text-block permutation: seed 42, %d/%d rows displaced\n",
            sum(perm != seq_len(N)), N))

v_med <- median(Xtxt[Xtxt != 0])   # same planted 'present' value as 06_injection.R
cat(sprintf("planted 'present' value = median nonzero real text value = %.7f\n", v_med))

foldid  <- make_foldid(N, seed = 42)
n_plant <- 20
plant_names <- paste0("plant_", seq_len(n_plant))
deltas  <- c(0, 0.1, 0.2, 0.4)

ate_from <- function(X) {
  f <- fit_propensity(X, W, foldid)
  p <- as.numeric(predict(f, newx = X, s = "lambda.min", type = "response"))
  hajek_ate(Y, W, p)
}

## reference estimates -----------------------------------------------------------
ate_unadj <- mean(Y[W == 1]) - mean(Y[W == 0])
ate_tab   <- ate_from(Xtab)
cat(sprintf("unadjusted diff in means: %.4f\n", ate_unadj))
cat(sprintf("tabular-only Hajek ATE (seeded replication; pipeline 5.70): %.4f\n", ate_tab))

## no-plant permuted baseline ----------------------------------------------------
fit_b <- fit_propensity(Xperm, W, foldid, keep = TRUE)
mb <- preval_metrics(fit_b, W)
ate_b <- ate_from(cbind(Xtab, Xperm))
cat(sprintf("permuted text, NO plants: detector acc=%.4f auc=%.4f | ATE(tab+permtext)=%.4f\n",
            mb$acc, mb$auc, ate_b))

rows <- list()
rows$unadj <- data.frame(
  condition = "unadjusted_diff_means", delta = NA, plant_seed = NA,
  detector_acc = NA, detector_auc = NA, detector_cv_acc = NA,
  planted_in_top20 = NA, recall_top20 = NA,
  planted_in_top50 = NA, recall_top50 = NA,
  ate_hajek = ate_unadj,
  prev_planted_treated = NA, prev_planted_control = NA)
rows$tab <- rows$unadj
rows$tab$condition <- "tabular_only"; rows$tab$ate_hajek <- ate_tab
rows$base <- rows$unadj
rows$base$condition <- "permuted_text_no_plants"
rows$base$detector_acc <- mb$acc; rows$base$detector_auc <- mb$auc
rows$base$detector_cv_acc <- mb$cv_acc; rows$base$ate_hajek <- ate_b

## injection sweep ---------------------------------------------------------------
for (delta in deltas) {
  seed_d <- 42 + round(1000 * delta)          # identical seed structure to 06_injection.R
  set.seed(seed_d)
  p_present <- 0.05 + delta * (W == 1)
  Pl <- matrix(rbinom(N * n_plant, 1, rep(p_present, n_plant)), nrow = N) * v_med
  colnames(Pl) <- plant_names
  prev_t <- mean(Pl[W == 1, ] > 0); prev_c <- mean(Pl[W == 0, ] > 0)

  ## (a) detector: permuted text + plants
  fit_det <- fit_propensity(cbind(Xperm, Pl), W, foldid, keep = TRUE)
  mdet <- preval_metrics(fit_det, W)

  ## (b) recall of plants in top-K by univariate F
  uf <- univariate_F(cbind(Xperm, Pl), W)
  rk <- order(uf$F, decreasing = TRUE)
  all_names <- c(colnames(Xperm), plant_names)
  caught20 <- sum(all_names[rk[1:20]] %in% plant_names)
  caught50 <- sum(all_names[rk[1:50]] %in% plant_names)

  ## (c) estimate: tabular + permuted text + plants
  ate_d <- ate_from(cbind(Xtab, Xperm, Pl))

  rows[[paste0("d", delta)]] <- data.frame(
    condition = sprintf("permuted_plus_plants_delta_%.1f", delta),
    delta = delta, plant_seed = seed_d,
    detector_acc = mdet$acc, detector_auc = mdet$auc, detector_cv_acc = mdet$cv_acc,
    planted_in_top20 = caught20, recall_top20 = caught20 / n_plant,
    planted_in_top50 = caught50, recall_top50 = caught50 / n_plant,
    ate_hajek = ate_d,
    prev_planted_treated = prev_t, prev_planted_control = prev_c)
  cat(sprintf("delta=%.1f: det acc=%.4f auc=%.4f | recall20=%d/20 recall50=%d/20 | ATE=%.4f | prev T/C=%.3f/%.3f\n",
              delta, mdet$acc, mdet$auc, caught20, caught50, ate_d, prev_t, prev_c))
}

tab <- do.call(rbind, rows)
tab$note <- paste("placebo corpus: text rows permuted (seed 42) within mcv sample;",
                  "illustrative point estimates (no bootstrap); N=349")
write.csv(tab, tab_out("tab_injection_placebo.csv"), row.names = FALSE)
cat("wrote tab_injection_placebo.csv -", nrow(tab), "rows\n")

# ---- figure: three aligned panels vs delta -------------------------------------
sw <- tab[!is.na(tab$delta), ]
ate0 <- sw$ate_hajek[sw$delta == 0]

d1 <- tidyr::pivot_longer(sw[, c("delta", "detector_acc", "detector_auc")],
                          -delta, names_to = "metric", values_to = "val")
d1$metric <- factor(d1$metric, levels = c("detector_acc", "detector_auc"),
                    labels = c("CV accuracy", "CV AUC"))
p1 <- ggplot(d1, aes(delta, val, colour = metric)) +
  geom_hline(yintercept = maj, linetype = "22", colour = PAL$secondary, linewidth = 0.4) +
  annotate("text", x = max(deltas), y = maj, hjust = 1, vjust = -0.7, size = 2.5,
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
  annotate("text", x = max(deltas), y = ate0, hjust = 1, vjust = -0.6, size = 2.5,
           colour = PAL$secondary, label = sprintf("δ = 0 estimate (%.2f)", ate0)) +
  annotate("text", x = 0, y = ate_tab, hjust = 0, vjust = 1.5, size = 2.5,
           colour = PAL$violet,
           label = sprintf("tabular-only estimate (%.2f; pipeline 5.70)", ate_tab)) +
  geom_line(linewidth = 0.6, colour = PAL$blue) +
  geom_point(size = 1.6, colour = PAL$blue) +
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
cat("done 07_placebo_injection\n")
