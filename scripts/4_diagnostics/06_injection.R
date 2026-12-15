# scripts/4_diagnostics/06_injection.R
# Leakage-injection test with known truth (synthetic planted terms, no generated text).
# Base: the pipeline's complete-case modeling data for outcome mcv (N=349).
# Add 20 synthetic term columns plant_1..plant_20. For delta in {0, .1, .2, .4}:
#   plant present (value = median nonzero real text value) w.p. 0.05 + delta for
#   treated, 0.05 for controls, independent across terms and units.
# Per delta: (i) DETECTOR = 5-fold CV text-only classification acc + AUC (ridge);
# (ii) ESTIMATE = Hajek IPW ATE for mcv with tabular(45, standardized) + text +
# planted; (iii) RESCUE = drop top-K columns by univariate F (K = 20, 50),
# re-estimate; recall of planted terms in top-K.
# All numbers are ILLUSTRATIVE POINT ESTIMATES (no bootstrap).
# Seeds: master foldid seed 42; plants seed 42 + 1000*delta (fresh per delta,
# reproducible).
#
# Inputs : pipeline intermediates (FILE_TABULAR_NAMES, DIR_MODELING/overlap_16384_10.rds)
# Outputs: output/tables/tab_injection.csv, output/tables/tab_injection_topK_terms.csv,
#          output/figures/fig_injection.pdf (first version; 06b_injection_figure.R
#          redraws this figure from tab_injection.csv with the final layout)
# Run tier: Tier B: needs the pipeline intermediates, see data/restricted/README.md

source(file.path(Sys.getenv("TL_ROOT", unset = getwd()), "R", "paths.R"))
source(file.path(ROOT, "R", "diag_helpers.R"))

suppressPackageStartupMessages({
  library(patchwork)
})

md <- load_modeling()
cc <- cc_index(md$df, "mcv", md$tab45, md$text_cols)
N  <- sum(cc)
W  <- md$df$IMF_T[cc]
Y  <- md$df$mcv[cc]
Xtxt <- as.matrix(md$df[cc, md$text_cols])
Xtab <- as.matrix(md$df_scaled[cc, md$tab45])
cat(sprintf("mcv sample: N=%d treated=%d control=%d\n", N, sum(W == 1), sum(W == 0)))

v_med <- median(Xtxt[Xtxt != 0])
cat(sprintf("planted 'present' value = median nonzero real text value = %.7f\n", v_med))

foldid <- make_foldid(N, seed = 42)   # same folds across deltas for comparability
n_plant <- 20
plant_names <- paste0("plant_", seq_len(n_plant))
deltas <- c(0, 0.1, 0.2, 0.4)

res <- list(); topk_rows <- list()
for (delta in deltas) {
  seed_d <- 42 + round(1000 * delta)
  set.seed(seed_d)
  p_present <- 0.05 + delta * (W == 1)
  Pl <- matrix(rbinom(N * n_plant, 1, rep(p_present, n_plant)), nrow = N) * v_med
  colnames(Pl) <- plant_names
  prev_t <- mean(Pl[W == 1, ] > 0); prev_c <- mean(Pl[W == 0, ] > 0)

  ## (i) detector: text + planted only
  Xdet <- cbind(Xtxt, Pl)
  fit_det <- fit_propensity(Xdet, W, foldid, keep = TRUE)
  mdet <- preval_metrics(fit_det, W)

  ## (ii) estimate: tabular + text + planted
  Xest <- cbind(Xtab, Xtxt, Pl)
  fit_est <- fit_propensity(Xest, W, foldid)
  p_est <- as.numeric(predict(fit_est, newx = Xest, s = "lambda.min", type = "response"))
  ate_full <- hajek_ate(Y, W, p_est)

  ## (iii) rescue: salient-feature distillation on text+planted columns
  uf <- univariate_F(cbind(Xtxt, Pl), W)
  rk <- order(uf$F, decreasing = TRUE)
  all_names <- c(colnames(Xtxt), plant_names)
  rescue <- list()
  for (K in c(20, 50)) {
    topK <- rk[1:K]
    caught <- sum(all_names[topK] %in% plant_names)
    Xres <- cbind(Xtab, cbind(Xtxt, Pl)[, -topK, drop = FALSE])
    fit_r <- fit_propensity(Xres, W, foldid)
    p_r <- as.numeric(predict(fit_r, newx = Xres, s = "lambda.min", type = "response"))
    rescue[[paste0("K", K)]] <- list(ate = hajek_ate(Y, W, p_r),
                                     caught = caught, recall = caught / n_plant)
    topk_rows[[paste0(delta, "_", K)]] <- data.frame(
      delta = delta, K = K,
      topK_terms = paste(sub("_text$", "", all_names[topK[1:min(K, 20)]]), collapse = "; "))
  }

  res[[as.character(delta)]] <- data.frame(
    delta = delta, plant_seed = seed_d, n_planted = n_plant,
    planted_value = v_med,
    prevalence_planted_treated = prev_t, prevalence_planted_control = prev_c,
    detector_acc = mdet$acc, detector_auc = mdet$auc, detector_cv_acc = mdet$cv_acc,
    ate_full = ate_full,
    ate_rescue_K20 = rescue$K20$ate, ate_rescue_K50 = rescue$K50$ate,
    planted_in_top20 = rescue$K20$caught, recall_K20 = rescue$K20$recall,
    planted_in_top50 = rescue$K50$caught, recall_K50 = rescue$K50$recall)
  cat(sprintf("delta=%.1f: det acc=%.3f auc=%.3f | ATE full=%.3f K20=%.3f K50=%.3f | recall K20=%.2f K50=%.2f\n",
              delta, mdet$acc, mdet$auc, ate_full, rescue$K20$ate, rescue$K50$ate,
              rescue$K20$recall, rescue$K50$recall))
}

tab <- do.call(rbind, res)
tab$note <- "illustrative point estimates (no bootstrap); mcv outcome; N=349"
write.csv(tab, tab_out("tab_injection.csv"), row.names = FALSE)
write.csv(do.call(rbind, topk_rows), tab_out("tab_injection_topK_terms.csv"), row.names = FALSE)
cat("wrote tab_injection.csv and tab_injection_topK_terms.csv\n")

# ---- figure: 3 aligned panels vs delta ----------------------------------------
ref_ate <- tab$ate_full[tab$delta == 0]

d1 <- tidyr::pivot_longer(tab[, c("delta", "detector_acc", "detector_auc")],
                          -delta, names_to = "metric", values_to = "val")
d1$metric <- factor(d1$metric, levels = c("detector_acc", "detector_auc"),
                    labels = c("CV accuracy", "CV AUC"))
p1 <- ggplot(d1, aes(delta, val, colour = metric)) +
  geom_line(linewidth = 0.6) + geom_point(size = 1.6) +
  scale_colour_manual(values = c("CV accuracy" = PAL$blue, "CV AUC" = PAL$aqua)) +
  scale_y_continuous(limits = c(0.9, 1.0)) +
  labs(x = NULL, y = "Detector performance", tag = "A",
       subtitle = "Text-only treatment classifier flags the injected leakage") +
  theme_leak()

p2 <- ggplot(tab, aes(delta, ate_full)) +
  geom_hline(yintercept = ref_ate, linetype = "22", colour = PAL$secondary, linewidth = 0.4) +
  geom_line(linewidth = 0.6, colour = PAL$blue) + geom_point(size = 1.6, colour = PAL$blue) +
  annotate("text", x = max(deltas), y = ref_ate, hjust = 1, vjust = -0.6, size = 2.5,
           colour = PAL$secondary, label = sprintf("no-injection estimate (%.2f)", ref_ate)) +
  labs(x = NULL, y = "Hajek IPW ATE, mcv (pp)", tag = "B",
       subtitle = "The ATE moves as injected leakage strengthens") +
  theme_leak()

d3 <- tidyr::pivot_longer(tab[, c("delta", "ate_rescue_K20", "ate_rescue_K50")],
                          -delta, names_to = "rule", values_to = "val")
d3$rule <- factor(d3$rule, levels = c("ate_rescue_K20", "ate_rescue_K50"),
                  labels = c("drop top 20 by F", "drop top 50 by F"))
p3 <- ggplot(d3, aes(delta, val, colour = rule)) +
  geom_hline(yintercept = ref_ate, linetype = "22", colour = PAL$secondary, linewidth = 0.4) +
  geom_line(linewidth = 0.6) + geom_point(size = 1.6) +
  scale_colour_manual(values = c("drop top 20 by F" = PAL$blue, "drop top 50 by F" = PAL$yellow)) +
  labs(x = expression(paste("Injected leakage strength ", delta,
                            "  (planted-term presence: treated 0.05 + ", delta, ", control 0.05)")),
       y = "Hajek IPW ATE after rescue (pp)", tag = "C",
       subtitle = "Salient-feature distillation removes the planted terms") +
  theme_leak()

fig <- p1 / p2 / p3 +
  plot_annotation(caption = "Illustrative point estimates (no bootstrap). 20 planted terms; ridge propensity (alpha = 0, 5-fold CV, lambda.min); outcome mcv (N = 349).",
                  theme = theme(plot.caption = element_text(size = 7, colour = PAL$muted, hjust = 0)))
save_pdf(fig, "fig_injection.pdf", width = 5.4, height = 7.6)
cat("done 06_injection\n")
