# scripts/4_diagnostics/05_residual_content.R
# Residual confounding content: if the treatment signal pervades the text, does
# the text also contain CONFOUNDER information worth keeping, rather than being
# pure leakage? Test: does text predict the OUTCOME beyond tabular covariates
# WITHIN treatment arms? Within an arm T is constant, so a text–outcome
# association cannot run through T; under the paper's DAG it must run through U
# (or related context) — non-treatment, outcome-relevant content.
# Procedure: for each of the 5 outcomes, on that outcome's complete-case sample
# of the pipeline: among CONTROLS only, among TREATED only, and POOLED (T included as a
# covariate in both models), fit 5-fold CV ridge (gaussian, alpha=0, lambda.min)
# predicting the outcome from
#   Model X  = 45 standardized tabular columns
#   Model XW = tabular + 16,384 text columns.
# Fixed folds per outcome-arm (seed 42) shared by X and XW so the A/B difference
# is not fold noise. Metrics: out-of-fold R^2 = 1 - MSE/Var (Var = mean squared
# deviation from the arm mean, so a predict-the-mean model scores exactly 0) and
# out-of-fold correlation cor(pred, y).
#
# Inputs : pipeline intermediates (FILE_TABULAR_NAMES, DIR_MODELING/overlap_16384_10.rds)
# Outputs: output/tables/tab_residual_content.csv, output/figures/fig_residual_content.pdf
# Run tier: Tier B: needs the pipeline intermediates, see data/restricted/README.md

source(file.path(Sys.getenv("TL_ROOT", unset = getwd()), "R", "paths.R"))
source(file.path(ROOT, "R", "diag_helpers.R"))

md <- load_modeling()
OUTCOMES <- c("mcv", "pol3", "dtp3", "bcg", "mr_under5_WDI")

fit_gauss <- function(X, y, foldid) {
  cv.glmnet(x = X, y = y, family = "gaussian",
            foldid = foldid, alpha = 0, keep = TRUE)
}
oof_stats <- function(fit, y) {
  idx <- which(fit$lambda == fit$lambda.min)
  pv  <- fit$fit.preval[, idx]
  vy  <- mean((y - mean(y))^2)
  list(r2 = 1 - mean((y - pv)^2) / vy,
       cor = suppressWarnings(cor(pv, y)))
}

rows <- list()
for (oc in OUTCOMES) {
  cc <- cc_index(md$df, oc, md$tab45, md$text_cols)
  Y  <- md$df[[oc]][cc]
  W  <- md$df$IMF_T[cc]
  Xtab <- as.matrix(md$df_scaled[cc, md$tab45])
  Xtxt <- as.matrix(md$df[cc, md$text_cols])
  cat(sprintf("\n== %s: N=%d (treated=%d, control=%d) ==\n",
              oc, length(Y), sum(W == 1), sum(W == 0)))

  arms <- list(control = which(W == 0), treated = which(W == 1),
               pooled_withT = seq_along(Y))
  for (a in names(arms)) {
    i <- arms[[a]]
    y_a <- Y[i]
    if (a == "pooled_withT") {
      XA <- cbind(IMF_T = W[i], Xtab[i, , drop = FALSE])
      XB <- cbind(IMF_T = W[i], Xtab[i, , drop = FALSE], Xtxt[i, , drop = FALSE])
    } else {
      XA <- Xtab[i, , drop = FALSE]
      XB <- cbind(Xtab[i, , drop = FALSE], Xtxt[i, , drop = FALSE])
    }
    foldid <- make_foldid(length(i), seed = 42)   # fixed per outcome-arm, shared X/XW
    t0 <- Sys.time()
    sA <- oof_stats(fit_gauss(XA, y_a, foldid), y_a)
    sB <- oof_stats(fit_gauss(XB, y_a, foldid), y_a)
    rows[[paste(oc, a)]] <- data.frame(
      outcome = oc, arm = a, n = length(i),
      r2_X = sA$r2, r2_XW = sB$r2, gain = sB$r2 - sA$r2,
      cor_X = sA$cor, cor_XW = sB$cor)
    cat(sprintf("  %-13s n=%3d | R2 X=%7.4f XW=%7.4f gain=%+7.4f | cor X=%6.3f XW=%6.3f  [%.0f s]\n",
                a, length(i), sA$r2, sB$r2, sB$r2 - sA$r2, sA$cor, sB$cor,
                difftime(Sys.time(), t0, units = "secs")))
  }
}

tab <- do.call(rbind, rows)
tab$note <- paste("out-of-fold (prevalidated) metrics; ridge alpha=0 lambda.min,",
                  "5-fold foldid seed 42 shared within outcome-arm;",
                  "R2 = 1 - MSE/Var(arm mean); X = 45 standardized tabular lags,",
                  "XW = X + 16,384 text columns; pooled_withT adds IMF_T to both models")
write.csv(tab, tab_out("tab_residual_content.csv"), row.names = FALSE)
cat("\nwrote tab_residual_content.csv -", nrow(tab), "rows\n")
cat(sprintf("\nwithin-arm gains: %d of %d positive; mean %.4f; range [%.4f, %.4f]\n",
            sum(tab$gain[tab$arm != "pooled_withT"] > 0), sum(tab$arm != "pooled_withT"),
            mean(tab$gain[tab$arm != "pooled_withT"]),
            min(tab$gain[tab$arm != "pooled_withT"]),
            max(tab$gain[tab$arm != "pooled_withT"])))

# ---- small figure: R2 X -> XW per outcome-arm ----------------------------------
oc_lab <- c(mcv = "Measles", pol3 = "Polio", dtp3 = "DTP3",
            bcg = "BCG", mr_under5_WDI = "Under-5 mortality")
arm_lab <- c(control = "Controls only", treated = "Treated only",
             pooled_withT = "Pooled (T as covariate)")
pd <- tab
pd$oc_f  <- factor(oc_lab[pd$outcome], levels = rev(oc_lab))
pd$arm_f <- factor(arm_lab[pd$arm], levels = arm_lab)

fig <- ggplot(pd, aes(y = oc_f)) +
  geom_vline(xintercept = 0, colour = PAL$axisline, linewidth = 0.4) +
  geom_segment(aes(x = r2_X, xend = r2_XW, y = oc_f, yend = oc_f),
               colour = PAL$muted, linewidth = 0.45, alpha = 0.7,
               arrow = arrow(length = unit(4, "pt"), type = "closed")) +
  geom_point(aes(x = r2_X,  colour = "Tabular only (X)"), size = 1.7) +
  geom_point(aes(x = r2_XW, colour = "Tabular + text (XW)"), size = 1.7) +
  scale_colour_manual(values = c("Tabular only (X)" = PAL$yellow,
                                 "Tabular + text (XW)" = PAL$blue),
                      breaks = c("Tabular only (X)", "Tabular + text (XW)")) +
  facet_wrap(~arm_f, ncol = 3) +
  labs(x = expression(paste("Out-of-fold ", R^2, " predicting the outcome")),
       y = NULL,
       title = "Does text carry outcome-relevant content beyond the tabular covariates?",
       subtitle = paste0("Within an arm, T is constant: any text–outcome signal must run through non-treatment content (U).\n",
                         "Arrow: adding 16,384 text columns to the 45 tabular lags (ridge, 5-fold CV, shared folds, seed 42).")) +
  theme_leak(base_size = 9) +
  theme(panel.grid.major.y = element_blank())

save_pdf(fig, "fig_residual_content.pdf", width = 7.2, height = 3.4)
cat("done 05_residual_content\n")
