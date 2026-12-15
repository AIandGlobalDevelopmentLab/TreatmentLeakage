# scripts/4_diagnostics/04_term_deletion.R
# Term deletion ("hydra" test): is the treatment signal concentrated in identifiable
# terms (cut off the head and it dies) or redundant (new heads appear)?
# Sample/conventions as 02_term_forensics.R: mcv complete-case (N=349, 182T/167C),
# TEXT columns only; ridge cv.glmnet alpha=0, 5-fold foldid seed 42, lambda.min;
# prevalidated (cross-fitted) accuracy + AUC.
# Procedure, rounds r = 1..10:
#   targeted arm: (a) univariate ANOVA F vs treatment on CURRENTLY surviving
#   terms; (b) record this round's top-30 terms; (c) delete the top-250 by F;
#   (d) retrain CV ridge on survivors, record acc + AUC.
#   random arm:   same, but delete 250 RANDOM surviving terms per round
#   (seed 42 + r for round r's draw, following the seed-per-condition structure
#   of 06_injection.R).
# Round 0 = full 16,384-term fit, shared by both arms.
#
# Inputs : pipeline intermediates (FILE_TABULAR_NAMES, DIR_MODELING/overlap_16384_10.rds)
# Outputs: output/tables/tab_hydra.csv, output/tables/tab_hydra_top30.csv,
#          output/figures/fig_hydra_decay.pdf
# Run tier: Tier B: needs the pipeline intermediates, see data/restricted/README.md

source(file.path(Sys.getenv("TL_ROOT", unset = getwd()), "R", "paths.R"))
source(file.path(ROOT, "R", "diag_helpers.R"))

suppressPackageStartupMessages({
  library(scales)
})

md <- load_modeling()
cc <- cc_index(md$df, "mcv", md$tab45, md$text_cols)
Xfull <- as.matrix(md$df[cc, md$text_cols])
W     <- md$df$IMF_T[cc]
N     <- nrow(Xfull)
foldid <- make_foldid(N, seed = 42)          # N constant across rounds -> same folds
maj <- max(mean(W == 1), mean(W == 0))       # sample majority rate (chance accuracy)
cat(sprintf("mcv sample: N=%d treated=%d control=%d | majority rate=%.4f\n",
            N, sum(W == 1), sum(W == 0), maj))

R_ROUNDS <- 10; DROP <- 250; TOPK <- 30

fit_and_score <- function(X) {
  f <- fit_propensity(X, W, foldid, keep = TRUE)
  preval_metrics(f, W)
}

rows <- list(); top30_rows <- list()

## round 0: full text (shared baseline for both arms)
t0 <- Sys.time()
m0 <- fit_and_score(Xfull)
cat(sprintf("round 0 (full 16,384 terms): acc=%.4f auc=%.4f  [%.0f s]\n",
            m0$acc, m0$auc, difftime(Sys.time(), t0, units = "secs")))
for (a in c("targeted", "random"))
  rows[[paste0("r0_", a)]] <- data.frame(
    arm = a, round = 0, n_terms_removed_cum = 0, n_terms_surviving = ncol(Xfull),
    accuracy = m0$acc, auc = m0$auc,
    note = "round 0 = identical full-text fit, listed under both arms")

## targeted arm: adaptive F-ranked deletion
Xcur <- Xfull
for (r in 1:R_ROUNDS) {
  uf <- univariate_F(Xcur, W)
  rk <- order(uf$F, decreasing = TRUE)
  top30_rows[[r]] <- data.frame(
    round = r, rank = 1:TOPK,
    term = sub("_text$", "", colnames(Xcur)[rk[1:TOPK]]),
    F_stat = uf$F[rk[1:TOPK]],
    n_terms_removed_before_round = (r - 1) * DROP)
  Xcur <- Xcur[, -rk[1:DROP], drop = FALSE]
  t0 <- Sys.time()
  mm <- fit_and_score(Xcur)
  rows[[paste0("t", r)]] <- data.frame(
    arm = "targeted", round = r, n_terms_removed_cum = r * DROP,
    n_terms_surviving = ncol(Xcur), accuracy = mm$acc, auc = mm$auc, note = "")
  cat(sprintf("targeted r=%2d: removed %4d cum, %5d survive | acc=%.4f auc=%.4f  [%.0f s]\n",
              r, r * DROP, ncol(Xcur), mm$acc, mm$auc,
              difftime(Sys.time(), t0, units = "secs")))
}

## random arm: 250 random deletions per round
Xcur <- Xfull
for (r in 1:R_ROUNDS) {
  set.seed(42 + r)
  drop <- sample(ncol(Xcur), DROP)
  Xcur <- Xcur[, -drop, drop = FALSE]
  t0 <- Sys.time()
  mm <- fit_and_score(Xcur)
  rows[[paste0("x", r)]] <- data.frame(
    arm = "random", round = r, n_terms_removed_cum = r * DROP,
    n_terms_surviving = ncol(Xcur), accuracy = mm$acc, auc = mm$auc, note = "")
  cat(sprintf("random   r=%2d: removed %4d cum, %5d survive | acc=%.4f auc=%.4f  [%.0f s]\n",
              r, r * DROP, ncol(Xcur), mm$acc, mm$auc,
              difftime(Sys.time(), t0, units = "secs")))
}

tab <- do.call(rbind, rows)
tab$chance_majority_rate <- maj
write.csv(tab, tab_out("tab_hydra.csv"), row.names = FALSE)
t30 <- do.call(rbind, top30_rows)
write.csv(t30, tab_out("tab_hydra_top30.csv"), row.names = FALSE)
cat("wrote tab_hydra.csv (", nrow(tab), "rows ) and tab_hydra_top30.csv (", nrow(t30), "rows )\n")

## headline: overlap of successive rounds' heads (should be ~0 by construction,
## since each round's top-250 is deleted; report top-30 turnover across rounds)
for (r in 1:R_ROUNDS)
  cat(sprintf("round %2d top-5 by F: %s\n", r,
              paste(t30$term[t30$round == r][1:5], collapse = ", ")))

# ---- figure -------------------------------------------------------------------
pd <- tab
pd$arm <- factor(pd$arm, levels = c("targeted", "random"),
                 labels = c("Targeted deletion (top 250 by F per round)",
                            "Random deletion (250 per round)"))
fig <- ggplot(pd, aes(n_terms_removed_cum, accuracy, colour = arm)) +
  geom_hline(yintercept = maj, linetype = "22", colour = PAL$secondary, linewidth = 0.4) +
  annotate("text", x = R_ROUNDS * DROP, y = maj + 0.015, hjust = 1, size = 2.5,
           colour = PAL$secondary,
           label = sprintf("Chance (majority class) = %.3f", maj)) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1.6) +
  geom_text(data = subset(pd, grepl("Targeted", arm)),
            aes(label = round), vjust = 2.1, size = 2.2,
            colour = PAL$muted, show.legend = FALSE) +
  scale_colour_manual(values = setNames(c(PAL$blue, PAL$yellow), levels(pd$arm))) +
  scale_x_continuous(labels = comma_format(),
                     breaks = seq(0, R_ROUNDS * DROP, 500),
                     expand = expansion(mult = c(0.02, 0.02))) +
  scale_y_continuous(limits = c(0.45, 1), breaks = seq(0.5, 1, 0.1)) +
  labs(x = "Cumulative number of text terms removed (250 per round; point labels = round)",
       y = "5-fold CV classification accuracy (treatment vs control)",
       title = "Hydra test: does deleting the most treatment-predictive terms kill the signal?",
       subtitle = paste0("Each round re-ranks the surviving terms by univariate F vs treatment and deletes the top 250,\n",
                         "then retrains the text-only ridge classifier. mcv sample (N = 349); AUC in tab_hydra.csv.")) +
  theme_leak(base_size = 9)

save_pdf(fig, "fig_hydra_decay.pdf", width = 6.4, height = 4.2)
cat("done 04_term_deletion\n")
