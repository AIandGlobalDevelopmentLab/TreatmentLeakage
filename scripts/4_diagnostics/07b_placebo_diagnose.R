# scripts/4_diagnostics/07b_placebo_diagnose.R
# Follow-up to 07_placebo_injection.R (placebo-corpus injection).
# 07_placebo_injection.R finds: with tabular + PERMUTED text at delta=0, the Hajek IPW ATE
# (10.68) equals the UNADJUSTED difference in means (10.65), not the
# tabular-only estimate (5.06). Two mechanisms could produce this under Hajek
# normalization, with opposite readings:
#   (i) dilution: lambda.min shrinks everything, p-hat ~ constant, weights uniform;
#  (ii) in-sample memorization: 16,384 noise columns interpolate W in-sample at
#       lambda.min, p-hat ~ W, per-arm weights again ~ uniform.
# This script diagnoses which: in-sample p-hat quantiles by arm, in-sample
# accuracy/AUC, PREVALIDATED (out-of-fold) accuracy/AUC, Kish ESS, and the
# correlation of p-hat with the tabular-only p-hat. Same construction as
# 07_placebo_injection.R (permutation seed 42, foldid seed 42, ridge lambda.min).
#
# Inputs : pipeline intermediates (FILE_TABULAR_NAMES, DIR_MODELING/overlap_16384_10.rds)
# Output : output/tables/tab_placebo_diagnose.csv
# Run tier: Tier B: needs the pipeline intermediates, see data/restricted/README.md

source(file.path(Sys.getenv("TL_ROOT", unset = getwd()), "R", "paths.R"))
source(file.path(ROOT, "R", "diag_helpers.R"))

md <- load_modeling()
cc <- cc_index(md$df, "mcv", md$tab45, md$text_cols)
N  <- sum(cc)
W  <- md$df$IMF_T[cc]
Y  <- md$df$mcv[cc]
Xtxt <- as.matrix(md$df[cc, md$text_cols])
Xtab <- as.matrix(md$df_scaled[cc, md$tab45])
set.seed(42); perm <- sample(N)
Xperm <- Xtxt[perm, , drop = FALSE]
foldid <- make_foldid(N, seed = 42)

diagnose <- function(X, label) {
  f <- fit_propensity(X, W, foldid, keep = TRUE)
  p <- as.numeric(predict(f, newx = X, s = "lambda.min", type = "response"))
  m <- preval_metrics(f, W)                    # out-of-fold
  ins_acc <- mean((p > 0.5) == (W == 1))       # in-sample
  ins_auc <- auc_rank(p, W)
  wts <- hajek_weights(W, p)
  q <- function(v) quantile(v, c(0, .05, .5, .95, 1))
  qt <- q(p[W == 1]); qc <- q(p[W == 0])
  cat(sprintf("%-22s lambda.min=%.4g (path %.3g..%.3g)\n", label,
              f$lambda.min, min(f$lambda), max(f$lambda)))
  cat(sprintf("  in-sample acc=%.4f auc=%.4f | preval acc=%.4f auc=%.4f\n",
              ins_acc, ins_auc, m$acc, m$auc))
  cat(sprintf("  p-hat treated:  %s\n", paste(sprintf("%.3f", qt), collapse = " / ")))
  cat(sprintf("  p-hat control:  %s\n", paste(sprintf("%.3f", qc), collapse = " / ")))
  cat(sprintf("  Kish ESS ratio: treated %.3f, control %.3f | ATE=%.4f\n",
              kish_ess(wts[W == 1]) / sum(W == 1),
              kish_ess(wts[W == 0]) / sum(W == 0), hajek_ate(Y, W, p)))
  data.frame(model = label, lambda_min = f$lambda.min,
             insample_acc = ins_acc, insample_auc = ins_auc,
             preval_acc = m$acc, preval_auc = m$auc,
             phat_treated_min = qt[1], phat_treated_p5 = qt[2],
             phat_treated_med = qt[3], phat_treated_p95 = qt[4], phat_treated_max = qt[5],
             phat_control_min = qc[1], phat_control_p5 = qc[2],
             phat_control_med = qc[3], phat_control_p95 = qc[4], phat_control_max = qc[5],
             kish_ratio_treated = kish_ess(wts[W == 1]) / sum(W == 1),
             kish_ratio_control = kish_ess(wts[W == 0]) / sum(W == 0),
             ate_hajek = hajek_ate(Y, W, p), phat = I(list(p)))
}

r1 <- diagnose(Xtab, "tabular_only")
r2 <- diagnose(cbind(Xtab, Xperm), "tabular_plus_permtext")
r3 <- diagnose(Xtxt, "realtext_only_ref")

cat(sprintf("\ncor(p-hat tabular-only, p-hat tab+permtext) = %.4f\n",
            cor(r1$phat[[1]], r2$phat[[1]])))

out <- rbind(r1, r2, r3)
out$phat <- NULL
write.csv(out, tab_out("tab_placebo_diagnose.csv"), row.names = FALSE)
cat("wrote tab_placebo_diagnose.csv\n")
cat("done 07b_placebo_diagnose\n")
