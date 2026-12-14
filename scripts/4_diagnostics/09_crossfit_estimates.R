# scripts/4_diagnostics/09_crossfit_estimates.R
# Cross-fitted (prevalidated) propensities compared with the pipeline's in-sample
# convention.
# Motivation: 07_placebo_injection.R and 07b_placebo_diagnose.R show that the
# in-sample convention lets ridge with 16,384 text columns memorize W even from
# pure-noise (permuted) text (in-sample acc = 1.000, out-of-fold acc = 0.496), which
# neutralizes the adjustment and pulls the Hajek IPW estimate to the raw difference
# in means.
# Remedy: out-of-fold (prevalidated) propensities from cv.glmnet(keep = TRUE):
# fit.preval[, which(lambda == lambda.min)] are the OOF linear predictors
# (link scale for binomial; scale verified below), so OOF p-hat = plogis(.).
# Design: for each outcome (mcv, pol3, dtp3, bcg, mr_under5_WDI), on its
# complete-case sample (the pipeline's filter), three specs sharing ONE foldid (seed 42):
#   (a) tabular-only (45 standardized lag columns)
#   (b) tabular + REAL text (16,384 undistilled `_text` columns)
#   (c) tabular + PERMUTED text (same fixed permutation rule as 07_placebo_injection.R:
#       set.seed(42); sample(N) on the outcome's complete-case sample — for
#       mcv, N = 349, this is bit-identical to the placebo permutation)
# For each spec: in-sample Hajek ATE (pipeline convention: predict on training
# data at lambda.min) and cross-fitted Hajek ATE (OOF p-hat), plus in-sample
# and OOF classification accuracy/AUC and OOF p-hat range by arm.
# All conventions from R/diag_helpers.R (alpha = 0, 5-fold, type.measure="class",
# lambda.min; Hajek: within-arm normalized 1/p and 1/(1-p) weights).
#
# Inputs : pipeline intermediates (FILE_TABULAR_NAMES, DIR_MODELING/overlap_16384_10.rds)
# Outputs: output/tables/tab_crossfit_<outcome>.csv per outcome (combined into
#          tab_crossfit.csv by 09b_crossfit_combine.R), output/tables/crossfit_mcv_phat.rds
#          (in-sample and out-of-fold propensities for measles; kept for inspection, no script of this package plots them)
# Run tier: Tier B: needs the pipeline intermediates, see data/restricted/README.md
# Usage: Rscript scripts/4_diagnostics/09_crossfit_estimates.R [outcome ...]
#        (default: all five; per-outcome invocation allows parallel runs — each
#        text fit takes about 70 s).
# The permutation of the text is the one of 07_placebo_injection.R.

source(file.path(Sys.getenv("TL_ROOT", unset = getwd()), "R", "paths.R"))
source(file.path(ROOT, "R", "diag_helpers.R"))

md <- load_modeling()
stopifnot(length(md$text_cols) == 16384)
outcomes <- c("mcv", "pol3", "dtp3", "bcg", "mr_under5_WDI")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) outcomes <- args
stopifnot(all(outcomes %in% md$outcomes))

# pipeline's stored in-sample point estimates (sanity anchors; CV lambda
# re-randomizes so ours are close, not identical)
anchor_tab <- c(mcv = 5.70, pol3 = 5.67, dtp3 = 5.41, bcg = 4.73, mr_under5_WDI = 1.07)
anchor_txt <- c(mcv = 9.63, pol3 = 10.05, dtp3 = 8.54, bcg = 7.47, mr_under5_WDI = -9.65)

# OOF p-hat from a keep=TRUE cv.glmnet fit; verifies link vs response scale
oof_phat <- function(fit) {
  idx <- which(fit$lambda == fit$lambda.min)
  pv  <- fit$fit.preval[, idx]
  on_response <- all(pv >= 0 & pv <= 1)
  p <- if (on_response) pv else plogis(pv)
  attr(p, "preval_scale") <- if (on_response) "response" else "link"
  p
}

eval_spec <- function(X, W, Y, foldid, label) {
  t0 <- Sys.time()
  fit <- fit_propensity(X, W, foldid, keep = TRUE)
  p_ins <- as.numeric(predict(fit, newx = X, s = "lambda.min", type = "response"))
  p_oof <- oof_phat(fit)
  idx   <- which(fit$lambda == fit$lambda.min)
  # scale check: pooled OOF accuracy must match cv.glmnet's own fold-averaged
  # class accuracy (1 - cvm at lambda.min) up to fold-weighting
  acc_oof_pooled <- mean((p_oof > 0.5) == (W == 1))
  cv_acc <- 1 - fit$cvm[idx]
  cat(sprintf("  [%s] preval scale=%s | pooled OOF acc=%.4f vs cv.glmnet acc=%.4f | lambda.min=%.4g | %.0fs\n",
              label, attr(p_oof, "preval_scale"), acc_oof_pooled, cv_acc,
              fit$lambda.min, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  stopifnot(abs(acc_oof_pooled - cv_acc) < 0.02)
  list(
    ate_insample = hajek_ate(Y, W, p_ins),
    ate_oof      = hajek_ate(Y, W, as.numeric(p_oof)),
    acc_insample = mean((p_ins > 0.5) == (W == 1)),
    acc_oof      = acc_oof_pooled,
    auc_insample = auc_rank(p_ins, W),
    auc_oof      = auc_rank(as.numeric(p_oof), W),
    p_oof_min_treated = min(p_oof[W == 1]), p_oof_max_treated = max(p_oof[W == 1]),
    p_oof_min_control = min(p_oof[W == 0]), p_oof_max_control = max(p_oof[W == 0]),
    lambda_min = fit$lambda.min,
    p_ins = p_ins, p_oof = as.numeric(p_oof))
}

rows <- list()
mcv_store <- NULL

for (oc in outcomes) {
  cc <- cc_index(md$df, oc, md$tab45, md$text_cols)
  N  <- sum(cc)
  W  <- md$df$IMF_T[cc]
  Y  <- md$df[[oc]][cc]
  Xtab <- as.matrix(md$df_scaled[cc, md$tab45])
  Xtxt <- as.matrix(md$df[cc, md$text_cols])
  set.seed(42); perm <- sample(N)              # permutation rule of 07_placebo_injection.R
  Xperm <- Xtxt[perm, , drop = FALSE]
  foldid <- make_foldid(N, seed = 42)          # ONE foldid per outcome sample
  cat(sprintf("\n=== %s: N=%d treated=%d control=%d | unadjusted diff=%.4f ===\n",
              oc, N, sum(W == 1), sum(W == 0),
              mean(Y[W == 1]) - mean(Y[W == 0])))

  specs <- list(tabular_only      = Xtab,
                tabular_plus_text = cbind(Xtab, Xtxt),
                tabular_plus_permuted_text = cbind(Xtab, Xperm))
  res <- list()
  for (sp in names(specs)) {
    r <- eval_spec(specs[[sp]], W, Y, foldid, paste(oc, sp))
    res[[sp]] <- r
    anchor <- if (sp == "tabular_only") anchor_tab[[oc]]
              else if (sp == "tabular_plus_text") anchor_txt[[oc]] else NA
    rows[[paste(oc, sp)]] <- data.frame(
      outcome = oc, spec = sp,
      ate_insample = r$ate_insample, ate_oof = r$ate_oof,
      acc_insample = r$acc_insample, acc_oof = r$acc_oof,
      auc_insample = r$auc_insample, auc_oof = r$auc_oof,
      n = N, n_treated = sum(W == 1),
      p_oof_min_treated = r$p_oof_min_treated, p_oof_max_treated = r$p_oof_max_treated,
      p_oof_min_control = r$p_oof_min_control, p_oof_max_control = r$p_oof_max_control,
      lambda_min = r$lambda_min,
      ate_unadjusted = mean(Y[W == 1]) - mean(Y[W == 0]),
      pipeline_anchor_insample = anchor)
    cat(sprintf("  %-28s ATE in-sample=%8.4f (anchor %s)  ATE cross-fit=%8.4f | acc ins=%.3f oof=%.3f\n",
                sp, r$ate_insample,
                ifelse(is.na(anchor), "  --  ", sprintf("%6.2f", anchor)),
                r$ate_oof, r$acc_insample, r$acc_oof))
  }
  if (oc == "mcv") {
    mcv_store <- list(W = W, res = lapply(res, function(r) r[c("p_ins", "p_oof")]))
    saveRDS(mcv_store, tab_out("crossfit_mcv_phat.rds"))
  }
  oc_tab <- do.call(rbind, rows[grep(paste0("^", oc, " "), names(rows))])
  oc_tab$note <- paste("cross-fitted = prevalidated OOF p-hat from cv.glmnet keep=TRUE at lambda.min;",
                       "foldid seed 42 shared across specs within outcome; text permutation seed 42",
                       "(as in 07_placebo_injection.R); illustrative point estimates (no bootstrap)")
  write.csv(oc_tab, tab_out(paste0("tab_crossfit_", oc, ".csv")), row.names = FALSE)
  cat(sprintf("wrote tab_crossfit_%s.csv - %d rows\n", oc, nrow(oc_tab)))
}
cat("done 09_crossfit_estimates for:", paste(outcomes, collapse = ", "), "\n")
