# R/diag_helpers.R
# Shared functions for the diagnostics in scripts/4_diagnostics/: loading the
# modeling data, the complete-case filter, the ridge propensity model, Hajek
# inverse-probability weights, classification metrics, and the figure style.
#
# The estimation conventions replicate the application pipeline
# (scripts/2_application_pipeline/06_ipw_text_bootstrap.R): same sample filter,
# same standardization of the tabular covariates, same ridge propensity model and
# same Hajek weights. The stored estimates in results/reference-estimates/ come from
# a pipeline run without a fixed seed; the diagnostics fix their cross-validation
# folds and random draws with seed 42.
#
# Use: source R/paths.R first, then this file. It uses the path names defined in
# R/paths.R (FILE_TABULAR_NAMES, DIR_MODELING, fig_out) and defines no paths itself.
# load_modeling() reads pipeline intermediates that are not shipped: scripts that
# call it are Tier B (see data/restricted/README.md).

suppressPackageStartupMessages({
  library(glmnet)
  library(ggplot2)
})

# ---- data loading, as in the pipeline ---------------------------------------
load_modeling <- function() {
  vn <- readRDS(need_restricted(FILE_TABULAR_NAMES))
  # as in the pipeline: drop lagged outcomes from the l1..l4 name sets
  result_list <- lapply(vn[3:6], function(X) X[-grep("pol3|mcv|dtp3|bcg|mr_under5_WDI", X)])
  vn2 <- c(vn[1:2], result_list)

  d  <- readRDS(need_restricted(file.path(DIR_MODELING, "overlap_16384_10.rds")))
  df <- d$df.joint
  tvn <- d$list_text_variable_names

  # model covariates, as in the pipeline: l1 + l2 + l3 only (45 columns)
  tab45 <- c(vn2$l1.lagged.variables1, vn2$l2.lagged.variables1, vn2$l3.lagged.variables1)
  stopifnot(length(tab45) == 45)

  # The diagnostics standardize the tabular covariates on the full 489-row sample
  # (NA-aware), before the per-outcome complete-case filter. The pipeline's own
  # scaling line returns the covariates unscaled (see 03_ipw_tabular_only.R); the
  # estimates agree because glmnet standardizes its inputs internally.
  df_scaled <- df
  df_scaled[tab45] <- lapply(df[tab45], function(v) as.numeric(scale(v)))

  list(df = df, df_scaled = df_scaled, vn = vn2, tvn = tvn,
       tab45 = tab45, text_cols = tvn$text_covariates,
       outcomes = vn2$outcomes)
}

# complete-case filter of the pipeline: outcome + treatment + l1/l2/l3 + text
cc_index <- function(df, outcome, tab45, text_cols) {
  complete.cases(df[c(outcome, "IMF_T", tab45, text_cols)])
}

# ---- estimation, as in the pipeline -----------------------------------------
# ridge propensity: cv.glmnet(family=binomial, alpha=0, 5-fold, type.measure="class"),
# in-sample prediction at lambda.min (the pipeline's convention)
fit_propensity <- function(X, W, foldid, keep = FALSE) {
  cv.glmnet(x = X, y = W, family = "binomial",
            foldid = foldid, alpha = 0, type.measure = "class",
            keep = keep)
}

make_foldid <- function(n, seed = 42, k = 5) {
  set.seed(seed)
  sample(rep(1:k, length.out = n))
}

# Hajek-normalized IPW ATE (the estimator used in the pipeline)
hajek_ate <- function(Y, W, p) {
  w1 <- 1 / p[W == 1];       w1 <- w1 / sum(w1)
  w0 <- 1 / (1 - p[W == 0]); w0 <- w0 / sum(w0)
  sum(w1 * Y[W == 1]) - sum(w0 * Y[W == 0])
}

hajek_weights <- function(W, p) {
  w <- numeric(length(W))
  w[W == 1] <- (1 / p[W == 1]) / sum(1 / p[W == 1])
  w[W == 0] <- (1 / (1 - p[W == 0])) / sum(1 / (1 - p[W == 0]))
  w
}

kish_ess <- function(w) sum(w)^2 / sum(w^2)

# rank-based AUC (Mann-Whitney), monotone-invariant so link or response scale both fine
auc_rank <- function(score, y) {
  r <- rank(score)
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# pooled prevalidated (cross-fitted) accuracy + AUC from cv.glmnet keep=TRUE
preval_metrics <- function(fit, y) {
  idx <- which(fit$lambda == fit$lambda.min)
  pv  <- fit$fit.preval[, idx]
  thr <- if (all(pv >= 0 & pv <= 1)) 0.5 else 0   # response vs link scale
  list(acc = mean((pv > thr) == (y == 1)),
       auc = auc_rank(pv, y),
       cv_acc = 1 - fit$cvm[idx])   # cv.glmnet's own fold-averaged class accuracy
}

# vectorized univariate ANOVA F (equivalent to two-sample equal-variance t^2)
univariate_F <- function(X, W) {
  n1 <- sum(W == 1); n0 <- sum(W == 0)
  X1 <- X[W == 1, , drop = FALSE]; X0 <- X[W == 0, , drop = FALSE]
  m1 <- colMeans(X1); m0 <- colMeans(X0)
  v1 <- colSums(sweep(X1, 2, m1)^2) / (n1 - 1)
  v0 <- colSums(sweep(X0, 2, m0)^2) / (n0 - 1)
  sp2 <- ((n1 - 1) * v1 + (n0 - 1) * v0) / (n1 + n0 - 2)
  Fst <- (m1 - m0)^2 / (sp2 * (1 / n1 + 1 / n0))
  Fst[!is.finite(Fst)] <- 0    # constant columns carry no signal (a term that separates
                               # the arms perfectly would also get 0 here; the undistilled 16,384-term matrix has none)
  list(F = Fst, mean_treated = m1, mean_control = m0)
}

# ---- figure style (colour-blind-checked palette on a white background) -------
PAL <- list(
  ink       = "#0b0b0b",
  secondary = "#52514e",
  muted     = "#898781",
  grid      = "#e1e0d9",
  axisline  = "#c3c2b7",
  blue      = "#2a78d6",  # slot 1
  aqua      = "#1baf7a",  # slot 2
  yellow    = "#eda100",  # slot 3
  green     = "#008300",  # slot 4
  violet    = "#4a3aa7",  # slot 5
  red       = "#e34948"   # diverging counter-pole
)

theme_leak <- function(base_size = 9) {
  theme_minimal(base_size = base_size) +
    theme(
      text            = element_text(colour = PAL$ink),
      plot.title      = element_text(size = base_size + 1, face = "bold", colour = PAL$ink),
      plot.subtitle   = element_text(size = base_size - 1, colour = PAL$secondary),
      axis.title      = element_text(size = base_size - 1, colour = PAL$secondary),
      axis.text       = element_text(size = base_size - 2, colour = PAL$muted),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = PAL$grid, linewidth = 0.3),
      axis.line.x     = element_line(colour = PAL$axisline, linewidth = 0.35),
      axis.ticks      = element_blank(),
      legend.position = "bottom",
      legend.title    = element_blank(),
      legend.text     = element_text(size = base_size - 2, colour = PAL$secondary),
      legend.key.size = unit(10, "pt"),
      plot.tag        = element_text(size = base_size + 1, face = "bold", colour = PAL$ink),
      strip.text      = element_text(size = base_size - 1, colour = PAL$ink, face = "bold"),
      plot.background = element_rect(fill = "white", colour = NA)
    )
}

# write a figure to output/figures/ (fig_out() from R/paths.R)
save_pdf <- function(plot, file, width, height) {
  dev <- if (capabilities("cairo")) cairo_pdf else pdf
  ggsave(filename = fig_out(file), plot = plot,
         width = width, height = height, device = dev)
  cat("wrote", fig_out(file), "\n")
}
