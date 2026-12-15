# scripts/4_diagnostics/08_overlap_trimming_balance.R
# Three diagnostics of the propensity model:
# (1) Overlap: propensity overlap/positivity (tabular-only vs tabular+text)
#         -> fig_overlap_propensities.pdf + tab_overlap.csv
# (2) Trimming: robustness of the Hajek IPW ATE for all 5 outcomes
#         (trim rules: none / p in [0.05,0.95] / p in [0.10,0.90]; NO refit after
#          trimming — same p-hat, weights renormalized on retained units)
#         -> tab_trimming.csv
# (3) Balance: covariate balance, unweighted vs Hajek-weighted SMD (mcv sample)
#         -> fig_balance_love.pdf + tab_balance.csv
# Conventions follow the pipeline (2_application_pipeline/06_ipw_text_bootstrap.R),
# including in-sample propensity prediction at lambda.min; folds fixed with seed 42.
#
# Inputs : pipeline intermediates (FILE_TABULAR_NAMES, DIR_MODELING/overlap_16384_10.rds);
#          optionally the stored point estimate point/effects.overlap_16384_10.rds
#          (est_in("point"); shipped in results/reference-estimates/) for the
#          pipeline_point_estimate column of tab_trimming.csv (NA if not found)
# Outputs: output/tables/tab_overlap.csv, tab_trimming.csv, tab_balance.csv;
#          output/figures/fig_overlap_propensities.pdf, fig_balance_love.pdf
# Run tier: Tier B: needs the pipeline intermediates, see data/restricted/README.md

source(file.path(Sys.getenv("TL_ROOT", unset = getwd()), "R", "paths.R"))
source(file.path(ROOT, "R", "diag_helpers.R"))

md <- load_modeling()
df <- md$df

# anomaly check: join-duplicate treatment column
cat("IMF_T.1 identical to IMF_T?", identical(df$IMF_T, df$IMF_T.1), "\n")

# stored pipeline point estimates for cross-check (undistilled spec; the shipped
# copies come from a pipeline run without a fixed seed); NULL, and NA in the
# table, if not available
pe <- tryCatch(readRDS(file.path(est_in("point"), "effects.overlap_16384_10.rds")),
               error = function(e) NULL)
if (!is.null(pe)) { cat("pipeline point estimates (effects.overlap_16384_10.rds):\n"); print(unlist(pe)) }

qs <- function(p) setNames(quantile(p, c(0, .01, .05, .5, .95, .99, 1)),
                           c("min", "p1", "p5", "median", "p95", "p99", "max"))

# ---------------- (1) overlap on the mcv sample -------------------------------
cc  <- cc_index(df, "mcv", md$tab45, md$text_cols)
W   <- df$IMF_T[cc]
Y   <- df$mcv[cc]
Xtab <- as.matrix(md$df_scaled[cc, md$tab45])
Xtxt <- as.matrix(df[cc, md$text_cols])
N <- sum(cc)
foldid <- make_foldid(N, seed = 42)
cat(sprintf("\nmcv sample N=%d treated=%d control=%d\n", N, sum(W == 1), sum(W == 0)))

t0 <- Sys.time()
fit_tab <- fit_propensity(Xtab, W, foldid)
p_tab <- as.numeric(predict(fit_tab, newx = Xtab, s = "lambda.min", type = "response"))
fit_txt <- fit_propensity(cbind(Xtab, Xtxt), W, foldid)
p_txt <- as.numeric(predict(fit_txt, newx = cbind(Xtab, Xtxt), s = "lambda.min", type = "response"))
cat("two propensity fits took", round(difftime(Sys.time(), t0, units = "secs")), "s\n")

models <- list("Tabular only" = p_tab, "Tabular + text" = p_txt)
ov_rows <- list()
for (mn in names(models)) {
  p <- models[[mn]]
  w <- hajek_weights(W, p)
  for (arm in c(1, 0)) {
    pi <- p[W == arm]; wi <- w[W == arm]
    ov_rows[[paste(mn, arm)]] <- data.frame(
      model = mn, arm = ifelse(arm == 1, "treated", "control"), n = length(pi),
      t(qs(pi)),
      n_outside_05_95 = sum(pi < 0.05 | pi > 0.95),
      n_outside_10_90 = sum(pi < 0.10 | pi > 0.90),
      ess_kish = kish_ess(wi), ess_ratio = kish_ess(wi) / length(pi),
      max_norm_weight = max(wi))
  }
}
ov <- do.call(rbind, ov_rows)
write.csv(ov, tab_out("tab_overlap.csv"), row.names = FALSE)
cat("wrote tab_overlap.csv\n"); print(ov[, c(1:3, 6, 10:15)], digits = 3)

## mirrored histograms
brk <- seq(0, 1, by = 0.05)
hd <- do.call(rbind, lapply(names(models), function(mn) {
  p <- models[[mn]]
  do.call(rbind, lapply(c(1, 0), function(arm) {
    ct <- table(cut(p[W == arm], brk, include.lowest = TRUE))
    data.frame(model = mn, arm = ifelse(arm == 1, "Treated", "Control"),
               mid = head(brk, -1) + 0.025,
               count = as.numeric(ct) * ifelse(arm == 1, 1, -1))
  }))
}))
hd$model <- factor(hd$model, levels = names(models))
ymax <- max(abs(hd$count))
lab_df <- data.frame(model = factor(rep(names(models), each = 2), levels = names(models)),
                     arm = rep(c("Treated", "Control"), 2),
                     x = 0.03, y = c(ymax * 0.92, -ymax * 0.92),
                     lab = rep(c(sprintf("Treated (n = %d)", sum(W == 1)),
                                 sprintf("Control (n = %d)", sum(W == 0))), 2))
figp <- ggplot(hd, aes(mid, count, fill = arm)) +
  geom_col(width = 0.046) +
  geom_hline(yintercept = 0, colour = PAL$axisline, linewidth = 0.4) +
  geom_vline(xintercept = c(0.05, 0.95), linetype = "22", colour = PAL$muted, linewidth = 0.35) +
  geom_vline(xintercept = c(0.10, 0.90), linetype = "dotted", colour = PAL$muted, linewidth = 0.35) +
  geom_text(data = lab_df, aes(x, y, label = lab), inherit.aes = FALSE, hjust = 0,
            size = 2.6, colour = PAL$ink) +
  facet_wrap(~model) +
  scale_fill_manual(values = c(Treated = PAL$blue, Control = PAL$aqua), guide = "none") +
  scale_y_continuous(labels = function(v) abs(v)) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  labs(x = "Estimated propensity score (ridge, lambda.min)",
       y = "Number of arrangements",
       caption = "Dashed guides: 0.05/0.95; dotted: 0.10/0.90. mcv estimation sample (N = 349).") +
  theme_leak() +
  theme(plot.caption = element_text(size = 7, colour = PAL$muted, hjust = 0))
save_pdf(figp, "fig_overlap_propensities.pdf", width = 6.8, height = 3.2)

# ---------------- (2) trimming robustness, all 5 outcomes ----------------------
trims <- list(none = c(0, 1), t05 = c(0.05, 0.95), t10 = c(0.10, 0.90))
trim_lab <- c(none = "none", t05 = "drop p outside [0.05,0.95]", t10 = "drop p outside [0.10,0.90]")
tr_rows <- list()
for (oc in md$outcomes) {
  cco <- cc_index(df, oc, md$tab45, md$text_cols)
  Wo <- df$IMF_T[cco]; Yo <- df[[oc]][cco]; No <- sum(cco)
  if (oc == "mcv") {                      # identical sample+foldid -> reuse fit
    po <- p_txt
  } else {
    fo <- make_foldid(No, seed = 42)
    Xo <- cbind(as.matrix(md$df_scaled[cco, md$tab45]), as.matrix(df[cco, md$text_cols]))
    fito <- fit_propensity(Xo, Wo, fo)
    po <- as.numeric(predict(fito, newx = Xo, s = "lambda.min", type = "response"))
  }
  for (tr in names(trims)) {
    keep <- po >= trims[[tr]][1] & po <= trims[[tr]][2]
    tr_rows[[paste(oc, tr)]] <- data.frame(
      outcome = oc, rule = trim_lab[[tr]],
      N_total = No, n_treated = sum(Wo == 1), n_control = sum(Wo == 0),
      N_used = sum(keep), N_dropped = sum(!keep),
      dropped_treated = sum(!keep & Wo == 1), dropped_control = sum(!keep & Wo == 0),
      ate_hajek = hajek_ate(Yo[keep], Wo[keep], po[keep]),
      pipeline_point_estimate = if (!is.null(pe)) as.numeric(pe[[oc]]) else NA)
  }
  cat(sprintf("outcome %-14s done (N=%d, treated=%d, control=%d)\n",
              oc, No, sum(Wo == 1), sum(Wo == 0)))
}
tr <- do.call(rbind, tr_rows)
tr$note <- "illustrative point estimates (no bootstrap); p-hat NOT refit after trimming"
write.csv(tr, tab_out("tab_trimming.csv"), row.names = FALSE)
cat("wrote tab_trimming.csv\n"); print(tr[, c(1, 2, 6, 7, 10, 11)], digits = 4, row.names = FALSE)

# ---------------- (3) covariate balance (mcv sample) ---------------------------
base_labels <- c(IMFnn = "IMF program participation", gdppc_WDI = "GDP per capita",
                 unna_pop_QOG = "Population", oda_pc_WDI = "ODA per capita",
                 trade_WDI = "Trade (% of GDP)", ross_oil_prod_QOG = "Oil production",
                 fh_cl_QOG = "Civil liberties (FH)", fh_pr_QOG = "Political rights (FH)",
                 civwar_UCDP = "Civil war (UCDP)", pop_density_WDI = "Population density",
                 pop_urb_tot_WDI = "Urban population (%)", pop_65nn_WDI = "Population 65+ (%)",
                 pop_0014_WDI = "Population 0-14 (%)", s_unga3g7 = "UNGA voting alignment with G7",
                 dpi_exelec_QOG = "Executive election year")
lab_of <- function(v) {
  lag <- sub("^(l[1-3])_.*", "\\1", v); base <- sub("^l[1-3]_", "", v)
  paste0(base_labels[base], " (t-", substr(lag, 2, 2), ")")
}

Xraw <- as.matrix(df[cc, md$tab45])       # raw scale; SMD is scale-invariant
w_hajek <- hajek_weights(W, p_txt)        # weights from the tabular+text model
sd_pool <- sqrt((apply(Xraw[W == 1, ], 2, var) + apply(Xraw[W == 0, ], 2, var)) / 2)

smd_un <- (colMeans(Xraw[W == 1, ]) - colMeans(Xraw[W == 0, ])) / sd_pool
wm <- function(Xa, wa) colSums(Xa * wa)   # per-arm weights already sum to 1
smd_w  <- (wm(Xraw[W == 1, ], w_hajek[W == 1]) - wm(Xraw[W == 0, ], w_hajek[W == 0])) / sd_pool

bal <- data.frame(variable = md$tab45, label = lab_of(md$tab45),
                  smd_unweighted = smd_un, smd_weighted = smd_w,
                  abs_smd_unweighted = abs(smd_un), abs_smd_weighted = abs(smd_w))
bal <- bal[order(-bal$abs_smd_unweighted), ]
write.csv(bal, tab_out("tab_balance.csv"), row.names = FALSE)
cat("wrote tab_balance.csv\n")
cat(sprintf("balance summary: mean |SMD| unweighted=%.3f weighted=%.3f; max |SMD| unweighted=%.3f (%s) weighted=%.3f\n",
            mean(bal$abs_smd_unweighted), mean(bal$abs_smd_weighted),
            max(bal$abs_smd_unweighted), bal$label[1], max(bal$abs_smd_weighted)))
cat(sprintf("n |SMD|>0.10: unweighted=%d weighted=%d; n>0.25: unweighted=%d weighted=%d\n",
            sum(bal$abs_smd_unweighted > 0.1), sum(bal$abs_smd_weighted > 0.1),
            sum(bal$abs_smd_unweighted > 0.25), sum(bal$abs_smd_weighted > 0.25)))

ld <- tidyr::pivot_longer(bal, c(abs_smd_unweighted, abs_smd_weighted),
                          names_to = "type", values_to = "asmd")
ld$type <- factor(ld$type, levels = c("abs_smd_unweighted", "abs_smd_weighted"),
                  labels = c("Unweighted", "Hajek IPW weighted (tabular + text)"))
ld$label <- factor(ld$label, levels = rev(bal$label))
figb <- ggplot(ld, aes(asmd, label, colour = type, shape = type)) +
  geom_vline(xintercept = c(0.1, 0.25), linetype = "22", colour = PAL$muted, linewidth = 0.35) +
  geom_point(size = 1.7, stroke = 0.7) +
  scale_colour_manual(values = setNames(c(PAL$muted, PAL$blue), levels(ld$type))) +
  scale_shape_manual(values = setNames(c(1, 16), levels(ld$type))) +
  scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.04))) +
  labs(x = "Absolute standardized mean difference", y = NULL,
       caption = "Guides at 0.10 and 0.25. Denominator: unweighted pooled SD. mcv estimation sample (N = 349).") +
  theme_leak(base_size = 9) +
  theme(axis.text.y = element_text(size = 6.8, colour = PAL$ink),
        panel.grid.major.y = element_line(colour = PAL$grid, linewidth = 0.2),
        plot.caption = element_text(size = 7, colour = PAL$muted, hjust = 0))
save_pdf(figb, "fig_balance_love.pdf", width = 6.0, height = 7.4)
cat("done 08_overlap_trimming_balance\n")
