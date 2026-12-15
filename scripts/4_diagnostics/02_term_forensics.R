# scripts/4_diagnostics/02_term_forensics.R
# Term-level leakage forensics: which text terms predict the treatment?
# Sample: the pipeline's complete-case sample for outcome mcv. TEXT-ONLY ridge
# predicting IMF_T from the 16,384 *_text relative-frequency columns; univariate
# ANOVA F per term. Robustness check: country-blocked cross-validation folds.
# Cross-validation folds fixed with seed 42.
#
# Inputs : pipeline intermediates (FILE_TABULAR_NAMES, DIR_MODELING/overlap_16384_10.rds)
# Outputs: output/tables/tab_top_terms.csv, output/figures/fig_top_terms.pdf
# Run tier: Tier B: needs the pipeline intermediates, see data/restricted/README.md

source(file.path(Sys.getenv("TL_ROOT", unset = getwd()), "R", "paths.R"))
source(file.path(ROOT, "R", "diag_helpers.R"))

md <- load_modeling()
cc <- cc_index(md$df, "mcv", md$tab45, md$text_cols)
cat(sprintf("mcv complete-case sample: N=%d, treated=%d, control=%d\n",
            sum(cc), sum(md$df$IMF_T[cc] == 1), sum(md$df$IMF_T[cc] == 0)))

Xtxt <- as.matrix(md$df[cc, md$text_cols])
W    <- md$df$IMF_T[cc]
foldid <- make_foldid(nrow(Xtxt), seed = 42)

t0 <- Sys.time()
fit <- fit_propensity(Xtxt, W, foldid, keep = TRUE)
cat("cv.glmnet (text-only, 349 x 16384) took",
    round(difftime(Sys.time(), t0, units = "secs"), 1), "s\n")

m <- preval_metrics(fit, W)
cat(sprintf("TEXT-ONLY detector on estimation sample: prevalidated acc=%.4f, AUC=%.4f, cv-acc(lambda.min)=%.4f\n",
            m$acc, m$auc, m$cv_acc))

beta <- as.numeric(coef(fit, s = "lambda.min"))[-1]           # drop intercept
sdx  <- apply(Xtxt, 2, sd)
std_coef <- beta * sdx                                        # coef on SD scale

uf <- univariate_F(Xtxt, W)

# document frequency (share of docs in which term appears), by arm — context for
# the article's treatment-descriptive vs context classification
dfreq_t <- colMeans(Xtxt[W == 1, ] > 0)
dfreq_c <- colMeans(Xtxt[W == 0, ] > 0)

terms <- sub("_text$", "", md$text_cols)

mk_rows <- function(idx, list_name) {
  data.frame(list = list_name, rank = seq_along(idx), term = terms[idx],
             direction = ifelse(std_coef[idx] > 0, "toward treated",
                          ifelse(std_coef[idx] < 0, "toward control", "zero")),
             ridge_std_coef = std_coef[idx], ridge_raw_coef = beta[idx],
             univariate_F = uf$F[idx],
             mean_relfreq_treated = uf$mean_treated[idx],
             mean_relfreq_control = uf$mean_control[idx],
             docfreq_treated = dfreq_t[idx], docfreq_control = dfreq_c[idx])
}

top_pos <- order(std_coef, decreasing = TRUE)[1:30]
top_neg <- order(std_coef)[1:30]
top_F   <- order(uf$F, decreasing = TRUE)[1:30]
out <- rbind(mk_rows(top_pos, "ridge_top30_positive"),
             mk_rows(top_neg, "ridge_top30_negative"),
             mk_rows(top_F,   "univariateF_top30"))
# for the F list, direction should follow the mean difference
i <- out$list == "univariateF_top30"
out$direction[i] <- ifelse(out$mean_relfreq_treated[i] > out$mean_relfreq_control[i],
                           "toward treated", "toward control")
write.csv(out, tab_out("tab_top_terms.csv"), row.names = FALSE)
cat("wrote tab_top_terms.csv -", nrow(out), "rows\n")

cat("\nTop 15 positive (ridge std coef):",  paste(terms[top_pos[1:15]], collapse = ", "), "\n")
cat("Top 15 negative (ridge std coef):",   paste(terms[top_neg[1:15]], collapse = ", "), "\n")
cat("Top 15 by univariate F:",             paste(terms[top_F[1:15]],  collapse = ", "), "\n")
cat("Overlap ridge-pos & F top30:", length(intersect(top_pos, top_F)),
    "| ridge-neg & F top30:", length(intersect(top_neg, top_F)), "\n")

# ---- figure: top +/-20 standardized coefficients ------------------------------
k <- 20
plot_idx <- c(order(std_coef, decreasing = TRUE)[1:k], order(std_coef)[1:k])
pd <- data.frame(term = terms[plot_idx], val = std_coef[plot_idx])
pd$sign <- ifelse(pd$val > 0, "pos", "neg")
pd$term <- factor(pd$term, levels = pd$term[order(pd$val)])

figt <- ggplot(pd, aes(x = val, y = term, fill = sign)) +
  geom_col(width = 0.72) +
  geom_vline(xintercept = 0, colour = PAL$axisline, linewidth = 0.4) +
  scale_fill_manual(values = c(pos = PAL$blue, neg = PAL$red), guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.05))) +
  labs(x = "Standardized ridge coefficient (coef × SD of term frequency)",
       y = NULL,
       title = "Which terms drive treatment classification?",
       subtitle = paste0("Text-only ridge propensity for labor conditionality; top ±",
                         k, " of 16,384 terms.\nBlue: more frequent under labor conditionality; red: more frequent in control documents.")) +
  theme_leak(base_size = 9) +
  theme(panel.grid.major.y = element_blank(),
        axis.text.y = element_text(size = 7.5, colour = PAL$ink))

save_pdf(figt, "fig_top_terms.pdf", width = 5.2, height = 6.6)

# ---- robustness: country-blocked CV ------------------------------------------
# The corpus has multiple arrangements per country; if within-country documents are
# near-duplicates, random-fold CV overstates T-predictability. Assign whole
# countries to folds (the bootstrap in 2_application_pipeline/06_ipw_text_bootstrap.R
# is also country-blocked).
ctry <- md$df$IMF_country[cc]
set.seed(42)
cfold_map <- setNames(sample(rep(1:5, length.out = length(unique(ctry)))), unique(ctry))
foldid_ctry <- cfold_map[ctry]
cat(sprintf("\ncountry-blocked folds: %d countries, fold sizes: %s\n",
            length(unique(ctry)), paste(table(foldid_ctry), collapse = "/")))
fit_c <- fit_propensity(Xtxt, W, foldid_ctry, keep = TRUE)
mc <- preval_metrics(fit_c, W)
cat(sprintf("TEXT-ONLY detector, country-blocked CV: prevalidated acc=%.4f, AUC=%.4f\n",
            mc$acc, mc$auc))
cat("done 02_term_forensics\n")
