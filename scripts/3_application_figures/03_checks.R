# scripts/3_application_figures/03_checks.R
# Consistency checks on the stored application estimates, printed to the console:
# largest estimates and bootstrap SDs, INLP iterations with identical estimates,
# where the envelope bounds of Figure 6 sit within each distiller, and LDA with
# zero topics removed compared with the tabular-only estimate.
#
# Inputs : data_specs.csv, data_tabular.csv (written by 01_extract_estimates.R;
#          read from output/tables/ if regenerated, otherwise results/reference-tables/)
# Outputs: none (console only)
# Run tier: Tier A: runs from the shipped files.

source(file.path(Sys.getenv("TL_ROOT", unset = getwd()), "R", "paths.R"))

suppressPackageStartupMessages({ library(dplyr); library(tidyr) })

d <- read.csv(tab_in("data_specs.csv"), stringsAsFactors = FALSE)

cat("--- Top 12 |point| across all 2115 spec-outcomes ---\n")
print(d %>% arrange(desc(abs(point))) %>% select(spec, outcome, point, boot_sd) %>% head(12), digits = 4)

cat("\n--- Top 10 bootstrap SDs ---\n")
print(d %>% arrange(desc(boot_sd)) %>% select(spec, outcome, point, boot_sd) %>% head(10), digits = 4)

cat("\n--- Specs with |point| > 20 (any outcome) ---\n")
print(d %>% filter(abs(point) > 20) %>% select(spec, outcome, point, boot_sd), digits = 4)

cat("\n--- INLP duplicate-iteration pattern (identical point vectors) ---\n")
inlp <- d %>% filter(distiller == "inlp") %>%
  select(size, stringency, outcome, point) %>%
  pivot_wider(names_from = outcome, values_from = point)
for (sz in sort(unique(inlp$size))) {
  sub <- inlp %>% filter(size == sz) %>% arrange(stringency)
  key <- apply(round(sub[, c("mcv","pol3","dtp3","bcg","mr_under5_WDI")], 10), 1, paste, collapse = "|")
  groups <- split(sub$stringency, key)
  dup <- groups[lengths(groups) > 1]
  if (length(dup)) {
    for (g in dup) cat(sprintf("size %6d: iterations {%s} have IDENTICAL point estimates\n",
                               sz, paste(g, collapse = ",")))
  } else cat(sprintf("size %6d: all 7 iterations distinct\n", sz))
}

cat("\n--- Where do 16384 envelope bounds sit within each distiller? (context) ---\n")
d16 <- d %>% filter(size == 16384)
for (o in c("mcv","pol3","dtp3","bcg","mr_under5_WDI")) {
  s <- d16 %>% filter(outcome == o) %>% group_by(distiller) %>%
    summarize(min_p = min(point), max_p = max(point), .groups = "drop")
  cat(sprintf("%-14s ", o))
  for (i in seq_len(nrow(s))) cat(sprintf("%s [%.2f, %.2f]  ", s$distiller[i], s$min_p[i], s$max_p[i]))
  cat("\n")
}

cat("\n--- LDA k=0 vs tabular-only (representation effect, all vocab sizes) ---\n")
tab <- read.csv(tab_in("data_tabular.csv")) %>% filter(series == "tabular") %>%
  select(outcome, tabular_observed = observed)
lda0 <- d %>% filter(distiller == "malletlda", stringency == 0) %>%
  select(size, outcome, point) %>% left_join(tab, by = "outcome") %>%
  mutate(diff_from_tabular = point - tabular_observed)
print(lda0 %>% pivot_wider(id_cols = size, names_from = outcome, values_from = diff_from_tabular),
      digits = 3)
