# run_tier_A.R
# Runs every script that needs only the files shipped with this package (about two
# minutes). It rebuilds the simulation table, the application tables and all figures
# that can be drawn from the shipped estimates, and writes them to output/ (or to the
# folder named in the environment variable TL_OUTPUT).
#
#   Rscript run_tier_A.R            from the repository root
#
# Afterwards, compare output/tables with results/reference-tables:
#   Rscript R/compare_with_reference.R

source(file.path(Sys.getenv("TL_ROOT", unset = getwd()), "R", "paths.R"))

tier_A <- c(
  "scripts/1_simulation/01_tab_simulation.R",
  "scripts/1_simulation/02_fig_sim_biasvar.R",
  "scripts/1_simulation/03_fig_sim_biasvar_article.R",
  "scripts/3_application_figures/01_extract_estimates.R",
  "scripts/3_application_figures/02_figures.R",
  "scripts/3_application_figures/03_checks.R",
  "scripts/3_application_figures/04_fig_panel_estimates_ranges.R",
  "scripts/4_diagnostics/01_leakdetect_decay.R",
  "scripts/4_diagnostics/04b_term_deletion_figure.R",
  "scripts/4_diagnostics/06b_injection_figure.R",
  "scripts/4_diagnostics/07c_placebo_figure.R",
  "scripts/4_diagnostics/09b_crossfit_combine.R",
  "scripts/5_appendix/identification_counterexample.R"
)

rscript <- file.path(R.home("bin"), "Rscript")
Sys.setenv(TL_ROOT = ROOT, TL_OUTPUT = DIR_OUT)
for (s in tier_A) {
  message("\n==== ", s, " ====")
  t0 <- Sys.time()
  status <- system2(rscript, shQuote(file.path(ROOT, s)))
  if (status != 0) stop("Script failed: ", s)
  message(sprintf("     finished in %.0f s", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
message("\nTier A finished. Tables: ", DIR_TABLES, "\n               Figures: ", DIR_FIGURES)
