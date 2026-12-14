# run_tier_B.R
# Reruns the application from the inputs that are not shipped (see
# data/restricted/README.md): the pipeline up to the point estimates, a check that the
# stored point estimates follow from the inputs, then the diagnostics that refit
# models, then every Tier A script on the regenerated files.
#
#   Rscript run_tier_B.R                 from the repository root
#   Rscript run_tier_B.R --bootstrap     also run the country-block bootstrap of the
#                                        423 text specifications (several days on a
#                                        40-core machine)
#
# Environment variables (see R/paths.R): TL_DATA_RESTRICTED, TL_OUTPUT, TL_WORKERS, TL_SEED.
#
# Without --bootstrap, the bootstrap folder of the output stays empty and the figure
# scripts take the shipped bootstrap draws from results/reference-estimates/bootstrap.

source(file.path(Sys.getenv("TL_ROOT", unset = getwd()), "R", "paths.R"))
with_bootstrap <- "--bootstrap" %in% commandArgs(trailingOnly = TRUE)

pipeline <- c(
  "scripts/2_application_pipeline/01_prepare_tabular.R",
  "scripts/2_application_pipeline/02_prepare_text.R",
  "scripts/2_application_pipeline/03_ipw_tabular_only.R",
  "scripts/2_application_pipeline/04_ipw_legacy_text_benchmark.R",
  "scripts/2_application_pipeline/05_ipw_text_point_estimates.R",
  if (with_bootstrap) "scripts/2_application_pipeline/06_ipw_text_bootstrap.R",
  "scripts/2_application_pipeline/07_verify_stored_point_estimates.R"
)
diagnostics <- c(
  "scripts/4_diagnostics/02_term_forensics.R",
  "scripts/4_diagnostics/03_top_terms.R",
  "scripts/4_diagnostics/04_term_deletion.R",
  "scripts/4_diagnostics/05_residual_content.R",
  "scripts/4_diagnostics/06_injection.R",
  "scripts/4_diagnostics/07_placebo_injection.R",
  "scripts/4_diagnostics/07b_placebo_diagnose.R",
  "scripts/4_diagnostics/08_overlap_trimming_balance.R",
  "scripts/4_diagnostics/09_crossfit_estimates.R"
)

rscript <- file.path(R.home("bin"), "Rscript")
Sys.setenv(TL_ROOT = ROOT, TL_OUTPUT = DIR_OUT)
run <- function(s) {
  message("\n==== ", s, " ====")
  t0 <- Sys.time()
  status <- system2(rscript, shQuote(file.path(ROOT, s)))
  if (status != 0) stop("Script failed: ", s)
  message(sprintf("     finished in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
for (s in c(pipeline, diagnostics, "run_tier_A.R")) run(s)
message("\nTier B finished. Compare with the shipped tables: Rscript R/compare_with_reference.R 1e-6")
