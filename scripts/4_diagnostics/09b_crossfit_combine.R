# scripts/4_diagnostics/09b_crossfit_combine.R
# Binds the per-outcome tables written by 09_crossfit_estimates.R into the final
# tab_crossfit.csv (fixed outcome order).
#
# Inputs : tab_crossfit_<outcome>.csv for mcv, pol3, dtp3, bcg, mr_under5_WDI
#          (read from output/tables/ if regenerated, otherwise from
#          results/reference-tables/)
# Output : output/tables/tab_crossfit.csv
# Run tier: Tier A: runs from the shipped files.

source(file.path(Sys.getenv("TL_ROOT", unset = getwd()), "R", "paths.R"))

outcomes <- c("mcv", "pol3", "dtp3", "bcg", "mr_under5_WDI")
parts <- lapply(outcomes, function(oc) {
  f <- tab_in(paste0("tab_crossfit_", oc, ".csv"))
  stopifnot(file.exists(f))
  read.csv(f)
})
tab <- do.call(rbind, parts)
stopifnot(nrow(tab) == 15)
write.csv(tab, tab_out("tab_crossfit.csv"), row.names = FALSE)
cat("wrote tab_crossfit.csv -", nrow(tab), "rows\n")
print(tab[, c("outcome", "spec", "ate_insample", "ate_oof", "acc_insample", "acc_oof",
              "ate_unadjusted", "pipeline_anchor_insample")], digits = 4)
