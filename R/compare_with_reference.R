# R/compare_with_reference.R
# Compares every table in the output folder with its counterpart in
# results/reference-tables and prints one line per table: identical, equal within a
# tolerance, different, or not regenerated. Tables in the output folder that have no
# reference are listed as well. The exit status is 1 if any table differs.
#
#   Rscript R/compare_with_reference.R [tolerance]      default tolerance 1e-8

source(file.path(Sys.getenv("TL_ROOT", unset = getwd()), "R", "paths.R"))

tol <- as.numeric(c(commandArgs(trailingOnly = TRUE), "1e-8")[1])
ref_files <- sort(list.files(DIR_REF_TABLES, pattern = "\\.csv$"))
verdict <- character(0)

for (f in ref_files) {
  new_file <- file.path(DIR_TABLES, f)
  if (!file.exists(new_file)) { verdict[f] <- "not regenerated"; next }
  ref <- read.csv(file.path(DIR_REF_TABLES, f), check.names = FALSE, stringsAsFactors = FALSE)
  new <- read.csv(new_file, check.names = FALSE, stringsAsFactors = FALSE)
  if (identical(ref, new)) { verdict[f] <- "identical"; next }
  if (!identical(dim(ref), dim(new)) || !identical(names(ref), names(new))) {
    verdict[f] <- "DIFFERENT (shape or column names)"; next
  }
  num <- vapply(ref, is.numeric, logical(1)) & vapply(new, is.numeric, logical(1))
  same_text <- identical(ref[!num], new[!num])
  max_diff <- 0
  if (any(num)) {
    d <- abs(as.matrix(ref[num]) - as.matrix(new[num]))
    same_na <- identical(is.na(as.matrix(ref[num])), is.na(as.matrix(new[num])))
    max_diff <- if (all(is.na(d))) 0 else max(d, na.rm = TRUE)
    if (!same_na) same_text <- FALSE
  }
  verdict[f] <- if (same_text && max_diff <= tol) {
    sprintf("equal within tolerance (largest difference %.2g)", max_diff)
  } else {
    sprintf("DIFFERENT (largest numeric difference %.4g%s)", max_diff,
            if (same_text) "" else "; text or missing-value pattern differs")
  }
}

width <- max(nchar(names(verdict)))
for (f in names(verdict)) cat(sprintf("%-*s  %s\n", width, f, verdict[f]))
cat(sprintf("\n%d identical, %d within tolerance, %d different, %d not regenerated (of %d reference tables)\n",
            sum(verdict == "identical"), sum(grepl("^equal", verdict)),
            sum(grepl("^DIFFERENT", verdict)), sum(verdict == "not regenerated"), length(verdict)))

no_reference <- setdiff(list.files(DIR_TABLES, pattern = "\\.csv$"), ref_files)
if (length(no_reference) > 0)
  cat("Output tables without a reference (not compared): ", paste(no_reference, collapse = ", "), "\n", sep = "")
if (any(verdict == "not regenerated"))
  cat("Tables that are not regenerated need Tier B (run_tier_B.R).\n")
if (any(grepl("^DIFFERENT", verdict))) quit(status = 1)
