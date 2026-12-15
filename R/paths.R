# R/paths.R
# One place for every path, the number of parallel workers and the random seed.
#
# Run every script with the repository root as the working directory, e.g.
#   Rscript scripts/1_simulation/01_tab_simulation.R
# or set the environment variable TL_ROOT to the repository root.
#
# Environment variables (all optional):
#   TL_ROOT             repository root (default: the working directory)
#   TL_DATA_RESTRICTED  folder holding the inputs that are not shipped
#                       (default: data/restricted; see its README.md)
#   TL_OUTPUT           folder for everything the scripts write (default: output/)
#   TL_WORKERS          number of parallel workers (default: all cores minus two)
#   TL_SEED             random seed (default: 42)

ROOT <- normalizePath(Sys.getenv("TL_ROOT", unset = getwd()), winslash = "/", mustWork = TRUE)
if (!file.exists(file.path(ROOT, "R", "paths.R")))
  stop("Cannot find R/paths.R under '", ROOT,
       "'. Run the script from the repository root, or set TL_ROOT to it.")

# ---- shipped inputs ---------------------------------------------------------
DIR_DATA_SIM      <- file.path(ROOT, "data", "simulation")    # simulation output data
DIR_DATA_APP      <- file.path(ROOT, "data", "application")   # all_stats.json
DIR_REF_TABLES    <- file.path(ROOT, "results", "reference-tables")
DIR_REF_ESTIMATES <- file.path(ROOT, "results", "reference-estimates")

# ---- inputs that are not shipped (see data/restricted/README.md) -------------
DIR_RESTRICTED    <- normalizePath(
  Sys.getenv("TL_DATA_RESTRICTED", unset = file.path(ROOT, "data", "restricted")),
  winslash = "/", mustWork = FALSE)
FILE_TABULAR_CSV  <- file.path(DIR_RESTRICTED, "IMF_vac_data.csv")
FILE_TABULAR_DTA  <- file.path(DIR_RESTRICTED, "IMFVAC_RD1_20161102.dta")
DIR_TEXT_MATRICES <- file.path(DIR_RESTRICTED, "IMFPolicyText")  # <distiller>_merged/*.csv

# ---- everything the scripts write (git-ignored) -------------------------------
DIR_OUT           <- normalizePath(
  Sys.getenv("TL_OUTPUT", unset = file.path(ROOT, "output")),
  winslash = "/", mustWork = FALSE)
DIR_TABLES        <- file.path(DIR_OUT, "tables")
DIR_FIGURES       <- file.path(DIR_OUT, "figures")
DIR_LOGS          <- file.path(DIR_OUT, "logs")
DIR_INTERMEDIATE  <- file.path(DIR_OUT, "intermediate")
FILE_DF_ESTIMATION <- file.path(DIR_INTERMEDIATE, "df.for.estimation.rds")
FILE_TABULAR_NAMES <- file.path(DIR_INTERMEDIATE, "list_tabular_variable_names.rds")
DIR_MODELING      <- file.path(DIR_INTERMEDIATE, "modeling-data")   # one .rds per specification
DIR_ESTIMATES     <- file.path(DIR_OUT, "estimates")
DIR_EST_TABULAR   <- file.path(DIR_ESTIMATES, "tabular")
DIR_EST_POINT     <- file.path(DIR_ESTIMATES, "point")
DIR_EST_BOOT      <- file.path(DIR_ESTIMATES, "bootstrap")

for (d in c(DIR_TABLES, DIR_FIGURES, DIR_LOGS, DIR_MODELING,
            DIR_EST_TABULAR, DIR_EST_POINT, DIR_EST_BOOT))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

# ---- helpers ------------------------------------------------------------------
# Where a script WRITES a table or a figure.
tab_out <- function(name) file.path(DIR_TABLES, name)
fig_out <- function(name) file.path(DIR_FIGURES, name)

# Where a script READS a table made by an earlier script: the regenerated copy in
# output/tables/ if it exists, otherwise the shipped copy in results/reference-tables/.
tab_in <- function(name) {
  regenerated <- file.path(DIR_TABLES, name)
  if (file.exists(regenerated)) return(regenerated)
  reference <- file.path(DIR_REF_TABLES, name)
  if (file.exists(reference)) return(reference)
  stop("Table '", name, "' is neither in ", DIR_TABLES, " nor in ", DIR_REF_TABLES, ".")
}

# Where a script READS stored estimates ("tabular", "point" or "bootstrap"): the
# regenerated folder under output/estimates/ if it holds files, otherwise the shipped
# folder under results/reference-estimates/.
est_in <- function(kind) {
  regenerated <- file.path(DIR_ESTIMATES, kind)
  if (length(list.files(regenerated)) > 0) return(regenerated)
  reference <- file.path(DIR_REF_ESTIMATES, kind)
  if (length(list.files(reference)) > 0) return(reference)
  stop("No '", kind, "' estimates in ", regenerated, " or ", reference, ".")
}

# Stop with a clear message when an input that is not shipped is missing: either a
# restricted input, or an intermediate file that the application pipeline writes.
need_restricted <- function(path) {
  if (!file.exists(path)) {
    if (startsWith(normalizePath(path, winslash = "/", mustWork = FALSE), DIR_OUT))
      stop("Missing intermediate file: ", path,
           "\nIt is written by the scripts in scripts/2_application_pipeline/ ",
           "(01_prepare_tabular.R, then 02_prepare_text.R), which need the inputs ",
           "described in data/restricted/README.md.")
    stop("Missing input that is not shipped with this package: ", path,
         "\nSee data/restricted/README.md for how to obtain it, or set TL_DATA_RESTRICTED.")
  }
  invisible(path)
}

# ---- parallel workers and seed --------------------------------------------------
N_WORKERS <- as.integer(Sys.getenv("TL_WORKERS", unset = max(1L, parallel::detectCores() - 2L)))
SEED      <- as.integer(Sys.getenv("TL_SEED", unset = 42L))
