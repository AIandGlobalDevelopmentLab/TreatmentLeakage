# scripts/2_application_pipeline/07_verify_stored_point_estimates.R
# Penalty-path consistency check of the stored point estimates
# (results/reference-estimates/point and .../tabular).
#
# Why a separate check is needed. The published estimates were computed without a
# random seed. The propensity model is a ridge-logistic regression whose penalty is
# chosen by five-fold cross-validation, and the random split into folds decides which
# penalty wins. A new run can therefore pick another penalty and return another
# estimate. The path of candidate penalties, however, does not depend on the folds:
# glmnet computes the same 100 penalties from the data every time. So for every
# specification and outcome this script fits the path once, computes the Hajek
# estimate at each penalty, and reports how close the stored estimate is to the
# nearest of these values. A distance of zero (up to rounding) means the stored
# estimate equals the estimate at one of the penalties cross-validation can choose.
# The check shows that the stored numbers follow from the inputs and the code. It
# does not show which penalty the original, unseeded cross-validation selected:
# the nearest penalty is found by looking at the stored estimate.
#
# The script stops with an error if a specification or a stored file is missing, if
# an estimate is not finite, or if a distance exceeds the tolerance of 1e-8.
#
# Inputs:  DIR_MODELING and FILE_TABULAR_NAMES (from 01_prepare_tabular.R and
#          02_prepare_text.R); the stored estimates in results/reference-estimates/
# Outputs: output/tables/verify_point_estimates_on_penalty_path.csv, one row per
#          specification and outcome: stored estimate, nearest value on the path,
#          their distance, and the smallest and largest estimate along the path
#          worker log: DIR_LOGS/07_verify_stored_point_estimates.log
# No random step, so no seed.
#
# Run from the repository root:
#   Rscript scripts/2_application_pipeline/07_verify_stored_point_estimates.R

source(file.path(Sys.getenv("TL_ROOT", unset = getwd()), "R", "paths.R"))

library(glmnet)
library(doParallel)  # also attaches foreach and parallel

need_restricted(FILE_TABULAR_NAMES)
modeling.data.files <- list.files(DIR_MODELING, full.names = TRUE)
if (length(modeling.data.files) == 0) need_restricted(file.path(DIR_MODELING, "overlap_16384_10.rds"))

TOLERANCE <- 1e-8

stored_point_dir   <- file.path(DIR_REF_ESTIMATES, "point")
stored_tabular_dir <- file.path(DIR_REF_ESTIMATES, "tabular")

# Hajek estimate: weighted mean of the treated minus weighted mean of the controls,
# with weights 1/p and 1/(1-p) normalised within each arm (as in 03 to 06).
hajek <- function(p, W, Y) {
  w1 <- 1 / p[W == 1]
  w0 <- 1 / (1 - p[W == 0])
  sum(w1 / sum(w1) * Y[W == 1]) - sum(w0 / sum(w0) * Y[W == 0])
}

# Estimates at every penalty of the ridge path, for one outcome and one set of columns
path_estimates <- function(df, outcome, treatment, columns) {
  d <- df[complete.cases(df[c(outcome, treatment, columns)]), ]
  X <- as.matrix(d[columns]); Y <- d[[outcome]]; W <- d[[treatment]]
  fit <- glmnet(x = X, y = W, family = "binomial", alpha = 0)
  list(n = nrow(d), est = apply(predict(fit, newx = X, type = "response"), 2, hajek, W = W, Y = Y))
}

one_row <- function(spec, outcome, stored, pe) {
  j <- which.min(abs(pe$est - stored))
  data.frame(specification = spec, outcome = outcome, n = pe$n, stored = stored,
             nearest_on_path = unname(pe$est[j]), distance = abs(unname(pe$est[j]) - stored),
             penalty_index = j, n_penalties = length(pe$est),
             path_min = min(pe$est), path_max = max(pe$est))
}

# lagged tabular covariates without the lagged outcomes, as in 03 to 06
lag_columns <- function(variable_names) {
  unlist(lapply(variable_names[3:5], function(X) X[-grep("pol3|mcv|dtp3|bcg|mr_under5_WDI", X)]))
}

# Tabular-only estimates (03_ipw_tabular_only.R) ----
variable_names <- readRDS(FILE_TABULAR_NAMES)
first <- readRDS(modeling.data.files[1])
tabular <- do.call(rbind, lapply(variable_names$outcomes, function(o) {
  stored <- readRDS(file.path(stored_tabular_dir, paste0("effects.", o, ".rds")))$observed_effect
  one_row("tabular_only", o, stored,
          path_estimates(first$df.joint, o, first$list_text_variable_names$text_treatment,
                         lag_columns(variable_names)))
}))

# Text specifications (05_ipw_text_point_estimates.R) ----
cl <- makeCluster(N_WORKERS, type = "PSOCK",
                  outfile = file.path(DIR_LOGS, "07_verify_stored_point_estimates.log"))
registerDoParallel(cl)
text <- foreach(f = modeling.data.files, .combine = rbind, .packages = "glmnet") %dopar% {
  m <- readRDS(f)
  tv <- m$list_text_variable_names
  stored_file <- file.path(stored_point_dir, paste0("effects.", m$clean.name, ".rds"))
  if (!file.exists(stored_file)) stop("No stored estimate for specification ", m$clean.name)
  stored <- readRDS(stored_file)
  do.call(rbind, lapply(variable_names$outcomes, function(o) {
    one_row(m$clean.name, o, as.numeric(stored[[o]]),
            path_estimates(m$df.joint, o, tv$text_treatment,
                           c(lag_columns(variable_names), tv$text_covariates)))
  }))
}
stopCluster(cl)

result <- rbind(tabular, text)
write.csv(result, tab_out("verify_point_estimates_on_penalty_path.csv"), row.names = FALSE)

cat(sprintf("\n%d stored estimates checked (%d specifications).\n",
            nrow(result), length(unique(result$specification))))
cat(sprintf("On the penalty path (distance at most %g): %d of %d\n",
            TOLERANCE, sum(result$distance <= TOLERANCE, na.rm = TRUE), nrow(result)))
cat(sprintf("Largest distance: %.3g\n", max(result$distance)))
cat("Median distance between the smallest and the largest estimate along the path, by outcome:\n")
print(round(tapply(result$path_max - result$path_min, result$outcome, median), 2))

# Completeness and tolerance: fail loudly instead of reporting a partial check.
stored_specs   <- sub("^effects\\.(.*)\\.rds$", "\\1", list.files(stored_point_dir, pattern = "\\.rds$"))
checked_specs  <- setdiff(unique(result$specification), "tabular_only")
n_outcomes     <- length(variable_names$outcomes)
problems <- c(
  if (length(setdiff(stored_specs, checked_specs)) > 0)
    sprintf("%d stored specifications have no modelling file", length(setdiff(stored_specs, checked_specs))),
  if (anyDuplicated(result[c("specification", "outcome")]) > 0) "duplicated rows",
  if (nrow(result) != (length(stored_specs) + 1) * n_outcomes)
    sprintf("%d rows, expected %d", nrow(result), (length(stored_specs) + 1) * n_outcomes),
  if (any(!is.finite(result$stored) | !is.finite(result$distance))) "non-finite estimates",
  if (any(result$distance > TOLERANCE, na.rm = TRUE))
    sprintf("%d estimates further than %g from the path", sum(result$distance > TOLERANCE, na.rm = TRUE), TOLERANCE)
)
if (length(problems) > 0) stop("Consistency check FAILED: ", paste(problems, collapse = "; "))
cat("Consistency check passed.\n")
