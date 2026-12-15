# scripts/2_application_pipeline/06_ipw_text_bootstrap.R
# Country-block bootstrap over all text representations. For every file in DIR_MODELING
# (one per text representation; 423 in the article), it draws 1014 country-block bootstrap
# samples and, in each, re-estimates the five outcome effects with the estimator of
# 05_ipw_text_point_estimates.R (Hajek IPW, ridge-logistic propensity on tabular lags plus
# that representation's text covariates). Representations run one after the other; the
# bootstrap draws of each run in parallel.
#
# Inputs:  every file in DIR_MODELING (from 02_prepare_text.R) and FILE_TABULAR_NAMES
#          (from 01_prepare_tabular.R)
# Outputs: DIR_EST_BOOT/effects.<representation>.rds, a list of 1014 one-row data frames
#          (one column per outcome)
#          worker log: DIR_LOGS/06_ipw_text_bootstrap.log
#
# Run from the repository root: Rscript scripts/2_application_pipeline/06_ipw_text_bootstrap.R [regex]
#   e.g. Rscript scripts/2_application_pipeline/06_ipw_text_bootstrap.R "^overlap_16384"

source(file.path(Sys.getenv("TL_ROOT", unset = getwd()), "R", "paths.R"))

library(dplyr)
library(plyr)        # attached AFTER dplyr on purpose; see the note at "Scaling" below
library(glmnet)
library(doParallel)  # also attaches foreach and parallel
library(doRNG)

# Experimental settings ----
# Run a Lasso or random forest for a propensity model?
# False equals a random forest
LASSO <- T

# Crossvalidation setup
Folds <- 5
Alpha <- 0 # alpha = 1 is the lasso penalty and alpha = 0 is the ridge
With.Parallel <- T


# Number of block-bootstrap draws per representation: 1014 (78 workers x 13 in the published run)
bootstrap_samples <- rep(NA, 1014)


# N_WORKERS is set in R/paths.R (environment variable TL_WORKERS). Worker output goes to
# the log file below; follow it with tail -f (or Get-Content -Wait in PowerShell).
cl <- makeCluster(N_WORKERS, type = "PSOCK",
                  outfile = file.path(DIR_LOGS, "06_ipw_text_bootstrap.log"))


registerDoParallel(cl) # register the cores

# The seed makes NEW runs reproducible; the published estimates were produced without a seed.
set.seed(SEED)       # main session
registerDoRNG(SEED)  # gives every %dopar% loop below reproducible random streams



# load data ####
# Optional argument: a regular expression. Only representations whose file name matches
# it are bootstrapped (default: all), so the work can be split over several processes.
# Representations whose output file already exists are skipped, so an interrupted run
# can be resumed; start a new run in an empty output folder.
all.modeling.data.files <- list.files(DIR_MODELING, full.names = T)
args <- commandArgs(trailingOnly = TRUE)
modeling.data.files <- if (length(args) > 0) {
  all.modeling.data.files[grepl(args[1], basename(all.modeling.data.files))]
} else all.modeling.data.files
if (length(modeling.data.files) == 0) stop("No modelling file in ", DIR_MODELING, " matches the argument.")

## load variable name sets
variable_names <- readRDS(FILE_TABULAR_NAMES)

# Define the datafram that will hold the results
df.bootsrap.outcomes <- data.frame(matrix(nrow = 1, ncol=5))
names(df.bootsrap.outcomes) <- variable_names$outcomes


for (d in 1:length(modeling.data.files)) {


  out.file <- file.path(DIR_EST_BOOT, paste0("effects.", sub("\\.rds$", "", basename(modeling.data.files[d])), ".rds"))
  if (file.exists(out.file)) { message("Already done, skipped: ", basename(out.file)); next }

  # One seed per representation (SEED plus its position among all files), so its draws
  # do not depend on which other representations run in the same process.
  registerDoRNG(SEED + match(modeling.data.files[d], all.modeling.data.files))

  df0.list <- readRDS(modeling.data.files[d])

  ## load variable name sets
  variable_names <- readRDS(FILE_TABULAR_NAMES)


  # Remove lagged outcomes
  result_list <- lapply(variable_names[3:6], function(X) {

    X[-grep("pol3|mcv|dtp3|bcg|mr_under5_WDI", X)]


  })

  # result_list will contain the output for each element of the original list
  variable_names <- c(variable_names[1:2], result_list)


  # create dataframe
  df01 <- df0.list$df.joint
  text_variable_names <- df0.list$list_text_variable_names

  # Standardize covariates, not normalizing as "that implies that we are making it Gaussian."
  # Dont standardize the outcome
  covariates <- unlist(variable_names[-1])

  ## Scaling
  # check if numeric
  numeric <- sapply(df01[covariates], is.numeric)

  # NB: plyr is attached after dplyr (as in the master script of the original pipeline),
  # so `mutate` below is plyr::mutate, which silently drops unnamed arguments: this step
  # returns the covariates UNSCALED. That is how the published estimates were computed.
  # cv.glmnet standardizes the covariates internally (standardize = TRUE), so the ridge
  # propensities do not depend on this step (up to floating-point rounding).
  df.tabular.scaled <- df01[covariates] %>%
    mutate(across(.fns = scale))

  # collect non-tabular data. NB "df1[,!covariates]" or  "df1[,-covariates]" does not work!
  # So we have to use a slightly complicated expresion
  df.non.tabular <- df01[ , -which(names(df01) %in% covariates)]

  # put them together again
  df <- cbind(df.tabular.scaled, # tabular scaled
              df.non.tabular # outcome, treatment, identifiers, and text data
  )


  start_time <- Sys.time()
  all_mods <- foreach(i=1:length(bootstrap_samples),
                      .errorhandling = "pass",
                      .verbose=T,
                      .packages = c("glmnet", "dplyr")) %dopar% {


                                      # block sampling
                                      countries <- unique(df[text_variable_names$text_id]$IMF_country)

                                      sampled.countries <- sample(countries, size = length(countries),  replace = T)


                                      # select sampled
                                      # keep each country as often as it was drawn (resampling with replacement);
                                        # before December 2026 each drawn country was kept once, about 63% of countries per draw
                                        rows.sampled <- unlist(lapply(sampled.countries, function(cc) which(df$IMF_country == cc)))
                                        df.sampled <- df[rows.sampled, ]

                                      df1 <- df.sampled

                                      for (OUTCOME in 1:length(variable_names$outcomes)) {

                                        # use complete cases only
                                        df2 <- df1[complete.cases(df1[c(variable_names$outcomes[OUTCOME],
                                                                        text_variable_names$text_treatment,
                                                                        variable_names$l1.lagged.variables1,
                                                                        variable_names$l2.lagged.variables1,
                                                                        variable_names$l3.lagged.variables1,
                                                                        text_variable_names$text_covariates)]),]

                                        X <- df2 %>%
                                          select(variable_names$l1.lagged.variables1,
                                                 variable_names$l2.lagged.variables1,
                                                 variable_names$l3.lagged.variables1,
                                                 text_variable_names$text_covariates)

                                        Y <- df2[,variable_names$outcomes[OUTCOME]]
                                        W <- df2[,text_variable_names$text_treatment]


                                        # First, estimate propensity
                                        if(LASSO) {

                                          # Penalized logistic propensity model (ridge, as Alpha = 0);
                                          # the penalty is chosen by Folds-fold cross-validation

                                          dat <- as.matrix(X)
                                          # Mostly-zero matrices (the large vocabularies) go to glmnet in sparse
                                          # form: the same fit (propensities agreed to 2e-15 in our checks) and up
                                          # to nine times faster. Dense matrices stay dense, which is faster for them.
                                          if (mean(dat != 0) < 0.25) dat <- Matrix::Matrix(dat, sparse = TRUE)

                                          cvfit <- cv.glmnet(y =W , x = dat, family = "binomial",
                                                             nfolds= Folds,
                                                             parallel= With.Parallel,
                                                             alpha = Alpha, # alpha = 1 is the lasso penalty and alpha = 0 is the ridge
                                                             type.measure = "class")

                                          propensity <- predict(cvfit, newx = dat, s = "lambda.min", type = "response")

                                        } else {


                                          # Run random forest for propensity (faster)
                                          # Not used in the published analysis (LASSO <- T); needs the grf package.
                                          start_time <- Sys.time()
                                          propensity.forest = regression_forest(X=X, Y=W)
                                          forest.predictions <- predict(propensity.forest)
                                          propensity = forest.predictions$predictions
                                          end_time <- Sys.time()
                                          end_time - start_time


                                        }


                                        # estimate
                                        Wobs <- W
                                        Wprob_pred <- propensity
                                        Yobs <- Y


                                        # hajek normalized weights
                                        # (the first four lines are superseded: the two one-line definitions
                                        # after them recompute Wts1 and Wts0, and those are the weights used)
                                        Wts1 <- 1 / Wprob_pred[Wobs==1]
                                        Wts1 <- Wts1 / sum( Wts1 )

                                        Wts0 <- 1 / Wprob_pred[Wobs==0]
                                        Wts0 <- Wts1 / sum( Wts0 )

                                        # (or, do it in one line!)
                                        Wts1  <- (Wts1 <- 1 / Wprob_pred[Wobs==1]) / sum(Wts1)
                                        Wts0  <- (Wts0 <- 1 / (1-Wprob_pred[Wobs==0])) / sum(Wts0)

                                        tauHat_hajekWt <- (EY1_hat <- sum( Wts1 * Yobs[Wobs == 1] )) -
                                          (EY0_hat <- sum( Wts0 * Yobs[Wobs == 0] ))


                                        df.bootsrap.outcomes[, OUTCOME] <- tauHat_hajekWt

                                      }


                                   return(df.bootsrap.outcomes)



                                    }

  end_time <- Sys.time()
  end_time - start_time

  # save
  stopifnot(identical(out.file, file.path(DIR_EST_BOOT, paste0("effects.", df0.list$clean.name, ".rds"))))
  saveRDS(all_mods, file = out.file)

  print(paste0("Done with ", df0.list$clean.name))

}

stopCluster(cl)
