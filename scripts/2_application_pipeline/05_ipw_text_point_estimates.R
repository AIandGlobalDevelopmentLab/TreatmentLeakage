# scripts/2_application_pipeline/05_ipw_text_point_estimates.R
# Point estimates over all text representations. For every file in DIR_MODELING (one per
# text representation; 423 in the article) and each of the five outcomes, it estimates the
# effect of IMF labor conditionality by Hajek IPW on the full sample. The propensity is a
# ridge-logistic regression on one- to three-year lags of the tabular covariates plus that
# representation's text covariates. Representations run in parallel; each worker saves
# its own file.
#
# Inputs:  every file in DIR_MODELING (from 02_prepare_text.R) and FILE_TABULAR_NAMES
#          (from 01_prepare_tabular.R)
# Outputs: DIR_EST_POINT/effects.<representation>.rds, a one-row data frame with one
#          column per outcome
#          worker log: DIR_LOGS/05_ipw_text_point_estimates.log
#
# Run from the repository root: Rscript scripts/2_application_pipeline/05_ipw_text_point_estimates.R

source(file.path(Sys.getenv("TL_ROOT", unset = getwd()), "R", "paths.R"))

library(doParallel)  # also attaches foreach and parallel
library(doRNG)
# dplyr, plyr and glmnet are used inside the parallel loop (see .packages); loading them
# here too stops the script early if one is missing. plyr must come after dplyr: see the
# note at "Scaling" inside the loop.
library(dplyr)
library(plyr)
library(glmnet)


# The point-estimate folder is not emptied. Each file is overwritten when this script saves
# a file of the same name; any other file already in the folder stays.
message(DIR_EST_POINT, " already holds ", length(list.files(DIR_EST_POINT)),
        " file(s); files with the same name are overwritten as this script saves them.")


# Experimental settings ----
# Run a Lasso or random forest for a propensity model?
# False equals a random forest
LASSO <- T

# Crossvalidation setup
Folds <- 5
Alpha <- 0 # alpha = 1 is the lasso penalty and alpha = 0 is the ridge
With.Parallel <- T


# N_WORKERS is set in R/paths.R (environment variable TL_WORKERS). Worker output goes to
# the log file below; follow it with tail -f (or Get-Content -Wait in PowerShell).
cl <- makeCluster(N_WORKERS, type = "PSOCK",
                  outfile = file.path(DIR_LOGS, "05_ipw_text_point_estimates.log"))


registerDoParallel(cl) # register the cores

# The seed makes NEW runs reproducible; the published estimates were produced without a seed.
# The only random step is the cross-validation fold assignment inside the parallel loop.
registerDoRNG(SEED)  # gives the %dopar% loop below reproducible random streams (also calls set.seed(SEED))



# load data ####
## load data
modeling.data.files <- list.files(DIR_MODELING, full.names = T)

## load variable name sets
variable_names <- readRDS(FILE_TABULAR_NAMES)

# Define the datafram that will hold the results
df.bootsrap.outcomes <- data.frame(matrix(nrow = 1, ncol=5))
names(df.bootsrap.outcomes) <- variable_names$outcomes




all_mods <- foreach(d=1:length(modeling.data.files),
                    .errorhandling = "pass",
                    .verbose=T,
                    .packages = c("glmnet", "dplyr", "plyr")) %dopar% {  # keep plyr after dplyr: see "Scaling"



                                    #### import and prpepare data ####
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

                                    # NB: plyr is attached after dplyr on the workers (.packages above, as in the
                                    # original script), so `mutate` below is plyr::mutate, which silently drops
                                    # unnamed arguments: this step returns the covariates UNSCALED. That is how the
                                    # published estimates were computed. cv.glmnet standardizes the covariates
                                    # internally (standardize = TRUE), so the ridge propensities do not depend on
                                    # this step (up to floating-point rounding).
                                    df.tabular.scaled <- df01[covariates] %>%
                                      mutate(across(.fns = scale))

                                    # collect non-tabular data. NB "df1[,!covariates]" or  "df1[,-covariates]" does not work!
                                    # So we have to use a slightly complicated expresion
                                    df.non.tabular <- df01[ , -which(names(df01) %in% covariates)]

                                    # put them together again
                                    df <- cbind(df.tabular.scaled, # tabular scaled
                                                df.non.tabular # outcome, treatment, identifiers, and text data
                                    )


                                    df1 <- df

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


                                    saveRDS(df.bootsrap.outcomes, file = file.path(DIR_EST_POINT, paste0("effects.", df0.list$clean.name, ".rds")))
                                    print(paste0("Done with ", df0.list$clean.name))


                                    return(df.bootsrap.outcomes)

                                  }


stopCluster(cl)
