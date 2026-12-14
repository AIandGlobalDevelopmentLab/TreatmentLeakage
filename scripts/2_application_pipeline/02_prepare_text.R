# scripts/2_application_pipeline/02_prepare_text.R
# Merges the tabular panel with each text representation (one term-document CSV per
# representation; 423 in the article) and saves one modelling data set per representation.
# Each saved .rds holds list(clean.name, df.joint, list_text_variable_names).
#
# Inputs:
#   FILE_DF_ESTIMATION, FILE_TABULAR_NAMES   from 01_prepare_tabular.R
#   DIR_TEXT_MATRICES  sub-folders dspara_merged, inlp_merged, lda_merged and overlap_merged
#                      with the term-document CSVs (not shipped; see data/restricted/README.md)
# Outputs:
#   DIR_MODELING/<representation>.rds, one per CSV
#   worker log: DIR_LOGS/02_prepare_text.log
# This script has no random step, so it sets no seed.
#
# Run from the repository root: Rscript scripts/2_application_pipeline/02_prepare_text.R

source(file.path(Sys.getenv("TL_ROOT", unset = getwd()), "R", "paths.R"))

library(doParallel)  # also attaches foreach and parallel
# dplyr and stringr are used inside the parallel loop (see .packages); loading them here
# too stops the script early if one is missing.
library(dplyr)
library(stringr)

## In this script, we are going to merge the tabular data and text data
## Then, we are saving each data out, preparing it for the estimation.


# Read in tabular data and variable names ----
imf.vac2 <- readRDS(file = FILE_DF_ESTIMATION)
list_tabular_variable_names <- readRDS(file = FILE_TABULAR_NAMES)

# The modelling-data folder is not emptied. Each file is overwritten when this script
# saves a file of the same name; any other file already in the folder stays, and the
# later scripts read every file in it.
message(DIR_MODELING, " already holds ", length(list.files(DIR_MODELING)),
        " file(s); files with the same name are overwritten as this script saves them.")


# Load in the Text data ----
need_restricted(DIR_TEXT_MATRICES)

# list directories
directories <- list.dirs(DIR_TEXT_MATRICES, recursive = F)

# list all IMF Text experiment files in the directories
all.names <- list.files(directories, full.names = T)


# Merge each text representation with the tabular data, in parallel ----
# N_WORKERS is set in R/paths.R (environment variable TL_WORKERS). Worker output goes to
# the log file below; follow it with tail -f (or Get-Content -Wait in PowerShell).
cl <- makeCluster(N_WORKERS, type = "PSOCK",
                  outfile = file.path(DIR_LOGS, "02_prepare_text.log"))


registerDoParallel(cl) # register the cores


start_time <- Sys.time()
all_data <- foreach(i=1:length(all.names),
                    .errorhandling = "pass",
                    .verbose=T,
                    .packages = c("dplyr", "stringr")) %dopar% {

                                    X <- all.names[i]
                                    # record file name for storage
                                    split.names <- unlist(str_split(X, "/"))
                                    found.name <- tail(split.names, n =1)
                                    clean.name <- str_remove(found.name, ".csv")

                                    # import text data ####
                                    imf.text <- read.csv(X)

                                    # split the country year and arrangement number
                                    imf.list <- str_split(imf.text$IMF_years_docs, "\\|")
                                    imf.text$IMF_years <- as.numeric(unlist(lapply(imf.list, `[[`, 1)))
                                    imf.text <- relocate(imf.text, IMF_years, .after = IMF_country) # relocate position

                                    ## Define text covariates W   ####
                                    text_covariates0 <- names(select(imf.text, -IMF_country, -IMF_years, -IMF_arrangement, -IMF_T, -IMF_years_docs))

                                    # Define text identifiers
                                    text_id <- names(select(imf.text, IMF_country, IMF_years, IMF_arrangement, IMF_T, IMF_years_docs))
                                    text_treatment <- "IMF_T"

                                    # select only tabular variables
                                    imf.text_id <- imf.text %>%
                                      select(-all_of(text_covariates0))

                                    # rename text covarites so that they do not clash with other tabular variables
                                    df.imf.text_text_covariates <- imf.text[text_covariates0] %>%
                                      rename_with(~ paste0(.x, "_text"))

                                    # store covariate names
                                    text_covariates <- names(df.imf.text_text_covariates)


                                    # merge imf text and renamed text covariates
                                    imf.text1 <- cbind(imf.text_id, df.imf.text_text_covariates)


                                    # create text only data frame with keys to merge the data
                                    imf.text2 <- imf.text1[c(text_id, text_treatment, text_covariates)]


                                    ## Merge the tabular data with the text data ####
                                    df.joint <- imf.text2 %>%
                                      left_join(imf.vac2, by = c("IMF_country" = "iso3", "IMF_years" = "year") )


                                    # save text variable names
                                    list_text_variable_names <- lst(text_id ,  # use dplyr's lst() function to retain the names of the objects instead of list()
                                                                    text_treatment,
                                                                    text_covariates)

                                    df.and.names.ready <- lst(clean.name,df.joint, list_text_variable_names)

                                    # Save output, and run the causal estimation with IPW ####
                                    saveRDS(df.and.names.ready, file = file.path(DIR_MODELING, paste0(clean.name, ".rds")))

                                    return(df.and.names.ready)

                                  }
end_time <- Sys.time()
end_time - start_time

stopCluster(cl)
