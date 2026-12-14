# scripts/2_application_pipeline/01_prepare_tabular.R
# Builds the country-year panel for the application. It defines the five child-health
# outcomes, the tabular covariates and the IMF-programme indicator, and adds one- to
# four-year lags of all of them within each country.
#
# Inputs (not shipped; see data/restricted/README.md):
#   FILE_TABULAR_CSV  IMF_vac_data.csv         countries with IMF policy text
#   FILE_TABULAR_DTA  IMFVAC_RD1_20161102.dta  all countries, treated and untreated years
# Outputs:
#   FILE_DF_ESTIMATION  df.for.estimation.rds            panel with lags
#   FILE_TABULAR_NAMES  list_tabular_variable_names.rds  outcome and covariate name sets
#
# Run from the repository root: Rscript scripts/2_application_pipeline/01_prepare_tabular.R

source(file.path(Sys.getenv("TL_ROOT", unset = getwd()), "R", "paths.R"))

library(haven)  # read_dta()
library(dplyr)
library(tidyr)  # unnest()


# Load data ####
# The country-year panel builds on IMF-programme data compiled for earlier published work on IMF programmes and child health (the article's appendix lists the variable sources).

# This dataset includes only those countries treated with IMF policy text data. This is the vaccination-outcome source dataset.
need_restricted(FILE_TABULAR_CSV)
imf.vac <- read.csv(FILE_TABULAR_CSV)

# This dataset includes all countries, treated and untreated years.
need_restricted(FILE_TABULAR_DTA)
imf.vac1 <- read_dta(FILE_TABULAR_DTA)


# Define variables ####

## Define the outcomes, Y  ####
vaccine_outcomes0 <- names(select(imf.vac1, mcv:yfv)) # as defined in the source data frame

# NB, after conducting an exploratory data analysis, I conclude that we should omit the following outcomes
remove_outcomes <- c("hib3" , "pab", "hpb",  "yfv")

vaccine_outcomes <- vaccine_outcomes0[!vaccine_outcomes0 %in% remove_outcomes]

# yfv is the sum of vaccinations, defined in the source data as follows:
# g vac=1*(mcv+pol3+dtp3)/3
# g yvac=ln(1E-5 +vac/(100-vac))

mortality_outcomes <- c("mr_under5_WDI")

outcomes <- c(vaccine_outcomes, mortality_outcomes)

## Define tabular covariates X  ####
tabular_covariates <- names(select(imf.vac, gdppc:dpi_exelec))

## Define the IMF program indicator D####
imf_program <- "IMFnn"

# We want to assume sequential ignorability. So summarize the history of outcome Y, treatment D, and covariates Z ####
# Sequential ignorability  is that the potential outcomes Y_1t, Y_0t \perp D_t |V_t-1 where V_t-1 is the history.
# As we need the matrix format of the same length, so we need the same format for the history. The history used here is four yearly lags

# The dataset imf.vac captures only the countries with IMF text, and these data define the covariates.
# We are therefore going to search over the covariates in the original data to compute lags and sum.
match.results <- lapply(tabular_covariates, function(x){
  grep(x, names(imf.vac1))

})

# One covariate does not match by name: odapc is called oda_pc_WDI in the original data,
# so that name is added by hand below.

# Check quality of matches
names(imf.vac1)[unique(unlist(match.results))]
## ==> looks ok!

# create new variable list with updated names
tabular_covariates_original <- c(names(imf.vac1)[unique(unlist(match.results))], "oda_pc_WDI")

# Sort the panel once by country and year, so that the lagged columns computed below
# and the non-lagged columns are in the same row order when they are put side by side
# with bind_cols(). The checks stop the script if a country-year occurs twice or a
# country has a missing year, because lag() counts rows, not calendar years. A damaged
# copy of the panel file fails these checks (see data/restricted/README.md).
imf.vac1 <- imf.vac1 %>% arrange(cid, year)
stopifnot("each country-year must occur once" = !anyDuplicated(imf.vac1[c("cid", "year")]))
stopifnot("each country must have consecutive years" =
            all(tapply(imf.vac1$year, imf.vac1$cid, function(y) all(diff(y) == 1))))

lag.these.variables <- c(tabular_covariates_original, imf_program, outcomes)
lag.these.variables.string <- paste(lag.these.variables, collapse="$|") # end the line with $, otherwise you will match more stuff

# crate lagged variables only. Then put them together with the dataframe of interest
imf.vac2.lagged <- imf.vac1 %>%
  arrange(cid, year) %>%
  group_by(cid) %>%
  transmute(
    l1 = across(matches(lag.these.variables.string), lag, 1),
    l2 = across(matches(lag.these.variables.string), lag, 2),
    l3 = across(matches(lag.these.variables.string), lag, 3),
    l4 = across(matches(lag.these.variables.string), lag, 4)) %>%
  unnest(cols = c(l1, l2,l3, l4), names_sep = "_")



# collect the names of the lagged variables except for the cid variabl
lagged.variables <- names(imf.vac2.lagged)[-1]

# select the non-lagged variables
imf.vac.non.lagged <- imf.vac1[c("iso3", "year", tabular_covariates_original, imf_program, outcomes)]

# put the data frames together (both are in the row order of the sorted imf.vac1)
stopifnot("lagged rows must line up with the panel" =
            identical(as.numeric(imf.vac2.lagged$cid), as.numeric(imf.vac1$cid)))
imf.vac2 <- bind_cols(imf.vac.non.lagged, imf.vac2.lagged)



# capture lagged names in separate vectors
l1.lagged.variables <- lagged.variables[grep("l1_", lagged.variables)]
l2.lagged.variables <- lagged.variables[grep("l2_", lagged.variables)]
l3.lagged.variables <- lagged.variables[grep("l3_", lagged.variables)]
l4.lagged.variables <- lagged.variables[grep("l4_", lagged.variables)]

list.of.laggs <- list(tabular_covariates_original, l1.lagged.variables, l2.lagged.variables, l3.lagged.variables, l4.lagged.variables)


# These are variables with high missingness. Therefore, do not use them for now.
remove_tabular_data <- c("reserves_WDI", "fdi_gdp_WDI")
remove_tabular_data_string <- paste(remove_tabular_data, collapse="|")


lagged.variables1 <- lagged.variables[!grepl(remove_tabular_data_string, lagged.variables)]
tabular_covariates_original1 <- tabular_covariates_original[!grepl(remove_tabular_data_string, tabular_covariates_original)]

l1.lagged.variables1 <- lagged.variables1[grep("l1_", lagged.variables1)]
l2.lagged.variables1 <- lagged.variables1[grep("l2_", lagged.variables1)]
l3.lagged.variables1 <- lagged.variables1[grep("l3_", lagged.variables1)]
l4.lagged.variables1 <- lagged.variables1[grep("l4_", lagged.variables1)]

list.of.laggs <- list(tabular_covariates_original1, l1.lagged.variables1, l2.lagged.variables1, l3.lagged.variables1, l4.lagged.variables1)

# check complete cases for each set of variables
nr.cases1 <- vector(length =  length(list.of.laggs))
for(i in 1:length(list.of.laggs)){

  df.test <- imf.vac2[complete.cases(imf.vac2[list.of.laggs[[i]]]),]
  nr.cases1[i] <- NROW(df.test)
}
nr.cases1

list_tabular_variable_names <- lst(outcomes, # use dplyr's lst() function to retain the names of the objects instead of list()
                            tabular_covariates_original1,
                            l1.lagged.variables1,
                            l2.lagged.variables1,
                            l3.lagged.variables1,
                            l4.lagged.variables1 )

# name the objects in the list

# rename "cid". There is a  problem with the variable “cid”.
# This variable exist in he tabular data, denoting “country id” but it also exist in the text  data as a text variable.
# The solution is the rename it in the tabular data in to “CountryId”.
imf.vac3 <- imf.vac2 %>%
  dplyr::rename(CountryID = cid)

# Save output, and run the causal estimation with IPW ####
saveRDS(imf.vac3, file = FILE_DF_ESTIMATION)
saveRDS(list_tabular_variable_names, file = FILE_TABULAR_NAMES)
