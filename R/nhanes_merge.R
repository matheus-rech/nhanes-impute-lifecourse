#' Convert the nhanes inputs to a single data frame
#'
#' Inputs are retrieved from the CDC website and saved in their own target,
#' called `data_nhanes_init`. We don't want to make that target over and
#' over again, because it takes a long time to download all those files
#' from the CDC website. So we do all the data merging and organizing in
#' other targets.
#'
#' First we stack each data type by cycle (e.g., stack demographics data).
#' To facilitate this, we rename variables and standardize across cycles.
#'
#'
#' @param data_nhanes_init see _targets.R
#'
#' @return a single dataframe of nhanes data
#'
#' @author Byron Jaeger
#'
#' @details
#' to debug, run tar_load(data_nhanes_init)
#'
#'
nhanes_merge <- function(...) {


  list(...) %>%
    map(
      ~ mutate(.x,
               # convert factors to character values
               # (easier to recode character values)
               across(where(is.factor), as.character),
               # make all the character values lower case so that I
               # don't need to remember where the capitals are
               across(where(is.character), str_to_lower))
    ) %>%
    reduce(.f = left_join)

}
