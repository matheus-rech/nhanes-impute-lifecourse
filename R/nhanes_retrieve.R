#' Retrieve NHANES tables from CDC website
#'
#' Uses the nhanesA package to engage with web scraping and apply formats
#'
#' @param cycles which cycles to retrieve data for. Valid options are :
#'
#' - "1999"
#' - "2001"
#' - "2003"
#' - "2005"
#' - "2007"
#' - "2009"
#' - "2011"
#' - "2013"
#' - "2015"
#' - "2017"
#' - "2021"
#'
#' @param include_labels TRUE/FALSE. see ?nhanesA::nhanes
#'
#' @param cleanse_numeric TRUE/FALSE. see ?nhanesA::nhanes
#'
#' @return a list of lists, comprising all requested cycles and relevant
#'   variables for this analysis.
#'
#' @author Byron Jaeger
#'
#' @details
#'
#' do not set cleanse_numeric to TRUE - it seems to mistakenly convert some
#' weight values to missing.
#'
#' TODO: open an issue on nhanesA github. use 2013 for the reprex
#'
#' To debug, run commented code below:
#'
# cycles = c("1999", "2001", "2003", "2005", "2007",
#            "2009", "2011", "2013", "2015", "2017", "2021")
# data_category <- "trigly"
# include_labels <- TRUE
# cleanse_numeric <- TRUE
#'

nhanes_retrieve <- function(cycles,
                            data_category,
                            include_labels = TRUE,
                            cleanse_numeric = FALSE) {

  # for each set of nhanes table names, apply the nhanes function to
  # load each table, separately, grouping tables from the same category
  # into a list named after the category (e.g., demographics is named 'demo').

  nhanes_table_names <- cycles %>%
    map_chr(nhanes_table_name, data_category = data_category)

  # From 2017-2020 and beyond, the BPX table is called BPXO b/c the blood
  # pressure device transitioned to Oscillometric.
  if(str_to_upper(data_category) == "BPX" & any(cycles >= 2017)){
    nhanes_table_names[cycles >= 2017] %<>% str_replace("BPX", "BPXO")
  }

  if(str_to_upper(data_category) == "LUX"){

    nhanes_table_names <- nhanes_table_names[cycles >= 2017]
    cycles <- cycles[cycles >= 2017]

    if(is_empty(nhanes_table_names)) stop(
      "LUX only available for 2017 and later",
      call. = FALSE
    )

  }

  # From 2017-2020 and beyond, the BPX table is called BPXO b/c the blood
  # pressure device transitioned to Oscillometric.
  if(str_to_upper(data_category) == "GHB"){

    # this won't change the value of nhanes_table_names if none of the
    # cycles are in the lab 10 era (i.e., prior to and including 2003)
    nhanes_table_names[cycles == 1999] <- "LAB10"
    nhanes_table_names[cycles == 2001] <- "L10_B"
    nhanes_table_names[cycles == 2003] <- "L10_C"

  }

  if(str_to_upper(data_category) == "HSCRP"){

    # this won't change the value of nhanes_table_names if none of the
    # cycles are in the lab 10 era (i.e., prior to and including 2003)
    nhanes_table_names[cycles == 1999] <- "LAB11"
    nhanes_table_names[cycles == 2001] <- "L11_B"
    nhanes_table_names[cycles == 2003] <- "L11_C"
    nhanes_table_names[cycles == 2005] <- "CRP_D"
    nhanes_table_names[cycles == 2007] <- "CRP_E"
    nhanes_table_names[cycles == 2009] <- "CRP_F"

    crp_collected <- cycles >= 2015 | cycles <= 2009

    nhanes_table_names <- nhanes_table_names[crp_collected]
    cycles <- cycles[crp_collected]

  }

  if(str_to_upper(data_category) %in% c("TCHOL", "HDL")){

    # this won't change the value of nhanes_table_names if none of the
    # cycles are in the lab 10 era (i.e., prior to and including 2003)
    nhanes_table_names[cycles == 1999] <- "LAB13"
    nhanes_table_names[cycles == 2001] <- "L13_B"
    nhanes_table_names[cycles == 2003] <- "L13_C"

  }

  if(str_to_upper(data_category) == "BIOPRO"){

    # this won't change the value of nhanes_table_names if none of the
    # cycles are in the lab 10 era (i.e., prior to and including 2003)
    nhanes_table_names[cycles == 1999] <- "LAB18"
    nhanes_table_names[cycles == 2001] <- "L40_B"
    nhanes_table_names[cycles == 2003] <- "L40_C"

  }

  if(str_to_upper(data_category) == "ALB_CR"){

    # this won't change the value of nhanes_table_names if none of the
    # cycles are in the lab 10 era (i.e., prior to and including 2003)
    nhanes_table_names[cycles == 1999] <- "LAB16"
    nhanes_table_names[cycles == 2001] <- "L16_B"
    nhanes_table_names[cycles == 2003] <- "L16_C"

  }

  if(str_to_upper(data_category) == "TRIGLY"){

    nhanes_table_names[cycles == 1999] <- "LAB13AM"
    nhanes_table_names[cycles == 2001] <- "L13AM_B"
    nhanes_table_names[cycles == 2003] <- "L13AM_C"

  }

  # sleep and depression questionnaire began in 2005-2006 cycle
  if(str_to_upper(data_category) %in% c("SLQ", "DPQ")){

    nhanes_table_names <- nhanes_table_names[cycles >= 2005]
    cycles <- cycles[cycles >= 2005]

  }

  # these are not released for 2021-2023 yet =[
  if(str_to_upper(data_category) %in% c("ALB_CR", "BIOPRO", "TRIGLY")){

    nhanes_table_names <- nhanes_table_names[cycles < 2021]
    cycles <- cycles[cycles < 2021]

  }

  map2(
    .x = nhanes_table_names,
    .y = cycles,
    .f = ~ nhanes(nh_table = .x,
                  includelabels = include_labels,
                  cleanse_numeric = cleanse_numeric) %>%
      mutate(cycle = as.numeric(.y), .after = SEQN) %>%
      as_tibble()
  ) %>%
    set_names(paste("cycle", cycles, sep = "_"))

}




#' NHANES table name generator
#'
#' @param data_category valid options are:
#'
#' - "DEMO" (Demographics)
#' - "DIET" (Dietary)
#' - "EXAM" (Examination)
#' - "LAB" (Laboratory)
#' - "Q" (Questionnaire)
#'
#' @param cycle valid options are :
#'
#' - "1999"
#' - "2001"
#' - "2003"
#' - "2005"
#' - "2007"
#' - "2009"
#' - "2011"
#' - "2013"
#' - "2015"
#' - "2017"
#' - "2021"
#'
#' @details
#'  the 2017 cycle is always treated as the 2017-2020 cycle.
#'
#' @return a string with the name of the requested table.
#'
#' @examples
#'
#' nhanes_table_name("2001", "DEMO")
#' nhanes_table_name("2017", "DEMO")
#'
nhanes_table_name <- function(cycle, data_category){

  data_category <- str_to_upper(data_category)

  # no letter for first cycle
  if(cycle == '1999') return(data_category)

  # order switch for the 2017-2020 cycle
  if(cycle == '2017'){
    return(paste("P", data_category, sep = '_'))
  }

  # other cycles reliably follow the same conventions.
  letter <- switch (
    cycle,
    "2001" = "B",
    "2003" = "C",
    "2005" = "D",
    "2007" = "E",
    "2009" = "F",
    "2011" = "G",
    "2013" = "H",
    "2015" = "I",
    "2021" = "L"
  )

  paste(data_category, letter, sep = '_')

}
