
nhanes_prep_demo <- function(nhanes_init_demo){

  map_dfr(
    .x = nhanes_init_demo,
    .f = ~ {

      # debug
      # .x <- nhanes_init_demo[[1]]

      # Asian race group was not in the race/ethnicity variable until
      # 2011, which is when RIDRETH3 was introduced.
      race_varname <- if_else(.x$cycle[1] < 2011, "RIDRETH1", "RIDRETH3")

      # weights are named by cycle - this will standardize them
      # so that each name is the same: wts_mec.
      wts_rename_key <-
        c("wts_mec" = names(select(.x, matches("^WTMEC2YR|WTMECPRP"))))

      as_tibble(.x) %>%
        select(SEQN,
               cycle,
               strata = SDMVSTRA,
               psu = SDMVPSU,
               all_of(wts_rename_key),
               interview_exam_status = RIDSTATR,
               gender = RIAGENDR,
               age_years = RIDAGEYR,
               race_ethnicity = !!race_varname,
               education = DMDEDUC2,
               inc2pvt_ratio = INDFMPIR,
               pregnant = RIDEXPRG)
    }

  ) %>%
    mutate(

      race_ethnicity = recode(race_ethnicity,
                              "Mexican American" =	"Hispanic",
                              "Other Hispanic" =	"Hispanic"),

      education_cdc = case_when(

        education %in% c(
          "Less Than 9th Grade",
          "Less than 9th grade",
          "9-11th Grade (Includes 12th grade with no diploma)",
          "9-11th grade (Includes 12th grade with no diploma)",
          "High School Grad/GED or Equivalent",
          "High school graduate/GED or equivalent"
        ) ~ "High school or less",

        education %in% c(
          "Some College or AA degree",
          "Some college or AA degree"
        ) ~ "Some college",

        education %in% c(
          "College Graduate or above",
          "College graduate or above"
        ) ~ "Bachelors or more"

      ),

      education = case_when(

        education %in% c(
          "Less Than 9th Grade",
          "Less than 9th grade",
          "9-11th Grade (Includes 12th grade with no diploma)",
          "9-11th grade (Includes 12th grade with no diploma)"
        ) ~ "Less than high school",

        education %in% c(
          "High School Grad/GED or Equivalent",
          "High school graduate/GED or equivalent",
          "Some College or AA degree",
          "Some college or AA degree"
        ) ~ "High school graduate",

        education %in% c(
          "College Graduate or above",
          "College graduate or above"
        ) ~ "College graduate"

      ),

      inc2pvt_ratio = cut(inc2pvt_ratio,
                          include.lowest = TRUE,
                          right = FALSE,
                          labels = c("<1", "1 to <4", "4+"),
                          breaks = c(0, 1, 4, Inf))

    )

}

nhanes_prep_bmx <- function(nhanes_init_bmx){

  map_dfr(
    .x = nhanes_init_bmx,
    .f = ~ select(.x,
                  SEQN,
                  cycle,
                  bmi = BMXBMI,
                  height_cm = BMXHT,
                  waist_circ_cm = BMXWAIST,
                  arm_circ_cm = BMXARMC)
  )

}

nhanes_prep_bpx <- function(nhanes_init_bpx){

  osci_cycles <- c("cycle_2021", "cycle_2017")
  sphy_cycles <- setdiff(names(nhanes_init_bpx), osci_cycles)

  nhanes_init_bpx[osci_cycles] %<>%
    map(
      ~ select(.x,
               SEQN,
               cycle,
               bp_sys_1 = BPXOSY1,
               bp_dia_1 = BPXODI1,
               bp_sys_2 = BPXOSY2,
               bp_dia_2 = BPXODI2,
               bp_sys_3 = BPXOSY3,
               bp_dia_3 = BPXODI3)
    )


  nhanes_init_bpx[sphy_cycles] %<>%
    map(
      ~ select(.x,
               SEQN,
               cycle,
               bp_sys_1 = BPXSY1,
               bp_dia_1 = BPXDI1,
               bp_sys_2 = BPXSY2,
               bp_dia_2 = BPXDI2,
               bp_sys_3 = BPXSY3,
               bp_dia_3 = BPXDI3,
               bp_sys_4 = BPXSY4,
               bp_dia_4 = BPXDI4)
    )

  bp_concat <- bind_rows(nhanes_init_bpx)

  bp_long <- bp_concat %>%
    pivot_longer(starts_with("bp")) %>%
    separate(name, into = c("drop", 'type', 'msr'))

  # aggregate and calibrate BP

  bp_smry <- bp_long %>%
    select(-drop) %>%
    group_by(cycle, SEQN, type) %>%
    drop_na(value) %>%
    filter(value > 0) %>%
    summarize(bp = mean(value)) %>%
    pivot_wider(names_from = type, values_from = bp) %>%
    ungroup() %>%
    mutate(

      dia_calib = case_when(
        cycle %in% osci_cycles ~ dia - 1.3,
        TRUE ~ dia
      ),

      sys_calib = case_when(
        cycle %in% osci_cycles ~ sys + 1.5,
        TRUE ~ sys
      )

    )

  # return simplified calibrated data
  bp_smry %>%
    select(SEQN, cycle,
           # bp_sys_mean_uncalib = sys,
           # bp_dia_mean_uncalib = dia,
           bp_sys_mean = sys_calib,
           bp_dia_mean = dia_calib)

}

nhanes_prep_bpq <- function(nhanes_init_bpq){

  # simpler questions in 2021
  nhanes_init_bpq$cycle_2021 %<>%
    transmute(SEQN,
              cycle,
              bp_ever_told_high = BPQ020,
              bp_meds_now = BPQ150,
              bp_age_htn = NA_real_,
              chol_ever_told_high = BPQ080,
              chol_meds_orig = BPQ101D)

  nhanes_init_bpq[c('cycle_1999',
                    'cycle_2001',
                    'cycle_2003',
                    'cycle_2005')] %<>%
    map(~mutate(.x, BPD035 = NA_real_))


  nhanes_init_bpq[setdiff(names(nhanes_init_bpq), "cycle_2021")] %<>%
    map(
      ~ transmute(
        .x,
        SEQN,
        cycle,
        bp_ever_told_high = BPQ020,
        bp_ever_told_meds = BPQ040A,
        bp_meds_now = BPQ050A,
        bp_age_htn = BPD035,
        chol_ever_checked = BPQ060,
        chol_ever_told_high = BPQ080,
        chol_ever_told_meds = BPQ090D,
        chol_meds_orig = BPQ100D
      )
    )

  bpq_concat <- bind_rows(nhanes_init_bpq)

  # see https://github.com/perisphere-rwe/amgen-obesity-trends/issues/8
  # if you don't know, it's likely that you're not taking meds
  # if you refused to answer, no way of knowing if you're taking meds
  cats_assume_missing <- c("Refused")

  bpq_concat %<>% mutate(

    bp_age_htn = if_else(bp_age_htn %in% c(777, 999),
                         true = NA_real_,
                         false = bp_age_htn),

    # this step assumes that if bp_ever_told_meds is missing,
    # you can use the value of bp_ever_told_high. I.e., if bp_ever_told
    # high is "No" or "Yes", it will be carried forward to bp_ever_told_meds
    # if bp_ever_told_meds is missing.
    # Then, if bp_meds_now is missing, you can use the value of
    # bp_ever_told_meds in a similar fashion. Note that the coalesce function
    # does not treat answers of refused/don't know as missing, so
    # if someone refused or didn't know the answer to bp_ever_told_meds
    # or bp_meds_now, that value is not overwritten, and they they are
    # correctly labeled as missing later on.
    bp_ever_told_meds = coalesce(bp_ever_told_meds, bp_ever_told_high),
    bp_meds_now = coalesce(bp_meds_now, bp_ever_told_meds),

    chol_meds_now = case_when(

      # the cholesterol questions are tricky because the skip
      # patterns changed from year to year. For example, in 2011,
      # BPQ080 == "No" did NOT cause the questionnaire to end, whereas
      # in 2007 it did. So this code is careful not to overwrite
      # values in the chol_meds_orig column

      chol_meds_orig == "Yes" ~ "Yes",
      chol_meds_orig == "No" ~ "No",
      chol_meds_orig %in% c("Refused", "Don't know") ~ NA_character_,

      # for some cycles, there was a nesting sequence:
      # have you ever had cholesterol checked?
      # if yes -> ever told it was high?
      #    if yes -> ever prescribed meds?
      #      if yes -> currently taking meds?

      # ever had cholesterol checked (assume meds are a no if you don't know)
      chol_ever_checked %in% c("No", "Don't know") ~ "No",
      # refused or didn't provide an answer to the cholesterol check question
      # (this triggers skipping past the cholesterol medication questions)
      (is.na(chol_ever_checked) & cycle <= 2009) |
        (chol_ever_checked == "Refused" & cycle <= 2009) ~ NA_character_,

      # ever told you had high cholesterol
      chol_ever_told_high == "No" & is.na(chol_ever_told_meds) ~ "No",
      # refused or didn't provide an answer to the high cholesterol question
      # (this triggers skipping past the cholesterol medication questions)
      is.na(chol_ever_told_meds) & (is.na(chol_ever_told_high) |
                                      chol_ever_told_high %in% c("Refused", "Don't know")) ~ NA_character_,

      # ever prescribed meds by a doctor
      chol_ever_told_meds %in% c("No", "Don't know", "Refused") ~ "No",
      # refused or didn't provide an answer to the cholesterol med question
      # (this triggers skipping past the cholesterol medication questions)
      is.na(chol_ever_told_meds) ~ NA_character_,

      # Nobody should get to this point of the logic. We assert that nothing
      # is a problem later on (i.e., an error is thrown in the pipeline to
      # alert us if anyone gets placed in this category b/c they shouldn't)
      TRUE ~ "PROBLEM"
    )

  )

  code_test <- bpq_concat %>%
    bind_rows() %>%
    split(.$cycle) %>%
    map(
      ~ count(.x,
              chol_ever_checked,
              chol_ever_told_high,
              chol_ever_told_meds,
              chol_meds_orig,
              chol_meds_now)
    )

  if(any(na.omit(bpq_concat$chol_meds_now) == 'PROBLEM')){

    stop("Something is wrong with the variable `chol_meds_now`",
         ", please check the nhanes_prep_bpq() function.",
         call. = FALSE)

  }

  transmute(bpq_concat,
            SEQN,
            cycle,
            htn_age_start = bp_age_htn,
            htn_aware = bp_ever_told_high,
            bp_med_use = factor(bp_meds_now, levels = c("No", "Yes")),
            chol_med_use = factor(chol_meds_now, levels = c("No", "Yes")))

}

nhanes_prep_ghb <- function(nhanes_init_ghb){

  bind_rows(nhanes_init_ghb) %>%
    rename(hba1c = LBXGH) %>%
    select(-WTPH2YR)

}

nhanes_prep_diq <- function(nhanes_init_diq){

  bind_rows(nhanes_init_diq) %>%
    transmute(
      SEQN,
      cycle,
      diabetes_prior_dx = DIQ010,
      diabetes_age_start = DID040,
      # make these be Yes, No, or missing
      across(.cols = c(DIQ070, DIQ050),
             .fns = ~ factor(.x, levels = c("No", "Yes"))),
      glucose_meds_now = if_else(
        # diabetic pills | insulin,
        DIQ070 == "Yes" | DIQ050 == "Yes",
        true = "Yes",
        false = "No"
      ),
      glucose_meds_now = if_else(
        # saying no to prior dx made survey skip the glucose med question.
        is.na(glucose_meds_now) & diabetes_prior_dx == "No",
        true = "No",
        false = glucose_meds_now
      )
    ) %>%
    rename(glucose_med_use = glucose_meds_now) %>%
    select(-starts_with("DIQ"))

}

nhanes_prep_tchol <- function(nhanes_init_tchol){

  bind_rows(nhanes_init_tchol) %>%
    select(SEQN, cycle,
           chol_total = LBXTC)

}

nhanes_prep_hdl <- function(nhanes_init_hdl){

  # HDL has been named three ways through the years.
  hdl_colname_key <- c(
    cycle_1999 = 'LBDHDL',
    cycle_2001 = 'LBDHDL',
    cycle_2003 = 'LBXHDD',
    cycle_2005 = 'LBDHDD',
    cycle_2007 = 'LBDHDD',
    cycle_2009 = 'LBDHDD',
    cycle_2011 = 'LBDHDD',
    cycle_2013 = 'LBDHDD',
    cycle_2015 = 'LBDHDD',
    cycle_2017 = 'LBDHDD',
    cycle_2021 = 'LBDHDD'
  )

  map2_dfr(
    .x = nhanes_init_hdl,
    .y = hdl_colname_key,
    .f = ~ rename(.x, chol_hdl = !!.y)
  ) %>%
    select(SEQN, cycle, chol_hdl)

}

nhanes_prep_mcq <- function(nhanes_init_mcq){

  copd_not_asked <- names(nhanes_init_mcq) %>%
    setdiff(c("cycle_2017", "cycle_2021"))

  nhanes_init_mcq[copd_not_asked] %<>%
    map(mutate, MCQ160P = NA_character_)

  out <- nhanes_init_mcq %>%
    map_dfr(
      ~ transmute(
        .x,
        SEQN,
        cycle,
        hx_hf = MCQ160B,
        hx_chd_orig = MCQ160C,
        hx_mi = MCQ160E,
        hx_stroke = MCQ160F,
        hx_copd = MCQ160P,
        hx_arthritis = MCQ160A,
        hx_asthma = MCQ010,
        hx_cancer = MCQ220,
        type_cancer_1 = str_to_lower(as.character(MCQ230A)),
        type_cancer_2 = str_to_lower(as.character(MCQ230B)),
        type_cancer_3 = str_to_lower(as.character(MCQ230C)),
        type_cancer_4 = str_to_lower(as.character(MCQ230D))
      )
    ) %>%
    unite(col = 'type_cancer',
          type_cancer_1, type_cancer_2, type_cancer_3, type_cancer_4,
          sep = ", ",
          na.rm = TRUE) %>%
    mutate(
      hx_chd = case_when(
        hx_chd_orig == "Yes" | hx_mi == "Yes" ~ "Yes",
        # almost everyone has no for both, but there are a few where
        # hx_chd is missing and hx_mi isn't and is no, or vice versa.
        # since these are so similar, we use a logical or instead of and
        hx_chd_orig == "No" | hx_mi == "No" ~ "No",
        # if they refuse or don't know both, nothing we can do
        hx_chd_orig == "Refused" & hx_mi == "Refused" ~ NA_character_,
        hx_chd_orig == "Don't know" & hx_mi == "Don't know" ~ NA_character_
      ),
      # these values should be set to NA so that the next variable,
      # hx_cancer_obesity, shows a value of NA instead of 'no' in cases
      # where a participants cancer type was unknown.
      type_cancer = if_else(type_cancer %in% c("",
                                               "refused",
                                               "9", # no idea
                                               "don't know"),
                            NA_character_, type_cancer),
      # account for those who skipped this b/c they answered "No" to MCQ220
      type_cancer = if_else(hx_cancer == "No", "none", type_cancer)

    )

  code_test <- count(out, hx_chd_orig, hx_mi, hx_chd)

  select(out, -hx_chd_orig) %>%
    mutate(
      # convenient way to set the don't know / refused values to missing
      across(
        starts_with("hx"),
        ~factor(.x, levels = c("No", "Yes"))
      )
    )

}


nhanes_prep_lux <- function(nhanes_init_lux){

  nhanes_init_lux %>%
    map_dfr(select, SEQN, cycle, liver_stiffness_kpa = LUXSMED)

}

nhanes_prep_trigly <- function(nhanes_init_trigly){

  out <- nhanes_init_trigly %>%
    map_dfr(
      ~ select(.x,
               SEQN,
               cycle,
               matches("WTSAF2YR|WTSAFPRP"),
               chol_ldl = LBDLDL,
               serum_trigs_mgdl = LBXTR)
    ) %>%
    mutate(wts_fast = coalesce(WTSAF2YR, WTSAFPRP), .keep = 'unused')

}

nhanes_prep_biopro <- function(nhanes_init_biopro){

  nhanes_init_biopro$cycle_2001 %<>% rename(LBXSCR = LBDSCR)

  out <- nhanes_init_biopro %>%
    map_dfr(
      ~ transmute(.x,
                  SEQN,
                  cycle,
                  serum_creat_mgdl = LBXSCR
                  # serum_trigs_mgdl = LBXSTR
                  )
    )

  out %>%
    mutate(
      # calibrate serum creatinine in 1999-2000 and 2005-2006 cycles
      # https://github.com/perisphere-rwe/amgen-obesity-trends/issues/9
      serum_creat_mgdl = case_when(
        cycle == 1999 ~  1.013 * serum_creat_mgdl + 0.147,
        cycle == 2005 ~  0.978 * serum_creat_mgdl - 0.016,
        TRUE ~ serum_creat_mgdl
      )
    )

}

nhanes_prep_alb_cr <- function(nhanes_init_alb_cr){

  nhanes_init_alb_cr %>%
    map_dfr(
      ~ transmute(.x,
                  SEQN,
                  cycle,
                  acr=URXUMA/URXUCR*100)
    )

}

nhanes_prep_slq <- function(nhanes_init_slq){

  nhanes_init_slq[c("cycle_2005",
                    "cycle_2007")] %<>%
    map(
      .f = ~ transmute(.x,
                       SEQN,
                       cycle,
                       slp_hrs = SLD010H,
                       slp_freq_sleepy = SLQ120,
                       slp_freq_problem_breathing = SLQ040,
                       slp_freq_snore = SLQ040)
    )

  nhanes_init_slq[c("cycle_2009",
                    "cycle_2011",
                    "cycle_2013")] %<>%
    map(
      .f = ~ transmute(.x,
                       SEQN,
                       cycle,
                       slp_hrs = SLD010H)
    )

  nhanes_init_slq[c("cycle_2015",
                    "cycle_2017")] %<>%
    map(
      .f = ~ transmute(.x,
                       SEQN,
                       cycle,
                       slp_hrs = SLD012,
                       slp_freq_sleepy = SLQ120,
                       slp_freq_problem_breathing = SLQ040,
                       slp_freq_snore = SLQ030)
    )

  nhanes_init_slq$cycle_2021 %<>% transmute(SEQN, cycle, slp_hrs = SLD012)

  bind_rows(nhanes_init_slq)

}

nhanes_prep_dpq <- function(nhanes_init_dpq){

  # For each symptom question, scores ranging from 0 to 3 are associated with
  # the response categories "not at all," "several days," "more than half
  # the days," and "nearly every day.” A total score, ranging from 0 to 27,
  # will be calculated for each NHANES participant.

  bind_rows(nhanes_init_dpq) %>%
    select(-DPQ100) %>%
    mutate(
      across(
        starts_with("DPQ"),
        # convert to scores of 0 to 3 by setting each variable
        # as a factor with levels in the upwards order, then
        # converting the factor to numeric, then subtracting 1
        # b/c factors numeric representation starts at 1 and
        # we want it to start at 0 for the scores.
        ~ .x %>%
          factor(levels = c("Not at all",
                            "Several days",
                            "More than half the days",
                            "Nearly every day")) %>%
          as.numeric() %>%
          subtract(1)
      ),
      phq_score = rowSums(across(starts_with("DPQ")), na.rm = TRUE)
    ) %>%
    select(-starts_with("DPQ"))

}

nhanes_prep_hscrp <- function(nhanes_init_hscrp){

  nhanes_init_hscrp %>%
    map_dfr(select, SEQN, cycle, contains("CRP")) %>%
    # convert older CRP to mg/L, then combine with newer
    mutate(LBXCRP = LBXCRP * 10,
           hscrp = coalesce(LBXHSCRP, LBXCRP)) %>%
    select(-starts_with("LBX"))

}

nhanes_prep_smq <- function(nhanes_init_smq){

  nhanes_init_smq$cycle_2021$SMD030 <- NA_real_

  for(i in seq_along(nhanes_init_smq)){
    if(!"SMD055" %in% names(nhanes_init_smq[[i]])){
      nhanes_init_smq[[i]]$SMD055 <- NA_real_
    }
  }


  nhanes_init_smq %>%
    map(transmute,
        SEQN, cycle,
        SMD030,
        SMD055,
        SMQ020 = as.numeric(SMQ020),
        SMQ040 = as.numeric(SMQ040)) %>%
    bind_rows() %>%
    mutate(
      smoking = case_when(
        SMQ020 == 1 & SMQ040 %in% c(1, 2) ~ "current",      # Current smoker
        SMQ020 == 1 & SMQ040 == 3         ~ "former", # Former smoker
        SMQ020 == 2                       ~ "never", # Never smoker
        TRUE                              ~ NA_character_
      ),
      smoking_age_start = SMD030,
      smoking_age_stop = SMD055,
      .keep = 'unused'
    )

}
