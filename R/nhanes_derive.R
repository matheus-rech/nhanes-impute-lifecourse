#' Create variables for analysis
#'
#' Variables created include:
#'
#' @param data_nhanes_combined
#'
#' @return the original data + the derived variables
#'
#' @author Byron Jaeger
#'
nhanes_derive <- function(nhanes_combined,
                          nhanes_wts_2021,
                          weight_related_health_conditions) {

  # used to derive hx_cancer_obesity
  obesity_related_cancers <- c(
    "brain", "breast", "colon", "rectum", "rectal", "esophageal",
    "gallbladder", "kidney", "liver", "ovary", "ovarian", "pancreas",
    "pancreatic", "stomach", "thyroid", "uterus", "uterine"
  ) %>%
    paste(collapse = "|")

  mutate(
    nhanes_combined,

    # Race and ethnicity will be categorized as Hispanic, non-Hispanic
    # White, non-Hispanic Black, or other/multiracial),

    race_ethnicity = recode(
      race_ethnicity,
      "non-hispanic white" = "white",
      "non-hispanic black" = "black",
      "non-hispanic asian" = "other",
      "other race - including multi-racial" = "other"
    ),

    race_ethnicity = factor(race_ethnicity,
                            levels = c("white",
                                       "black",
                                       "hispanic",
                                       "other")),

    # Hypertension will be defined as mean systolic blood pressure ≥ 130 mm Hg
    # and/or mean diastolic blood pressure ≥ 80 mm Hg, and/or self-reported
    # antihypertensive medication use. Note: if someone has controlled BP but
    # missing value for antihypertensive med use, they are currently coded
    # as NA for our hypertension variable. This is because we don't know whether
    # they have it or not due to missing med info.
    htn_acc_aha = if_else(
      condition = bp_sys_mean >= 130 | bp_dia_mean >= 80 | bp_med_use == "yes",
      true = "yes",
      false = 'no'
    ),

    htn_jnc7 = if_else(
      condition = bp_sys_mean >= 140 | bp_dia_mean >= 90 | bp_med_use == "yes",
      true = "yes",
      false = 'no'
    ),

    # compute untreated BP levels

    bp_sys_mean = if_else(bp_med_use == 'yes',
                          bp_sys_mean + 15,
                          bp_sys_mean),

    dp_dia_mean = if_else(bp_med_use == 'yes',
                          bp_dia_mean + 7,
                          bp_dia_mean),

    # Diabetes will be defined by HbA1c ≥ 6.5% or self-report of a prior
    # diagnosis of diabetes. NHANES does not have data to distinguish between
    # type 1 and type 2 diabetes.
    diabetes = if_else(diabetes_prior_dx == "yes" | hba1c >= 6.5,
                       true = "yes",
                       false = "no"),

    # Non-HDL cholesterol will be calculated as total minus HDL cholesterol.
    chol_non_hdl = chol_total - chol_hdl,

    # History of ASCVD: history of CHD or stroke
    hx_ascvd = if_else(hx_chd == "yes" | hx_stroke == "yes",
                       true = "yes",
                       false = "no"),

    # ldl?
    # lbxtc/0.948-LBDHDD/0.971-(lbxtr/8.56+lbxtr*
    # (lbxtc-LBDHDD)/2140-lbxtr*lbxtr/16100)-9.44;

    # Dyslipidemia will be defined by non-HDL cholesterol ≥ 130 mg/dL for
    # participants without a history of atherosclerotic cardiovascular disease
    # (ASCVD), non-HDL cholesterol ≥ 100 mg/dL for participants with a history
    # of ASCVD, or self-reported use of cholesterol-lowering medications.
    dyslipidemia = if_else(
      (hx_ascvd == "no" & chol_non_hdl >= 130) |
        (hx_ascvd == "yes" & chol_non_hdl >= 100) |
        chol_med_use == "yes",
      true = "yes",
      false = "no"
    ),

    # dyslipidemia = case_when(
    #   hx_ascvd == "no" & chol_non_hdl >= 130 ~ "yes",
    #   hx_ascvd == "yes" & chol_non_hdl >= 100 ~ "yes",
    #   chol_med_use == "yes" ~ "yes",
    #   !is.na(hx_ascvd) & !is.na(chol_non_hdl) & !is.na(chol_med_use) ~ "no"
    # ),


    liver_disease = if_else(
      liver_stiffness_kpa >= 8 &
        (bmi>=25 | htn_acc_aha=="yes" | dyslipidemia=="yes" | diabetes=="yes"),
      true = "yes",
      false = "no"
    ),

    # if liver stiffness is missing, you can still be a 'no' for this
    # variable if all of the comorbidities are negative. We have to prevent
    # that from happening b/c otherwise we have a bunch of 'no' values in
    # years where liver stiffness wasn't measured and that is confusing,
    # and it also causes models to fail when we fit them by cycle.

    liver_disease = if_else(cycle >= 2017, liver_disease, NA_character_),

    # eGFR has been back-calculated using the 2021 Chronic Kidney Disease
    # Epidemiology Collaboration equation without race
    egfr = CKDEpi2021.creat(creatinine = serum_creat_mgdl,
                            sex = as.numeric(gender == "male"),
                            age = age_years),

    # Chronic kidney disease will be defined by an albumin-to-creatinine
    # ratio (ACR) > 30 mg/dL or an estimated glomerular filtration rate
    # (eGFR) < 60 ml/min per 1.73 m².
    egfr_lt60 = if_else(egfr < 60, "yes", "no"),
    acr_gt30 = if_else(acr > 30, "yes", "no"),
    ckd = if_else(egfr_lt60 == 'yes' | acr_gt30 == 'yes', "yes", "no"),

    # Sleep apnea will be defined as a response of “yes” to one or more of
    # the following three questions:
    # (1) Feeling excessively sleepy during the day 16–30 times per month
    #   despite sleeping approximately 7 or more hours per night on weekdays
    #   or work nights;
    # (2) Gasping, snorting or stopping breathing 3 or more nights per week
    # (3) Snoring 3 or more nights per week

    slp_apnea = if_else(
      (str_detect(slp_freq_sleepy, "^almost always") & slp_hrs >= 7) |
        str_detect(slp_freq_snore, "^frequently|occasionally") |
        str_detect(slp_freq_snore, "^frequently|occasionally"),
      true = "yes",
      false = "no"
    ),

    # History of obesity-related cancer: Participants were asked if they had
    # been told by a doctor or other health professional that they had cancer
    # or a malignancy. Those who answered yes were asked what type of cancer
    # they had been diagnosed as having. Participants who report a prior
    # diagnosis of brain, breast, colorectal, esophageal, gallbladder, kidney,
    # liver, ovarian, pancreatic, stomach, thyroid, or uterine cancer will be
    # categorized as having a history of obesity-related cancer. Note that
    # this is a derived variable and we make it during the data prep step because
    # it makes more sense (to me at least) to create the obesity related cancer
    # variable here. Creating it during the derive step would require

    hx_cancer_obesity = if_else(
      str_detect(type_cancer, pattern = obesity_related_cancers),
      true = "yes",
      false = "no"
    ),

    # Metabolic syndrome will be defined as having at least three of the
    # following risk factors: abdominal obesity (waist circumference > 88 cm
    # in women; >102 cm in men), high blood pressure (systolic blood pressure
    # ≥ 130 mm Hg, diastolic blood pressure ≥ 85 mm Hg, or antihypertensive
    # medication use), high blood sugar (HbA1c ≥ 5.7% or self-reported
    # glucose-lowering medication use), low HDL cholesterol (< 50 mg/dL in
    # women, < 40 mg/dL in men), and high serum triglycerides (≥ 150 mg/dL).
    # As of March 23, 2025, serum triglycerides have not been released in the
    # NHANES 2021-2023 dataset. We anticipate that serum triglycerides will
    # be released soon; if not, we will define metabolic syndrome as having
    # three of the remaining four components listed above.

    metsyn_obesity = as.numeric(
      (gender == "male" & waist_circ_cm > 102) |
        (gender == "female" & waist_circ_cm > 88)
    ),

    metsyn_bp = as.numeric(
      bp_sys_mean >= 130 | bp_dia_mean >= 85 | bp_med_use == "yes"
    ),

    metsyn_sugar = as.numeric(hba1c >= 5.7 | glucose_med_use == "yes"),

    metsyn_trigs = as.numeric(serum_trigs_mgdl >= 150),

    metsyn_hdl = as.numeric(
      (gender == "male" & chol_hdl < 40) |
        (gender == "female" & chol_hdl < 50)
    ),

    # . indicates temporary variables - they get removed after this step
    .metsyn_n_miss = rowSums(is.na(across(starts_with("metsyn"))), na.rm = TRUE),
    .metsyn_n_pos = rowSums(across(starts_with("metsyn")), na.rm = TRUE),

    # Safe to assume "no" if the highest possible count is < 3.
    metsyn = case_when(
      .metsyn_n_pos >= 3 ~ "yes",
      .metsyn_n_pos + .metsyn_n_miss < 3 ~ "no",
      TRUE ~ NA_character_
    ),

    # On the PHQ-9, scores of 5-9 indicate mild depression, 10-14 moderate,
    # 15-19 moderately severe,and 20-27 severe depression. We will define
    # depressive symptoms as a score ≥10.

    depression = if_else(phq_score >= 10, "yes", "no"),

    # Inflammation will be defined as high levels (≥ 3 mg/L) of high-
    # sensitivity C-reactive protein (hsCRP), which was measured using
    # a near-infrared particle immunoassay method

    inflammation = if_else(hscrp >= 3, "yes", "no"),

    # The crude and age-adjusted prevalence of each weight-related health
    # condition and the mean number of weight-related health conditions will
    # be calculated for US adults overall, with obesity, with severe obesity
    # and within each body mass index category: <25, 25 to <27, 27 to <30,
    # 30 to <35, 35 to <40, and ≥40 kg/m2.
    bmi_group = cut(bmi,
                    breaks = c(0, 25, 27, 30, 35, 40, Inf),
                    right = FALSE,
                    labels = c("<25",
                               "25 to <27",
                               "27 to <30",
                               "30 to <35",
                               "35 to <40",
                               "\u226540")),

    bmi_27_30 = if_else(bmi_group == "27 to <30", "yes", "no"),

    age_group = cut(age_years,
                    breaks = c(20, 40, 60, Inf),
                    include.lowest = TRUE,
                    right = FALSE),

    across(all_of(weight_related_health_conditions),
           .fns = ~as.numeric(.x == 'yes'),
           .names = "{.col}_01_temp"),

    n_health_conditions = rowSums(
      across(ends_with("01_temp")),
      na.rm = TRUE
    ),

    d_health_conditions = rowSums(
      !is.na(across(ends_with("01_temp"))),
      na.rm = TRUE
    ),

    # obesity outcomes based on bmi
    obesity_1 = factor(bmi >= 30, levels = c(F, T), labels = c("no", "yes")),
    obesity_2 = factor(bmi >= 40, levels = c(F, T), labels = c("no", "yes")),


    # Confirmed obesity will be defined as a body mass index ≥ 30 kg/m2 with
    # large waist circumference (>88 cm for women and >102 cm for men).
    obesity_confirmed = factor(
      case_when(gender == "male" ~ bmi >= 30 & waist_circ_cm >102,
                gender == "female" ~ bmi >= 30 & waist_circ_cm >88),
      levels = c(FALSE, TRUE),
      labels = c("no", "yes")
    ),

    obesity_plus_condition = factor(
      obesity_1 == "yes" &
        (htn_acc_aha == "yes"  |
         diabetes == "yes"     |
         dyslipidemia == "yes" |
         ckd == "yes"          |
         metsyn == "yes"       |
         hx_hf == "yes"        |
         hx_chd == "yes"       |
         hx_stroke == "yes"),
      levels = c(FALSE, TRUE),
      labels = c("no", "yes")
    ),

    # only analyze this variable in 2017-2020 and 2021-2023
    obesity_plus_condition_2017 = factor(
      if_else(
        cycle >= 2017,
        true = obesity_plus_condition == "yes" | liver_disease == "yes" | inflammation == "yes",
        false = NA
      ),
      levels = c(FALSE, TRUE),
      labels = c("no", "yes")
    ),


  ) %>%
    left_join(nhanes_wts_2021, by = "SEQN") %>%
    select(-c(starts_with("."),
              ends_with("01_temp"),
              type_cancer)) %>%
    relocate(bmi_group, .after = bmi) %>%
    relocate(obesity_1, obesity_2, obesity_confirmed, obesity_plus_condition,
             .after = bmi_group) %>%
    relocate(age_group, .after = age_years) %>%
    relocate(wts_ph, .after = wts_mec) %>%
    relocate(chol_non_hdl, .before = chol_total) %>%
    relocate(chol_med_use, .after = chol_total) %>%
    relocate(diabetes, .after = hba1c) %>%
    relocate(depression, .after = phq_score) %>%
    relocate(htn_acc_aha, .before = htn_aware) %>%
    mutate(

      # order factors with >2 levels

      education = fct_relevel(factor(education),
                              "less than high school",
                              "high school graduate",
                              "college graduate"),

      inc2pvt_ratio = fct_relevel(factor(inc2pvt_ratio),
                                  "<1",
                                  "1 to <4",
                                  "4+"),

      # keeping character valued columns can cause issues later.
      # in particular, I need to use as.numeric() on some character
      # valued columns to convert from yes/no to 1/0 in model steps.
      across(where(is.character), as.factor)

    )


}


