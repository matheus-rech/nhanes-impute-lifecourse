source("packages.R")
source("conflicts.R")

# Load your R files
tar_source()

# Allow crew package to use 3 parallel workers
tar_option_set(
  controller = crew_controller_local(workers = 5),
  storage = "worker",
  retrieval = "worker"
)

# use to debug
# tar_make(trends_obesity_plus_condition_2017,
#          use_crew = FALSE, callr_function = NULL, as_job = FALSE)

results_version_major <- 1
results_version_minor <- 0

if(!dir.exists(glue("doc/results-v{results_version_major}"))){
  dir.create(glue("doc/results-v{results_version_major}"))
}

weight_related_health_conditions <- c(
  "htn_acc_aha", "diabetes", "dyslipidemia", "hx_stroke", "hx_chd", "hx_hf",
  "liver_disease", "ckd", "slp_apnea", "hx_cancer_obesity", "hx_copd",
  "hx_arthritis", "hx_asthma", "metsyn", "depression", "inflammation"
)


cycles <- c('1999', '2001', '2003', '2005',
            '2007', '2009', '2011', '2013',
            '2015', '2017', '2021')

data_categories <- c(
  # demographics
  "demo",
  # body measurements
  "bmx",
  # blood pressure exam and questionnaire
  "bpx", "bpq",
  # hba1c and diabetes questionnaire
  "ghb", "diq",
  # HDL and total cholesterol
  "hdl", "tchol",
  # triglycerides
  "trigly",
  # medical conditions
  "mcq",
  # liver ultrasound transient elastography
  "lux",
  # biochemistry profile
  "biopro",
  # urine analysis
  "alb_cr",
  # sleep questionnaire
  "slq",
  # depression questionnaire
  "dpq",
  # High sensitivity C-reactive protein
  "hscrp",
  # Smoking questionnaire
  "smq"
)


data_preppers <- syms(paste("nhanes_prep", data_categories, sep = '_'))


tar_plan(

  # data (i.e., nhanes) targets ----

  # process: initialize, combine, derive, exclude, and (optional) select

  nhanes_data <- tar_map(
    values = tibble(category = data_categories,
                    nhanes_prep = data_preppers),
    tar_target(nhanes_init, nhanes_retrieve(cycles, category)),
    tar_target(nhanes_prepped, nhanes_prep(nhanes_init)),
    names = category
  ),

  tar_combine(nhanes_combined,
              nhanes_data[[2]],
              command = nhanes_merge(!!!.x)),

  nhanes_wts_2021 = nhanesSearchVarName("WTPH2YR") %>%
    map(~select(nhanes(.x), SEQN, WTPH2YR)) %>%
    reduce(full_join, by = c("SEQN", "WTPH2YR")) %>%
    rename(wts_ph = WTPH2YR),

  nhanes_derived = nhanes_derive(nhanes_combined,
                                 nhanes_wts_2021,
                                 weight_related_health_conditions),

  age_breaks = breaks <- c(0, 18, seq(25, 80, by=5), Inf),

  tar_target(nhanes_filtered, command = {

    labs   <- paste(head(age_breaks, -1), tail(age_breaks, -1), sep = "_")

    filter(nhanes_derived,
           age_years >= 18,
           cycle >= 2011,
           cycle < 2021) %>%
      select(
        SEQN,
        age_years,
        gender,
        race_ethnicity,
        bmi,
        bp_sys_mean,
        bp_dia_mean,
        htn_jnc7,
        htn_age_start,
        chol_total,
        chol_hdl,
        chol_ldl,
        dyslipidemia,
        egfr,
        acr,
        diabetes,
        diabetes_age_start,
        hba1c,
        smoking,
        smoking_age_start,
        smoking_age_stop
      ) %>%
      mutate(age_group = cut(age_years,
                             breaks = age_breaks,
                             labels = labs,
                             right = FALSE))

  }),

  tar_target(nhanes_lifecourse, command = {

    age_key <- tibble(age_group = levels(nhanes_filtered$age_group),
                      age_max = age_breaks[-1])

    age_key %>%
      expand_grid(SEQN = nhanes_filtered$SEQN) %>%
      left_join(nhanes_filtered) %>%
      rename(age_exam = age_years) %>%
      arrange(SEQN, age_group) %>%
      group_by(SEQN) %>%
      fill(gender, race_ethnicity, age_exam, matches("start$|stop$"),
           .direction = 'updown') %>%
      fill(smoking, .direction = 'up') %>%
      mutate(
        htn_jnc7 = case_when(
          is.na(htn_age_start) ~ htn_jnc7,
          htn_age_start > age_max ~ 'no',
          htn_age_start <= age_max ~ 'yes'
        ),
        diabetes = case_when(
          is.na(diabetes_age_start) ~ diabetes,
          diabetes_age_start > age_max ~ 'no',
          diabetes_age_start <= age_max ~ 'yes'
        ),

        smoking = case_when(
          age_max < smoking_age_start ~ "never",
          smoking_age_start < age_max & age_max <= age_exam ~ "current",
          TRUE ~ smoking
        ),
        smoking = case_when(
          smoking_age_stop < age_max & age_max <= age_exam ~ "former",
          TRUE ~ smoking
        )
      )

  }),


  tar_target(nhanes_lifecourse_imputed, command = {

    nhanes_wide <- nhanes_lifecourse %>%
      select(-age_max, -age_exam, -matches("start$|stop$")) %>%
      pivot_wider(names_from = age_group,
                  values_from = -c(age_group,
                                   SEQN,
                                   gender,
                                   race_ethnicity)) %>%
      ungroup() %>%
      select(-SEQN, -ends_with("0_18"))


    miceRanger(nhanes_wide)

  }, cue = tar_cue(mode = 'never')),

  tar_target(nhanes_analysis, command = {

    nhanes_imputed <- completeData(nhanes_lifecourse_imputed)

    nhanes_imputed_pooled <- nhanes_imputed %>%
      map_dfr(.f = ~ mutate(.x, id = seq(n()), .before = 1), .id = 'impute')

    age_levels <- c("18_25","25_30","30_35","35_40","40_45",
                    "45_50","50_55","55_60","60_65","65_70",
                    "70_75","75_80","80_Inf")

    age_suffix_re <- paste(age_levels, collapse = "|") %>%
      paste0("(", ., ")$")

    numerics <- nhanes_imputed_pooled %>%
      select(where(is.numeric)) %>%
      names() %>%
      str_remove(age_suffix_re)%>%
      str_remove("_$") %>%
      unique()

    nhanes_imputed_long <- nhanes_imputed_pooled %>%
      mutate(across(everything(), as.character)) %>%
      pivot_longer(
        # choose all columns that end with one of the age suffixes
        cols = matches(paste0("_", age_suffix_re)),
        # split the source column name into 2 new columns:
        #   measure = the part before the last "_<age>"
        #   age     = the captured age suffix
        names_to = c("measure", "age"),
        names_pattern = paste0("^(.*)_", age_suffix_re),
        values_to = "value"
      ) %>%
      mutate(
        age = factor(age, levels = age_levels)  # keep desired order
      )

    nhanes_imputed_long %>%
      pivot_wider(names_from = measure, values_from = value) %>%
      mutate(across(all_of(numerics), as.numeric))

  }),

  tar_target(
    fig_longitudinal,
    command = {

      tmp <- nhanes_analysis %>%
        filter(id == 3)

      ggplot(tmp, aes(x=age, y=bmi, group = impute, color=impute)) +
        geom_point() +
        geom_smooth(se=F)

      data_gg <- nhanes_analysis %>%
        select(impute, id, age, gender, race_ethnicity, where(is.numeric)) %>%
        as.data.table() %>%
        melt(id.vars = c('impute', 'id', 'age', 'gender', 'race_ethnicity')) %>%
        .[, age := str_extract(age, "^\\d\\d")]

      library(collapse)

      data_gg_collapsed <- data_gg %>%
        fgroup_by(age, gender, race_ethnicity, variable) %>%
        fsummarise(median = fmedian(value),
                   lower = fquantile(value, probs = 0.25),
                   upper = fquantile(value, probs = 0.75)) %>%
        split(by = c('variable'))

      out <- map(data_gg_collapsed, .f = ~ {

        ggplot(.x) +
          aes(x = age, y = median, ymin = lower, ymax = upper, color = gender) +
          geom_pointrange(position = position_dodge(width = 1/3)) +
          facet_wrap(~race_ethnicity) +
          labs(title = .x$variable[1])

      })



    }
  ),

  tar_target(
    within_slopes,
    command = {

      slope_smry <- nhanes_analysis %>%
        filter(id < 1000) %>%
        mutate(
          age_numeric = as.numeric(tstrsplit(age, split = "_")[[1]])
        ) %>%
        group_by(id) %>%
        nest() %>%
        summarize(
          slope_bmi = map_dbl(data, .f = ~ {
            10 * coef(lm(bmi~age_numeric, data = .x))['age_numeric']
          }),
          slope_bp_sys = map_dbl(data, .f = ~ {
            10 * coef(lm(bp_sys_mean~age_numeric, data = .x))['age_numeric']
          }),
          slope_bp_dia = map_dbl(data, .f = ~ {
            10 * coef(lm(bp_dia_mean~age_numeric, data = .x))['age_numeric']
          }),
          chol_total = map_dbl(data, .f = ~ {
            10 * coef(lm(chol_total~age_numeric, data = .x))['age_numeric']
          }),
          chol_hdl = map_dbl(data, .f = ~ {
            10 * coef(lm(chol_hdl~age_numeric, data = .x))['age_numeric']
          }),
          chol_ldl = map_dbl(data, .f = ~ {
            10 * coef(lm(chol_ldl~age_numeric, data = .x))['age_numeric']
          })
        ) %>%
        ungroup() %>%
        summarize(
          across(
            .cols = -id,
            .fns = list(..median = ~median(.x),
                        ..lwr = ~quantile(.x, probs = 1/4),
                        ..upr = ~quantile(.x, probs = 3/4))
          )
        )

      slope_smry %>%
        pivot_longer(everything()) %>%
        separate(col = 'name', into = c('variable', 'stat'),
                 sep = '_\\.\\.') %>%
        pivot_wider(names_from = stat, values_from = value)

    }
  )



) %>%
  tar_hook_before(
    hook = {source("conflicts.R")},
    names = everything()
  )
