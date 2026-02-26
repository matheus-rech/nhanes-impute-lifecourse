
<!-- README.md is generated from README.Rmd. Please edit that file -->

# nhanes-impute-lifecourse

This project uses random forests to generate imputed values of NHANES
participant’s data over the span of an average adult life (i.e., ages 18
through 80).

## Reproducing the results

**Step 1**: Starting from Rstudio, run the code below in your console
after adjusting the value of `destdir`

``` r

usethis::create_from_github("perisphere-rwe/nhanes-impute-lifecourse", 
                            destdir = "where/you/want/this/project")
```

This should generate the project at the `destdir` you provide.

**Step 2**: Review the `packages.R` file and install any needed
packages.

**Step 3**: Run `targets::tar_make()` in your console to run the
pipeline. Note: this may take awhile as the imputation procedure is
computationally intensive.
