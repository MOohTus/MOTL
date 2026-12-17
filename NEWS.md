---

editor_options: 
  markdown: 
    wrap: 72
---

# MOTL 0.99.2

## Bug fixes

* `intercepts_calculation()`:

  * works without error for Poisson data
  
  * error from Inf and -Inf values are still catch but the error message is also catch

## Main changes

* New functions ()

* Use MOFA2 accessors instead of `@` 

* Only one function to read external files instead of many

* Functions which were saving files return object and saving is control with a parameter

* Documentation was check and extended: new documentation on how to create is how learning dataset and use it

## New functions

- `initLearningModel()` to wrap the four learning model initialisation steps (`Tau_init()`, `TauLn_calculation()`, `WSq_calculation()` and `W0_calculation()`) into a single call. It returns a named list `Lrn_init` instead of modifying MOFA2 object.

- `readExpectationFiles()` to read pre-computed expectation files (`Tau`, `TauLn`, `W0` and `WSq`) useful when user don't want to use **MT** (i.e. `LrnSimple = FALSE`). It return a named list `Fctrzn_expectations` used by the `initLearningModel()` function.

- as.mofa

- `get_default_TL_opts()` to get default options to run MOTL (i.e. `transferLearning_function()`)

- new data object also

## DESCRIPTION file

- Remove `base` from `Imports`

- Remove `dplyr` from `Imports` and use `base:match()` instead of `dplyr::left_join()`

- Fixed `BugReports` field: now contains a single URL

## Documentation

- Examples in `transferLearning_function()` are now runnable (remove `dontrun{}`)

- Roxygen blocks moved outside of functions

## Code changes

* `initTransferLearningParamaters()`:
    
    * The `Fctrzn` argument is replaced by `Lrn_init` (output of `initLearningModel()`)
    
    * Direct slot access (`@`) on the MOFA2 object is no longer used.

* `transferLearning_function()`:

    * `Fctrzn` argument removed
    
    * ZMu initialisation now uses `TL_param$Fctrzn_Lrn_Z` instead of `Fctrzn`
    
    * Added `verbose` argument (default `TRUE`) to control messages
    
    * `outputDir` now defaults to `NULL` (no file written) - pass a directory path to save `TL_data.rds`
    
    * removed trailing `rm()` and `invisible(gc())` calls

* `intercepts_calculation()`:

    * now returns the `EstimatedIntercepts` list instead of `NULL`

    * `FctrznDir` defaults to `NULL` (no file written) - pass a directory path to save `EstimatedIntercepts.rds`
    
    * Now uses MOFA2 accessors (`views_names()`, `get_default_model_options()`, `get_dimensions()`, `get_expectations()`) instead of `@`.
    
* `W0_calculation()`:
    
    * `LrnFctrnDir` argument replaced by `EstInts` (the object returned by `intercepts_calculation()`) 
    
    * Function doesn't read a file any more, retrieve information from `EstInts`

* `TauLn_calculation()`: 

    * takes `Tau` from `Expectations` as arguments instead of reading from `Fctrzn@expectations` or CSV files directly
    
* `WSq_calculation()`:

    * now takes `Expectations` as argument
    
    * Function doesn't read a file any more, retrieve information from `Expectations`
    
    * `MOFA2::get_expectations()` instead of `@`

* `Tau_init()`:

    * `InputModel` argument replaced by `Expectations`
    
    * no longer reads the HDF5 file directly - retrieve `Tau` from `Expectations`

* added `verbose` argument (default `FALSE`) to `preprocessCountsData()`, `TargetDataPreparation()`, `initTransferLearningParamaters()`

* `Tau_calculation()`, `Tau_init()`, `TauLn_calculation()`, `WSq_calculation()`, `W0_calculation()` are now internal functions


# MOTL 0.99.1

- Submission of MOTL round two (new way of submission)

# MOTL - 0.99.0

- MOTL is ready for Bioconductor submission.

# MOTL - 0.0.0

## Version before the R packaging

- Work published in Genome Biology - 2025 <https://genomebiology.biomedcentral.com/articles/10.1186/s13059-025-03675-7>

- Paper related github: <https://github.com/david-hirst/MOTL>

- Users can find scripts, codes and results of the paper in this repository.
