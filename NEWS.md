# rTG 1.1.4
* new data set data_treetalkers: hourly dendrometer data of four trees from Slovenia
* new vignette "Dendrometer data: from hourly values to growth curves"
* new vignette "A complete example: does phloem grow earlier than xylem?"
* the other vignettes describe the changes since rTG 1.0.4, the meaning of the parameters and the residual bootstrap
* Richards function: the shape parameter nu has an upper limit (new argument richards_max_nu = 3), so growth is fastest when 37 % to 63 % of the final size is reached. Without the limit nu was larger than 10 in 11 of the 36 example series, and in 6 of them larger than 100. The curve then increased exponentially and stopped abruptly, and in two series it jumped from zero to 8 % and 13 % of the final size within one day, because a part of the equation was larger than the largest number in R. With the limit the cross-validated error is practically the same. Results of the method "richards" from rTG 1.1.0 to 1.1.2 should be repeated
* growth_cv(): the printed table has the new column relative_RMSE_cv, which can be used if the series differ in unit or size
* doy and width can be arrays, e.g. the result of tapply() or scale(). Previously the method "scam" failed with the message "non-conformable arrays"

# rTG 1.1.2
* post-process algorithm of the 'gam', 'brnn', 'hgam' and 'double_gompertz' methods: a decrease of the fitted curve could set it to zero late in the season, or at the first sampling dates of a series that does not start at zero. Now only small values at the beginning of the season are set to zero, and only in series that start close to zero. The processed curve never decreases. The problem is present in all previous versions, but it was mostly hidden by the zeros added before the first measurement. Since rTG 1.1.0, which adds zeros only where they are needed, it affected for example the 'brnn' curve of one oak in the example data. All curves of the example data that changed are now closer to the measurements, the others are the same

# rTG 1.1.1
* double Gompertz function: a component has to take at least three sampling intervals to grow from 5 % to 95 % of its size (new argument d_gom_min_intervals). In rTG 1.1.0, which selected the fit with the lowest residual sum of squares without this limit, one component was completed within a week in 6 of the 36 example series, which gave unrealistic growth rates. With the limit the cross-validated error is lower for the example data
* growth_phenology(): if growth had started before the first sampling, the days for the shares that were already reached on the first observed day (e.g. the onset of growth) and the duration are now NA. rTG 1.1.0 returned the first observed day instead. The new column share_at_start shows how much of the seasonal growth was already present on the first observed day
* growth_phenology(): doy_max_rate is NA if the largest increment is on the first or on the last observed day, because growth may have been faster outside the observed period
* growth_boot() and growth_cv(): a refit of the Gompertz function that does not succeed no longer starts the grid search for the initial parameters, which could take minutes for each replicate
* growth_boot(): no confidence interval is given for a phenological variable that is NA for the fitted curve, and the new column n shows in how many replicates the variable was known
* "mixed_gompertz": a model that did not converge is no longer returned as if it had. The table tree_effects has the same columns for all series

# rTG 1.1.0

## Changes that affect results
* zero observations at the beginning of the growing season: the new default add_zeros = "auto" adds them only to the series whose first measurement is zero or close to zero (not larger than add_zeros_threshold = 1 % of the largest measurement). For other series, e.g. phloem or xylem that was already growing at the first sampling, zeros before the first measurement do not describe the data. add_zeros = TRUE (or "always") and FALSE (or "never") work as before, so calls that state add_zeros explicitly give the same results as rTG 1.0.5
* Gompertz function: the initial parameter values are calculated from the data, so no parameter table and no grid search are needed. The grid search is used only if this does not result in a fit. The fitted curves are the same as in rTG 1.0.5, the calculation is faster
* double Gompertz function: the search for the initial parameters starts from values derived from the Gompertz function and selects the best of several fits; the asymptotes and rates of the two components (a1, a2, k1, k2) cannot be negative, and if the second component does not improve the fit, the function reduces to the Gompertz function (a2 = 0). Random combinations of the values from the d_gom_..._range arguments are used only if the Gompertz function cannot be fitted either. The results no longer depend on random numbers and the residual sum of squares is never higher than in rTG 1.0.5 for the example data

## New fitting methods
* "logistic", "richards" and "weibull" functions, with initial values calculated from the data
* "custom": a user-defined function, see the arguments custom_formula and custom_start
* "scam": monotone increasing spline (shape constrained additive model), which needs no post-processing
* "hgam" and "mixed_gompertz": hierarchical models for series that consist of several trees (new argument tree_var). One curve is fitted for the series together with the deviations of the trees

## New functions
* growth_phenology(): onset, cessation and duration of growth, the days on which selected shares of the seasonal growth are reached, and the maximum growth rate with its timing
* growth_cv(): cross-validated comparison of the fitting methods (leave-one-date-out or k-fold)
* growth_boot(): bootstrap confidence bands of the fitted curves and confidence intervals of phenology
* prepare_growth_data(): converts dates and date-times to the day of the year, aggregates sub-daily measurements to daily values and supports seasons that cross the New Year
* print() and predict() methods for the output of XPSgrowth(); plot() has three types: "series" (new default: one panel for each series with the measurements and the curves of all methods), "methods" (the plot of the previous versions) and "rate"

## New output elements and arguments of XPSgrowth()
* daily (fitted curves with one value per day and the daily growth rate), parameters (parameters and standard errors of all parametric methods in one table), models (fitted model objects), data, settings, and for the hierarchical methods tree_effects and daily_trees
* seed: reproducible results for the methods that use random numbers
* keep_models, progress, fitted_save_dir, add_zeros_threshold, d_gom_best_of, mixed_random

## Other changes
* brnn and minpack.lm are imported and no longer attached with the package (Depends). Scripts that call functions of these two packages directly need library(brnn) or library(minpack.lm)
* knitr is no longer imported; scam and nlme are new imports
* NAMESPACE is generated with roxygen2
* three vignettes and an extended README

# rTG 1.0.5
This is a bug-fix release. The fitted curves of the 'gam' and 'brnn' methods are the same as in rTG 1.0.4.

* double Gompertz: the search for the initial parameters now draws the 10,000 parameter combinations directly. Previously a table with 25^6 combinations (about 11 GB of memory) was created first, so the method, which is also one of the default fitting methods, failed on computers with less memory. Ranges with fewer than 25 values are now accepted
* double Gompertz: manually defined parameters (d_gom_a1, ..., d_gom_k2, or the corresponding columns of the parameter table) are now used. Previously they were ignored and the search algorithm was always applied
* the tables gompertz_model_parameters and double_gompertz_model_parameters now have one row for each fitted series. Previously rows could be overwritten when some series were fitted with the manually defined parameters and others with the search algorithm
* the results no longer depend on the unit of width (e.g. micrometres or millimetres). The check that prevents fitting a straight line is now based on the explained variance (a fit is discarded if it explains less than 0.1 % of the variance), and the thresholds of the post-process algorithm are relative to the fitted curve. Previously, series with small numerical values were discarded, some of them without any message
* a fit that is discarded as a straight line is now followed by the search for the initial parameters, the same as a fit that fails
* summary(): RMSE is now calculated on the measurements only. Previously the zeros added at the beginning of the growing season were included, which made RMSE too low. The previous values are available with summary(x, include_added_zeros = TRUE)
* a series that cannot be fitted no longer stops the calculation. It is skipped, reported with a warning and listed in the new output element 'failed'. This also applies to series where all width values are equal, e.g. a tree without growth
* add_zeros = TRUE now works for series that start on the first day of the year (no zeros are added to such series)
* the post-process algorithm of the 'brnn' and 'double_gompertz' methods no longer fails when a fitted curve decreases at the first observation
* the post-process algorithm is now applied to all Gompertz and double Gompertz fits. Previously it depended on whether the initial parameters were defined manually or found by the search algorithm
* input data: tibbles are accepted; ID variables are converted to the series key in the same way in data_trees and in the parameter table (previously a numeric ID such as 100000 could result in different keys); missing values are checked only in the ID variables, doy and width; the arguments fitting_method and add_zeros_before are checked before the first model is fitted
* the citation of the package is corrected (author names, title, volume)
* documentation: the Gompertz and double Gompertz equations are described, the description of the data sets, the output and the search arguments is corrected

# rTG 1.0.4
* new functionality now allows analyses to be performed without the parameter table. In this case, random (reasonable) parameter values are assigned
* a new check ensures that all instances in data_trees also have corresponding parameters in the 'parameters' table

# rTG 1.0.3
* minor bug was removed related to the definition of sequence parameters 
* additional checks were implemented to prevent fitting s straight line
* new output elements were added to the XPSgrowth(), i.e. tables with model parameters for Gompertz and double Gompertz functions

# rTG 1.0.2
* Dobule Gompertz function is implemented as an alternative option for model fitting

# rTG 1.0.1
* dendrometer data is added (see data_dendrometers)
* new examples are added to the XPSgrowth() description
* minor modifications allow for more flexible input data structures
* slightly modified default values of the XPSgrowth() arguments

# rTG 1.0.0
* The post processing algorithm is improved according to the suggestion from reviewers
* the generic plot() is now improved, so artificial points are labeled so it can be separated from raw data
* temporary citation is added
* there was a NOTE on CRAN check machine due to missing knitr dependency, which is now added to NAMESPACE
* rTG version is changed to 1.0.0 since this is now the first revised version of our package

# rTG 0.2.2
* This is the first (fixed) submission of rTG 

# rTG 0.2.1
* This is the first submission of rTG 
