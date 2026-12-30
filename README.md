
<!-- README.md is generated from README.Rmd. Please edit that file -->

# rTG

rTG (radial Tree Growth) is an R package for the analysis of seasonal
radial tree growth, such as xylem and phloem formation measured on
microcores, or dendrometer measurements. It fits and compares different
types of growth curves and calculates the timing and rate of growth from
them.

## Installation

``` r
install.packages("rTG") # from CRAN
devtools::install_github("jernejjevsenak/rTG") # current version under development from GitHub
```

## Example

`XPSgrowth()` fits the selected methods to each series, i.e. to each
combination of the ID variables.

``` r
library(rTG)
data(data_trees)

spruce <- data_trees[data_trees$Species == "PCAB" & data_trees$Tissue == "XYLEM" &
                       data_trees$Tree %in% c("1", "2", "3"), ]

simulation <- XPSgrowth(spruce,
                        ID_vars = c("Species", "Tissue", "Site", "Year", "Tree"),
                        fitting_method = c("gompertz", "gam", "brnn"),
                        unified_parameters = TRUE,
                        gam_k = 10, gam_sp = 0.5, brnn_neurons = 3,
                        seed = 1, progress = FALSE)

plot(simulation)
```

<img src="man/figures/README-example-1.png" width="100%" />

The timing and rate of growth are calculated from the fitted curves:

``` r
growth_phenology(simulation, methods = "gompertz")[, c("key", "total", "onset",
                                                        "cessation", "duration",
                                                        "doy_max_rate")]
#>                     key    total    onset cessation duration doy_max_rate
#> 1 PCAB_XYLEM_PAN_2011_1  45.5025 113.4315  238.9068 125.4753        150.5
#> 2 PCAB_XYLEM_PAN_2011_2 104.6932 114.5085  271.0265 156.5180        193.5
#> 3 PCAB_XYLEM_PAN_2011_3 116.0932 116.5676  268.4880 151.9204        183.5
```

## Main functions

| function                           | purpose                                                                                                                                                |
|:-----------------------------------|:-------------------------------------------------------------------------------------------------------------------------------------------------------|
| `XPSgrowth()`                      | fits Gompertz, double Gompertz, logistic, Richards, Weibull and user-defined functions, GAM, monotone splines, neural networks and hierarchical models |
| `plot()`, `summary()`, `predict()` | fitted curves, RMSE and daily values                                                                                                                   |
| `growth_phenology()`               | onset, cessation and duration of growth, maximum growth rate and its timing                                                                            |
| `growth_cv()`                      | cross-validated comparison of the fitting methods                                                                                                      |
| `growth_boot()`                    | bootstrap confidence bands of the curves and confidence intervals of phenology                                                                         |
| `prepare_growth_data()`            | converts dates and sub-daily measurements to the day of the year                                                                                       |

## Vignettes

| vignette | content |
|:---|:---|
| `vignette("rTG")` | getting started |
| `vignette("complete-example")` | a complete analysis: does phloem grow earlier than xylem? |
| `vignette("dendrometers")` | from hourly dendrometer data to growth curves |
| `vignette("phenology-validation-uncertainty")` | timing and rate of growth, cross-validation and confidence bands |
| `vignette("fitting-methods")` | all fitting methods and hierarchical models |

## Citation

Jevšenak, J., Gričar, J., Rossi, S., Prislan, P., 2022. Modelling
seasonal dynamics of secondary growth in R. Ecography 2022, e06030.
<https://doi.org/10.1111/ecog.06030>

## Authors

- **Jernej Jevšenak**
