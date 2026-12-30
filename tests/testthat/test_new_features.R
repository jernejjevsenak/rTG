# Tests of the functions and options added in rTG 1.1.0

test_that("the Gompertz function is fitted without a parameter table or a grid search", {

  temp_data <- select_trees("PCAB", "XYLEM", c("1", "2"))

  simulation_1 <- quiet_fit(temp_data, ID_vars = ID_trees,
                            fitting_method = "gompertz", post_process = FALSE,
                            seed = 1)

  # the initial values come from the data
  expect_equal(nrow(simulation_1$gompertz_initial_parameters), 2)
  expect_equal(nrow(simulation_1$gompertz_model_parameters), 2)

  cf <- simulation_1$gompertz_model_parameters[1, ]
  temp_fitted <- simulation_1$fitted[simulation_1$fitted$key == cf$ID, ]

  expect_equal(temp_fitted$width_pred,
               cf$a * exp(-exp(cf$b - cf$k * temp_fitted$doy)), tolerance = 1e-8)

  # the same optimum is found from other initial values
  simulation_2 <- quiet_fit(temp_data, ID_vars = ID_trees,
                            fitting_method = "gompertz", post_process = FALSE,
                            unified_parameters = TRUE,
                            gom_a = 100, gom_b = 6, gom_k = 0.04)

  expect_equal(nrow(simulation_2$gompertz_initial_parameters), 0)
  expect_equal(simulation_2$fitted$width_pred, simulation_1$fitted$width_pred,
               tolerance = 1e-4)

  # search_initial_gom = FALSE: only the manual values are used
  expect_error(
    quiet_fit(temp_data, ID_vars = ID_trees, fitting_method = "gompertz",
              unified_parameters = TRUE, gom_a = 1e6, gom_b = 2000, gom_k = 10,
              search_initial_gom = FALSE),
    "all trials to fit the data failed")
})

test_that("the double Gompertz search does not depend on random numbers", {

  temp_data <- select_trees("FASY", "XYLEM", c("1", "2"))

  simulation_1 <- quiet_fit(temp_data, ID_vars = ID_trees, seed = 1,
                            fitting_method = c("gompertz", "double_gompertz"))
  simulation_2 <- quiet_fit(temp_data, ID_vars = ID_trees, seed = 99,
                            fitting_method = c("gompertz", "double_gompertz"))

  expect_equal(simulation_1$fitted$width_pred, simulation_2$fitted$width_pred)

  # the two components can not be negative
  cf <- simulation_1$double_gompertz_model_parameters
  expect_true(all(unlist(cf[, c("a1", "a2", "k1", "k2", "b1", "b2")]) >= 0))

  # six parameters fit at least as well as three (on the data used for
  # fitting, i.e. with the added zeros)
  s1 <- as.data.frame(summary(simulation_1, include_added_zeros = TRUE))
  expect_true(all(s1$RMSE[s1$method == "double_gompertz"] <=
                    s1$RMSE[s1$method == "gompertz"] * 1.0001))

  # the parameters are also in the long table
  long <- simulation_1$parameters
  expect_equal(long$estimate[long$key == cf$ID[1] & long$method == "double_gompertz" &
                               long$parameter == "b2"], cf$b2[1])
  expect_equal(colnames(long), c(ID_trees, "key", "method", "parameter",
                                 "estimate", "std_error"))
})

test_that("the double Gompertz function reduces to Gompertz if the second component does not help", {

  # for this series the second component can not be estimated
  temp_data <- select_trees("FASY", "PHLOEM", "3")

  # (without the limit on the rate of the components)
  simulation <- quiet_fit(temp_data, ID_vars = ID_trees,
                          fitting_method = c("gompertz", "double_gompertz"),
                          d_gom_min_intervals = 0)

  expect_equal(nrow(simulation$failed), 0)

  cf <- simulation$double_gompertz_model_parameters
  gom <- simulation$gompertz_model_parameters

  expect_equal(cf$a2, 0)
  expect_equal(cf$a1, gom$a)
  expect_equal(cf$b1, exp(gom$b))
  expect_equal(cf$k1, gom$k)

  # the two curves are the same, and double_gompertz() reproduces them
  expect_equal(simulation$fitted$width_pred[simulation$fitted$method == "double_gompertz"],
               simulation$fitted$width_pred[simulation$fitted$method == "gompertz"])

  x <- simulation$fitted[simulation$fitted$method == "double_gompertz", ]
  expect_equal(double_gompertz(x$doy, a1 = cf$a1, b1 = cf$b1, k1 = cf$k1,
                               a2 = cf$a2, b2 = cf$b2, k2 = cf$k2),
               x$width_pred, tolerance = 1e-6)
})

test_that("the components of the double Gompertz function are not faster than the sampling", {

  # weekly samples: at least 21 days from 5 % to 95 %
  max_rate <- rTG:::.double_gompertz_max_rate(seq(80, 283, by = 7), 3)
  growth_days <- (log(-log(0.05)) - log(-log(0.95))) / max_rate

  expect_equal(growth_days, 21)
  expect_equal(rTG:::.double_gompertz_max_rate(c(80, 80, 87, 87), 3), max_rate)
  expect_equal(rTG:::.double_gompertz_max_rate(seq(80, 283, by = 7), 0), Inf)

  # in rTG 1.1.0 one component of these two series was a jump between two dates
  temp_data <- rbind(select_trees("PCAB", "XYLEM", c("3", "6")),
                     select_trees("QUPU", "XYLEM", "5"))

  simulation <- quiet_fit(temp_data, ID_vars = ID_trees,
                          fitting_method = c("gompertz", "double_gompertz"))

  cf <- simulation$double_gompertz_model_parameters

  for (i in cf$ID){

    dates <- simulation$data$doy[simulation$data$key == i &
                                   simulation$data$note == "raw measurement"]
    limit <- rTG:::.double_gompertz_max_rate(dates, 3)

    expect_true(all(unlist(cf[cf$ID == i, c("k1", "k2")]) <= limit * 1.000001))
  }

  # still not worse than the Gompertz function
  s1 <- as.data.frame(summary(simulation, include_added_zeros = TRUE))
  expect_true(all(s1$RMSE[s1$method == "double_gompertz"] <=
                    s1$RMSE[s1$method == "gompertz"] * 1.0001))

  # the limit can be changed, and refits use the limit of the complete series
  no_limit <- quiet_fit(temp_data, ID_vars = ID_trees, d_gom_min_intervals = 0,
                        fitting_method = "double_gompertz")
  expect_gt(max(growth_phenology(no_limit)$max_rate),
            max(growth_phenology(simulation, methods = "double_gompertz")$max_rate))

  temp_parameters <- rTG:::.refit_parameters(simulation, cf$ID[1], "double_gompertz")
  expect_equal(temp_parameters$.max_rate, max_rate, tolerance = 0.01)

  expect_error(quiet_fit(temp_data, ID_vars = ID_trees, d_gom_min_intervals = -1,
                         fitting_method = "double_gompertz"), "d_gom_min_intervals")
})

test_that("zero observations are added only where the first measurement is close to zero", {

  # the first measurement of FASY is 0, of QUPU 13 % of the largest one
  temp_data <- rbind(select_trees("FASY", "XYLEM", "1"),
                     select_trees("QUPU", "XYLEM", "1"))

  n_zeros <- function(x){
    tapply(x$data$note == "added zero", x$data$key, sum)[unique(x$data$key)]
  }

  fit_gam <- function(...){
    quiet_fit(temp_data, ID_vars = ID_trees, fitting_method = "gam",
              unified_parameters = TRUE, gam_k = 10, gam_sp = 0.5, ...)
  }

  simulation <- fit_gam()
  expect_equal(as.numeric(n_zeros(simulation)), c(75, 0))
  expect_equal(unname(simulation$settings$zeros_added), c(TRUE, FALSE))
  expect_equal(simulation$settings$add_zeros, "auto")

  # as in the previous versions
  expect_equal(as.numeric(n_zeros(fit_gam(add_zeros = "always"))), c(75, 86))
  expect_equal(as.numeric(n_zeros(fit_gam(add_zeros = TRUE))), c(75, 86))
  expect_equal(as.numeric(n_zeros(fit_gam(add_zeros = "never"))), c(0, 0))
  expect_equal(as.numeric(n_zeros(fit_gam(add_zeros = FALSE))), c(0, 0))

  # a larger threshold
  expect_equal(as.numeric(n_zeros(fit_gam(add_zeros_threshold = 0.2))), c(75, 86))

  expect_error(fit_gam(add_zeros = "sometimes"), "add_zeros")
  expect_error(fit_gam(add_zeros_threshold = -1), "add_zeros_threshold")
})

test_that("the argument seed gives reproducible results", {

  temp_data <- select_trees("PCAB", "XYLEM", "1")

  fit_brnn <- function(seed){
    quiet_fit(temp_data, ID_vars = ID_trees, fitting_method = "brnn",
              unified_parameters = TRUE, brnn_neurons = 3, seed = seed)
  }

  expect_equal(fit_brnn(5)$fitted$width_pred, fit_brnn(5)$fitted$width_pred)

  # the same as set.seed() before the call
  set.seed(5)
  simulation <- fit_brnn(NULL)
  expect_equal(simulation$fitted$width_pred, fit_brnn(5)$fitted$width_pred)
})

test_that("the output contains daily curves, parameters and models", {

  temp_data <- select_trees("PCAB", "XYLEM", c("1", "2"))

  simulation <- quiet_fit(temp_data, ID_vars = ID_trees,
                          fitting_method = c("gompertz", "gam"),
                          unified_parameters = TRUE, gam_k = 10, gam_sp = 0.5)

  # one value for each day of the series
  daily <- simulation$daily
  temp_daily <- daily[daily$key == "PCAB_XYLEM_PAN_2011_1" & daily$method == "gam", ]

  expect_equal(temp_daily$doy, 1:max(temp_data$doy[temp_data$Tree == "1"]))
  expect_equal(temp_daily$rate[-1], diff(temp_daily$width_pred))
  expect_true(all(diff(temp_daily$width_pred) >= 0))
  expect_true(all(ID_trees %in% colnames(daily)))

  # the daily curve of the Gompertz function agrees with the fitted values
  temp_fitted <- simulation$fitted[simulation$fitted$key == "PCAB_XYLEM_PAN_2011_1" &
                                     simulation$fitted$method == "gompertz", ]
  temp_daily <- daily[daily$key == "PCAB_XYLEM_PAN_2011_1" & daily$method == "gompertz", ]

  expect_equal(temp_daily$width_pred[match(temp_fitted$doy, temp_daily$doy)],
               temp_fitted$width_pred, tolerance = 1e-8)

  # models
  expect_equal(names(simulation$models), c("gompertz", "gam"))
  expect_s3_class(simulation$models$gompertz[["PCAB_XYLEM_PAN_2011_1"]], "nls")
  expect_s3_class(simulation$models$gam[["PCAB_XYLEM_PAN_2011_2"]], "gam")

  simulation_small <- quiet_fit(temp_data, ID_vars = ID_trees,
                                fitting_method = "gompertz", keep_models = FALSE)
  expect_equal(length(simulation_small$models), 0)

  # predict
  expect_equal(predict(simulation), daily)

  prediction <- predict(simulation, doy = c(150.5, 1000),
                        keys = "PCAB_XYLEM_PAN_2011_1", methods = "gompertz")

  cf <- simulation$gompertz_model_parameters[1, ]
  expect_equal(nrow(prediction), 2)
  expect_equal(prediction$width_pred[1], cf$a * exp(-exp(cf$b - cf$k * 150.5)),
               tolerance = 1e-3)
  expect_true(is.na(prediction$width_pred[2]))

  # print and plot
  expect_output(print(simulation), "Fitted series by method")
  expect_s3_class(plot(simulation), "ggplot")
  expect_s3_class(plot(simulation, type = "methods"), "ggplot")
  expect_s3_class(plot(simulation, type = "rate", methods = "gam"), "ggplot")
  expect_error(plot(simulation, keys = "unknown"), "no fitted values")

  # the progress bar can be switched off
  expect_silent(suppressWarnings(
    XPSgrowth(temp_data, ID_vars = ID_trees, fitting_method = "gompertz",
              progress = FALSE)))
})

test_that("logistic, Richards, Weibull, monotone spline and user-defined functions are fitted", {

  temp_data <- select_trees("PCAB", "XYLEM", c("1", "2"))

  simulation <- quiet_fit(temp_data, ID_vars = ID_trees, post_process = FALSE,
                          fitting_method = c("logistic", "richards", "weibull",
                                             "scam", "custom"),
                          custom_formula = width ~ a * (1 - exp(-k * doy))^m,
                          custom_start = list(a = 100, k = 0.02, m = 20))

  expect_equal(nrow(simulation$failed), 0)
  expect_equal(nrow(unique(simulation$fitted[, c("key", "method")])), 10)

  parameter <- function(method, name){
    simulation$parameters$estimate[simulation$parameters$key == "PCAB_XYLEM_PAN_2011_1" &
                                     simulation$parameters$method == method &
                                     simulation$parameters$parameter == name]
  }

  fitted_values <- function(method){
    simulation$fitted[simulation$fitted$key == "PCAB_XYLEM_PAN_2011_1" &
                        simulation$fitted$method == method, ]
  }

  # the reported parameters describe the fitted curves
  x <- fitted_values("logistic")
  expect_equal(x$width_pred, parameter("logistic", "a") /
                 (1 + exp(-parameter("logistic", "k") * (x$doy - parameter("logistic", "t0")))),
               tolerance = 1e-8)

  x <- fitted_values("richards")
  expect_equal(x$width_pred, parameter("richards", "a") *
                 (1 + parameter("richards", "nu") *
                    exp(-parameter("richards", "k") * (x$doy - parameter("richards", "t0"))))^
                 (-1 / parameter("richards", "nu")), tolerance = 1e-8)

  x <- fitted_values("weibull")
  expect_equal(x$width_pred, parameter("weibull", "a") *
                 (1 - exp(-(x$doy / parameter("weibull", "b"))^parameter("weibull", "c"))),
               tolerance = 1e-8)

  x <- fitted_values("custom")
  expect_equal(x$width_pred, parameter("custom", "a") *
                 (1 - exp(-parameter("custom", "k") * x$doy))^parameter("custom", "m"),
               tolerance = 1e-8)

  # the monotone spline does not decrease
  x <- simulation$daily[simulation$daily$method == "scam" &
                          simulation$daily$key == "PCAB_XYLEM_PAN_2011_1", ]
  expect_true(all(diff(x$width_pred) >= -1e-8))

  # Richards with four parameters fits at least as well as logistic (on the
  # data used for fitting, i.e. with the added zeros)
  s1 <- as.data.frame(summary(simulation, include_added_zeros = TRUE))
  expect_true(all(s1$RMSE[s1$method == "richards"] <=
                    s1$RMSE[s1$method == "logistic"] * 1.001))

  expect_error(quiet_fit(temp_data, ID_vars = ID_trees, fitting_method = "custom"),
               "custom_formula")
  expect_error(quiet_fit(temp_data, ID_vars = ID_trees, fitting_method = "custom",
                         custom_formula = y ~ a * x, custom_start = list(a = 1)),
               "width as the response")
})

test_that("hierarchical models fit the series and the deviations of trees", {

  temp_data <- data_trees[data_trees$Species == "PCAB" & data_trees$Tissue == "XYLEM", ]
  ID_series <- c("Species", "Tissue", "Site", "Year")

  simulation <- quiet_fit(temp_data, ID_vars = ID_series, tree_var = "Tree",
                          fitting_method = c("hgam", "mixed_gompertz", "gam"),
                          unified_parameters = TRUE, gam_k = 10, gam_sp = 0.5)

  expect_equal(nrow(simulation$failed), 0)
  expect_equal(unique(simulation$fitted$key), "PCAB_XYLEM_PAN_2011")
  expect_true("width_pred_group" %in% colnames(simulation$fitted))

  # zeros are added for each tree
  expect_equal(sum(simulation$data$note == "added zero"), 6 * 75)

  # tree-level curves describe the measurements better than one common curve
  s1 <- as.data.frame(summary(simulation))
  expect_lt(s1$RMSE[s1$method == "hgam"], s1$RMSE[s1$method == "gam"])
  expect_lt(s1$RMSE[s1$method == "mixed_gompertz"], s1$RMSE[s1$method == "gam"])

  # the curve of the series and the curves of the trees
  expect_equal(sort(unique(simulation$daily$method)), c("gam", "hgam", "mixed_gompertz"))
  expect_equal(sort(unique(simulation$daily_trees$tree)), as.character(1:6))
  expect_equal(nrow(simulation$tree_effects), 6)
  expect_equal(simulation$parameters$parameter[simulation$parameters$method == "mixed_gompertz"],
               c("a", "b", "k"))

  # the common curve is the same for all trees
  x <- simulation$fitted[simulation$fitted$method == "hgam" & simulation$fitted$doy == 150, ]
  expect_equal(length(unique(round(x$width_pred_group, 8))), 1)
  expect_gt(length(unique(round(x$width_pred, 8))), 1)

  expect_s3_class(growth_phenology(simulation), "data.frame")

  expect_error(quiet_fit(temp_data, ID_vars = ID_series, fitting_method = "hgam"),
               "tree_var")
  expect_error(quiet_fit(temp_data, ID_vars = ID_trees, tree_var = "Tree",
                         fitting_method = "hgam"), "tree_var should not be one of the ID_vars")
  expect_error(quiet_fit(temp_data, ID_vars = ID_series, tree_var = "Tree",
                         fitting_method = "mixed_gompertz", mixed_random = "z"),
               "mixed_random")
})

test_that("growth_phenology() returns the timing and rate of growth", {

  # measurements without error from a known Gompertz function
  doy <- seq(80, 300, by = 5)
  temp_data <- data.frame(tree = "A", doy = doy,
                          width = 100 * exp(-exp(8 - 0.05 * doy)))

  simulation <- quiet_fit(temp_data, ID_vars = "tree",
                          fitting_method = c("gompertz", "scam"),
                          add_zeros = "never", post_process = FALSE)

  phenology <- growth_phenology(simulation)

  expect_equal(nrow(phenology), 2)
  expect_true(all(c("tree", "key", "method", "total", "onset", "cessation",
                    "duration", "max_rate", "doy_max_rate", "doy_5", "doy_50",
                    "doy_95", "asymptote", "share_of_asymptote") %in%
                    colnames(phenology)))

  gom <- phenology[phenology$method == "gompertz", ]
  total <- 100 * exp(-exp(8 - 0.05 * 300))
  day_of_share <- function(p){(8 - log(-log(p * total / 100))) / 0.05}

  expect_equal(gom$total, total, tolerance = 1e-6)
  expect_equal(gom$doy_50, day_of_share(0.5), tolerance = 1e-3)
  expect_equal(gom$onset, day_of_share(0.05), tolerance = 1e-3)
  expect_equal(gom$cessation, day_of_share(0.95), tolerance = 1e-3)
  expect_equal(gom$duration, gom$cessation - gom$onset)

  # the largest rate of the Gompertz function is a * k / e on day b / k
  expect_equal(gom$max_rate, 100 * 0.05 / exp(1), tolerance = 1e-3)
  expect_equal(gom$doy_max_rate, 8 / 0.05, tolerance = 0.01)
  expect_equal(gom$asymptote, 100, tolerance = 1e-6)
  expect_equal(gom$share_of_asymptote, total / 100, tolerance = 1e-6)

  # the monotone spline gives similar dates and has no asymptote
  spline <- phenology[phenology$method == "scam", ]
  expect_lt(abs(spline$doy_50 - gom$doy_50), 2)
  expect_true(is.na(spline$asymptote))

  # other definitions
  phenology_2 <- growth_phenology(simulation, thresholds = c(0.1, 0.9),
                                  onset = 0.1, cessation = 0.9, methods = "gompertz")

  expect_equal(nrow(phenology_2), 1)
  expect_equal(phenology_2$onset, phenology_2$doy_10)
  expect_equal(phenology_2$cessation, phenology_2$doy_90)

  expect_error(growth_phenology(simulation, thresholds = c(0, 0.5)), "thresholds")
  expect_error(growth_phenology(simulation, onset = 0.9, cessation = 0.1), "onset")
  expect_error(growth_phenology(list()), "XPSgrowth")

  # the helper for one curve
  expect_equal(rTG:::.day_of_value(c(1, 2, 3), c(0, 10, 20), 5), 1.5)
  expect_true(is.na(rTG:::.day_of_value(c(1, 2, 3), c(0, 10, 20), 30)))
})

test_that("growth_cv() compares the methods with cross-validation", {

  temp_data <- select_trees("PCAB", "XYLEM", c("1", "2"))

  simulation <- quiet_fit(temp_data, ID_vars = ID_trees,
                          fitting_method = c("gompertz", "gam"),
                          unified_parameters = TRUE, gam_k = 10, gam_sp = 0.5)

  validation <- growth_cv(simulation)

  expect_s3_class(validation, "xpsg_cv")
  expect_equal(nrow(validation$summary), 4)
  expect_equal(colnames(validation$summary),
               c("key", "method", "n", "RMSE", "RMSE_cv", "n_failed"))
  expect_equal(validation$summary$n, c(26, 26, 25, 25))
  expect_equal(sum(validation$summary$n_failed), 0)

  # predictions for all measurements, each sampling date is one fold
  expect_equal(nrow(validation$predictions), 2 * (26 + 25))
  expect_false(anyNA(validation$predictions$width_cv))

  # the error of the predictions is larger than the error of the fitted values
  expect_true(all(validation$summary$RMSE_cv > validation$summary$RMSE))

  s1 <- as.data.frame(summary(simulation))
  expect_equal(validation$summary$RMSE, s1$RMSE[match(
    paste(validation$summary$key, validation$summary$method), paste(s1$key, s1$method))])

  expect_output(print(validation), "leave-one-date-out")
  expect_s3_class(plot(validation), "ggplot")

  # k-fold cross-validation is reproducible with a seed
  validation_5a <- growth_cv(simulation, k = 5, seed = 2, methods = "gompertz")
  validation_5b <- growth_cv(simulation, k = 5, seed = 2, methods = "gompertz")

  expect_equal(validation_5a$summary, validation_5b$summary)
  expect_equal(sort(unique(validation_5a$predictions$fold)), 1:5)
  expect_equal(unique(validation_5a$summary$method), "gompertz")

  expect_error(growth_cv(simulation, k = 1), "k should be")
  expect_error(growth_cv(simulation, keys = "unknown"), "no fitted series")
})

test_that("growth_boot() gives confidence bands and intervals", {

  temp_data <- select_trees("PCAB", "XYLEM", "1")

  simulation <- quiet_fit(temp_data, ID_vars = ID_trees,
                          fitting_method = c("gompertz", "gam"),
                          unified_parameters = TRUE, gam_k = 10, gam_sp = 0.5)

  uncertainty <- growth_boot(simulation, n_boot = 20, seed = 1, progress = FALSE)

  expect_s3_class(uncertainty, "xpsg_boot")
  expect_equal(uncertainty$replicates$n_boot, c(20, 20))
  expect_true(all(uncertainty$replicates$n_fitted >= 15))

  # the band of each method covers the whole season
  bands <- uncertainty$bands
  expect_equal(nrow(bands), nrow(simulation$daily))
  expect_equal(bands$width_pred, simulation$daily$width_pred)
  expect_true(all(bands$lower <= bands$upper))
  expect_gt(mean(bands$width_pred >= bands$lower - 1e-8 &
                   bands$width_pred <= bands$upper + 1e-8), 0.9)

  # confidence intervals of the phenology
  phenology <- uncertainty$phenology
  estimate <- growth_phenology(simulation)

  expect_equal(phenology$estimate[phenology$variable == "onset"], estimate$onset)
  expect_true(all(phenology$lower <= phenology$upper, na.rm = TRUE))
  expect_true(all(c("onset", "cessation", "duration", "max_rate", "doy_50") %in%
                    phenology$variable))

  # reproducible with a seed
  uncertainty_2 <- growth_boot(simulation, n_boot = 20, seed = 1, progress = FALSE)
  expect_equal(uncertainty_2$bands, uncertainty$bands)

  # residual bootstrap of one method
  uncertainty_3 <- growth_boot(simulation, n_boot = 10, type = "residual",
                               methods = "gompertz", level = 0.8, seed = 1,
                               progress = FALSE)

  expect_equal(unique(uncertainty_3$bands$method), "gompertz")
  expect_equal(uncertainty_3$level, 0.8)

  expect_output(print(uncertainty), "Bootstrap of the fitted growth curves")
  expect_s3_class(plot(uncertainty), "ggplot")

  expect_error(growth_boot(simulation, n_boot = 1), "n_boot")
  expect_error(growth_boot(simulation, level = 2), "level")
})

test_that("prepare_growth_data() converts dates to the day of the season", {

  # dates
  temp_data <- data.frame(tree = "T1",
                          date = as.Date(c("2019-06-30", "2019-07-01", "2019-12-31",
                                           "2020-01-01", "2020-06-30", "2020-07-01")),
                          width = 1:6)

  calendar <- prepare_growth_data(temp_data, date_var = "date")

  expect_equal(colnames(calendar), c("tree", "season", "doy", "width"))
  expect_equal(calendar$season, c("2019", "2019", "2019", "2020", "2020", "2020"))
  expect_equal(calendar$doy, c(181, 182, 365, 1, 182, 183))

  # a season that starts on 1 July; 2020 is a leap year
  south <- prepare_growth_data(temp_data, date_var = "date", season_start = "07-01")

  expect_equal(south$season, c("2018/2019", rep("2019/2020", 4), "2020/2021"))
  expect_equal(south$doy, c(365, 1, 184, 185, 366, 1))
  expect_equal(south$width, 1:6)

  # date-times: fractional days or one value per day
  hourly <- data.frame(tree = rep(c("T1", "T2"), each = 48),
                       time = rep(seq(as.POSIXct("2021-04-01 00:00", tz = "UTC"),
                                      by = "hour", length.out = 48), 2),
                       size = c(1:48, 101:148))

  sub_daily <- prepare_growth_data(hourly, date_var = "time", width_var = "size")

  expect_equal(nrow(sub_daily), 96)
  expect_equal(sub_daily$doy[1:3], 91 + c(0, 1, 2) / 24)

  daily_max <- prepare_growth_data(hourly, date_var = "time", width_var = "size",
                                   aggregate = "max")

  expect_equal(daily_max$tree, c("T1", "T1", "T2", "T2"))
  expect_equal(daily_max$doy, c(91, 92, 91, 92))
  expect_equal(daily_max$width, c(24, 48, 124, 148))

  daily_mean <- prepare_growth_data(hourly, date_var = "time", width_var = "size",
                                    aggregate = "mean")
  expect_equal(daily_mean$width, c(12.5, 36.5, 112.5, 136.5))

  # dates as text
  hourly$time <- format(hourly$time, "%Y-%m-%d %H:%M:%S")
  expect_equal(prepare_growth_data(hourly, date_var = "time", width_var = "size",
                                   aggregate = "max"), daily_max)

  # rows with missing values are removed
  temp_data$width[2] <- NA
  expect_warning(calendar <- prepare_growth_data(temp_data, date_var = "date"),
                 "1 row")
  expect_equal(nrow(calendar), 5)

  expect_error(prepare_growth_data(temp_data, date_var = "day"), "date_var")
  expect_error(prepare_growth_data(temp_data, date_var = "date", season_start = "1 July"),
               "season_start")
  expect_error(prepare_growth_data(temp_data, date_var = "date", width_var = "tree"),
               "numeric")

  # dates are not accepted as doy in XPSgrowth()
  temp_data <- data.frame(tree = "T1", doy = as.Date("2020-05-01") + 0:9, width = 1:10)
  expect_error(quiet_fit(temp_data, fitting_method = "gompertz"), "prepare_growth_data")

  # the prepared data are ready for XPSgrowth()
  temp_data <- data.frame(tree = "T1", date = as.Date("2020-03-01") + seq(0, 200, by = 4))
  temp_data$width <- 2 * exp(-exp(6 - 0.045 * as.numeric(format(temp_data$date, "%j"))))

  simulation <- quiet_fit(prepare_growth_data(temp_data, date_var = "date"),
                          fitting_method = "gompertz")

  expect_equal(unique(simulation$fitted$key), "T1_2020")
  expect_equal(simulation$gompertz_model_parameters$a, 2, tolerance = 1e-4)
})

test_that("growth_phenology() does not invent days before the first sampling", {

  # a known Gompertz function, sampled from day 130, when 1 % of the seasonal
  # growth was already reached
  doy <- seq(130, 300, by = 5)
  temp_data <- data.frame(tree = "A", doy = doy,
                          width = 100 * exp(-exp(8 - 0.05 * doy)))
  share_at_start <- temp_data$width[1] / max(temp_data$width)

  expect_gt(share_at_start, 0.01)

  simulation <- quiet_fit(temp_data, ID_vars = "tree", fitting_method = "gompertz")
  phenology <- growth_phenology(simulation, thresholds = c(0.005, 0.01, 0.5, 0.95),
                                onset = 0.01)

  # shares that were reached before the first sampling
  expect_true(is.na(phenology$doy_0.5))
  expect_true(is.na(phenology$doy_1))
  expect_true(is.na(phenology$onset))
  expect_true(is.na(phenology$duration))
  expect_equal(phenology$share_at_start, share_at_start, tolerance = 1e-6)

  # the other values are not affected
  day_of_share <- function(p){(8 - log(-log(p * max(temp_data$width) / 100))) / 0.05}
  expect_equal(phenology$doy_50, day_of_share(0.5), tolerance = 1e-3)
  expect_equal(phenology$cessation, day_of_share(0.95), tolerance = 1e-3)
  expect_equal(phenology$doy_max_rate, 160, tolerance = 0.01)

  # the oak xylem was already growing at the first sampling, the spruce not
  temp_data <- rbind(select_trees("QUPU", "XYLEM", "1"),
                     select_trees("PCAB", "XYLEM", "1"))
  simulation <- quiet_fit(temp_data, ID_vars = ID_trees,
                          fitting_method = c("gompertz", "gam"),
                          unified_parameters = TRUE, gam_k = 10, gam_sp = 0.5)
  phenology <- growth_phenology(simulation)
  oak <- phenology$Species == "QUPU"

  expect_true(all(is.na(phenology$onset[oak])))
  expect_true(all(phenology$share_at_start[oak] > 0.05))
  expect_false(anyNA(phenology$onset[!oak]))
  expect_true(all(phenology$share_at_start[!oak] < 0.01))
  expect_false(anyNA(phenology$cessation))

  # the largest increment on the first or on the last observed day
  curve_1 <- rTG:::.phenology_curve(1:6, c(1, 5, 8, 10, 11, 11.5), 0.5, 0.05, 0.95)
  curve_2 <- rTG:::.phenology_curve(1:6, c(0, 0.5, 1, 2, 4, 9), 0.5, 0.05, 0.95)
  curve_3 <- rTG:::.phenology_curve(1:6, c(0, 1, 2, 6, 7, 7.5), 0.5, 0.05, 0.95)

  expect_true(is.na(curve_1[["doy_max_rate"]]))
  expect_equal(curve_1[["max_rate"]], 4)
  expect_true(is.na(curve_2[["doy_max_rate"]]))
  expect_equal(curve_3[["doy_max_rate"]], 3.5)
})

test_that("growth_boot() handles unknown days and refits that fail", {

  # the onset of the oak is not known, so there is no interval for it
  simulation <- quiet_fit(select_trees("QUPU", "XYLEM", "1"), ID_vars = ID_trees,
                          fitting_method = "gam", unified_parameters = TRUE,
                          gam_k = 10, gam_sp = 0.5)

  uncertainty <- growth_boot(simulation, n_boot = 10, seed = 1, progress = FALSE)
  phenology <- uncertainty$phenology
  onset <- phenology[phenology$variable == "onset", ]
  half <- phenology[phenology$variable == "doy_50", ]

  expect_true(all(is.na(c(onset$estimate, onset$lower, onset$upper))))
  expect_false(anyNA(c(half$estimate, half$lower, half$upper)))
  expect_equal(half$n, 10)

  # some replicates of this series cannot be fitted. In rTG 1.1.0 each of them
  # started a search over more than 30,000 initial values
  simulation <- quiet_fit(select_trees("FASY", "XYLEM", "6"), ID_vars = ID_trees,
                          fitting_method = "gompertz")

  tasks <- rTG:::.refit_tasks(simulation, NULL, NULL)
  expect_null(tasks$settings$gom_grid)

  uncertainty <- growth_boot(simulation, n_boot = 20, seed = 1, progress = FALSE)
  expect_gt(uncertainty$replicates$n_fitted, 5)
})

test_that("the table of tree effects has the same columns for all series", {

  effects <- data.frame(a = c(1, -1), row.names = c("T1", "T2"))
  effects <- rTG:::.tree_effects_table(effects, c("a", "k"))

  expect_equal(colnames(effects), c("tree", "a", "k"))
  expect_equal(effects$tree, c("T1", "T2"))
  expect_true(all(is.na(effects$k)))

  temp_data <- data_trees[data_trees$Species == "PCAB" & data_trees$Tissue == "XYLEM", ]
  simulation <- quiet_fit(temp_data, ID_vars = c("Species", "Tissue", "Site", "Year"),
                          tree_var = "Tree", fitting_method = "mixed_gompertz",
                          mixed_random = c("a", "k"))

  expect_equal(colnames(simulation$tree_effects), c("key", "method", "tree", "a", "k"))
})
