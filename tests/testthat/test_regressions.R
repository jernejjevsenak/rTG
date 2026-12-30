# One test for each problem that was fixed in rTG 1.0.5

test_that("double Gompertz does not create the table of all parameter combinations", {

  temp_data <- select_trees("FASY", "XYLEM", c("1", "2"))

  # In rTG 1.0.4 this call needed about 11 GB of memory
  set.seed(1)
  simulation <- quiet_fit(temp_data, ID_vars = ID_trees,
                          fitting_method = "double_gompertz")

  expect_equal(length(unique(simulation$fitted$key)), 2)
  expect_equal(nrow(simulation$double_gompertz_model_parameters), 2)
  expect_equal(nrow(simulation$double_gompertz_initial_parameters), 2)
  expect_true(all(is.finite(unlist(simulation$double_gompertz_model_parameters[, -1]))))
  expect_true(all(simulation$fitted$width_pred >= 0))

  # ranges with fewer than 25 values are accepted
  set.seed(1)
  expect_error(
    quiet_fit(temp_data, ID_vars = ID_trees,
              fitting_method = "double_gompertz",
              d_gom_k1_range = seq(0.02, 0.2, by = 0.02),
              d_gom_k2_range = c(0.05, 0.1)),
    NA)
})

test_that("manually defined double Gompertz parameters are used", {

  temp_data <- select_trees("FASY", "XYLEM", "1")

  simulation <- quiet_fit(temp_data, ID_vars = ID_trees,
                          fitting_method = "double_gompertz",
                          unified_parameters = TRUE,
                          d_gom_a1 = 1000, d_gom_a2 = 800,
                          d_gom_b1 = 5000, d_gom_b2 = 50000,
                          d_gom_k1 = 0.07, d_gom_k2 = 0.06,
                          search_initial_double_gom = FALSE,
                          post_process = FALSE)

  expect_equal(length(unique(simulation$fitted$key)), 1)

  # the search algorithm was not needed
  expect_equal(nrow(simulation$double_gompertz_initial_parameters), 0)
  expect_equal(length(simulation$double_gompertz_initial_parameters_errors), 0)

  # the extracted parameters describe the fitted curve
  cf <- simulation$double_gompertz_model_parameters
  expect_equal(nrow(cf), 1)

  curve <- double_gompertz(simulation$fitted$doy, a1 = cf$a1, b1 = cf$b1,
                           k1 = cf$k1, a2 = cf$a2, b2 = cf$b2, k2 = cf$k2)

  expect_equal(simulation$fitted$width_pred, curve, tolerance = 1e-8)
  expect_gt(cor(simulation$fitted$width_pred, simulation$fitted$width), 0.9)
})

test_that("the table of model parameters has one row for each fitted series", {

  temp_data <- select_trees("FASY", "XYLEM", c("4", "5", "6"))
  keys <- paste0("FASY_XYLEM_PAN_2011_", c("4", "5", "6"))

  # tree 4 and 6: manual parameters, tree 5: the search algorithm
  temp_parameters <- unique(temp_data[, ID_trees])
  temp_parameters$gom_a <- c(2000, NA, 2000)
  temp_parameters$gom_b <- c(8, NA, 8)
  temp_parameters$gom_k <- c(0.05, NA, 0.05)

  simulation <- quiet_fit(temp_data, parameters = temp_parameters,
                          ID_vars = ID_trees, fitting_method = "gompertz",
                          post_process = FALSE)

  expect_equal(unique(simulation$fitted$key), keys)
  expect_equal(simulation$gompertz_model_parameters$ID, keys)
  expect_equal(simulation$gompertz_initial_parameters$ID, keys[2])
  expect_equal(length(simulation$gompertz_initial_parameters_errors), 0)

  # each row describes the fitted curve of its own series
  for (i in keys){

    cf <- simulation$gompertz_model_parameters[simulation$gompertz_model_parameters$ID == i, ]
    temp_fitted <- simulation$fitted[simulation$fitted$key == i, ]

    expect_equal(temp_fitted$width_pred,
                 cf$a * exp(-exp(cf$b - cf$k * temp_fitted$doy)),
                 tolerance = 1e-8)
  }
})

test_that("the results do not depend on the unit of width", {

  # the seasonal maxima of these two series are 61 and 37 micrometres
  temp_um <- select_trees("PCAB", "XYLEM", c("1", "6"))
  temp_mm <- temp_um
  temp_mm$width <- temp_mm$width / 1000

  # Gompertz with the search for the initial parameters
  simulation_um <- quiet_fit(temp_um, ID_vars = ID_trees, fitting_method = "gompertz")
  simulation_mm <- quiet_fit(temp_mm, ID_vars = ID_trees, fitting_method = "gompertz")

  expect_equal(length(unique(simulation_um$fitted$key)), 2)
  expect_equal(length(unique(simulation_mm$fitted$key)), 2)
  expect_equal(nrow(simulation_mm$failed), 0)
  expect_equal(simulation_mm$fitted$width_pred * 1000,
               simulation_um$fitted$width_pred, tolerance = 1e-4)

  # Gompertz with manually defined parameters: in rTG 1.0.4 the second series
  # was dropped without any message
  simulation_mm <- quiet_fit(temp_mm, ID_vars = ID_trees,
                             fitting_method = "gompertz",
                             unified_parameters = TRUE,
                             gom_a = 0.05, gom_b = 8, gom_k = 0.05)

  expect_equal(length(unique(simulation_mm$fitted$key)), 2)
  expect_equal(nrow(simulation_mm$gompertz_model_parameters), 2)
  expect_equal(nrow(simulation_mm$gompertz_initial_parameters), 0)

  # GAM
  simulation_um <- quiet_fit(temp_um, ID_vars = ID_trees, fitting_method = "gam",
                             unified_parameters = TRUE, gam_k = 10, gam_sp = 0.5)
  simulation_mm <- quiet_fit(temp_mm, ID_vars = ID_trees, fitting_method = "gam",
                             unified_parameters = TRUE, gam_k = 10, gam_sp = 0.5)

  expect_equal(simulation_mm$fitted$width_pred * 1000,
               simulation_um$fitted$width_pred, tolerance = 1e-6)
})

test_that("a straight line is not accepted as a Gompertz fit", {

  x <- 1:100
  y_curve <- 10 * exp(-exp(5 - 0.1 * x))

  expect_false(rTG:::.is_straight_line(y_curve, y_curve + 0.1))
  expect_false(rTG:::.is_straight_line(y_curve / 1e6, (y_curve + 0.1) / 1e6))

  # flat line at zero and flat line at the mean of the data
  expect_true(rTG:::.is_straight_line(rep(0, 100), y_curve))
  expect_true(rTG:::.is_straight_line(rep(mean(y_curve), 100), y_curve))
  expect_true(rTG:::.is_straight_line(rep(NaN, 100), y_curve))
})

test_that("summary() calculates RMSE on the measurements", {

  temp_data <- select_trees("FASY", "XYLEM", c("1", "2"))

  simulation <- quiet_fit(temp_data, ID_vars = ID_trees, fitting_method = "gam",
                          unified_parameters = TRUE, gam_k = 10, gam_sp = 0.5)

  temp_fitted <- simulation$fitted[simulation$fitted$key == "FASY_XYLEM_PAN_2011_1", ]
  temp_raw <- temp_fitted[temp_fitted$note == "raw measurement", ]

  expect_equal(nrow(temp_raw), 27)
  expect_equal(nrow(temp_fitted), 27 + 75)

  rmse <- function(x){sqrt(mean((x$width_pred - x$width)^2))}

  s1 <- as.data.frame(summary(simulation))
  s2 <- as.data.frame(summary(simulation, include_added_zeros = TRUE))

  expect_equal(s1$RMSE[s1$key == "FASY_XYLEM_PAN_2011_1"], rmse(temp_raw))
  expect_equal(s2$RMSE[s2$key == "FASY_XYLEM_PAN_2011_1"], rmse(temp_fitted))
  expect_true(all(s1$RMSE > s2$RMSE))
})

test_that("a series that cannot be fitted does not stop the calculation", {

  temp_good <- select_trees("FASY", "XYLEM", "1")
  temp_zero <- select_trees("FASY", "XYLEM", "2")
  temp_zero$width <- 0

  set.seed(1)
  expect_warning(
    utils::capture.output(
      simulation <- XPSgrowth(rbind(temp_good, temp_zero), ID_vars = ID_trees,
                              fitting_method = c("gompertz", "gam", "brnn"),
                              unified_parameters = TRUE,
                              gom_a = 2000, gom_b = 8, gom_k = 0.05,
                              gam_k = 10, gam_sp = 0.5, brnn_neurons = 3)),
    "could not be fitted")

  expect_equal(unique(simulation$fitted$key), "FASY_XYLEM_PAN_2011_1")
  expect_equal(sort(unique(simulation$fitted$method)), c("brnn", "gam", "gompertz"))

  expect_equal(nrow(simulation$failed), 3)
  expect_equal(unique(simulation$failed$key), "FASY_XYLEM_PAN_2011_2")
  expect_equal(sort(simulation$failed$method), c("brnn", "gam", "gompertz"))
  expect_equal(simulation$gompertz_initial_parameters_errors, "FASY_XYLEM_PAN_2011_2")
})

test_that("add_zeros = TRUE works for a series that starts on the first day", {

  temp_data <- data.frame(tree = "A", doy = 1:150,
                          width = 3 / (1 + exp(-(1:150 - 100) / 10)))

  simulation <- quiet_fit(temp_data, ID_vars = "tree", fitting_method = "gam",
                          unified_parameters = TRUE, gam_k = 9, gam_sp = 0.5,
                          add_zeros = TRUE)

  expect_equal(nrow(simulation$fitted), 150)
  expect_true(all(simulation$fitted$note == "raw measurement"))

  # zeros are added before the first measurement of other series
  simulation <- quiet_fit(temp_data[temp_data$doy > 50, ], ID_vars = "tree",
                          fitting_method = "gam", unified_parameters = TRUE,
                          gam_k = 9, gam_sp = 0.5, add_zeros = TRUE)

  expect_equal(simulation$fitted$doy, 1:150)
  expect_equal(sum(simulation$fitted$note == "added zero"), 50)

  expect_equal(rTG:::.add_zero_rows(data.frame(doy = c(3, 5), width = c(1, 2),
                                               note = "raw measurement"), "min")$doy,
               c(1, 2, 3, 5))
  expect_equal(rTG:::.add_zero_rows(data.frame(doy = c(3, 5), width = c(1, 2),
                                               note = "raw measurement"), 4)$width,
               c(0, 0, 0, 0, 1, 2))
})

test_that("the post-process algorithm gives a curve that does not decrease", {

  post_process <- function(pred, ...){
    rTG:::.post_process_curve(data.frame(doy = seq_along(pred), width_pred = pred),
                              avg_fit = mean(pred), ...)$width_pred
  }

  # small decreasing values at the beginning of the season are set to zero
  expect_equal(post_process(c(0.4, 0.3, 0.2, 1, 3, 6, 7, 7)), c(0, 0, 0, 1, 3, 6, 7, 7))

  # but not if the series does not start close to zero
  expect_equal(post_process(c(0.4, 0.3, 0.2, 1, 3, 6, 7, 7), zero_share = 0.01),
               c(0.4, 0.4, 0.4, 1, 3, 6, 7, 7))
  expect_equal(post_process(c(5, 4, 3, 2, 3, 6, 7, 6.5)), c(5, 5, 5, 5, 5, 6, 7, 7))

  # negative predictions at the beginning of the season
  expect_equal(post_process(c(0.5, -1, -0.5, 1, 3, 6, 7, 8)), c(0, 0, 0, 1, 3, 6, 7, 8))

  # a decrease at the end of the season, also below the average. In the previous
  # versions the last values were set to zero
  expect_equal(post_process(c(0, 2, 6, 9, 10, 8, 4, 3)), c(0, 2, 6, 9, 10, 10, 10, 10))

  # two periods of growth, the first one stays below the average
  expect_equal(post_process(c(0, 1, 3, 2.5, 2.6, 8, 10, 10)), c(0, 1, 3, 3, 3, 8, 10, 10))

  # nothing to correct
  expect_equal(post_process(c(0, 1, 2, 4)), c(0, 1, 2, 4))

  # a series with such a curve, fitted with brnn (failed in rTG 1.0.4)
  set.seed(3)
  doy <- 1:200
  temp_series <- data.frame(id = "A", doy = doy,
                            width = 4 - 0.02 * pmin(doy, 100) +
                              1.5 / (1 + exp(-(doy - 150) / 10)) + rnorm(200, 0, 0.03))

  simulation <- quiet_fit(temp_series, ID_vars = "id", fitting_method = "brnn",
                          unified_parameters = TRUE, brnn_neurons = 3,
                          add_zeros = FALSE)

  expect_equal(nrow(simulation$fitted), 200)
  expect_equal(nrow(simulation$failed), 0)
})

test_that("input data are checked and converted consistently", {

  temp_data <- select_trees("FASY", "XYLEM", c("1", "2"))
  temp_data$id <- paste("tree", temp_data$Tree)

  fit_gam <- function(x, ...){
    quiet_fit(x, fitting_method = "gam", unified_parameters = TRUE,
              gam_k = 10, gam_sp = 0.5, ...)
  }

  # a tibble with one ID variable
  simulation_df <- fit_gam(temp_data[, c("id", "doy", "width")], ID_vars = "id")
  simulation_tbl <- fit_gam(dplyr::as_tibble(temp_data[, c("id", "doy", "width")]),
                            ID_vars = "id")

  expect_equal(unique(simulation_df$fitted$key), c("tree 1", "tree 2"))
  expect_equal(simulation_tbl$fitted$key, simulation_df$fitted$key)
  expect_equal(simulation_tbl$fitted$width_pred, simulation_df$fitted$width_pred)

  # numeric ID variables give the same key in both tables
  temp_numeric <- temp_data[temp_data$Tree == "1", c("doy", "width")]
  temp_numeric$plot <- 100000
  temp_numeric$subplot <- 2.5

  temp_parameters <- data.frame(plot = c(100000, 123456), subplot = c(2.5, 3),
                                brnn_neurons = 2, gam_k = 9, gam_sp = 0.5)

  simulation <- quiet_fit(temp_numeric, parameters = temp_parameters,
                          ID_vars = c("plot", "subplot"), fitting_method = "gam")

  expect_equal(unique(simulation$fitted$key), "100000_2.5")
  expect_equal(nrow(simulation$failed), 0)

  expect_equal(rTG:::.make_key(data.frame(a = c(1, 100000, 2.5), b = c("x y", "z", "w")),
                               c("a", "b")),
               c("1_xy", "100000_z", "2.5_w"))

  # missing values in a column that is not used
  temp_data$comment <- NA
  expect_error(fit_gam(temp_data, ID_vars = ID_trees), NA)
  expect_error(fit_gam(temp_data), "remove missing values")

  temp_data$comment <- NULL
  temp_na <- temp_data
  temp_na$width[3] <- NA
  expect_error(fit_gam(temp_na, ID_vars = ID_trees), "remove missing values")

  # the arguments are checked before the models are fitted
  expect_error(fit_gam(temp_data, ID_vars = ID_trees, add_zeros_before = "MIN"),
               "add_zeros_before")
  expect_error(fit_gam(temp_data, ID_vars = ID_trees, add_zeros_before = -5),
               "add_zeros_before")
  expect_error(quiet_fit(temp_data, ID_vars = ID_trees,
                         fitting_method = c("gam", "gompertz2"),
                         unified_parameters = TRUE, gam_k = 10, gam_sp = 0.5),
               "Select proper fitting_method")
  expect_error(fit_gam(temp_data, ID_vars = c("Tree", "Plot")), "ID_vars")
})

test_that("the citation of the package is correct", {

  rTG_citation <- utils::citation("rTG")

  expect_equal(unlist(rTG_citation$author$family),
               c("Jevsenak", "Gricar", "Rossi", "Prislan"))
  expect_equal(rTG_citation$title,
               "Modelling seasonal dynamics of secondary growth in R")
  expect_equal(rTG_citation$doi, "10.1111/ecog.06030")
})

test_that("fitted curves of the example data do not decrease", {

  # in rTG 1.1.1 the brnn curve of the oak xylem of tree 4 was zero from day 247
  simulation <- quiet_fit(data_trees[data_trees$Species == "QUPU", ], ID_vars = ID_trees,
                          fitting_method = c("gam", "brnn"), unified_parameters = TRUE,
                          gam_k = 20, gam_sp = 0.5, brnn_neurons = 3, seed = 1)

  for (x in list(simulation$fitted, simulation$daily)){

    decrease <- tapply(x$width_pred, paste(x$key, x$method), function(z){min(diff(z))})
    expect_true(all(decrease >= 0))
  }

  # a quarter of the phloem of tree 6 was present at the first sampling. In rTG
  # 1.1.1 the gam curve was zero on the first four sampling dates
  expect_false(any(simulation$settings$starts_at_zero))

  x <- simulation$fitted[simulation$fitted$key == "QUPU_PHLOEM_KRAS_2017_6" &
                           simulation$fitted$method == "gam", ]
  expect_gt(min(x$width_pred), 0)

  phenology <- growth_phenology(simulation, keys = "QUPU_PHLOEM_KRAS_2017_6",
                                methods = "gam")
  expect_true(is.na(phenology$onset))
  expect_gt(phenology$share_at_start, 0.1)
})

test_that("doy and width can be arrays, e.g. the result of tapply() or scale()", {

  data(data_dendrometers)
  season <- data_dendrometers[data_dendrometers$doy >= 140 & data_dendrometers$doy <= 300 &
                                data_dendrometers$species == "Black spruce", ]

  first_week <- season[season$doy < 147, ]
  start <- tapply(first_week$width, first_week$tree, mean)

  plain <- season
  plain$width <- season$width - as.numeric(start)

  arrays <- season
  arrays$width <- season$width - start[season$tree]
  expect_true(is.array(arrays$width))

  fit <- function(x){
    XPSgrowth(x, ID_vars = c("species", "tree"),
              fitting_method = c("gompertz", "gam", "scam"), unified_parameters = TRUE,
              gam_k = 20, gam_sp = 0.5, add_zeros = "never", progress = FALSE)
  }

  # rTG 1.1.0 to 1.1.2: "non-conformable arrays" for the method "scam"
  expect_warning(from_arrays <- fit(arrays), NA)
  expect_equal(from_arrays$fitted$width_pred, fit(plain)$fitted$width_pred)
})
