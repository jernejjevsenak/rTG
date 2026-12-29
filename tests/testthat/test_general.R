test_that("XPSgrowth() returns the expected output", {

  temp_data <- select_trees("FASY", "XYLEM", c("1", "2"))

  set.seed(1)
  simulation_1 <- quiet_fit(data_trees = temp_data,
        parameters = parameters,
        ID_vars = ID_trees,
        fitting_method = c("gompertz", "gam", "brnn"),
        fitted_save = FALSE,
        add_zeros = TRUE,
        post_process = TRUE)

  expect_s3_class(simulation_1, "xpsg")
  expect_type(simulation_1, "list")

  expect_named(simulation_1, c("fitted",
                               "gompertz_initial_parameters",
                               "gompertz_initial_parameters_errors",
                               "gompertz_model_parameters",
                               "double_gompertz_initial_parameters",
                               "double_gompertz_initial_parameters_errors",
                               "double_gompertz_model_parameters",
                               "failed", "daily", "parameters", "models",
                               "tree_effects", "daily_trees", "data",
                               "settings"))

  expect_s3_class(simulation_1$fitted, "data.frame")
  expect_true(all(c(colnames(temp_data), "key", "note", "width_pred", "method")
                  %in% colnames(simulation_1$fitted)))

  # both series are fitted with all three methods
  expect_equal(sort(unique(simulation_1$fitted$method)),
               c("brnn", "gam", "gompertz"))
  expect_equal(unique(simulation_1$fitted$key),
               c("FASY_XYLEM_PAN_2011_1", "FASY_XYLEM_PAN_2011_2"))
  expect_equal(nrow(simulation_1$failed), 0)

  # each series has the measurements and the zeros added before doy 76
  n_rows <- table(simulation_1$fitted$method, simulation_1$fitted$note)
  expect_true(all(n_rows[, "added zero"] == 2 * 75))
  expect_true(all(n_rows[, "raw measurement"] == nrow(temp_data)))

  expect_true(all(is.finite(simulation_1$fitted$width_pred)))
  expect_true(all(simulation_1$fitted$width_pred >= 0))

  expect_s3_class(simulation_1$gompertz_model_parameters, "data.frame")
  expect_equal(colnames(simulation_1$gompertz_model_parameters),
               c("ID", "a", "b", "k"))

  # the generic functions
  expect_s3_class(plot(simulation_1), "ggplot")
  expect_equal(colnames(summary(simulation_1)), c("key", "method", "RMSE"))
  expect_equal(nrow(summary(simulation_1)), 6)
})

test_that("unified_parameters = TRUE requires the parameter values", {

  expect_error(
  XPSgrowth(data_trees = data_trees,
            unified_parameters = TRUE,
            ID_vars = ID_trees,
            fitting_method = c("gompertz", "gam", "brnn"),
            fitted_save = FALSE,
            search_initial_gom = FALSE,
            add_zeros = TRUE,
            post_process = TRUE),
  "you must provide")
})

test_that("the series key is built in the same way as in previous versions", {

  set.seed(1)
  simulation_1 <- quiet_fit(data_trees[1:27, ], parameters = parameters,
                            ID_vars = ID_trees, fitting_method = "gam")

  expect_equal(unique(simulation_1$fitted$key), "FASY_PHLOEM_PAN_2011_1")

  simulation_2 <- quiet_fit(data_dendrometers, unified_parameters = TRUE,
                            ID_vars = c("site", "species", "year", "tree"),
                            fitting_method = "gam", gam_k = 9, gam_sp = 0.5,
                            add_zeros = FALSE)

  expect_equal(unique(simulation_2$fitted$key),
               c("Simoncouche_Sugarmaple_2020_ERS603",
                 "Simoncouche_Blackspruce_2017_T002"))
})
