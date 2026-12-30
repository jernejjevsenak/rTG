data(data_trees)
ID_trees <- c("Species", "Tissue", "Site", "Year", "Tree")

fit_richards <- function(data, ...){
  XPSgrowth(data, ID_vars = ID_trees, fitting_method = "richards",
            progress = FALSE, ...)
}

# the two series for which nu was above 200 without the limit
steep <- data_trees[data_trees$Tissue == "XYLEM" &
                      ((data_trees$Species == "FASY" & data_trees$Tree == "5") |
                         (data_trees$Species == "PCAB" & data_trees$Tree == "4")), ]

largest_step <- function(object){
  vapply(split(object$daily, object$daily$key), function(x){
    max(diff(x$width_pred)) / max(x$width_pred)}, numeric(1))
}

test_that("nu of the Richards function has an upper limit", {

  limited <- fit_richards(steep)
  nu <- limited$parameters[limited$parameters$parameter == "nu", ]

  expect_equal(nu$estimate, c(3, 3), tolerance = 1e-6)
  expect_true(all(is.na(nu$std_error)))

  # the curve has no jumps
  expect_true(all(largest_step(limited) < 0.06))

  # the limit can be changed
  other <- fit_richards(steep, richards_max_nu = 5)
  expect_true(all(other$parameters$estimate[other$parameters$parameter == "nu"] <= 5 + 1e-6))
})

test_that("a Richards curve without the limit does not jump to zero", {

  # with a large nu a part of the equation was larger than the largest number
  # in R, and the curve was zero up to one day and 13 % of its size on the next
  no_limit <- fit_richards(steep, richards_max_nu = Inf)
  expect_true(all(largest_step(no_limit) < 0.06))
})

test_that("the Richards function includes the logistic function", {

  doy <- seq(80, 300, by = 7)
  logistic <- data.frame(id = "a", doy = doy, width = 100 / (1 + exp(-0.07 * (doy - 170))))
  logistic$width <- logistic$width + rep(c(-0.2, 0.2), length.out = length(doy))

  fit <- XPSgrowth(logistic, ID_vars = "id", fitting_method = "richards", progress = FALSE)
  estimates <- stats::setNames(fit$parameters$estimate, fit$parameters$parameter)

  expect_equal(estimates[["a"]], 100, tolerance = 0.01)
  expect_equal(estimates[["t0"]], 170, tolerance = 0.01)
  expect_equal(estimates[["nu"]], 1, tolerance = 0.1)
  expect_false(is.na(fit$parameters$std_error[fit$parameters$parameter == "nu"]))
})

test_that("richards_max_nu is checked", {

  expect_error(fit_richards(steep, richards_max_nu = 0.5), "richards_max_nu")
  expect_error(fit_richards(steep, richards_max_nu = NA), "richards_max_nu")
})

test_that("the printed output is readable", {

  two <- XPSgrowth(steep, ID_vars = ID_trees, fitting_method = c("gompertz", "richards"),
                   progress = FALSE)

  overview <- utils::capture.output(print(two))
  expect_true(any(grepl("^Elements: fitted", overview)))
  expect_true(all(nchar(overview) <= 80))

  # the series differ in unit and size, so the relative error is shown too
  validation <- growth_cv(two, k = 5, seed = 1)
  shown <- utils::capture.output(print(validation))
  expect_true(any(grepl("relative_RMSE_cv", shown)))
  expect_true(all(nchar(shown) <= 90))
})
