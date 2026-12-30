#' Cross-validation of the fitting methods
#'
#' Compares the fitting methods with cross-validation: the measurements of one
#' sampling date (or of a group of dates) are left out, the curve is fitted to
#' the remaining data and used to predict the measurements that were left
#' out. In contrast to the RMSE of the fitted values (see
#' \code{\link{summary.xpsg}}), the cross-validated RMSE does not favour the
#' more flexible methods.
#'
#' @details
#' Each series is refitted with the same settings as in the call of
#' XPSgrowth(), including the post-process algorithm. The parametric methods
#' start from the parameters of the model fitted to all data. The zero
#' observations added at the beginning of the season stay in the data, only
#' measurements are left out. The hierarchical methods ("hgam" and
#' "mixed_gompertz") are not cross-validated.
#'
#' When the first or the last sampling date is left out, the curve has to be
#' extrapolated to predict it, and these errors can be much larger than the
#' errors within the season. Use the element 'predictions' to calculate the
#' RMSE without them.
#'
#' The default is to leave out one sampling date at a time. For long series,
#' e.g. daily dendrometer data, this takes long and the neighbouring days
#' carry almost the same information, so k-fold cross-validation with a
#' smaller number of folds is more suitable.
#'
#' @param object an object of class 'xpsg', the output of
#' \code{\link{XPSgrowth}}
#' @param k the number of folds. The default (NULL) leaves out one sampling
#' date at a time. With a number, the sampling dates of each series are
#' randomly divided into k groups.
#' @param keys character vector with the series to be used. The default is all
#' series.
#' @param methods character vector with the fitting methods to be used. The
#' default is all methods.
#' @param seed an optional integer. If given, set.seed(seed) is called at the
#' start, so the division into folds and the results of the methods that use
#' random numbers can be reproduced.
#' @param x an object of class 'xpsg_cv'
#' @param ... not used
#'
#' @return a list of class 'xpsg_cv' with the elements:
#' \enumerate{
#'  \item $summary - a data frame with one row for each series and method: the
#'  number of measurements (n), the RMSE of the fitted values (RMSE), the
#'  cross-validated RMSE (RMSE_cv) and the number of measurements without a
#'  prediction because the refit failed (n_failed)
#'  \item $predictions - a data frame with the cross-validated prediction
#'  (width_cv) for each measurement
#'  \item $k - the number of folds, NULL for leave-one-date-out
#' }
#' The \code{print} method shows the mean RMSE of each method, the mean of
#' RMSE_cv relative to the best method of each series (relative_RMSE_cv), which
#' can also be used if the series differ in unit or size, and the number of
#' series for which each method is the best. The \code{plot} method shows the
#' RMSE relative to the best method of each series.
#'
#' @export
#'
#' @examples
#' data(data_trees)
#'
#' simulation <- XPSgrowth(data_trees = data_trees[data_trees$Tissue == "XYLEM" &
#'                           data_trees$Species == "PCAB" &
#'                           data_trees$Tree %in% c("1", "2"), ],
#'      ID_vars = c("Species", "Tissue", "Site", "Year", "Tree"),
#'      fitting_method = c("gompertz", "gam"),
#'      unified_parameters = TRUE, gam_k = 10, gam_sp = 0.5)
#'
#' validation <- growth_cv(simulation)
#' validation
#' validation$summary

growth_cv <- function(object, k = NULL, keys = NULL, methods = NULL,
                      seed = NULL){

  .check_xpsg(object)

  if (!is.null(k) && !(is.numeric(k) && length(k) == 1 && !is.na(k) && k >= 2)){
    stop("k should be NULL (leave-one-date-out) or a number of folds, at least 2")
  }

  if (!is.null(seed)){
    set.seed(seed)
  }

  tasks <- .refit_tasks(object, keys, methods)
  settings <- tasks$settings

  list_predictions <- list()

  for (i in unique(tasks$table$key)){

    series_data <- object$data[object$data$key == i, ]
    raw_rows <- which(series_data$note == "raw measurement")
    dates <- sort(unique(series_data$doy[raw_rows]))

    if (length(dates) < 3){
      next()
    }

    # the folds are the same for all methods
    if (is.null(k) || k >= length(dates)){

      fold_id <- seq_along(dates)

    } else {

      fold_id <- sample(rep(seq_len(k), length.out = length(dates)))

    }

    for (method in tasks$table$method[tasks$table$key == i]){

      temp_parameters <- .refit_parameters(object, i, method)

      width_cv <- rep(NA_real_, nrow(series_data))
      fold <- rep(NA_integer_, nrow(series_data))

      for (f in sort(unique(fold_id))){

        test_rows <- raw_rows[series_data$doy[raw_rows] %in% dates[fold_id == f]]
        fold[test_rows] <- f

        temp_result <- .fit_series(method,
                                   list(data = series_data[-test_rows, ],
                                        zeros_added = settings$zeros_added[[i]],
                                        starts_at_zero = settings$starts_at_zero[[i]]),
                                   temp_parameters, settings,
                                   doy_range = range(series_data$doy))

        if (temp_result$ok == TRUE){

          width_cv[test_rows] <- stats::approx(temp_result$daily$doy,
                                               temp_result$daily$width_pred,
                                               xout = series_data$doy[test_rows],
                                               rule = 2)$y
        }
      }

      list_predictions[[length(list_predictions) + 1]] <-
        data.frame(key = i, method = method,
                   doy = series_data$doy[raw_rows],
                   width = series_data$width[raw_rows],
                   width_cv = width_cv[raw_rows],
                   fold = fold[raw_rows], stringsAsFactors = FALSE)
    }
  }

  if (length(list_predictions) < 1){
    stop("There are no series with at least three sampling dates")
  }

  predictions <- do.call(rbind, list_predictions)

  # RMSE of the fitted values and cross-validated RMSE
  in_sample <- as.data.frame(summary(object))

  group <- paste(predictions$key, predictions$method, sep = "\r")
  groups <- split(predictions, factor(group, levels = unique(group)))

  cv_summary <- lapply(groups, function(x){

    data.frame(key = x$key[1], method = x$method[1], n = nrow(x),
               RMSE = in_sample$RMSE[in_sample$key == x$key[1] &
                                       in_sample$method == x$method[1]][1],
               RMSE_cv = sqrt(mean((x$width_cv - x$width)^2, na.rm = TRUE)),
               n_failed = sum(is.na(x$width_cv)), stringsAsFactors = FALSE)
  })

  cv_summary <- do.call(rbind, cv_summary)
  rownames(cv_summary) <- NULL

  output <- list(summary = cv_summary, predictions = predictions, k = k)

  class(output) <- "xpsg_cv"

  output
}

# The series and methods that are refitted, and the settings for the refits
.refit_tasks <- function(object, keys, methods){

  fitted <- object$fitted

  if (is.null(fitted)){
    stop("There are no fitted values in the object")
  }

  tasks <- unique(fitted[, c("key", "method")])
  rownames(tasks) <- NULL

  hier <- tasks$method %in% .rtg_hier_methods()

  if (any(hier)){

    message("The hierarchical methods are not used in this function")
    tasks <- tasks[!hier, ]

  }

  if (!is.null(keys)){
    tasks <- tasks[tasks$key %in% keys, ]
  }

  if (!is.null(methods)){
    tasks <- tasks[tasks$method %in% tolower(methods), ]
  }

  if (nrow(tasks) < 1){
    stop("There are no fitted series for the selected keys and methods")
  }

  # The refits start from the parameters of the model fitted to all data and
  # from values calculated from the data. The grid search of the Gompertz
  # function is not used: it has more than 30,000 combinations and would take
  # minutes for each refit that cannot be fitted
  settings <- object$settings
  settings$fitting_method <- unique(tasks$method)
  settings <- .make_grids(settings)
  settings$gom_grid <- NULL

  list(table = tasks, settings = settings)
}

# The parameters of one series for a refit: the parametric methods start from
# the parameters of the model fitted to all data
.refit_parameters <- function(object, key, method){

  parameters <- object$settings$parameters

  temp_parameters <- as.list(parameters[parameters$key == key, , drop = FALSE][1, ])

  if (method == "double_gompertz"){

    series_data <- object$data[object$data$key == key &
                                 object$data$note == "raw measurement", ]

    temp_parameters[[".max_rate"]] <-
      .double_gompertz_max_rate(series_data$doy,
                                object$settings$d_gom_min_intervals)
  }

  full_fit <- object$parameters

  if (!is.null(full_fit)){

    full_fit <- full_fit[full_fit$key == key & full_fit$method == method, ]

    if (nrow(full_fit) > 0){

      temp_parameters[[".start"]] <- stats::setNames(full_fit$estimate,
                                                     full_fit$parameter)
    }
  }

  temp_parameters
}

#' @rdname growth_cv
#' @method print xpsg_cv
#' @export

print.xpsg_cv <- function(x, ...){

  s1 <- x$summary

  cat("Cross-validation of the fitting methods:",
      ifelse(is.null(x$k), "leave-one-date-out", paste0(x$k, "-fold")), "\n")
  cat("Series:", length(unique(s1$key)), "\n\n")

  best <- function(column){

    winners <- vapply(split(s1, factor(s1$key, levels = unique(s1$key))), function(z){
      z$method[which.min(z[[column]])]}, character(1))

    table(factor(winners, levels = unique(s1$method)))
  }

  # the series can differ in unit and size (e.g. number of cells and
  # micrometres), so the errors are also compared within each series
  relative_cv <- s1$RMSE_cv / stats::ave(s1$RMSE_cv, s1$key, FUN = function(z){
    if (all(is.na(z))) NA_real_ else min(z, na.rm = TRUE)})

  overview <- data.frame(
    method = unique(s1$method),
    mean_RMSE = as.numeric(tapply(s1$RMSE, factor(s1$method, levels = unique(s1$method)), mean)),
    mean_RMSE_cv = as.numeric(tapply(s1$RMSE_cv, factor(s1$method, levels = unique(s1$method)), mean)),
    relative_RMSE_cv = as.numeric(tapply(relative_cv, factor(s1$method, levels = unique(s1$method)),
                                         mean, na.rm = TRUE)),
    best_RMSE = as.numeric(best("RMSE")),
    best_RMSE_cv = as.numeric(best("RMSE_cv")),
    stringsAsFactors = FALSE)

  print(overview, row.names = FALSE, digits = 4)

  cat("\nrelative_RMSE_cv: RMSE_cv divided by the lowest value of the same series, mean of",
      "\n  all series. Use it if the series differ in unit or size",
      "\nbest_RMSE, best_RMSE_cv: number of series for which the method has the lowest value\n")

  if (sum(s1$n_failed) > 0){
    cat("Refits failed for", sum(s1$n_failed), "measurement(s), see the column n_failed in $summary\n")
  }

  invisible(x)
}

#' @rdname growth_cv
#' @method plot xpsg_cv
#' @export

plot.xpsg_cv <- function(x, ...){

  method <- NULL
  relative <- NULL
  type <- NULL

  s1 <- x$summary

  relative_to_best <- function(column){
    as.numeric(s1[[column]] / stats::ave(s1[[column]], s1$key, FUN = min))
  }

  long <- rbind(data.frame(key = s1$key, method = s1$method,
                           type = "fitted values",
                           relative = relative_to_best("RMSE")),
                data.frame(key = s1$key, method = s1$method,
                           type = "cross-validation",
                           relative = relative_to_best("RMSE_cv")))

  long$type <- factor(long$type, levels = c("fitted values", "cross-validation"))

  ggplot(long, aes(x = method, y = relative, fill = type)) +
    geom_boxplot() +
    ylab("RMSE relative to the best method of the series") +
    theme_light()
}
