#' Bootstrap uncertainty of the fitted curves and of growth phenology
#'
#' Estimates the uncertainty of the curves fitted with
#' \code{\link{XPSgrowth}} and of the phenology calculated with
#' \code{\link{growth_phenology}}. The series are resampled and refitted
#' n_boot times, and the confidence bands and intervals are the percentiles of
#' the refitted curves and of their phenology.
#'
#' @details
#' Two types of bootstrap are available. With type = "case" the measurements
#' of a series are resampled with replacement. With type = "residual" the
#' differences between the measurements and the fitted values are resampled
#' and added to the fitted values. The zero observations added at the
#' beginning of the season are not resampled. The first type makes fewer
#' assumptions, the second keeps all sampling dates in each replicate and
#' assumes that the size of the errors does not change during the season.
#'
#' Each replicate is fitted with the same settings as in the call of
#' XPSgrowth(), including the post-process algorithm. The parametric methods
#' start from the parameters of the model fitted to all data. Replicates that
#' cannot be fitted are left out; their number is reported in the element
#' 'replicates'. The hierarchical methods are not used.
#'
#' The calculation time is n_boot times the time needed for one fit. Use the
#' arguments 'keys' and 'methods' to limit the calculation to the series and
#' methods of interest.
#'
#' @param object an object of class 'xpsg', the output of
#' \code{\link{XPSgrowth}}
#' @param n_boot the number of bootstrap replicates. The default is 200.
#' @param type the type of bootstrap, "case" (default) or "residual". See
#' Details.
#' @param level the confidence level. The default is 0.95.
#' @param keys character vector with the series to be used. The default is all
#' series.
#' @param methods character vector with the fitting methods to be used. The
#' default is all methods.
#' @param thresholds,onset,cessation the definition of phenology, see
#' \code{\link{growth_phenology}}
#' @param seed an optional integer. If given, set.seed(seed) is called at the
#' start, so the results can be reproduced.
#' @param progress logical, should the progress bar be shown? The default is
#' TRUE.
#' @param x an object of class 'xpsg_boot'
#' @param ... not used
#'
#' @return a list of class 'xpsg_boot' with the elements:
#' \enumerate{
#'  \item $bands - a data frame with the fitted curve (width_pred) and the
#'  lower and upper limit of the confidence band for each day
#'  \item $phenology - a data frame with the estimate, the lower and upper
#'  limit of the confidence interval and the number of replicates (n) in which
#'  the value was known, for each phenological variable. See
#'  \code{\link{growth_phenology}} for the values that are not known (NA)
#'  \item $replicates - the number of successful replicates for each series
#'  and method
#'  \item $data - the data of the selected series
#'  \item $level, $type, $n_boot - the arguments of the function
#' }
#' The \code{plot} method shows the curves with the confidence bands and the
#' measurements.
#'
#' @export
#'
#' @examples
#' data(data_trees)
#'
#' simulation <- XPSgrowth(data_trees = data_trees[data_trees$Tissue == "XYLEM" &
#'                           data_trees$Species == "PCAB" &
#'                           data_trees$Tree == "1", ],
#'      ID_vars = c("Species", "Tissue", "Site", "Year", "Tree"),
#'      fitting_method = c("gompertz", "gam"),
#'      unified_parameters = TRUE, gam_k = 10, gam_sp = 0.5)
#'
#' # a small number of replicates to keep the example fast
#' uncertainty <- growth_boot(simulation, n_boot = 30, seed = 1)
#' uncertainty
#' plot(uncertainty)

growth_boot <- function(object, n_boot = 200, type = c("case", "residual"),
                        level = 0.95, keys = NULL, methods = NULL,
                        thresholds = c(0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95),
                        onset = 0.05, cessation = 0.95, seed = NULL,
                        progress = TRUE){

  .check_xpsg(object)
  .check_phenology_arguments(thresholds, onset, cessation)

  type <- match.arg(type)

  if (!(is.numeric(n_boot) && length(n_boot) == 1 && !is.na(n_boot) && n_boot >= 2)){
    stop("n_boot should be a number, at least 2")
  }

  if (!(is.numeric(level) && length(level) == 1 && !is.na(level) &&
        level > 0 && level < 1)){
    stop("level should be a number between 0 and 1")
  }

  if (!is.null(seed)){
    set.seed(seed)
  }

  tasks <- .refit_tasks(object, keys, methods)
  settings <- tasks$settings
  probs <- c((1 - level) / 2, 1 - (1 - level) / 2)

  list_bands <- list()
  list_phenology <- list()
  list_replicates <- list()

  if (progress == TRUE){

    pb <- txtProgressBar(min = 0, max = nrow(tasks$table), style = 3)
    on.exit(close(pb), add = TRUE)

  }

  for (j in seq_len(nrow(tasks$table))){

    i <- tasks$table$key[j]
    method <- tasks$table$method[j]

    curve <- object$daily[object$daily$key == i & object$daily$method == method, ]
    estimate <- .phenology_curve(curve$doy, curve$width_pred, thresholds,
                                 onset, cessation)

    # the data of the series with the fitted values, sorted by doy
    series_data <- object$fitted[object$fitted$key == i &
                                   object$fitted$method == method, ]

    fitted_values <- series_data$width_pred
    series_data <- series_data[, setdiff(colnames(series_data),
                                         c("width_pred", "width_pred_group", "method"))]

    raw_rows <- which(series_data$note == "raw measurement")
    other_rows <- which(series_data$note != "raw measurement")
    residuals <- series_data$width[raw_rows] - fitted_values[raw_rows]

    temp_parameters <- .refit_parameters(object, i, method)

    boot_curves <- matrix(NA_real_, nrow = n_boot, ncol = nrow(curve))
    boot_phenology <- matrix(NA_real_, nrow = n_boot, ncol = length(estimate))

    for (b in seq_len(n_boot)){

      if (type == "case"){

        new_rows <- raw_rows[sample.int(length(raw_rows), replace = TRUE)]
        boot_data <- series_data[c(other_rows, new_rows), ]

      } else {

        boot_data <- series_data
        boot_data$width[raw_rows] <- fitted_values[raw_rows] +
          residuals[sample.int(length(residuals), replace = TRUE)]
      }

      temp_result <- .fit_series(method,
                                 list(data = boot_data,
                                      zeros_added = settings$zeros_added[[i]],
                                      starts_at_zero = settings$starts_at_zero[[i]]),
                                 temp_parameters, settings,
                                 doy_range = range(curve$doy))

      if (temp_result$ok == TRUE &&
          nrow(temp_result$daily) == nrow(curve)){

        boot_curves[b, ] <- temp_result$daily$width_pred

        boot_phenology[b, ] <- .phenology_curve(temp_result$daily$doy,
                                                temp_result$daily$width_pred,
                                                thresholds, onset, cessation)
      }
    }

    n_ok <- sum(!is.na(boot_curves[, 1]))

    quantile_or_na <- function(z){

      if (sum(!is.na(z)) < 2){
        return(c(NA_real_, NA_real_))
      }

      as.numeric(stats::quantile(z, probs = probs, na.rm = TRUE))
    }

    limits <- apply(boot_curves, 2, quantile_or_na)

    list_bands[[j]] <- data.frame(key = i, method = method, doy = curve$doy,
                                  width_pred = curve$width_pred,
                                  lower = limits[1, ], upper = limits[2, ],
                                  stringsAsFactors = FALSE)

    limits <- apply(boot_phenology, 2, quantile_or_na)

    # no interval for the variables that are not known for the fitted curve
    limits[, is.na(estimate)] <- NA_real_

    list_phenology[[j]] <- data.frame(key = i, method = method,
                                      variable = names(estimate),
                                      estimate = as.numeric(estimate),
                                      lower = limits[1, ], upper = limits[2, ],
                                      n = colSums(!is.na(boot_phenology)),
                                      stringsAsFactors = FALSE)

    list_replicates[[j]] <- data.frame(key = i, method = method,
                                       n_boot = n_boot, n_fitted = n_ok,
                                       stringsAsFactors = FALSE)

    if (progress == TRUE){
      setTxtProgressBar(pb, j)
    }
  }

  output <- list(bands = do.call(rbind, list_bands),
                 phenology = do.call(rbind, list_phenology),
                 replicates = do.call(rbind, list_replicates),
                 data = object$data[object$data$key %in% tasks$table$key, ],
                 level = level, type = type, n_boot = n_boot)

  class(output) <- "xpsg_boot"

  output
}

#' @rdname growth_boot
#' @method print xpsg_boot
#' @export

print.xpsg_boot <- function(x, ...){

  cat("Bootstrap of the fitted growth curves\n")
  cat("Type: ", x$type, " | replicates: ", x$n_boot, " | confidence level: ",
      x$level, "\n", sep = "")
  cat("Series and methods:", nrow(x$replicates), "\n")

  if (any(x$replicates$n_fitted < x$replicates$n_boot)){
    cat("Some replicates could not be fitted, see the element 'replicates'\n")
  }

  main <- x$phenology[x$phenology$variable %in% c("onset", "cessation",
                                                   "duration", "doy_max_rate"), ]

  cat("\nPhenology with confidence intervals (first rows):\n")
  print(utils::head(main, 12), row.names = FALSE, digits = 4)

  cat("\nElements: bands, phenology, replicates, data\n")

  invisible(x)
}

#' @rdname growth_boot
#' @method plot xpsg_boot
#' @export

plot.xpsg_boot <- function(x, ...){

  doy <- NULL
  width_pred <- NULL
  width <- NULL
  lower <- NULL
  upper <- NULL
  method <- NULL
  note <- NULL

  bands <- x$bands
  points <- x$data

  bands$key <- factor(bands$key, levels = unique(bands$key))
  points$key <- factor(points$key, levels = levels(bands$key))

  ggplot(bands, aes(x = doy, y = width_pred)) +
    geom_point(data = points, mapping = aes(x = doy, y = width, alpha = note),
               size = 1) +
    geom_ribbon(aes(ymin = lower, ymax = upper, fill = method), alpha = 0.25) +
    geom_line(aes(col = method)) +
    scale_alpha_manual(values = c("raw measurement" = 0.6, "added zero" = 0.15),
                       guide = "none") +
    facet_grid(key ~ method, scales = "free_y") +
    ylab("width") + theme_light() + theme(legend.position = "none")
}
