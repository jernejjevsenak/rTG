#' Print, plot and predict methods for the output of XPSgrowth
#'
#' \code{print} gives a short overview of the fitted object, \code{plot}
#' shows the fitted curves, and \code{predict} returns the fitted curves for
#' each day or for selected days. See also \code{\link{summary.xpsg}}.
#'
#' @param x,object an object of class 'xpsg', the output of
#' \code{\link{XPSgrowth}}
#' @param type the type of the plot: "series" (default) shows one panel for
#' each series with the measurements and the curves of all methods, "methods"
#' shows one panel for each method with the curves of all series, and "rate"
#' shows the daily growth rate of each series.
#' @param keys character vector with the series (see the column key in the
#' output of XPSgrowth) to be used. The default is all series; in the plot of
#' type "series" and "rate" the first 'max_series' series.
#' @param methods character vector with the fitting methods to be used. The
#' default is all methods.
#' @param max_series the largest number of series (panels) in the plot of type
#' "series" and "rate"
#' @param doy numeric vector with the days of the year for which the fitted
#' curve is returned. The default (NULL) returns one value for each day of the
#' observed period. Days outside the observed period give NA.
#' @param ... not used
#'
#' @return \code{print} returns the object invisibly, \code{plot} a ggplot
#' object, and \code{predict} a data frame with the ID variables and the
#' columns key, method, doy, width_pred and rate (daily increment).
#'
#' @details The fitted curve with one value per day is calculated from the
#' fitted model, and the same post-process algorithm as for the fitted values
#' is applied to it. For the hierarchical methods it is the curve of the
#' whole series.
#'
#' @examples
#' data(data_trees)
#'
#' simulation <- XPSgrowth(data_trees = data_trees[c(1:27),],
#'      ID_vars = c("Species", "Tissue", "Site", "Year", "Tree"),
#'      fitting_method = c("gompertz", "gam"),
#'      unified_parameters = TRUE, gam_k = 10, gam_sp = 0.5)
#'
#' simulation
#' plot(simulation)
#' plot(simulation, type = "rate")
#' head(predict(simulation))
#' predict(simulation, doy = c(100, 150, 200))
#'
#' @name xpsg-methods
NULL

#' @rdname xpsg-methods
#' @method print xpsg
#' @export

print.xpsg <- function(x, ...){

  fitted <- x[["fitted"]]

  cat("Seasonal radial growth curves fitted with XPSgrowth()\n")

  if (is.null(fitted)){

    cat("No series could be fitted. See the element 'failed'.\n")
    return(invisible(x))
  }

  n_methods <- table(fitted$method[!duplicated(paste(fitted$key, fitted$method))])
  n_series <- length(unique(c(fitted$key, x$failed$key)))

  cat("Series:", n_series, "\n")
  cat("Fitted series by method:",
      paste0(names(n_methods), " ", as.numeric(n_methods), collapse = ", "), "\n")

  if (!is.null(x$failed) && nrow(x$failed) > 0){
    cat("Not fitted:", nrow(x$failed),
        "combination(s) of series and method, see the element 'failed'\n")
  }

  if (!is.null(x$settings$zeros_added)){
    cat("Zero observations added to ", sum(x$settings$zeros_added), " of ",
        length(x$settings$zeros_added), " series (add_zeros = \"",
        x$settings$add_zeros, "\")\n", sep = "")
  }

  s1 <- as.data.frame(summary(x))
  s2 <- stats::aggregate(RMSE ~ method, data = s1, FUN = function(z){
    c(mean = mean(z), median = stats::median(z))})
  s2 <- data.frame(method = s2$method, s2$RMSE)

  cat("\nRMSE on the measurements:\n")
  print(s2, row.names = FALSE, digits = 4)

  has_content <- !vapply(x, function(z){
    is.null(z) || (length(z) == 1 && is.atomic(z) && is.na(z)) ||
      (is.data.frame(z) && nrow(z) < 1) || (is.list(z) && length(z) < 1)},
    logical(1))

  elements <- paste("Elements:", paste(names(x)[has_content], collapse = ", "))
  cat("", strwrap(elements, width = 80, exdent = 2), sep = "\n")

  invisible(x)
}

#' @rdname xpsg-methods
#' @method plot xpsg
#' @export

plot.xpsg <- function(x, type = c("series", "methods", "rate"), keys = NULL,
                      methods = NULL, max_series = 36, ...){

  doy <- NULL
  width_pred <- NULL
  width <- NULL
  key <- NULL
  method <- NULL
  note <- NULL
  rate <- NULL

  type <- match.arg(type)

  fitted <- x[["fitted"]]

  if (is.null(fitted)){
    stop("There are no fitted values in the object")
  }

  # objects from the previous versions have only the fitted values
  if (is.null(x$daily)){
    type <- "methods"
  }

  if (!is.null(methods)){
    fitted <- fitted[fitted$method %in% tolower(methods), ]
  }

  if (!is.null(keys)){
    fitted <- fitted[fitted$key %in% keys, ]
  }

  if (nrow(fitted) < 1){
    stop("There are no fitted values for the selected keys and methods")
  }

  if (type == "methods"){

    p1 <- ggplot(fitted, aes(x = doy, y = width_pred, col = key)) +
          geom_line() + facet_grid(.~method)

    return(p1)
  }

  selected_keys <- unique(fitted$key)

  if (length(selected_keys) > max_series){

    message(paste0("The first ", max_series, " of ", length(selected_keys),
                   " series are shown. Use the arguments keys or max_series to select others."))

    selected_keys <- selected_keys[seq_len(max_series)]
  }

  daily <- x$daily[x$daily$key %in% selected_keys &
                     x$daily$method %in% unique(fitted$method), ]

  daily$key <- factor(daily$key, levels = selected_keys)

  if (type == "rate"){

    p1 <- ggplot(daily[!is.na(daily$rate), ],
                 aes(x = doy, y = rate, col = method)) +
      geom_line() + facet_wrap(~key, scales = "free_y") +
      ylab("daily growth rate") + theme_light()

    return(p1)
  }

  points <- x$data[x$data$key %in% selected_keys, ]
  points$key <- factor(points$key, levels = selected_keys)

  p1 <- ggplot(daily, aes(x = doy, y = width_pred)) +
    geom_point(data = points, mapping = aes(x = doy, y = width, alpha = note),
               size = 1) +
    geom_line(aes(col = method)) +
    scale_alpha_manual(values = c("raw measurement" = 0.6, "added zero" = 0.15),
                       guide = "none") +
    facet_wrap(~key, scales = "free_y") +
    ylab("width") + theme_light()

  return(p1)

}

#' @rdname xpsg-methods
#' @method predict xpsg
#' @export

predict.xpsg <- function(object, doy = NULL, keys = NULL, methods = NULL, ...){

  .check_xpsg(object)

  daily <- object$daily

  if (is.null(daily)){
    stop("There are no fitted curves in the object")
  }

  if (!is.null(keys)){
    daily <- daily[daily$key %in% keys, ]
  }

  if (!is.null(methods)){
    daily <- daily[daily$method %in% tolower(methods), ]
  }

  rownames(daily) <- NULL

  if (is.null(doy)){
    return(daily)
  }

  if (!is.numeric(doy)){
    stop("doy should be numeric")
  }

  id_columns <- setdiff(colnames(daily), c("doy", "width_pred", "rate"))
  groups <- split(daily, paste(daily$key, daily$method), drop = TRUE)
  groups <- groups[unique(paste(daily$key, daily$method))]

  out <- lapply(groups, function(x){

    data.frame(x[rep(1, length(doy)), id_columns, drop = FALSE],
               doy = doy,
               width_pred = stats::approx(x$doy, x$width_pred, xout = doy)$y,
               rate = stats::approx(x$doy, x$rate, xout = doy)$y,
               row.names = NULL, stringsAsFactors = FALSE)
  })

  out <- do.call(rbind, out)
  rownames(out) <- NULL

  out
}
