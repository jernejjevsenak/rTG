#' Growth phenology
#'
#' Calculates the timing and the rate of seasonal growth from the curves
#' fitted with \code{\link{XPSgrowth}}: the days on which selected shares of
#' the seasonal growth are reached, the onset, cessation and duration of
#' growth, and the maximum daily growth rate with its timing.
#'
#' @details
#' The calculations are based on the fitted curve with one value per day (the
#' element 'daily' of the output of XPSgrowth), so they are available for all
#' fitting methods. The seasonal growth (total) is the largest value of the
#' fitted curve in the observed period. The day on which a share of the
#' seasonal growth is reached is the first day on which the curve reaches
#' this value, with linear interpolation between two days. Onset and
#' cessation are the days on which the shares given by the arguments 'onset'
#' and 'cessation' are reached, and duration is the difference between them.
#'
#' If growth had started before the first sampling, some of the shares were
#' already reached on the first observed day. The days for these shares are
#' not known and are NA, and so is the duration if this applies to the onset.
#' The column share_at_start shows how much of the seasonal growth was already
#' present on the first observed day: it is 0 for a season that was sampled
#' from the beginning.
#'
#' The maximum growth rate is the largest daily increment of the fitted curve
#' in the observed period. The first increase from zero is not considered,
#' because it can be a consequence of the post-process algorithm and not of
#' growth. If the largest increment is on the first or on the last observed
#' day, growth may have been faster outside the observed period, so
#' doy_max_rate is NA.
#'
#' The dates depend on the fitting method, especially the onset and cessation
#' of growth, so compare only curves fitted with the same method and settings.
#' Splines with few basis functions ("gam" and "scam" with a small gam_k)
#' smooth the beginning of the season and give a too early onset; a larger
#' gam_k (e.g. 20) reduces this.
#'
#' If the measurements end before growth is completed, the values describe
#' the growth in the observed period only. For the methods with an upper
#' asymptote (Gompertz, double Gompertz, logistic, Richards, Weibull and the
#' mixed Gompertz function) the asymptote and the share of the asymptote
#' reached in the observed period are given, so such cases can be recognised.
#'
#' @param object an object of class 'xpsg', the output of
#' \code{\link{XPSgrowth}}
#' @param thresholds numeric vector with values between 0 and 1: the shares of
#' the seasonal growth for which the day of the year is calculated
#' @param onset the share of the seasonal growth that defines the onset of
#' growth. The default is 0.05.
#' @param cessation the share of the seasonal growth that defines the
#' cessation of growth. The default is 0.95.
#' @param keys character vector with the series to be used. The default is all
#' series.
#' @param methods character vector with the fitting methods to be used. The
#' default is all methods.
#'
#' @return a data frame with one row for each series and fitting method, and
#' the columns: the ID variables, key, method, total (seasonal growth), onset,
#' cessation, duration (days), max_rate (the largest daily increment),
#' doy_max_rate, one column for each threshold (e.g. doy_50), share_at_start,
#' asymptote and share_of_asymptote.
#'
#' @seealso \code{\link{growth_boot}} for the uncertainty of these values
#'
#' @export
#'
#' @examples
#' data(data_trees)
#'
#' simulation <- XPSgrowth(data_trees = data_trees[data_trees$Tissue == "XYLEM" &
#'                                      data_trees$Species == "PCAB", ],
#'      ID_vars = c("Species", "Tissue", "Site", "Year", "Tree"),
#'      fitting_method = c("gompertz", "gam"),
#'      unified_parameters = TRUE, gam_k = 10, gam_sp = 0.5)
#'
#' growth_phenology(simulation)
#'
#' # other definitions of the onset and cessation of growth
#' growth_phenology(simulation, thresholds = c(0.1, 0.5, 0.9),
#'                  onset = 0.1, cessation = 0.9)

growth_phenology <- function(object,
                             thresholds = c(0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95),
                             onset = 0.05, cessation = 0.95,
                             keys = NULL, methods = NULL){

  .check_xpsg(object)
  .check_phenology_arguments(thresholds, onset, cessation)

  daily <- object$daily

  if (!is.null(keys)){
    daily <- daily[daily$key %in% keys, ]
  }

  if (!is.null(methods)){
    daily <- daily[daily$method %in% tolower(methods), ]
  }

  if (is.null(daily) || nrow(daily) < 1){
    stop("There are no fitted curves for the selected keys and methods")
  }

  id_columns <- setdiff(colnames(daily), c("doy", "width_pred", "rate"))

  group <- paste(daily$key, daily$method, sep = "\r")
  groups <- split(daily, factor(group, levels = unique(group)))

  out <- lapply(groups, function(x){

    total <- max(x$width_pred)

    data.frame(x[1, id_columns, drop = FALSE],
               t(.phenology_curve(x$doy, x$width_pred, thresholds, onset, cessation)),
               share_at_start = ifelse(total > 0, x$width_pred[1] / total, NA_real_),
               row.names = NULL, stringsAsFactors = FALSE)
  })

  out <- do.call(rbind, out)
  rownames(out) <- NULL

  # the upper asymptote of the parametric curves
  out$asymptote <- NA_real_

  pars <- object$parameters

  if (!is.null(pars)){

    for (j in seq_len(nrow(out))){

      temp <- pars[pars$key == out$key[j] & pars$method == out$method[j], ]

      if (out$method[j] == "double_gompertz"){

        out$asymptote[j] <- sum(temp$estimate[temp$parameter %in% c("a1", "a2")])

      } else if (out$method[j] %in% c("gompertz", "logistic", "richards",
                                      "weibull", "mixed_gompertz") &
                 "a" %in% temp$parameter){

        out$asymptote[j] <- temp$estimate[temp$parameter == "a"][1]
      }
    }
  }

  out$share_of_asymptote <- out$total / out$asymptote

  out
}

# Checks the arguments that define the phenology
.check_phenology_arguments <- function(thresholds, onset, cessation){

  if (!is.numeric(thresholds) || length(thresholds) < 1 || anyNA(thresholds) ||
      any(thresholds <= 0 | thresholds > 1)){
    stop("thresholds should be numbers larger than 0 and not larger than 1")
  }

  if (!is.numeric(onset) || !is.numeric(cessation) || length(onset) != 1 ||
      length(cessation) != 1 || is.na(onset) || is.na(cessation) ||
      onset <= 0 || cessation > 1 || onset >= cessation){
    stop("onset and cessation should be numbers between 0 and 1, and onset should be smaller than cessation")
  }

  invisible(TRUE)
}

# The phenology of one curve (doy and predictions for each day)
.phenology_curve <- function(doy, pred, thresholds, onset, cessation){

  threshold_names <- paste0("doy_", format(thresholds * 100, trim = TRUE,
                                           drop0trailing = TRUE))

  out <- stats::setNames(rep(NA_real_, 6 + length(thresholds)),
                         c("total", "onset", "cessation", "duration",
                           "max_rate", "doy_max_rate", threshold_names))

  n <- length(pred)
  total <- max(pred)

  if (n < 2 || !is.finite(total) || total <= 0){
    return(out)
  }

  shares <- c(onset, cessation, thresholds)

  days <- vapply(shares, function(p){.day_of_value(doy, pred, p * total)},
                 numeric(1))

  # daily increments. The first increase from zero is not considered
  rate <- diff(pred) / diff(doy)
  use <- pred[-n] > 0

  if (!any(use)){
    use[] <- TRUE
  }

  j <- which(use)[which.max(rate[use])]

  out[["total"]] <- total
  out[["onset"]] <- days[1]
  out[["cessation"]] <- days[2]
  out[["duration"]] <- days[2] - days[1]
  out[["max_rate"]] <- rate[j]

  # the largest increment at the edge of the observed period does not show
  # when growth was the fastest
  if (j > 1 & j < n - 1){
    out[["doy_max_rate"]] <- (doy[j] + doy[j + 1]) / 2
  }

  out[threshold_names] <- days[-c(1, 2)]

  out
}
