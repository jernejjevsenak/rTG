#' Prepare data with dates for XPSgrowth
#'
#' Converts dates or date-times into the day of the year (doy) used by
#' \code{\link{XPSgrowth}}. Sub-daily measurements, e.g. from automatic
#' dendrometers, can be aggregated to one value per day, and the growing
#' season can start on any day of the year, so seasons that cross the New Year
#' (Southern Hemisphere, tropics) are supported.
#'
#' @details
#' The day of the year is counted from the start of the season: the day given
#' by 'season_start' is day 1. With the default season_start = "01-01" this
#' is the ordinary day of the year and season is the calendar year. With
#' another start, e.g. season_start = "07-01", the season that starts on 1
#' July 2019 is labelled "2019/2020" and 1 July is day 1.
#'
#' If 'aggregate' is "none", measurements with the time of the day get a
#' fractional doy (e.g. 1.5 for noon of the first day). Otherwise the
#' measurements of each day are aggregated with the selected function, e.g.
#' "max" for the daily maximum of dendrometer measurements.
#'
#' The growth curves start at zero. Dendrometer measurements with another
#' starting value should therefore be expressed as the difference from the
#' first value of the season before they are used in
#' \code{\link{XPSgrowth}}.
#'
#' @param data a data frame with a column of dates or date-times, a column
#' with the measurements and ID variables
#' @param date_var character, the name of the column with dates (class Date,
#' POSIXct, or character in a standard format such as "2020-05-17" or
#' "2020-05-17 14:30:00")
#' @param width_var character, the name of the column with the measurements.
#' The default is "width".
#' @param ID_vars character vector with the names of the ID variables. The
#' default (NULL) are all columns other than 'date_var' and 'width_var'.
#' @param season_start character, the month and day on which the season starts
#' in the form "MM-DD". The default is "01-01".
#' @param aggregate should the measurements of each day be aggregated to one
#' value? One of "none" (default), "mean", "median", "max" or "min".
#' @param tz the time zone used to convert character date-times. The default
#' is "UTC".
#'
#' @return a data frame with the ID variables, season, doy and width, which
#' can be used as data_trees in \code{\link{XPSgrowth}}, with season as one of
#' the ID variables. Rows with missing dates or measurements are removed.
#'
#' @export
#'
#' @examples
#' # hourly measurements of two months, aggregated to the daily maximum
#' hourly <- data.frame(
#'   tree = "T1",
#'   time = seq(as.POSIXct("2021-04-01 00:00", tz = "UTC"),
#'              as.POSIXct("2021-05-31 23:00", tz = "UTC"), by = "hour"))
#'
#' hourly$width <- 1 / (1 + exp(-(as.numeric(format(hourly$time, "%j")) - 121) / 8)) +
#'   0.02 * sin(2 * pi * as.numeric(format(hourly$time, "%H")) / 24)
#'
#' daily <- prepare_growth_data(hourly, date_var = "time", aggregate = "max")
#' head(daily)
#'
#' # a season that starts on 1 July (Southern Hemisphere)
#' south <- data.frame(tree = "T1",
#'                     date = as.Date(c("2019-09-15", "2019-12-01", "2020-02-10")),
#'                     width = c(0, 350, 800))
#'
#' prepare_growth_data(south, date_var = "date", season_start = "07-01")

prepare_growth_data <- function(data, date_var, width_var = "width",
                                ID_vars = NULL, season_start = "01-01",
                                aggregate = c("none", "mean", "median", "max", "min"),
                                tz = "UTC"){

  aggregate <- match.arg(aggregate)

  data <- as.data.frame(data)

  if (!(is.character(date_var) && length(date_var) == 1 &&
        date_var %in% colnames(data))){
    stop("date_var should be the name of one column in data")
  }

  if (!(is.character(width_var) && length(width_var) == 1 &&
        width_var %in% colnames(data))){
    stop("width_var should be the name of one column in data")
  }

  if (is.null(ID_vars)){
    ID_vars <- setdiff(colnames(data), c(date_var, width_var))
  }

  if (any(!(ID_vars %in% colnames(data)))){
    stop("check your ID_vars, they don't exist in your data")
  }

  if (any(c("season", "doy") %in% ID_vars)){
    stop("ID_vars should not be named 'season' or 'doy', these columns are created by the function")
  }

  if (!(is.character(season_start) && length(season_start) == 1 &&
        grepl("^[0-9]{2}-[0-9]{2}$", season_start)) ||
      is.na(as.Date(paste0("2001-", season_start), optional = TRUE))){
    stop("season_start should be the month and day in the form 'MM-DD', e.g. '07-01'")
  }

  if (!is.numeric(data[[width_var]])){
    stop("The column with the measurements should be numeric")
  }

  # dates and the time of the day
  dates <- data[[date_var]]

  if (inherits(dates, "Date")){

    day <- dates
    day_fraction <- rep(0, length(dates))

  } else {

    if (!inherits(dates, "POSIXt")){

      dates <- try(as.POSIXct(as.character(dates), tz = tz), silent = TRUE)

      if (inherits(dates, "try-error")){
        stop("The dates could not be converted. Please use the class Date or POSIXct, or a standard format such as '2020-05-17 14:30:00'")
      }
    }

    dates <- as.POSIXlt(dates)
    day <- as.Date(format(dates, "%Y-%m-%d"))
    day_fraction <- (dates$hour + dates$min / 60 + dates$sec / 3600) / 24
  }

  keep <- !is.na(day) & !is.na(data[[width_var]])

  if (sum(!keep) > 0){
    warning(paste0(sum(!keep), " row(s) with missing dates or measurements were removed"))
  }

  data <- data[keep, , drop = FALSE]
  day <- day[keep]
  day_fraction <- day_fraction[keep]

  if (nrow(data) < 1){
    stop("There are no rows with a date and a measurement")
  }

  # the season to which each day belongs and the day of the season
  year <- as.numeric(format(day, "%Y"))
  start_this_year <- as.Date(paste0(year, "-", season_start))
  season_year <- ifelse(day < start_this_year, year - 1, year)
  season_first_day <- as.Date(paste0(season_year, "-", season_start))

  doy <- as.numeric(day - season_first_day) + 1

  if (season_start == "01-01"){
    season <- as.character(season_year)
  } else {
    season <- paste0(season_year, "/", season_year + 1)
  }

  out <- data.frame(data[, ID_vars, drop = FALSE], season = season,
                    doy = doy, width = data[[width_var]],
                    stringsAsFactors = FALSE)

  if (aggregate == "none"){

    out$doy <- out$doy + day_fraction

  } else {

    group <- do.call(paste, c(lapply(out[c(ID_vars, "season", "doy")], as.character),
                              sep = "\r"))
    group <- factor(group, levels = unique(group))

    aggregated <- tapply(out$width, group, get(aggregate, mode = "function"))

    out <- out[!duplicated(group), , drop = FALSE]
    out$width <- as.numeric(aggregated)
  }

  out <- out[do.call(order, c(lapply(out[c(ID_vars, "season")], function(x){
    match(x, unique(x))}), list(out$doy))), , drop = FALSE]

  rownames(out) <- NULL

  out
}
