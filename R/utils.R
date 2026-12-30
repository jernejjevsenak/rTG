# Internal helpers. None of them is exported.

# The fitting methods and the type of their post-process algorithm:
# "cut"      - predictions below a (relative) threshold are set to zero
# "monotone" - the algorithm described in Jevsenak et al. (2022)
# "clamp"    - negative predictions are set to zero
.rtg_methods <- function(){

  c(gompertz = "cut", double_gompertz = "monotone", gam = "monotone",
    brnn = "monotone", scam = "clamp", richards = "cut", logistic = "cut",
    weibull = "cut", custom = "cut", hgam = "monotone",
    mixed_gompertz = "cut")

}

# Methods that need the tree identifier (argument tree_var)
.rtg_hier_methods <- function(){

  c("hgam", "mixed_gompertz")

}

# Builds the series key from the ID columns. Every value is converted on its
# own, so the same ID always gives the same text, whichever table it comes
# from and whatever other values are in that column.
.make_key <- function(df, ID_vars){

  cols <- lapply(df[ID_vars], function(x){

    if (is.numeric(x)){

      format(x, scientific = FALSE, digits = 15, drop0trailing = TRUE,
             trim = TRUE)

    } else {

      as.character(x)

    }
  })

  if (length(ID_vars) > 1){

    key <- do.call(paste, c(cols, sep = "_"))
    key <- gsub(" ", "", key) # remove empty characters

  } else {

    key <- cols[[1]]

  }

  unname(key)
}

# Adds the zero observations before the first measurement.
# Nothing is added when the series already starts on the first day.
.add_zero_rows <- function(temp_data, add_zeros_before){

  if (identical(add_zeros_before, "min")){

    last_zero_doy <- min(temp_data$doy) - 1

  } else {

    last_zero_doy <- add_zeros_before

  }

  last_zero_doy <- floor(last_zero_doy)

  if (last_zero_doy < 1){
    return(temp_data)
  }

  new_rows <- temp_data[rep(1, last_zero_doy), , drop = FALSE]
  new_rows$doy <- seq_len(last_zero_doy)
  new_rows$width <- 0
  new_rows$note <- "added zero"

  rbind(new_rows, temp_data)
}

# Should the zeros be added to this series? With add_zeros = "auto" they are
# added only if the first measurement is zero or close to zero, i.e. not
# larger than the selected share of the seasonal maximum.
.zeros_needed <- function(temp_data, add_zeros, add_zeros_threshold){

  if (add_zeros == "always"){
    return(TRUE)
  }

  if (add_zeros == "never"){
    return(FALSE)
  }

  first_width <- mean(temp_data$width[temp_data$doy == min(temp_data$doy)])
  max_width <- max(temp_data$width)

  if (max_width <= 0){
    return(TRUE)
  }

  first_width <= add_zeros_threshold * max_width
}

# Prepares one series: marks the measurements and adds the zeros. If the
# trees are known (tree_var), the zeros are added for each tree separately.
# Returns the data and the information whether the zeros were added and
# whether the series starts close to zero. The second one is only tested with
# add_zeros = "auto", otherwise it is TRUE as in the previous versions.
.prepare_series <- function(temp_data, settings){

  temp_data$note <- "raw measurement"
  n_before <- nrow(temp_data)

  if (is.null(settings$tree_var)){

    needed <- .zeros_needed(temp_data, settings$add_zeros,
                            settings$add_zeros_threshold)

    if (needed){
      temp_data <- .add_zero_rows(temp_data, settings$add_zeros_before)
    }

  } else {

    tree_list <- split(temp_data, factor(temp_data[[settings$tree_var]],
                         levels = unique(temp_data[[settings$tree_var]])))

    needed <- vapply(tree_list, .zeros_needed, logical(1),
                     add_zeros = settings$add_zeros,
                     add_zeros_threshold = settings$add_zeros_threshold)

    tree_list[needed] <- lapply(tree_list[needed], .add_zero_rows,
                                add_zeros_before = settings$add_zeros_before)

    temp_data <- do.call(rbind, tree_list)
  }

  rownames(temp_data) <- NULL

  list(data = temp_data,
       zeros_added = settings$add_zeros == "always" | nrow(temp_data) > n_before,
       starts_at_zero = settings$add_zeros != "auto" | any(needed))
}

# The numerical threshold of the algorithm (0.01) was chosen for curves with a
# seasonal maximum of about 1000, e.g. widths in micrometres. It is multiplied
# by this factor, so that the result does not depend on the unit in which width
# is expressed.
.unit_scale <- function(pred){

  max(abs(pred), na.rm = TRUE) / 1000

}

# TRUE if a fitted curve is a straight line, i.e. it explains less than 0.1 %
# of the variance of the data. This covers the flat line at zero as well as a
# flat line at any other level, and does not depend on the unit of width.
.is_straight_line <- function(pred, width){

  if (any(!is.finite(pred))){
    return(TRUE)
  }

  tss <- sum((width - mean(width))^2)

  if (tss <= 0){
    return(TRUE)
  }

  rss <- sum((width - pred)^2)

  (1 - rss / tss) < 0.001

}

# Post-processing of the fitted curve (brnn, gam and double Gompertz). A
# cumulative growth curve does not decrease:
# 1 At the beginning of the season, negative predictions and small decreasing
#   predictions (below the average and below zero_share of the maximum) are set
#   to zero, together with everything before them. This applies only until
#   growth has started, i.e. until the curve has risen by 10 % of its maximum.
#   Without these conditions a decrease late in the season, or in a series that
#   does not start at zero, would set the curve to zero.
# 2 Any other decrease is replaced by the last largest value.
# temp_data must be sorted by doy and have the column width_pred.
.post_process_curve <- function(temp_data, avg_fit, zero_share = 0.1){

  n <- nrow(temp_data)

  if (n < 2){
    return(temp_data)
  }

  pred <- temp_data$width_pred

  first_diff <- pred - c(NA, pred[-n])
  first_diff[1] <- first_diff[2]

  # the increase of the curve since its lowest value, before each day
  rise <- cummax(pred - cummin(pred))
  started <- c(FALSE, rise[-n] >= 0.1 * max(pred))

  before_season <- (pred < 0 & seq_len(n) < which.max(pred)) |
    (first_diff < 0 & pred < avg_fit & pred < zero_share * max(pred) & !started)

  if (any(before_season)){
    pred[seq_len(max(which(before_season)))] <- 0
  }

  temp_data$width_pred <- cummax(pmax(pred, 0))

  temp_data
}

# Applies the post-process algorithm of the selected method to the predictions
# (sorted by doy). The thresholds are calculated from the predictions for the
# observations (info = NULL) and are then reused for the daily curve, so both
# are processed in the same way.
.pp_apply <- function(doy, pred, method, prep, settings, info = NULL){

  if (settings$post_process == FALSE){
    return(list(pred = pred, info = NULL))
  }

  pp_type <- .rtg_methods()[[method]]

  if (pp_type == "cut"){

    if (is.null(info)){
      info <- list(threshold = 0.01 * .unit_scale(pred))
    }

    pred <- ifelse(pred < info$threshold, 0, pred)

    return(list(pred = pred, info = info))
  }

  if (pp_type == "clamp"){

    return(list(pred = pmax(pred, 0), info = list()))

  }

  # the algorithm for brnn, gam and double Gompertz
  if (is.null(info)){

    avg_fit <- mean(pred)

    # That is a rule of thumb, but works nice for all the data
    if (method %in% c("gam", "hgam") & prep$zeros_added == FALSE){
      avg_fit <- avg_fit / 2
    }

    info <- list(avg_fit = avg_fit)
  }

  # in a series that does not start close to zero, the first predictions are
  # not set to zero
  zero_share <- ifelse(prep$starts_at_zero, 0.1, settings$add_zeros_threshold)

  temp <- .post_process_curve(data.frame(doy = doy, width_pred = pred),
                              avg_fit = info$avg_fit, zero_share = zero_share)

  list(pred = temp$width_pred, info = info)
}

# The reason why a series could not be fitted, as a short text
.fit_error_text <- function(x){

  if (inherits(x, "try-error")){

    cond <- attr(x, "condition")

    if (!is.null(cond)){
      return(trimws(conditionMessage(cond)))
    }

    return(trimws(as.character(x)))
  }

  "the model did not return valid predictions"
}

# The value of a parameter of one series, or the default if it is not given
.par_value <- function(pars, name, default = NA_real_){

  value <- pars[[name]]

  if (is.null(value) || length(value) < 1 || is.na(value[1])){
    return(default)
  }

  value[1]
}

# Saves the plot of one fitted series (fitted_save = TRUE)
.save_fitted_plot <- function(temp_data, file_name){

  doy <- NULL
  width <- NULL
  width_pred <- NULL
  note <- NULL

  p1 <- ggplot(temp_data, aes(x = doy, y = width_pred)) + geom_line() +
    geom_point(temp_data, mapping = aes(x = doy, y = width, alpha = note)) +
    ylab("width predicted") + theme_light() + guides(alpha = "none")

  ggsave(file_name, plot = p1, width = 7, height = 6)

  invisible(file_name)
}

# Checks that the object is the output of XPSgrowth() of this version
.check_xpsg <- function(object, need_data = TRUE){

  if (!inherits(object, "xpsg")){
    stop("object should be the output of XPSgrowth()")
  }

  if (need_data & (is.null(object$settings) | is.null(object$daily))){
    stop("The object was created with an older version of rTG. Please run XPSgrowth() again")
  }

  invisible(TRUE)
}

# The first (interpolated) day on which the curve reaches the target value. The
# day is not known (NA) if the curve is at or above this value already on its
# first day, because the value was reached before the observed period.
.day_of_value <- function(doy, pred, target){

  j <- which(pred >= target)[1]

  if (is.na(j) || j == 1){
    return(NA_real_)
  }

  if (pred[j] == pred[j - 1]){
    return(doy[j])
  }

  doy[j - 1] + (target - pred[j - 1]) / (pred[j] - pred[j - 1]) *
    (doy[j] - doy[j - 1])
}
