#' Summary of the fitted curves
#'
#' Calculates the root mean square error (RMSE) of the fitted values for each
#' series and each fitting method.
#'
#' @param object an object of class 'xpsg', the output of
#' \code{\link{XPSgrowth}}
#' @param include_added_zeros logical, should the zero observations which were
#' added at the beginning of the growing season (see the argument 'add_zeros'
#' of \code{\link{XPSgrowth}}) be used in the calculation? The default is
#' FALSE, so RMSE describes the fit to the measurements only. Use TRUE to get
#' the values as calculated in rTG 1.0.4 and earlier versions.
#' @param ... not used
#'
#' @return a data frame with the columns key, method and RMSE
#'
#' @details The RMSE is calculated on the same measurements that were used
#' for fitting, so it is lower for the more flexible methods. See
#' \code{\link{growth_cv}} for a cross-validated comparison of the methods.
#' For the hierarchical methods the fitted values of individual trees are
#' used.
#'
#' @examples
#' data(parameters)
#' data(data_trees)
#'
#' simulation <- XPSgrowth(data_trees = data_trees[c(1:27),],
#'      parameters = parameters,
#'      ID_vars = c("Species", "Tissue", "Site", "Year", "Tree"),
#'      fitting_method = c("gam"))
#'
#' summary(simulation)
#'
#' @method summary xpsg
#' @export

summary.xpsg <- function(object, include_added_zeros = FALSE, ...){

  key <- NULL
  method <- NULL
  width_pred <- NULL
  width <- NULL

  fitted <- object[["fitted"]]

  if (is.null(fitted)){
    stop("There are no fitted values in the object")
  }

  # The added zeros are not measurements
  if (include_added_zeros == FALSE & "note" %in% colnames(fitted)){
    fitted <- fitted[fitted$note != "added zero", ]
  }

  s1 <-  group_by(fitted, key, method) %>%
    summarise(RMSE =sqrt(sum((width_pred - width)^2)/n()), .groups = "drop")

  return(s1)

}
