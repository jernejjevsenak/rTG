#' double_gompertz
#'
#' The double Gompertz function, i.e. the sum of two Gompertz functions:
#' \code{a1 * exp(-b1 * exp(-k1 * x)) + a2 * exp(-b2 * exp(-k2 * x))}. It is
#' used by \code{\link{XPSgrowth}} when the fitting method 'double_gompertz'
#' is selected.
#'
#' @param x independent variable
#' @param a1 parameter a1
#' @param a2 parameter a2
#' @param b1 parameter b1
#' @param b2 parameter b2
#' @param k1 parameter k1
#' @param k2 parameter k2
#'
#' @return a numeric vector with the values of the double Gompertz function
#'
#' @keywords internal
#' @export

# define the double_gompertz function
double_gompertz <- function(x, a1, b1, k1, a2, b2, k2) {
  y1 <- a1 * exp(-b1 * exp(-k1 * x))
  y2 <- a2 * exp(-b2 * exp(-k2 * x))
  return(y1 + y2)
}

