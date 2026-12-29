#' rTG: Methods to Analyse Seasonal Radial Tree Growth Data
#'
#' Methods for fitting and comparing regression algorithms that describe the
#' seasonal dynamics of secondary tree growth (xylem and phloem), measured on
#' microcores or with dendrometers.
#'
#' The core function is \code{\link{XPSgrowth}}, which fits the selected
#' methods to each series. Its output can be explored with \code{print},
#' \code{plot}, \code{summary} and \code{predict}, and analysed further with
#' \code{\link{growth_phenology}} (timing and rate of growth),
#' \code{\link{growth_cv}} (cross-validated comparison of the methods) and
#' \code{\link{growth_boot}} (bootstrap uncertainty of the curves and of the
#' phenology). Data with dates or date-times are converted with
#' \code{\link{prepare_growth_data}}.
#'
#' @references Jevsenak, J., Gricar, J., Rossi, S., Prislan, P., 2022.
#' Modelling seasonal dynamics of secondary growth in R. Ecography 2022,
#' e06030. \doi{10.1111/ecog.06030}
#'
#' @keywords internal
#' @import ggplot2
#' @importFrom brnn brnn
#' @importFrom dplyr summarise group_by n rename mutate distinct all_of select
#' anti_join mutate_all
#' @importFrom magrittr %>%
#' @importFrom methods is
#' @importFrom mgcv gam
#' @importFrom minpack.lm nlsLM nls.lm.control
#' @importFrom scam scam
#' @importFrom stats nls nls.control predict coef
#' @importFrom utils capture.output setTxtProgressBar txtProgressBar
"_PACKAGE"
