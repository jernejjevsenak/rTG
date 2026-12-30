#' data_treetalkers
#'
#' A data set with hourly dendrometer data of four trees from the growing season
#' 2026: one European beech, one silver fir and two Norway spruces from a mixed
#' forest at Osankarica on Pohorje, Slovenia.
#'
#' @details
#' The stem radius was recorded every hour by the point dendrometers of
#' TreeTalker Cyber devices (Nature 4.0), which are magnetic linear encoders.
#' The sensor repeats its values after every 2 mm of growth, and these steps
#' were joined. Spikes and readings of a stuck sensor were removed, so there are
#' gaps of several hours to several days. The sensors were not calibrated for
#' each tree, so the absolute values are approximate.
#'
#' The radius does not only change with growth. The stem also shrinks during the
#' day, in dry weather and in frost, and it swells during the night and after
#' rain. This is strongest in the spruce 91263120. The vignette
#' \code{vignette("dendrometers", package = "rTG")} shows how to get from these
#' data to growth curves.
#'
#' @format A data frame with 21639 rows and 4 variables:
#' \describe{
#'   \item{species}{Beech (Fagus sylvatica), Fir (Abies alba), Spruce (Picea
#'   abies)}
#'   \item{tree}{number of the device on the tree}
#'   \item{time}{date and time, Central European Time (UTC+1) during the whole
#'   year}
#'   \item{radius}{change of the stem radius since the beginning of May 2026, in
#'   micrometres}
#' }
#' @source Slovenian Forestry Institute, project READY (J4-70160)
#'
"data_treetalkers"
