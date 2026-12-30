#' XPSgrowth
#'
#' XylemPhloemSeasonalGrowth: This Function fits and compares the selected
#' methods for modeling seasonal xylem and phloem data.
#'
#' @details
#' Each series, i.e. each combination of the ID variables, is fitted
#' separately with each of the selected methods. A series that cannot be
#' fitted with one of the methods does not stop the calculation: it is
#' skipped, a warning is given at the end, and the series is listed in the
#' element \code{failed} of the output.
#'
#' \strong{Fitting methods}
#' \itemize{
#'  \item "gompertz": \code{width = a * exp(-exp(b - k * doy))}
#'  \item "double_gompertz": \code{width = a1 * exp(-b1 * exp(-k1 * doy)) + a2
#'  * exp(-b2 * exp(-k2 * doy))}, see \code{\link{double_gompertz}}. Note that
#'  b1 and b2 correspond to exp(b) of the Gompertz function. The model is
#'  fitted with log(b1) and log(b2), the reported values are transformed back.
#'  \item "logistic": \code{width = a / (1 + exp(-k * (doy - t0)))}
#'  \item "richards": \code{width = a * (1 + nu * exp(-k * (doy - t0)))^(-1 /
#'  nu)}
#'  \item "weibull": \code{width = a * (1 - exp(-(doy / b)^c))}
#'  \item "custom": the function given in the argument 'custom_formula'
#'  \item "gam": General Additive Model with a P-spline
#'  \item "scam": monotone increasing P-spline (shape constrained additive
#'  model), which uses the parameter gam_k
#'  \item "brnn": Bayesian Regularised Neural Network
#'  \item "hgam" and "mixed_gompertz": hierarchical models for series that
#'  consist of several trees, see the argument 'tree_var'. One curve is fitted
#'  for the whole series, together with the deviations of individual trees. In
#'  "hgam" each tree has its own smooth deviation from the common GAM curve,
#'  "mixed_gompertz" is a Gompertz function with random effects of trees.
#' }
#'
#' \strong{Initial parameter values}. The Gompertz function is first fitted
#' with the manually defined parameters, if they are given. If this does not
#' result in a fit and 'search_initial_gom' is TRUE, the initial values are
#' calculated from the data, and only if this fails, the grid of values from
#' the arguments 'gom_a_range', 'gom_b_range' and 'gom_k_range' is searched.
#' For the double Gompertz function the search starts from several sets of
#' initial values derived from the Gompertz function (the curve is split into
#' two components) and selects the fit with the lowest residual sum of
#' squares. The asymptotes and rates of the two components (a1, a2, k1, k2)
#' are not allowed to be negative, and the rates have an upper limit (see
#' 'd_gom_min_intervals'), because a component that is completed between two
#' sampling dates follows the noise in the data. If the second component does
#' not improve the fit, the double Gompertz function reduces to the Gompertz
#' function and a2 is 0. Random combinations of the values in the 'd_gom_..._range'
#' arguments are tested only if the Gompertz function cannot be fitted
#' either. The logistic, Richards and Weibull functions always use initial
#' values calculated from the data. The shape parameter nu of the Richards
#' function has an upper limit (argument 'richards_max_nu').
#'
#' \strong{Zero observations}. With add_zeros = "auto" (default) zeros are
#' added before the first measurement only for the series whose first
#' measurement is zero or close to zero (see 'add_zeros_threshold'). For
#' other series growth has started before the first sampling, or the tissue
#' is present all year (e.g. phloem), so zeros before the first measurement
#' would not describe the data. Use add_zeros = "always" (or TRUE) to add the
#' zeros to all series, which was the behaviour of rTG 1.0.4 and earlier
#' versions.
#'
#' The numerical thresholds used to discard straight-line fits and in the
#' post-process algorithm are relative to the size of the fitted curve, so the
#' results do not depend on the unit of width (e.g. micrometres or
#' millimetres).
#'
#' @param data_trees a data frame with ID variables and wood formation data with
#' columns doy and width
#' @param parameters a data frame with ID variables and initial parameter values
#' for the selected methods
#' @param search_initial_gom logical, should the algorithm to search initial
#' Gompertz parameters be applied? The search is used for each series where
#' the manually defined Gompertz parameter values do not result in a fit (or
#' are not given), and the values found by the search then replace them
#' @param search_initial_double_gom logical, should the algorithm to search
#' initial parameters for double Gompertz function be applied? The search is
#' used for each series where the manually defined parameter values for double
#' Gompertz do not result in a fit (or are not given), and the values found by
#' the search then replace them
#' @param fitting_method vector of one or more methods to be compared:
#' "gompertz", "double_gompertz", "gam", "brnn", "scam", "richards",
#' "logistic", "weibull", "custom", "hgam", "mixed_gompertz". See Details.
#' @param ID_vars character vector of variables which indicate column names of
#' ID variables
#' @param fitted_save logical, should the fitted curves be saved in current
#' working directory?
#' @param add_zeros should zero observations at the beginning of growing season
#' be added? "auto" (default) adds them only to the series whose first
#' measurement is zero or close to zero, "always" (or TRUE) adds them to all
#' series and "never" (or FALSE) to none. See Details.
#' @param add_zeros_before if 'min' (character) then zeros will be added prior
#' to the first observation in each year. Alternatively, users can specify
#' absolute doy prior which zeros will be added. No zeros are added to a
#' series that starts on the first day of the year.
#' @param post_process logical, should the post-process algorithm be applied?
#' @param unified_parameters logical, if TRUE, the algorithm will use only
#' manually selected function parameters. See the arguments 'gom_a', 'gom_b',
#' 'd_gom_k', 'd_gom_a1', 'd_gom_a2', 'd_gom_b1', 'd_gom_b2', 'd_gom_k1',
#' 'd_gom_k2', 'brnn_neurons', 'gam_k' and 'gam_sp'. Default is FALSE
#' @param gom_a numeric, the parameter a for the Gompertz function
#' @param gom_b numeric, the parameter b for the Gompertz function
#' @param gom_k numeric, the parameter k for the Gompertz function
#' @param d_gom_a1 numeric, the parameter a1 for the double Gompertz function
#' @param d_gom_a2 numeric, the parameter a2 for the double Gompertz function
#' @param d_gom_b1 numeric, the parameter b1 for the double Gompertz function
#' @param d_gom_b2 numeric, the parameter b2 for the double Gompertz function
#' @param d_gom_k1 numeric, the parameter k1 for the double Gompertz function
#' @param d_gom_k2 numeric, the parameter k2 for the double Gompertz function
#' @param brnn_neurons positive integer, the number of neurons to be used by
#' the BRNN method
#' @param gam_k numeric, the parameter k for General Additive Model (GAM)
#' @param gam_sp numeric, the parameter sp for General Additive Model (GAM)
#' @param gom_a_range a numerical vector of the possible values of the
#' parameter a, which is considered in the search for the initial Gompertz
#' parameter values
#' @param gom_b_range a numerical vector of the possible values of the
#' parameter b, which is considered in the search for the initial Gompertz
#' parameter values
#' @param gom_k_range a numerical vector of the possible values of the
#' parameter k, which is considered in the search for the initial Gompertz
#' parameter values
#' @param d_gom_a1_range A numerical vector representing the range of potential
#' values for the 'a1' parameter within the double Gompertz function.
#' @param d_gom_a2_range A numerical vector representing the range of potential
#' values for the 'a2' parameter within the double Gompertz function.
#' @param d_gom_b1_range A numerical vector representing the range of potential
#' values for the 'b1' parameter within the double Gompertz function.
#' @param d_gom_b2_range A numerical vector representing the range of potential
#' values for the 'b2' parameter within the double Gompertz function.
#' @param d_gom_k1_range A numerical vector representing the range of potential
#' values for the 'k1' parameter within the double Gompertz function.
#' @param d_gom_k2_range A numerical vector representing the range of potential
#' values for the 'k2' parameter within the double Gompertz function. In the
#' search for the initial parameters of the double Gompertz function, random
#' combinations of the values from the six ranges are tested.
#' @param add_zeros_threshold numeric, used with add_zeros = "auto": zeros are
#' added to a series if its first measurement is not larger than this share of
#' the largest measurement of the series. The default is 0.01.
#' @param tree_var character, the name of the column in data_trees which
#' identifies the trees within a series. It is required by the hierarchical
#' methods "hgam" and "mixed_gompertz" and must not be one of the ID
#' variables. If it is given, zero observations are added for each tree
#' separately.
#' @param custom_formula a formula for the fitting method "custom", with width
#' as the response and doy as the independent variable, e.g.
#' \code{width ~ a * (1 - exp(-k * doy))^3}
#' @param custom_start a named list or vector with the starting values of the
#' parameters in 'custom_formula'
#' @param d_gom_best_of positive integer. When random combinations of the
#' values from the 'd_gom_..._range' arguments are tested (see Details), they
#' are tested until this number of fits is collected, and the fit with the
#' lowest residual sum of squares is selected. The default is 10.
#' @param d_gom_min_intervals non-negative number. Each component of the double
#' Gompertz function has to take at least this number of sampling intervals
#' (the median time between two sampling dates of the series) to grow from
#' 5 \% to 95 \% of its size. The default is 3, i.e. three weeks for weekly
#' samples. Use 0 for no limit.
#' @param richards_max_nu number not lower than 1, the upper limit of the shape
#' parameter nu of the Richards function. With the default (3) growth is
#' fastest when 37 \% (nu close to 0) to 63 \% (nu = 3) of the final size is
#' reached. With a much larger nu the curve rises exponentially and stops
#' abruptly. The standard error of nu is NA if nu is at the limit. Use Inf for
#' no limit.
#' @param mixed_random character vector with the parameters of the Gompertz
#' function ("a", "b", "k") that vary among trees in the method
#' "mixed_gompertz". The default is "a". If the model with several varying
#' parameters cannot be fitted to a series, only the asymptote a varies and
#' the deviations of the other parameters are NA in 'tree_effects'.
#' @param keep_models logical, should the fitted model objects be returned in
#' the element 'models' of the output? The default is TRUE. Use FALSE for
#' large data sets to save memory.
#' @param seed an optional integer. If given, set.seed(seed) is called at the
#' start, so the results of the methods that use random numbers ("brnn", and
#' "double_gompertz" when random initial values are needed) can be
#' reproduced.
#' @param fitted_save_dir character, the folder in which the plots are saved
#' if fitted_save = TRUE. The default is the current working directory.
#' @param progress logical, should the progress bar be shown? The default is
#' TRUE.
#'
#' @return a list of class 'xpsg' with the following elements:
#' \enumerate{
#'  \item $fitted - a data frame with fitted values
#'  \item $gompertz_initial_parameters - a data frame with the initial parameter values for the Gompertz function, for the series where they were calculated from the data or found by the search.
#'  \item $gompertz_initial_parameters_errors - the series for which the Gompertz function could not be fitted.
#'  \item $gompertz_model_parameters - a data frame with final model coefficients for the Gompertz function.
#'  \item $double_gompertz_initial_parameters - a data frame with the initial parameter values for the double Gompertz function, for the series where they were found by the search.
#'  \item $double_gompertz_initial_parameters_errors - the series for which the double Gompertz function could not be fitted.
#'  \item $double_gompertz_model_parameters - a data frame with final model coefficients for the double Gompertz function.
#'  \item $failed - a data frame with the series (key) that could not be fitted, the fitting method and the reason.
#'  \item $daily - a data frame with the fitted curves with one value per day (width_pred) and the daily increment (rate). It is used by \code{\link{growth_phenology}}, \code{predict} and \code{plot}.
#'  \item $parameters - a data frame with the parameters and their standard errors for all parametric methods, in long format.
#'  \item $models - the fitted model objects, a list with one element for each method, which is a list with one model for each series.
#'  \item $tree_effects - the deviations of the trees from the common curve for the method "mixed_gompertz".
#'  \item $daily_trees - the daily curves of the trees for the hierarchical methods.
#'  \item $data - the data used for fitting, with the added zeros.
#'  \item $settings - the arguments of the function, used by \code{\link{growth_cv}} and \code{\link{growth_boot}}.
#'}
#'
#' @seealso \code{\link{growth_phenology}}, \code{\link{growth_cv}},
#' \code{\link{growth_boot}}, \code{\link{prepare_growth_data}},
#' \code{\link{plot.xpsg}}, \code{\link{summary.xpsg}}
#'
#' @export
#'
#' @examples
#' library(rTG)
#'
#' # 1 Example on xylem and phloem data
#' data(parameters)
#' data(data_trees)
#'
#' # subset data_trees
#' data_trees <- data_trees[c(1:27),]
#'
#' # 1a Example using neural network
#' simulation_1a <- XPSgrowth(data_trees = data_trees,
#'      parameters = parameters,
#'      ID_vars = c("Species", "Tissue", "Site", "Year", "Tree"),
#'      fitting_method = c("brnn"),
#'      fitted_save = FALSE,
#'      search_initial_gom = FALSE,
#'      add_zeros = TRUE,
#'      add_zeros_before = 'min',
#'      post_process = TRUE)
#'
#' # 1b Example on Gompertz and double Gompertz function. No parameter
#' # values are needed, the initial values are calculated from the data
#' simulation_1b <- XPSgrowth(data_trees = data_trees,
#'      ID_vars = c("Species", "Tissue", "Site", "Year"),
#'      fitting_method = c("gompertz", "double_gompertz"),
#'      seed = 1)
#'
#' simulation_1b
#' plot(simulation_1b)
#'
#' # Obtain model parameters
#' simulation_1b$parameters
#'
#' # 2 Example on dendrometer data
#' data("data_dendrometers")
#'
#' simulation_2 <- XPSgrowth(data_dendrometers, unified_parameters = TRUE,
#'                   ID_vars = c("site", "species", "year", "tree"),
#'                   fitting_method = c("brnn", "gam"),
#'                   brnn_neurons = 2, gam_k = 9, gam_sp = 0.5,
#'                   search_initial_gom = TRUE, add_zeros = FALSE,
#'                   post_process = TRUE)
#'
#' plot(simulation_2)

XPSgrowth <- function(data_trees, parameters = NULL,
                 search_initial_gom = TRUE,
                 search_initial_double_gom = TRUE,
                 fitting_method = c("gompertz", "GAM", "brnn", "double_gompertz"),
                 ID_vars = NULL,
                 fitted_save = FALSE,
                 add_zeros = "auto",
                 add_zeros_before = 'min',
                 post_process = TRUE,
                 unified_parameters = FALSE,
                 gom_a = NA, gom_b = NA, gom_k = NA,
                 d_gom_a1 = NA, d_gom_a2 = NA,
                 d_gom_b1 = NA, d_gom_b2 = NA,
                 d_gom_k1 = NA, d_gom_k2 = NA,
                 brnn_neurons = NA,
                 gam_k = NA, gam_sp = NA,
                 gom_a_range = seq(0, 3000, by = 500),
                 gom_b_range = seq(0.01, 1000, by = 50),
                 gom_k_range = seq(0, 500, by = 2),
                 d_gom_a1_range = seq(0, 1, by = 0.001),
                 d_gom_a2_range = seq(0, 5, by = 0.01),
                 d_gom_b1_range = seq(0, 5, by = 0.001),
                 d_gom_b2_range = seq(0, 10, by = 0.1),
                 d_gom_k1_range = seq(0, 1, by = 0.001),
                 d_gom_k2_range = seq(0, 1, by = 0.001),
                 add_zeros_threshold = 0.01,
                 tree_var = NULL,
                 custom_formula = NULL,
                 custom_start = NULL,
                 d_gom_best_of = 10,
                 d_gom_min_intervals = 3,
                 richards_max_nu = 3,
                 mixed_random = "a",
                 keep_models = TRUE,
                 seed = NULL,
                 fitted_save_dir = NULL,
                 progress = TRUE
                 ){

  # Reproducible results of the methods that use random numbers
  if (!is.null(seed)){
    set.seed(seed)
  }

  # tibbles and other data frame extensions are converted to plain data frames
  data_trees <- as.data.frame(data_trees)

  if (!is.null(parameters)){
    parameters <- as.data.frame(parameters)
  }

  # make sure you have doy and width in lowercase
  if ("DOY" %in% colnames(data_trees)){data_trees <- rename(data_trees, "doy" = "DOY")}
  if ("Doy" %in% colnames(data_trees)){data_trees <- rename(data_trees, "doy" = "Doy")}
  if ("WIDTH" %in% colnames(data_trees)){data_trees <- rename(data_trees, "width" = "WIDTH")}
  if ("Width" %in% colnames(data_trees)){data_trees <- rename(data_trees, "width" = "Width")}

  # Columns doy & width must be present in data_trees
  if (!("doy" %in% colnames(data_trees))){
    stop("Column 'doy' is missing in data_trees")
  }

  if (!("width" %in% colnames(data_trees))){
    stop("Column 'width' is missing in data_trees")
  }

  # The column with tree identifiers
  if (!is.null(tree_var)){

    if (!(is.character(tree_var) && length(tree_var) == 1 &&
          tree_var %in% colnames(data_trees))){
      stop("tree_var should be the name of one column in data_trees")
    }

    if (tree_var %in% ID_vars){
      stop("tree_var should not be one of the ID_vars: ID_vars define the series, tree_var the trees within a series")
    }
  }

  # If ID_vars is null, we assume that all variables other than doy and width in data_trees are ID_vars
  if (is.null(ID_vars)){
    ID_vars <- colnames(data_trees)
    ID_vars <- ID_vars[!(ID_vars %in% c("doy", "width", tree_var))]
  }

  if (length(ID_vars) < 1){
    stop("data_trees should have at least one ID variable in addition to doy and width")
  }

  if (sum(ID_vars %in% colnames(data_trees) == FALSE)>0){
    stop("check your ID_vars, they don't exist in your data_trees")
  }

  # Missing values are not allowed in the columns that are used
  if (anyNA(data_trees[, unique(c(ID_vars, tree_var, "doy", "width")), drop = FALSE])){
    stop("Please remove missing values from data_trees")
  }

  # doy and width must be numeric
  for (num_var in c("doy", "width")){

    if (!is.numeric(data_trees[[num_var]])){

      if (inherits(data_trees[[num_var]], c("Date", "POSIXt"))){
        stop("Column 'doy' should be the day of the year. Use prepare_growth_data() to convert dates")
      }

      num_values <- suppressWarnings(as.numeric(as.character(data_trees[[num_var]])))

      if (anyNA(num_values)){
        stop(paste0("Column '", num_var, "' in data_trees should be numeric"))
      }

      data_trees[[num_var]] <- num_values
    }

    # a plain numeric vector: the results of e.g. tapply() and scale() are
    # arrays, which scam() does not accept
    data_trees[[num_var]] <- as.numeric(data_trees[[num_var]])
  }

  # Just in case, convert fitting methods to lowercase
  fitting_method <- unique(tolower(fitting_method))

  # All methods are checked before the first one is fitted
  if (length(fitting_method) < 1 ||
      sum(fitting_method %in% names(.rtg_methods()) == FALSE) > 0){
    stop(paste0("Select proper fitting_method! The options are '",
                paste(names(.rtg_methods()), collapse = "', '"), "'"))
  }

  if (any(fitting_method %in% .rtg_hier_methods()) & is.null(tree_var)){
    stop("The methods 'hgam' and 'mixed_gompertz' need the argument tree_var")
  }

  if ("custom" %in% fitting_method){

    if (!inherits(custom_formula, "formula") || is.null(custom_start) ||
        is.null(names(custom_start))){
      stop("The method 'custom' needs the arguments custom_formula and custom_start (a named list)")
    }

    if (!all(c("width", "doy") %in% all.vars(custom_formula))){
      stop("custom_formula should have width as the response and doy as the independent variable")
    }
  }

  if (!(is.character(mixed_random) && length(mixed_random) > 0 &&
        all(mixed_random %in% c("a", "b", "k")))){
    stop("mixed_random should be a vector with one or more of 'a', 'b' and 'k'")
  }

  if (!(is.numeric(d_gom_best_of) && length(d_gom_best_of) == 1 &&
        !is.na(d_gom_best_of) && d_gom_best_of >= 1)){
    stop("d_gom_best_of should be a positive integer")
  }

  if (!(is.numeric(d_gom_min_intervals) && length(d_gom_min_intervals) == 1 &&
        !is.na(d_gom_min_intervals) && d_gom_min_intervals >= 0)){
    stop("d_gom_min_intervals should be a non-negative number")
  }

  if (!(is.numeric(richards_max_nu) && length(richards_max_nu) == 1 &&
        !is.na(richards_max_nu) && richards_max_nu >= 1)){
    stop("richards_max_nu should be a number not lower than 1")
  }

  # add_zeros: TRUE and FALSE have the same meaning as in the previous versions
  if (is.logical(add_zeros) && length(add_zeros) == 1 && !is.na(add_zeros)){
    add_zeros <- ifelse(add_zeros, "always", "never")
  }

  if (!(is.character(add_zeros) && length(add_zeros) == 1 &&
        add_zeros %in% c("auto", "always", "never"))){
    stop("The argument 'add_zeros' should be 'auto', 'always' (or TRUE) or 'never' (or FALSE)")
  }

  if (!(is.numeric(add_zeros_threshold) && length(add_zeros_threshold) == 1 &&
        !is.na(add_zeros_threshold) && add_zeros_threshold >= 0)){
    stop("The argument 'add_zeros_threshold' should be a non-negative number")
  }

  # The argument add_zeros_before is 'min' or a positive number
  if (add_zeros != "never"){

    if (!(identical(add_zeros_before, 'min') ||
          (is.numeric(add_zeros_before) && length(add_zeros_before) == 1 &&
           !is.na(add_zeros_before) && add_zeros_before > 0))){

      stop("The argument 'add_zeros_before' should be 'min' or numeric and greater than 0")

    }
  }

  # If parameters table is provided, we make sure that all combinations are present
  if (!is.null(parameters) && unified_parameters == FALSE){

    if (sum(ID_vars %in% colnames(parameters) == FALSE)>0){
      stop("check your ID_vars, they don't exist in your parameters")
    }

  distinct_combinations_data <- data_trees %>% dplyr::select(all_of(ID_vars)) %>% distinct()
  distinct_combinations_data <- distinct_combinations_data %>% mutate_all(as.character)

  distinct_combinations_parameters <- parameters %>% dplyr::select(all_of(ID_vars)) %>% distinct()
  distinct_combinations_parameters <- distinct_combinations_parameters %>% mutate_all(as.character)

  missing_rows <- anti_join(distinct_combinations_data, distinct_combinations_parameters,
                            by = colnames(distinct_combinations_data))

  if (nrow(missing_rows) > 0){

    stop(
      "data_trees and parameters do not match\n
      The following rows are missing:\n",
      paste(apply(missing_rows, 1, paste, collapse = " | "), collapse = "\n")
    )

  }

  }

  # In case parameters table is missing, we simulate one
  if (is.null(parameters)){

    parameters <- data_trees %>% dplyr::select(all_of(ID_vars)) %>% distinct() %>%

      mutate(
        # The initial values of the Gompertz and double Gompertz functions
        # come from the data and from the search algorithm
        gom_a = NA_real_,
        gom_b = NA_real_,
        gom_k = NA_real_,

        d_gom_a1 = NA_real_,
        d_gom_a2 = NA_real_,
        d_gom_b1 = NA_real_,
        d_gom_b2 = NA_real_,
        d_gom_k1 = NA_real_,
        d_gom_k2 = NA_real_,

        brnn_neurons = 3,
        gam_k = 10,
        gam_sp = 0.5)

    if ("gam" %in% fitting_method & unified_parameters == FALSE){

      warning("No parameters for GAM were provided. The following default values will be used: gam_k = 10 and gam_sp = 0.5")

    }

    if ("brnn" %in% fitting_method & unified_parameters == FALSE){

      warning("No parameters for brnn were provided. The following default values will be used: brnn_neurons = 3")

    }

    if ("gompertz" %in% fitting_method & unified_parameters == FALSE & search_initial_gom == FALSE){

      warning("the parameter search_initial_gom was set to TRUE")

      search_initial_gom = TRUE

    }


    if ("double_gompertz" %in% fitting_method & unified_parameters == FALSE & search_initial_double_gom == FALSE){

      warning("the parameter search_initial_double_gom was set to TRUE")

      search_initial_double_gom = TRUE

    }

  }


  # If you use unified parameters, you must provide them
  if (unified_parameters == TRUE){

    if ("gompertz" %in% fitting_method){

      tm_g_p <- c(gom_a, gom_b, gom_k)

      if (sum(is.na(tm_g_p) > 0)   & search_initial_gom == FALSE){

        stop("If unified_parameters is used, you must provide Gompertz parameters")

      }
    }


    if ("double_gompertz" %in% fitting_method){

      tm_d_g_p <- c(d_gom_a1, d_gom_a2, d_gom_b1, d_gom_b2, d_gom_k1, d_gom_k2)

      if (sum(is.na(tm_d_g_p) > 0) & search_initial_double_gom == FALSE){

        stop("If unified_parameters is used, you must provide double Gompertz parameters")

      }
    }


    if ("brnn" %in% fitting_method){

      if (sum(is.na(brnn_neurons) > 0)){

        stop("If unified_parameters is used, you must provide brnn_neurons parameter")

      }
    }


    if ("gam" %in% fitting_method){

      tm_g_p <- c(gam_k, gam_sp)

      if (sum(is.na(tm_g_p) > 0)){

        stop("If unified_parameters is used, you must provide GAM parameters")


      }
    }

  }

  # Create data key
  data_trees$key <- .make_key(data_trees, ID_vars)

  if (unified_parameters == TRUE){

    parameters <- data.frame(key = unique(data_trees$key))

    parameters$gom_a <- gom_a
    parameters$gom_b <- gom_b
    parameters$gom_k <- gom_k
    parameters$d_gom_a1 <- d_gom_a1
    parameters$d_gom_a2 <- d_gom_a2
    parameters$d_gom_b1 <- d_gom_b1
    parameters$d_gom_b2 <- d_gom_b2
    parameters$d_gom_k1 <- d_gom_k1
    parameters$d_gom_k2 <- d_gom_k2
    parameters$brnn_neurons <- brnn_neurons
    parameters$gam_k <- gam_k
    parameters$gam_sp <- gam_sp

  } else {

    parameters$key <- .make_key(parameters, ID_vars)

  }

  # All settings that are needed to fit a series. They are also returned, so
  # the series can be fitted again (cross-validation, bootstrap)
  settings <- list(ID_vars = ID_vars,
                   tree_var = tree_var,
                   fitting_method = fitting_method,
                   add_zeros = add_zeros,
                   add_zeros_before = add_zeros_before,
                   add_zeros_threshold = add_zeros_threshold,
                   post_process = post_process,
                   search_initial_gom = search_initial_gom,
                   search_initial_double_gom = search_initial_double_gom,
                   d_gom_best_of = d_gom_best_of,
                   d_gom_min_intervals = d_gom_min_intervals,
                   richards_max_nu = richards_max_nu,
                   mixed_random = mixed_random,
                   custom_formula = custom_formula,
                   custom_start = custom_start,
                   ranges = list(gom_a = gom_a_range, gom_b = gom_b_range,
                                 gom_k = gom_k_range,
                                 d_gom_a1 = d_gom_a1_range, d_gom_a2 = d_gom_a2_range,
                                 d_gom_b1 = d_gom_b1_range, d_gom_b2 = d_gom_b2_range,
                                 d_gom_k1 = d_gom_k1_range, d_gom_k2 = d_gom_k2_range),
                   parameters = parameters)

  settings <- .make_grids(settings)

  # The series are prepared once and used by all methods
  unique_keys <- unique(data_trees$key)

  series <- lapply(unique_keys, function(i){
    .prepare_series(data_trees[data_trees$key == i, ], settings)
  })

  names(series) <- unique_keys

  # Results
  list_temps <- list()
  list_daily <- list()
  list_daily_trees <- list()
  list_parameters <- list()
  list_tree_effects <- list()
  models <- list()

  # the tables of the Gompertz and double Gompertz functions
  gom_tables <- list(gompertz = list(solution = list(), extracted = list(),
                                     errors = character()),
                     double_gompertz = list(solution = list(), extracted = list(),
                                            errors = character()))

  # Series that could not be fitted
  failed <- data.frame(key = character(), method = character(),
                       reason = character(), stringsAsFactors = FALSE)

  if (fitted_save == TRUE & !is.null(fitted_save_dir)){

    if (!dir.exists(fitted_save_dir)){
      stop("fitted_save_dir does not exist")
    }
  }

  # Progress bar
  if (progress == TRUE){

    pb <- txtProgressBar(min = 0, max = length(fitting_method), style = 3)
    on.exit(close(pb), add = TRUE)

  }

  pbar_holder = 1

  for (ut in fitting_method){

    if (keep_models == TRUE){
      models[[ut]] <- list()
    }

    for (i in unique_keys){

      temp_parameters <- as.list(parameters[parameters$key == i, , drop = FALSE][1, ])

      temp_result <- .fit_series(ut, series[[i]], temp_parameters, settings)

      if (temp_result$ok == FALSE){

        failed[nrow(failed) + 1, ] <- list(i, ut, temp_result$reason)

        if (ut %in% names(gom_tables)){
          gom_tables[[ut]]$errors <- c(gom_tables[[ut]]$errors, i)
        }

        next()
      }

      temp_fit <- temp_result$fit

      # 1 Fitted values
      temp_data <- temp_result$fitted
      temp_data$method <- ut

      list_temps[[length(list_temps) + 1]] <- temp_data

      # 2 Daily curves
      list_daily[[length(list_daily) + 1]] <- data.frame(key = i, method = ut,
                                                        temp_result$daily,
                                                        stringsAsFactors = FALSE)

      if (!is.null(temp_result$daily_trees)){

        list_daily_trees[[length(list_daily_trees) + 1]] <-
          data.frame(key = i, method = ut, temp_result$daily_trees,
                     stringsAsFactors = FALSE)
      }

      # 3 Model parameters
      if (!is.null(temp_fit$coef)){

        list_parameters[[length(list_parameters) + 1]] <-
          data.frame(key = i, method = ut, parameter = names(temp_fit$coef),
                     estimate = as.numeric(temp_fit$coef),
                     std_error = as.numeric(temp_fit$se),
                     stringsAsFactors = FALSE)
      }

      if (ut %in% names(gom_tables)){

        gom_tables[[ut]]$extracted[[length(gom_tables[[ut]]$extracted) + 1]] <-
          data.frame(ID = i, t(temp_fit$coef), stringsAsFactors = FALSE)

        # These are the initial input parameters, calculated from the data or
        # found by the search algorithm
        if (!identical(temp_fit$source, "manual")){

          gom_tables[[ut]]$solution[[length(gom_tables[[ut]]$solution) + 1]] <-
            data.frame(ID = i, t(temp_fit$start), stringsAsFactors = FALSE)
        }
      }

      if (!is.null(temp_fit$tree_effects)){

        list_tree_effects[[length(list_tree_effects) + 1]] <-
          data.frame(key = i, method = ut, temp_fit$tree_effects,
                     stringsAsFactors = FALSE)
      }

      # 4 Model objects
      if (keep_models == TRUE){
        models[[ut]][[i]] <- temp_fit$model
      }

      if (fitted_save == TRUE){

        file_prefix <- switch(ut, gompertz = "gom_", double_gompertz = "d_gom_",
                              paste0(ut, "_"))

        file_name <- paste0(file_prefix, i, ".png")

        if (!is.null(fitted_save_dir)){
          file_name <- file.path(fitted_save_dir, file_name)
        }

        .save_fitted_plot(temp_data, file_name)
      }
    }

    if (progress == TRUE){
      setTxtProgressBar(pb, pbar_holder)
    }

    pbar_holder = pbar_holder + 1

  } # end of ut


  if (length(list_temps) < 1){

    if ("double_gompertz" %in% fitting_method & search_initial_double_gom == FALSE){

      stop("all trials to fit the data failed. \ntry to set the parameter search_initial_double_gom = TRUE ")

    }

    if ("gompertz" %in% fitting_method & search_initial_gom == FALSE){

      stop("all trials to fit the data failed. \ntry to set the parameter search_initial_gom = TRUE ")

    }

  }

  # Series that could not be fitted are reported
  if (nrow(failed) > 0){

    warning(paste0(nrow(failed), " combination(s) of series and fitting method could not be fitted. ",
                   "See the element 'failed' of the output."))

  }

  rownames(failed) <- NULL

  # The fitted values of the hierarchical methods have one more column
  if (any(fitting_method %in% .rtg_hier_methods())){

    list_temps <- lapply(list_temps, function(x){

      if (!("width_pred_group" %in% colnames(x))){
        x$width_pred_group <- NA_real_
      }

      x[, c(setdiff(colnames(x), c("width_pred_group", "method")),
            "width_pred_group", "method")]
    })
  }

  fitted <- do.call(rbind, list_temps)

  if (!is.null(fitted)){
    rownames(fitted) <- NULL
  }

  # The tables of the Gompertz and double Gompertz functions. They are NA if
  # the method was not used
  gom_output <- .gompertz_tables(gom_tables, fitting_method)

  # ID variables are added to the daily curves and to the parameters
  id_table <- unique(data_trees[, c("key", ID_vars), drop = FALSE])

  add_id <- function(x){

    if (is.null(x)){
      return(NULL)
    }

    rownames(x) <- NULL

    cbind(id_table[match(x$key, id_table$key), ID_vars, drop = FALSE], x,
          row.names = NULL, stringsAsFactors = FALSE)
  }

  settings$zeros_added <- vapply(series, function(x){x$zeros_added}, logical(1))
  settings$starts_at_zero <- vapply(series, function(x){x$starts_at_zero}, logical(1))
  settings$gom_grid <- NULL
  settings$dg_grid <- NULL
  settings$rtg_version <- as.character(utils::packageVersion("rTG"))

  temp_data_all <- do.call(rbind, lapply(series, function(x){x$data}))
  rownames(temp_data_all) <- NULL

  output_list <- list(fitted = fitted,
                      gompertz_initial_parameters = gom_output$gompertz$solution,
                      gompertz_initial_parameters_errors = gom_output$gompertz$errors,
                      gompertz_model_parameters = gom_output$gompertz$extracted,
                      double_gompertz_initial_parameters = gom_output$double_gompertz$solution,
                      double_gompertz_initial_parameters_errors = gom_output$double_gompertz$errors,
                      double_gompertz_model_parameters = gom_output$double_gompertz$extracted,
                      failed = failed,
                      daily = add_id(do.call(rbind, list_daily)),
                      parameters = add_id(do.call(rbind, list_parameters)),
                      models = models,
                      tree_effects = do.call(rbind, list_tree_effects),
                      daily_trees = do.call(rbind, list_daily_trees),
                      data = temp_data_all,
                      settings = settings
                      )

  class(output_list) <- "xpsg"

  return(output_list)

}

# The grids of initial values for the search algorithms. The grid of the
# double Gompertz function consists of 10,000 random combinations of the
# values from the six ranges. They are sampled directly, without creating the
# table of all possible combinations.
.make_grids <- function(settings){

  methods <- settings$fitting_method
  ranges <- settings$ranges

  if (any(c("gompertz", "mixed_gompertz") %in% methods) &
      settings$search_initial_gom == TRUE){

    settings$gom_grid <- expand.grid(gom_a = ranges$gom_a,
                                     gom_b = ranges$gom_b,
                                     gom_k = ranges$gom_k)
  }

  if ("double_gompertz" %in% methods){

    n_grid <- 10000

    sample_range <- function(x){
      x[sample.int(length(x), n_grid, replace = TRUE)]
    }

    settings$dg_grid <- data.frame(d_gom_a1 = sample_range(ranges$d_gom_a1),
                                   d_gom_a2 = sample_range(ranges$d_gom_a2),
                                   d_gom_b1 = sample_range(ranges$d_gom_b1),
                                   d_gom_b2 = sample_range(ranges$d_gom_b2),
                                   d_gom_k1 = sample_range(ranges$d_gom_k1),
                                   d_gom_k2 = sample_range(ranges$d_gom_k2))
  }

  settings
}

# Creates the tables with the initial and the final parameters of the Gompertz
# and double Gompertz functions in the same form as in the previous versions
.gompertz_tables <- function(gom_tables, fitting_method){

  out <- list()

  for (method in names(gom_tables)){

    if (!(method %in% fitting_method)){

      out[[method]] <- list(solution = NA, errors = NA, extracted = NA)
      next()
    }

    solution <- do.call(rbind, gom_tables[[method]]$solution)
    extracted <- do.call(rbind, gom_tables[[method]]$extracted)
    errors <- gom_tables[[method]]$errors

    if (is.null(solution)){

      solution <- data.frame()

    } else if (method == "gompertz"){

      colnames(solution) <- c("ID", "solution_a", "solution_b", "solution_k")

    } else {

      solution <- solution[, c("ID", "a1", "a2", "b1", "b2", "k1", "k2")]
      colnames(solution) <- c("solutions_double_gompertz", "solution_a1",
                              "solution_a2", "solution_b1", "solution_b2",
                              "solution_k1", "solution_k2")
    }

    if (is.null(extracted)){
      extracted <- data.frame()
    }

    if (length(errors) < 1){
      errors <- NULL
    }

    out[[method]] <- list(solution = solution, errors = errors,
                          extracted = extracted)
  }

  out
}
