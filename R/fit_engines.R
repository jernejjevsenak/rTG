# Fitting of one method to one prepared series. None of the functions is
# exported. Each .fit_* function returns NULL if the series cannot be fitted,
# or a list with the elements:
#   model     - the fitted model object
#   source    - where the initial parameter values came from: "manual",
#               "self-start" or "search" (NA for methods without them)
#   start     - the initial parameter values (as reported to the user)
#   coef, se  - the model parameters and their standard errors
#   asymptote - the upper asymptote of the curve (NA if there is none)

# ---------------------------------------------------------------------------
# general tools
# ---------------------------------------------------------------------------

# nls() or nlsLM() which returns NULL instead of an error, and also NULL if
# the fitted curve is a straight line
.try_nls <- function(formula, temp_data, start, use_lm = FALSE,
                     lower = NULL, upper = NULL, maxiter = 1000){

  fit <- NULL

  if (use_lm == TRUE & !is.null(lower)){

    # the initial values must be inside the limits
    lower <- lower[names(start)]
    upper <- if (is.null(upper)) rep(Inf, length(start)) else upper[names(start)]
    start <- as.list(pmin(pmax(unlist(start), lower), upper))

    capture.output(fit <- try(suppressWarnings(
      nlsLM(formula, data = temp_data, start = start,
            lower = lower, upper = upper,
            control = nls.lm.control(maxiter = maxiter))), silent = TRUE))

  } else if (use_lm == TRUE){

    capture.output(fit <- try(suppressWarnings(
      nlsLM(formula, data = temp_data, start = start,
            control = nls.lm.control(maxiter = maxiter))), silent = TRUE))

  } else {

    capture.output(fit <- try(nls(formula, data = temp_data, start = start,
                      nls.control(maxiter = 1000, tol = 1e-05,
                                  minFactor = 1/1024, printEval = FALSE,
                                  warnOnly = FALSE)), silent = TRUE))
  }

  if (!is(fit, "nls")){
    return(NULL)
  }

  pred <- try(as.numeric(predict(fit)), silent = TRUE)

  if (inherits(pred, "try-error") || length(pred) != nrow(temp_data)){
    return(NULL)
  }

  # In some cases, when data is very noise, straight line fits
  if (.is_straight_line(pred, temp_data$width)){
    return(NULL)
  }

  fit
}

# standard errors of the parameters of a nls model
.nls_se <- function(fit){

  cf <- coef(fit)
  se <- try(summary(fit)$coefficients[, "Std. Error"], silent = TRUE)

  if (inherits(se, "try-error") || length(se) != length(cf)){
    se <- rep(NA_real_, length(cf))
  }

  stats::setNames(as.numeric(se), names(cf))
}

# The initial values supplied by the functions that refit a series (cross-
# validation and bootstrap): the parameters of the model fitted to all data
.refit_start <- function(pars){

  start <- pars[[".start"]]

  if (is.null(start) || anyNA(start)){
    return(NULL)
  }

  as.list(start)
}

# ---------------------------------------------------------------------------
# initial values calculated from the data (self-start)
# ---------------------------------------------------------------------------

# Gompertz: the asymptote is set above the largest measurement, b and k come
# from the linear form log(-log(width / a)) = b - k * doy
.gompertz_starts <- function(doy, width){

  out <- list()
  ok <- width > 0

  if (sum(ok) < 3 || length(unique(doy[ok])) < 2){
    return(out)
  }

  for (mult in c(1.05, 1.3, 2)){

    a0 <- max(width) * mult
    z <- log(-log(width[ok] / a0))
    x <- doy[ok]
    cf <- try(coef(stats::lm(z ~ x)), silent = TRUE)

    if (inherits(cf, "try-error") || anyNA(cf) || cf[2] >= 0){
      next()
    }

    out[[length(out) + 1]] <- list(a = a0, b = unname(cf[1]), k = unname(-cf[2]))
  }

  out
}

# logistic: log(a / width - 1) = k * t0 - k * doy
.logistic_starts <- function(doy, width){

  out <- list()
  ok <- width > 0

  if (sum(ok) < 3 || length(unique(doy[ok])) < 2){
    return(out)
  }

  for (mult in c(1.05, 1.3, 2)){

    a0 <- max(width) * mult
    z <- log(a0 / width[ok] - 1)
    x <- doy[ok]
    cf <- try(coef(stats::lm(z ~ x)), silent = TRUE)

    if (inherits(cf, "try-error") || anyNA(cf) || cf[2] >= 0){
      next()
    }

    k <- unname(-cf[2])

    out[[length(out) + 1]] <- list(a = a0, k = k, t0 = unname(cf[1]) / k)
  }

  out
}

# Weibull: log(-log(1 - width / a)) = c * log(doy) - c * log(b)
.weibull_starts <- function(doy, width){

  out <- list()
  ok <- width > 0 & doy > 0

  if (sum(ok) < 3 || length(unique(doy[ok])) < 2){
    return(out)
  }

  for (mult in c(1.05, 1.3, 2)){

    a0 <- max(width) * mult
    z <- log(-log(1 - width[ok] / a0))
    x <- log(doy[ok])
    cf <- try(coef(stats::lm(z ~ x)), silent = TRUE)

    if (inherits(cf, "try-error") || anyNA(cf) || cf[2] <= 0){
      next()
    }

    shape <- unname(cf[2])

    out[[length(out) + 1]] <- list(a = a0, b = exp(-unname(cf[1]) / shape),
                                   c = shape)
  }

  out
}

# ---------------------------------------------------------------------------
# Gompertz
# ---------------------------------------------------------------------------

.fit_gompertz <- function(temp_data, pars, settings){

  gom_formula <- width ~ a*exp(-exp(b - k*doy))

  finish <- function(fit, source, start){

    list(model = fit, source = source, start = unlist(start),
         coef = coef(fit), se = .nls_se(fit),
         asymptote = unname(coef(fit)["a"]))
  }

  # 0 The parameters of the model fitted to all data (refits only)
  start <- .refit_start(pars)

  if (!is.null(start)){

    fit <- .try_nls(gom_formula, temp_data, start)

    if (is.null(fit)){
      fit <- .try_nls(gom_formula, temp_data, start, use_lm = TRUE)
    }

    if (!is.null(fit)){
      return(finish(fit, "manual", start))
    }
  }

  # 1 Manually defined parameters. When they are missing, nls would still
  # return a model, therefore they are used only if all three are available
  manual <- c(a = .par_value(pars, "gom_a"), b = .par_value(pars, "gom_b"),
              k = .par_value(pars, "gom_k"))

  if (!anyNA(manual)){

    fit <- .try_nls(gom_formula, temp_data, as.list(manual))

    if (!is.null(fit)){
      return(finish(fit, "manual", manual))
    }
  }

  if (settings$search_initial_gom == FALSE){
    return(NULL)
  }

  # 2 Initial values calculated from the data
  for (start in .gompertz_starts(temp_data$doy, temp_data$width)){

    fit <- .try_nls(gom_formula, temp_data, start)

    if (is.null(fit)){
      fit <- .try_nls(gom_formula, temp_data, start, use_lm = TRUE)
    }

    if (!is.null(fit)){
      return(finish(fit, "self-start", start))
    }
  }

  # 3 The search over the grid of initial values
  par_grid <- settings$gom_grid

  for (ii in seq_len(NROW(par_grid))){

    start <- list(a = par_grid$gom_a[ii], b = par_grid$gom_b[ii],
                  k = par_grid$gom_k[ii])

    fit <- .try_nls(gom_formula, temp_data, start)

    if (!is.null(fit)){
      return(finish(fit, "search", start))
    }
  }

  NULL
}

# ---------------------------------------------------------------------------
# double Gompertz
# ---------------------------------------------------------------------------

# The largest rate (k1, k2) of a component of the double Gompertz function. A
# component needs 4.07 / k days to grow from 5 % to 95 % of its final size
# (4.07 = log(log(20)) - log(log(20 / 19))). This has to take at least
# d_gom_min_intervals sampling intervals. A faster component is only a jump
# between two sampling dates, and its rate cannot be estimated from the data.
.double_gompertz_max_rate <- function(doy, min_intervals){

  dates <- sort(unique(doy))

  if (length(dates) < 2 || min_intervals <= 0){
    return(Inf)
  }

  (log(log(20)) - log(log(20 / 19))) /
    (min_intervals * stats::median(diff(dates)))
}

# The model is fitted with the logarithms of b1 and b2 (lb1, lb2), because b1
# and b2 can take extremely large values. The reported values are transformed
# back, so they correspond to the function double_gompertz(). The asymptotes
# (a1, a2) and the rates (k1, k2) of the two components cannot be negative, and
# the rates have an upper limit.
.fit_double_gompertz <- function(temp_data, pars, settings){

  dg_formula <- width ~ a1 * exp(-exp(lb1 - k1 * doy)) +
    a2 * exp(-exp(lb2 - k2 * doy))

  # the refits use the limit of the complete series
  max_rate <- pars[[".max_rate"]]

  if (is.null(max_rate)){
    max_rate <- .double_gompertz_max_rate(
      temp_data$doy[temp_data$note == "raw measurement"],
      settings$d_gom_min_intervals)
  }

  dg_lower <- c(a1 = 0, a2 = 0, lb1 = -Inf, lb2 = -Inf, k1 = 0, k2 = 0)
  dg_upper <- c(a1 = Inf, a2 = Inf, lb1 = Inf, lb2 = Inf,
                k1 = max_rate, k2 = max_rate)

  to_internal <- function(x){

    list(a1 = x[["a1"]], a2 = x[["a2"]],
         lb1 = log(max(x[["b1"]], 1e-8)), lb2 = log(max(x[["b2"]], 1e-8)),
         k1 = x[["k1"]], k2 = x[["k2"]])
  }

  to_reported <- function(x){

    c(a1 = x[["a1"]], b1 = exp(x[["lb1"]]), k1 = x[["k1"]],
      a2 = x[["a2"]], b2 = exp(x[["lb2"]]), k2 = x[["k2"]])
  }

  finish <- function(fit, source, start){

    cf <- coef(fit)
    se <- .nls_se(fit)
    cf_reported <- to_reported(cf)

    se_reported <- c(a1 = se[["a1"]], b1 = cf_reported[["b1"]] * se[["lb1"]],
                     k1 = se[["k1"]], a2 = se[["a2"]],
                     b2 = cf_reported[["b2"]] * se[["lb2"]], k2 = se[["k2"]])

    list(model = fit, source = source, start = to_reported(start),
         coef = cf_reported, se = se_reported,
         asymptote = cf_reported[["a1"]] + cf_reported[["a2"]])
  }

  # 0 The parameters of the model fitted to all data (refits only)
  start <- .refit_start(pars)

  if (!is.null(start)){

    fit <- .try_nls(dg_formula, temp_data, to_internal(start), use_lm = TRUE,
                    lower = dg_lower, upper = dg_upper)

    if (!is.null(fit)){
      return(finish(fit, "manual", to_internal(start)))
    }
  }

  # 1 Manually defined parameters, used only if all six are available
  manual <- c(a1 = .par_value(pars, "d_gom_a1"), a2 = .par_value(pars, "d_gom_a2"),
              b1 = .par_value(pars, "d_gom_b1"), b2 = .par_value(pars, "d_gom_b2"),
              k1 = .par_value(pars, "d_gom_k1"), k2 = .par_value(pars, "d_gom_k2"))

  if (!anyNA(manual)){

    fit <- .try_nls(dg_formula, temp_data, to_internal(manual), use_lm = TRUE,
                    lower = dg_lower, upper = dg_upper)

    if (!is.null(fit)){
      return(finish(fit, "manual", to_internal(manual)))
    }
  }

  if (settings$search_initial_double_gom == FALSE){
    return(NULL)
  }

  # 2 The search. Several fits are collected and the one with the lowest
  # residual sum of squares is selected
  candidates <- list()
  gompertz_fit <- NULL

  # 2a Initial values derived from the Gompertz function: the curve is split
  # into two components, one before and one after the inflection point. This
  # step does not use random numbers
  for (start in .gompertz_starts(temp_data$doy, temp_data$width)){

    fit <- .try_nls(width ~ a*exp(-exp(b - k*doy)), temp_data, start)

    if (is.null(fit)){
      next()
    }

    gompertz_fit <- fit
    cf <- coef(fit)
    t_i <- cf[["b"]] / cf[["k"]]

    for (share in c(0.5, 0.3, 0.7)){

      for (shift in c(0.5, 1.5) / cf[["k"]]){

        for (rate in c(1.5, 3) * cf[["k"]]){

          start_dg <- list(a1 = share * cf[["a"]], a2 = (1 - share) * cf[["a"]],
                           lb1 = rate * (t_i - shift), lb2 = rate * (t_i + shift),
                           k1 = rate, k2 = rate)

          fit_dg <- .try_nls(dg_formula, temp_data, start_dg, use_lm = TRUE,
                             lower = dg_lower, upper = dg_upper, maxiter = 200)

          if (!is.null(fit_dg)){
            candidates[[length(candidates) + 1]] <- list(fit = fit_dg, start = start_dg)
          }
        }
      }
    }

    break()
  }

  # 2b If the second component does not improve the fit, its parameters can
  # not be estimated and none of the fits above succeeds, or they are not better
  # than the Gompertz function. The double Gompertz function then reduces to the
  # Gompertz function (a2 = 0)
  rss_of <- function(fit){sum(stats::residuals(fit)^2)}

  if (!is.null(gompertz_fit)){

    not_better <- vapply(candidates, function(x){
      rss_of(x$fit) >= rss_of(gompertz_fit)}, logical(1))

    candidates <- candidates[!not_better]
  }

  if (length(candidates) < 1 & !is.null(gompertz_fit)){

    cf <- coef(gompertz_fit)
    se <- .nls_se(gompertz_fit)

    cf_reported <- c(a1 = cf[["a"]], b1 = exp(cf[["b"]]), k1 = cf[["k"]],
                     a2 = 0, b2 = 1, k2 = 0)

    return(list(model = gompertz_fit, source = "search", start = cf_reported,
                coef = cf_reported,
                se = c(a1 = se[["a"]], b1 = exp(cf[["b"]]) * se[["b"]],
                       k1 = se[["k"]], a2 = NA_real_, b2 = NA_real_,
                       k2 = NA_real_),
                asymptote = cf[["a"]]))
  }

  # 2c If the Gompertz function can not be fitted either: random combinations
  # of the values from the user-defined ranges
  if (length(candidates) < 1){

    par_grid <- settings$dg_grid

    for (ii in seq_len(min(NROW(par_grid), 2000))){

      start_dg <- to_internal(c(a1 = par_grid$d_gom_a1[ii], a2 = par_grid$d_gom_a2[ii],
                                b1 = par_grid$d_gom_b1[ii], b2 = par_grid$d_gom_b2[ii],
                                k1 = par_grid$d_gom_k1[ii], k2 = par_grid$d_gom_k2[ii]))

      fit_dg <- .try_nls(dg_formula, temp_data, start_dg, use_lm = TRUE,
                         lower = dg_lower, upper = dg_upper, maxiter = 200)

      if (!is.null(fit_dg)){
        candidates[[length(candidates) + 1]] <- list(fit = fit_dg, start = start_dg)
      }

      if (length(candidates) >= settings$d_gom_best_of){
        break()
      }
    }
  }

  if (length(candidates) < 1){
    return(NULL)
  }

  rss <- vapply(candidates, function(x){rss_of(x$fit)}, numeric(1))
  best <- candidates[[which.min(rss)]]

  finish(best$fit, "search", best$start)
}

# ---------------------------------------------------------------------------
# logistic, Richards, Weibull and user-defined functions
# ---------------------------------------------------------------------------

# log(1 + exp(z)) without overflow for large z
.log1pexp <- function(z){

  pmax(z, 0) + log1p(exp(-abs(z)))

}

.fit_curve <- function(method, temp_data, pars, settings){

  lower <- NULL
  upper <- NULL

  if (method == "logistic"){

    curve_formula <- width ~ a / (1 + exp(-k * (doy - t0)))
    starts <- .logistic_starts(temp_data$doy, temp_data$width)
    to_reported <- function(x){unlist(x)}
    se_reported <- function(se, cf){se}

  } else if (method == "richards"){

    # width = a * (1 + nu * exp(-k * (doy - t0)))^(-1 / nu), with nu on the
    # logarithmic scale, so it stays positive, and written in a form that can
    # not overflow. nu needs an upper limit: with a very large nu the curve
    # rises exponentially and stops abruptly
    curve_formula <- width ~ a * exp(-.log1pexp(lnu - k * (doy - t0)) / exp(lnu))
    lower <- c(a = -Inf, k = -Inf, t0 = -Inf, lnu = -Inf)
    upper <- c(a = Inf, k = Inf, t0 = Inf, lnu = log(settings$richards_max_nu))

    starts <- list()
    logistic_starts <- .logistic_starts(temp_data$doy, temp_data$width)

    # the fitted logistic function (nu = 1) is the first set of initial
    # values, so the Richards function can not fit worse than the logistic
    for (start in logistic_starts){

      fit <- .try_nls(width ~ a / (1 + exp(-k * (doy - t0))), temp_data, start,
                      use_lm = TRUE)

      if (!is.null(fit)){

        starts[[1]] <- c(as.list(coef(fit)), list(lnu = 0))
        break()
      }
    }

    for (start in logistic_starts){
      for (lnu in c(0, log(0.1), log(3))){
        starts[[length(starts) + 1]] <- c(start, list(lnu = lnu))
      }
    }

    to_reported <- function(x){
      c(a = x[["a"]], k = x[["k"]], t0 = x[["t0"]], nu = exp(x[["lnu"]]))
    }

    # the standard error is not defined for nu at its upper limit
    se_reported <- function(se, cf){
      at_limit <- cf[["lnu"]] > upper[["lnu"]] - 1e-6
      c(a = se[["a"]], k = se[["k"]], t0 = se[["t0"]],
        nu = ifelse(at_limit, NA_real_, exp(cf[["lnu"]]) * se[["lnu"]]))
    }

  } else if (method == "weibull"){

    curve_formula <- width ~ a * (1 - exp(-(doy / b)^c))
    starts <- .weibull_starts(temp_data$doy, temp_data$width)
    to_reported <- function(x){unlist(x)}
    se_reported <- function(se, cf){se}

  } else {

    # user-defined function
    curve_formula <- settings$custom_formula
    starts <- list(as.list(settings$custom_start))
    to_reported <- function(x){unlist(x)}
    se_reported <- function(se, cf){se}

  }

  refit <- .refit_start(pars)

  if (!is.null(refit)){

    if (method == "richards"){
      refit <- list(a = refit$a, k = refit$k, t0 = refit$t0, lnu = log(refit$nu))
    }

    starts <- c(list(refit), starts)
  }

  best <- NULL
  best_rss <- Inf

  for (start in starts){

    fit <- .try_nls(curve_formula, temp_data, start, use_lm = TRUE,
                    lower = lower, upper = upper)

    if (!is.null(fit)){

      rss <- sum(stats::residuals(fit)^2)

      if (rss < best_rss){
        best <- list(fit = fit, start = start)
        best_rss <- rss
      }

      # the parameters of the model fitted to all data are sufficient
      if (!is.null(refit)){
        break()
      }
    }
  }

  if (is.null(best)){
    return(NULL)
  }

  cf <- coef(best$fit)
  cf_reported <- to_reported(cf)

  list(model = best$fit,
       source = ifelse(method == "custom", "manual", "self-start"),
       start = to_reported(best$start), coef = cf_reported,
       se = se_reported(.nls_se(best$fit), cf),
       asymptote = ifelse("a" %in% names(cf_reported) & method != "custom",
                          cf_reported[["a"]], NA_real_))
}

# ---------------------------------------------------------------------------
# brnn, gam and scam
# ---------------------------------------------------------------------------

.fit_smooth <- function(method, temp_data, pars, settings){

  if (method == "brnn"){

    neurons <- .par_value(pars, "brnn_neurons", 3)

    capture.output(fit <- try(brnn(width ~ doy, data = temp_data,
                                   neurons = neurons), silent=TRUE))

  } else if (method == "gam"){

    gam_k <- .par_value(pars, "gam_k", 10)
    gam_sp <- .par_value(pars, "gam_sp", 0.5)

    fit <- try(gam(width ~ s(doy, k = gam_k, bs ="ps", sp = gam_sp),
                   data = temp_data, method = "REML"), silent = TRUE)

  } else {

    # monotone increasing P-spline, the smoothing parameter is estimated
    gam_k <- .par_value(pars, "gam_k", 10)

    fit <- try(suppressWarnings(scam(width ~ s(doy, k = gam_k, bs = "mpi"),
                                     data = temp_data)), silent = TRUE)
  }

  if (inherits(fit, "try-error")){
    return(.fit_error_text(fit))
  }

  list(model = fit, source = NA_character_, start = NULL, coef = NULL,
       se = NULL, asymptote = NA_real_)
}

# ---------------------------------------------------------------------------
# hierarchical models: one curve for the series and deviations of the trees
# ---------------------------------------------------------------------------

.fit_hier <- function(method, temp_data, pars, settings){

  if (nlevels(temp_data$rtg_tree) < 2){
    return("at least two trees are needed for a hierarchical model")
  }

  if (method == "hgam"){

    gam_k <- .par_value(pars, "gam_k", 10)
    gam_sp <- .par_value(pars, "gam_sp", 0.5)

    # mgcv warns about two smooths of the same variable, which is intended
    fit <- try(suppressWarnings(
      gam(width ~ s(doy, k = gam_k, bs = "ps", sp = gam_sp) +
            s(doy, rtg_tree, bs = "fs", k = 5),
          data = temp_data, method = "REML")), silent = TRUE)

    if (inherits(fit, "try-error")){
      return(.fit_error_text(fit))
    }

    return(list(model = fit, source = NA_character_, start = NULL,
                coef = NULL, se = NULL, asymptote = NA_real_,
                tree_effects = NULL))
  }

  # mixed-effects Gompertz. The fixed effects start from the Gompertz
  # function fitted to all trees together
  pooled <- .fit_gompertz(temp_data, pars, settings)

  if (is.null(pooled)){
    return("the Gompertz function could not be fitted to the pooled data")
  }

  start <- coef(pooled$model)

  # if the model with the selected random effects fails, the simplest one
  # (random asymptote) is tried
  random_sets <- unique(list(settings$mixed_random, "a"))

  fit <- NULL

  for (random_set in random_sets){

    random_formula <- stats::as.formula(paste(paste(random_set, collapse = " + "), "~ 1"))

    fit <- try(suppressWarnings(nlme::nlme(
      width ~ a*exp(-exp(b - k*doy)),
      data = temp_data,
      fixed = a + b + k ~ 1,
      random = nlme::pdDiag(random_formula),
      groups = ~ rtg_tree,
      start = start,
      control = nlme::nlmeControl(maxIter = 200, pnlsMaxIter = 30,
                                  msMaxIter = 200))),
      silent = TRUE)

    if (!inherits(fit, "try-error")){
      break()
    }
  }

  if (inherits(fit, "try-error")){
    return(.fit_error_text(fit))
  }

  cf <- nlme::fixef(fit)

  se <- try(summary(fit)$tTable[, "Std.Error"], silent = TRUE)

  if (inherits(se, "try-error") || length(se) != length(cf)){
    se <- rep(NA_real_, length(cf))
  }

  tree_effects <- .tree_effects_table(nlme::ranef(fit), settings$mixed_random)

  list(model = fit, source = pooled$source, start = pooled$start,
       coef = cf, se = stats::setNames(as.numeric(se), names(cf)),
       asymptote = cf[["a"]], tree_effects = tree_effects)
}

# The deviations of the trees as a data frame with the same columns for all
# series. A deviation is NA if the simplest model (random asymptote) was used
# instead of the selected one.
.tree_effects_table <- function(effects, mixed_random){

  for (name in setdiff(mixed_random, colnames(effects))){
    effects[[name]] <- NA_real_
  }

  data.frame(tree = rownames(effects),
             effects[, mixed_random, drop = FALSE],
             row.names = NULL, stringsAsFactors = FALSE)
}

# ---------------------------------------------------------------------------
# one method, one series
# ---------------------------------------------------------------------------

# Predictions of the model for selected days. For the hierarchical models
# these are the predictions for the whole series (level = "series") or for
# the selected tree.
.raw_predict <- function(model, method, doy, tree = NULL, tree_levels = NULL){

  new_data <- data.frame(doy = doy)

  if (method == "hgam"){

    if (is.null(tree)){

      new_data$rtg_tree <- factor(tree_levels[1], levels = tree_levels)

      return(as.numeric(predict(model, newdata = new_data,
                                exclude = "s(doy,rtg_tree)")))
    }

    new_data$rtg_tree <- factor(tree, levels = tree_levels)

    return(as.numeric(predict(model, newdata = new_data)))
  }

  if (method == "mixed_gompertz"){

    if (is.null(tree)){
      return(as.numeric(predict(model, newdata = new_data, level = 0)))
    }

    new_data$rtg_tree <- factor(tree, levels = tree_levels)

    return(as.numeric(predict(model, newdata = new_data, level = 1)))
  }

  as.numeric(predict(model, newdata = new_data))
}

# Fits one method to one prepared series (prep is the output of
# .prepare_series) and calculates the fitted values and the daily curve.
# Returns a list with ok = FALSE and the reason, or with ok = TRUE and:
#   fit         - the output of the .fit_* function
#   fitted      - the data of the series, sorted by doy, with width_pred
#   daily       - the curve with one value per day (doy, width_pred, rate)
#   daily_trees - the daily curves of the trees (hierarchical models)
.fit_series <- function(method, prep, pars, settings, daily = TRUE,
                        doy_range = NULL){

  doy <- NULL

  temp_data <- prep$data

  # a series without any variation can not be fitted
  if (length(unique(temp_data$width)) < 2){
    return(list(ok = FALSE, reason = "all width values are equal"))
  }

  hier <- method %in% .rtg_hier_methods()

  if (hier){
    temp_data$rtg_tree <- factor(temp_data[[settings$tree_var]])
  }

  fit <- switch(method,
    gompertz = .fit_gompertz(temp_data, pars, settings),
    double_gompertz = .fit_double_gompertz(temp_data, pars, settings),
    logistic = , richards = , weibull = ,
    custom = .fit_curve(method, temp_data, pars, settings),
    brnn = , gam = ,
    scam = .fit_smooth(method, temp_data, pars, settings),
    hgam = ,
    mixed_gompertz = .fit_hier(method, temp_data, pars, settings))

  if (is.null(fit)){

    manual_only <- (method == "gompertz" & settings$search_initial_gom == FALSE) |
      (method == "double_gompertz" & settings$search_initial_double_gom == FALSE)

    return(list(ok = FALSE, reason = ifelse(manual_only,
      paste0("no fit with the manually defined parameters, the search for the initial parameters is switched off"),
      ifelse(method == "custom",
             "no fit with the starting values in custom_start",
             "no fit with the manually defined parameters or with the search for the initial parameters"))))
  }

  if (is.character(fit)){
    return(list(ok = FALSE, reason = fit))
  }

  # 1 Fitted values for the observations
  pred <- try(as.numeric(predict(fit$model)), silent = TRUE)

  if (inherits(pred, "try-error") || length(pred) != nrow(temp_data) ||
      any(!is.finite(pred))){

    return(list(ok = FALSE, reason = .fit_error_text(pred)))
  }

  temp_data$width_pred <- pred
  temp_data <- dplyr::arrange(temp_data, doy)

  # the days of the daily curve: the period of the series, or the period
  # required by the functions that refit the series
  if (is.null(doy_range)){
    doy_range <- range(temp_data$doy)
  }

  grid <- seq(floor(doy_range[1]), ceiling(doy_range[2]), by = 1)

  daily_trees <- NULL

  if (hier == FALSE){

    pp <- .pp_apply(temp_data$doy, temp_data$width_pred, method, prep, settings)

    temp_data$width_pred <- pp$pred

    daily_curve <- NULL

    if (daily == TRUE){

      daily_pred <- .raw_predict(fit$model, method, grid)

      daily_pred <- .pp_apply(grid, daily_pred, method, prep, settings, info = pp$info)$pred
    }

  } else {

    tree_levels <- levels(temp_data$rtg_tree)

    # the curve of the whole series
    daily_pred <- .raw_predict(fit$model, method, grid, tree_levels = tree_levels)

    daily_pred <- .pp_apply(grid, daily_pred, method, prep, settings)$pred

    temp_data$width_pred_group <- stats::approx(grid, daily_pred,
                                                xout = temp_data$doy, rule = 2)$y

    # the curves of the trees
    daily_trees <- list()

    for (tree in tree_levels){

      rows <- which(temp_data$rtg_tree == tree)

      pp <- .pp_apply(temp_data$doy[rows], temp_data$width_pred[rows], method, prep, settings)

      temp_data$width_pred[rows] <- pp$pred

      tree_grid <- seq(floor(min(temp_data$doy[rows])),
                       ceiling(max(temp_data$doy[rows])), by = 1)

      tree_pred <- .raw_predict(fit$model, method, tree_grid, tree = tree,
                                tree_levels = tree_levels)

      tree_pred <- .pp_apply(tree_grid, tree_pred, method, prep, settings, info = pp$info)$pred

      daily_trees[[tree]] <- data.frame(tree = tree, doy = tree_grid,
                                        width_pred = tree_pred,
                                        rate = c(NA, diff(tree_pred)),
                                        stringsAsFactors = FALSE)
    }

    daily_trees <- do.call(rbind, daily_trees)
    rownames(daily_trees) <- NULL

    temp_data$rtg_tree <- NULL
  }

  daily_curve <- NULL

  if (daily == TRUE){

    if (any(!is.finite(daily_pred))){
      return(list(ok = FALSE, reason = "the model did not return valid predictions"))
    }

    daily_curve <- data.frame(doy = grid, width_pred = daily_pred,
                              rate = c(NA, diff(daily_pred)))
  }

  list(ok = TRUE, fit = fit, fitted = temp_data, daily = daily_curve,
       daily_trees = daily_trees)
}
