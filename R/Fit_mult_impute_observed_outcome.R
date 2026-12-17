#' Fit a model on multiply imputed data using only observations with non-missing
#'   outcome(s)
#'
#' This function is a wrapper for fitting models with `Hmisc::fit.mult.impute()` on a
#'   multiply imputed dataset generated with `mice::mice()`. Cases with a
#'   missing outcome in the original dataset are removed from the mids object
#'   by using the "subset" argument in `Hmisc::fit.mult.impute()`.
#'
#' All variables on the left-hand side of `formula` count as outcome: for
#'   `Surv(time, event) ~ ...` a case is used only if both `time` and `event`
#'   were observed.
#'
#' @param mids a mids object, i.e. the imputed dataset.
#' @param formula a formula that describes the model to be fit. The variables on
#'   its left-hand side are used to remove cases with missing outcome.
#' @param fitter a modeling function (not in quotes) that is compatible with
#'   `Hmisc::fit.mult.impute()`.
#' @param ... additional arguments to `Hmisc::fit.mult.impute()` or to the
#'   fitter (see Details).
#' @param fitargs a list of additional arguments to the fitter. `x = TRUE` and
#'   `y = TRUE` are always set.
#' @param verbose a logical. If TRUE, a message reports how many cases were
#'   excluded because of a missing outcome.
#'
#' @return mod a fit.mult.impute object.
#'
#' @examples
#' # create an imputed dataset
#' imputed_data <- mice::mice(airquality, printFlag = FALSE)
#'
#' fit_mult_impute_obs_outcome(mids = imputed_data, formula = Ozone ~ Solar.R + Wind, fitter = glm)
#'
#' # arguments for the fitter can be given directly ...
#' fit_mult_impute_obs_outcome(mids = imputed_data,
#'                             formula = I(Ozone > 60) ~ Solar.R + Wind,
#'                             fitter = glm,
#'                             family = binomial)
#'
#' # ... or as a list
#' fit_mult_impute_obs_outcome(mids = imputed_data,
#'                             formula = I(Ozone > 60) ~ Solar.R + Wind,
#'                             fitter = glm,
#'                             fitargs = list(family = binomial))
#'
#' @importFrom assertthat assert_that
#' @importFrom mice is.mids
#' @importFrom Hmisc fit.mult.impute
#' @importFrom stats formula complete.cases
#' @importFrom utils packageVersion
#'
#' @export
#'
#' @author Till D. Best, J. Peter Marquardt
fit_mult_impute_obs_outcome <- function(mids,
                                        formula,
                                        fitter,
                                        ...,
                                        fitargs = list(),
                                        verbose = TRUE) {
  assertthat::assert_that(mice::is.mids(mids))
  assertthat::assert_that(inherits(formula, "formula"))
  assertthat::assert_that(is.list(fitargs))
  assertthat::assert_that(is.logical(verbose))

  # all variables on the left-hand side count as outcome (time and event for Surv())
  if (length(formula) != 3) {
    stop("formula has no left-hand side (outcome).", call. = FALSE)
  }
  y_vars <- all.vars(formula[[2]])
  unknown_vars <- setdiff(y_vars, names(mids$data))
  if (length(unknown_vars) > 0) {
    stop(sprintf("Outcome variable(s) not found in the imputed data: %s",
                 paste(unknown_vars, collapse = ", ")),
         call. = FALSE)
  }

  # observed in the original data, i.e. before imputation
  obs_outcome <- stats::complete.cases(mids$data[y_vars])
  if (!any(obs_outcome)) {
    stop(sprintf("No case has an observed outcome [%s].", paste(y_vars, collapse = ", ")),
         call. = FALSE)
  }
  if (verbose && any(!obs_outcome)) {
    message(sprintf("%s case(s) with missing outcome [%s] excluded from model fitting.",
                    sum(!obs_outcome), paste(y_vars, collapse = ", ")))
  }

  dots <- list(...)
  dot_names <- if (is.null(names(dots))) rep("", length(dots)) else names(dots)
  if (any(dot_names == "")) {
    stop("All arguments in ... must be named.", call. = FALSE)
  }

  # symbols instead of values keep the constructed call (and error messages) short
  base_args <- list(formula = quote(formula),
                    fitter = quote(fitter),
                    xtrans = quote(mids),
                    pr = FALSE,
                    subset = quote(obs_outcome))

  if (.hmisc_has_fitargs()) {
    # arguments of fit.mult.impute() stay at the top level, all others go to the fitter
    own_args <- setdiff(names(formals(Hmisc::fit.mult.impute)), "fitargs")
    is_own <- dot_names %in% own_args
    all_fitargs <- utils::modifyList(utils::modifyList(fitargs, dots[!is_own]),
                                     list(x = TRUE, y = TRUE))
    args <- c(base_args, dots[is_own], list(fitargs = all_fitargs))
    mod <- do.call("fit.mult.impute", args)
  } else {
    # Hmisc < 5.0-1 takes fitter arguments directly
    args <- c(base_args, list(x = TRUE, y = TRUE), fitargs, dots)
    args <- args[!duplicated(names(args), fromLast = TRUE)]
    mod <- tryCatch(
      do.call("fit.mult.impute", args),
      error = function(e) {
        stop(sprintf(paste0(
          "Hmisc::fit.mult.impute() failed with the installed Hmisc %s.\n",
          "basecamb is developed for Hmisc >= 5.0-1, which passes fitter arguments ",
          "through `fitargs`. Updating Hmisc (install.packages(\"Hmisc\")) is likely to fix this.\n",
          "Original error: %s"),
          as.character(utils::packageVersion("Hmisc")), conditionMessage(e)),
          call. = FALSE)
      }
    )
  }

  # record this call (as written by the user) instead of the internal one, for
  # print() and update()
  mod$call <- match.call()

  return(mod)
}


#' Check whether Hmisc::fit.mult.impute() takes fitter arguments in `fitargs`
#'
#' `fitargs` was added in Hmisc 5.0-1. Kept as a separate function so tests can
#'   simulate older Hmisc versions.
#'
#' @return a logical.
#'
#' @keywords internal
.hmisc_has_fitargs <- function() {
  "fitargs" %in% names(formals(Hmisc::fit.mult.impute))
}


#' Remove missing cases from a mids object
#'
#' Deprecated, use \code{\link{apply_function_to_imputed_data}} instead.
#'
#'   Remove_missing_from_mids is used to filter a mids object for missing cases
#'   in the original dataset in the variable var. This is useful for situations
#'   where you want to use as many observations as possible for imputation but
#'   only fit your model on a subset of these. Or, if you want to create one
#'   large imputed datset from which multiple analyses with multiple outcomes
#'   are derived.
#'
#' @param mids mids objects that is filtered.
#' @param var a string or vector of strings specifying the variable(s). All
#'   cases (i.e. rows) for which there are missing values are removed.
#'
#' @return a mids object filtered for observed cases of var.
#'
#' @importFrom mice filter is.mids
#' @importFrom assertthat assert_that is.string
#'
#' @export
#'
#' @seealso \code{\link{apply_function_to_imputed_data}}
#'
#' @author Till D. Best
remove_missing_from_mids <- function(mids, var) {
  .Deprecated(new='apply_function_to_imputed_data', package='basecamb')

  # assert that inputed is as expected
  assertthat::assert_that(mice::is.mids(mids))
  assertthat::is.string(var)

  # calculate a logical vector indicating cases with missing var
    miss_matrix <- is.na(mids$data[var])

    any_miss <- miss_matrix[, 1]

    for (i in seq(ncol(miss_matrix))) {
      any_miss <- any_miss | miss_matrix[, i]
      }

  # filter mids object for cases where var is not missing
  mids_filtered <- mice::filter(mids, !any_miss)
  # message the number of cases that have a missing outcome
  message(sprintf("%s missing case(s) in [%s] found and removed.\n",
                  sum(any_miss),
                  paste(var, collapse = ", ")))

  return(mids_filtered)
}
