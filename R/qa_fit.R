# --- Small internal helper: wrap the raw smooth.spline as a plain callable,
# eta_spline(p), rather than requiring predict(eta_spline, p)$y.
#
# A windowed-OLS linear override for the sparse boundary region was tried
# and reverted: it was built to fix R-vs-Python cross-implementation tail
# instability (no longer a live concern -- the Python port is shelved), but
# was found, via Monte Carlo validation, to introduce a systematic
# DOWNWARD bias in recovered variance -- replacing a genuinely curved
# (accelerating) tail shape with a flatter windowed-average linear
# approximation understates how extreme the correction should be exactly
# where it matters most for the distribution's variance. Plain spline
# extrapolation (this version) was empirically closer to unbiased across
# repeated simulation, at the cost of occasional instability in individual
# replications -- a trade-off judged acceptable now that cross-language
# matching is not a goal.
.build_eta_function <- function(eta_spline_raw) {
  function(p) stats::predict(eta_spline_raw, p)$y
}

#' Quantile Adjustment for Two-Sample Two-Stage (TSTS) Imputation
#'
#' Fits a first-stage prediction model in the donor sample, constructs the
#' empirical quantile-gap function \eqn{\hat\eta(p)} between observed and
#' predicted outcomes, and applies the corresponding position-specific
#' correction to the target sample. This implements the quantile adjustment
#' of Section 3.2 (population level) and Section 4.1 (estimation) of
#' Torres-Lopez, "Bias Reduction in Two-Sample Two-Stage Imputation: A
#' Quantile Adjustment Method."
#'
#' @details
#' The choice of \code{outcome_scale} determines both the estimation scale
#' and the first-stage model family, not just a cosmetic transform:
#' \itemize{
#'   \item \code{"log"}: the outcome is log-transformed before fitting an
#'     ordinary least squares model, \code{lm(log(y) ~ X)}. The quantile
#'     gap is estimated in log space and the final adjusted values are
#'     exponentiated back to levels.
#'   \item \code{"level"}: the outcome is left untransformed and the first
#'     stage is a GLM fit with the \code{family} argument,
#'     \code{glm(y ~ X, family = family)} (defaulting to a Gaussian log-link
#'     GLM, \code{gaussian(link = "log")}, to match earlier package
#'     versions). Predictions are
#'     the quantile gap is estimated directly in levels and no
#'     back-transformation is applied. This distinction matters because
#'     the additive variance-restoration property
#'     (\eqn{\mathrm{Var}(\tilde y_q) = \mathrm{Var}(y)}) is derived on
#'     whatever scale the adjustment is applied on; exponentiating a
#'     log-scale additive adjustment does not preserve it in levels.
#' }
#'
#' The estimation grid runs from \eqn{1/(n\_grid+1)} to
#' \eqn{n\_grid/(n\_grid+1)}. Two different things can put a target
#' observation beyond it, and the function reports them separately.
#' \itemize{
#'   \item A position below the first or above the last grid point. The
#'     adjustment there relies on \code{smooth.spline}'s own extrapolation
#'     beyond its fitted domain. This happens even under perfect common
#'     support, to about \eqn{1/(n\_grid+1)} of the target at each end, so
#'     it is recorded (\code{share_outside_grid}) but does not warn.
#'   \item A prediction below the smallest or above the largest donor
#'     prediction. Such an observation lies outside the donor's predicted
#'     support (Section 4.2), its position sits at 0 or 1, and its
#'     adjustment is pure extrapolation. This is recorded
#'     (\code{share_outside_range}) and triggers a \code{warning()}.
#' }
#' Neither is a complete check of common support in the covariates, which
#' concerns \eqn{\mathbf{X}} rather than the prediction.
#'
#' Tied predictions share one position, the weighted share of donor
#' predictions at or below their value, \eqn{\hat F_{\hat y_d}(\hat y_t)},
#' and therefore one adjustment (Section 4.3).
#'
#' The population map \eqn{\hat y \mapsto \hat y + \eta(F(\hat y))} is
#' nondecreasing, but the smoothed estimate need not be.
#' \code{rank_reversals} counts the adjacent pairs of target observations,
#' ordered by prediction, whose adjusted values fall where the predictions
#' rise, and \code{rank_spearman} is the Spearman correlation between
#' predicted and adjusted values. Zero reversals means the adjustment keeps
#' the ordering of the predictions exactly.
#'
#' On the boundary of the gap, an earlier version of this
#' function overrode that extrapolation with a windowed linear
#' approximation, built to keep results reproducible against an
#' (since-shelved) Python port; Monte Carlo validation found that override
#' introduced a systematic downward bias in recovered variance, since a
#' linear approximation understates the genuinely accelerating shape
#' \eqn{\hat\eta(p)} takes near the extremes. Plain spline extrapolation
#' (the current behavior) was empirically closer to unbiased across
#' repeated simulation, at the cost of occasional instability in
#' individual replications.
#'
#' \code{family} is only ever used on the \code{"level"} branch. The
#' \code{"log"} branch always fits \code{lm(log(y) ~ X)}, since that specific
#' OLS-on-log-scale form is what the variance-restoration derivation above
#' assumes; passing a non-default \code{family} together with
#' \code{outcome_scale = "log"} triggers a \code{warning()} and is ignored.
#' Any family accepted by \code{\link[stats]{glm}} may be used on the
#' \code{"level"} branch (e.g. \code{Gamma(link = "log")} for strictly
#' positive, right-skewed outcomes); it is the caller's responsibility to
#' choose a family appropriate to the outcome (e.g. a Gamma family requires
#' strictly positive \code{y_var} values, which is not separately checked
#' here beyond whatever \code{glm()} itself enforces).
#'
#' Weighting (via \code{donor_weights}) enters the first-stage fit, the
#' two empirical quantile functions used to build \eqn{\hat\eta(p)}, and
#' the empirical CDF of donor predictions that assigns target positions.
#' Fitting the first stage with the same weights keeps the residuals
#' orthogonal to the predictors in the metric the weighted moments use. The
#' weights are rescaled to average one before use, so any positive common
#' rescaling gives identical results. It is the caller's responsibility to
#' supply weights appropriate for the population (survey weights, or weights
#' aligning the donor's covariate distribution with the target's, e.g. via
#' inverse probability weighting or entropy balancing); this function does
#' not estimate weights itself. The spline interpolating the quantile gap is
#' always fit unweighted, since the weighting has already entered through
#' the quantile step.
#'
#' @param donor_data Data frame containing the donor sample. Must include
#'   \code{y_var} and all \code{x_vars}, with no missing values in these
#'   columns.
#' @param target_data Data frame containing the target sample. Must include
#'   all \code{x_vars}, with no missing values in these columns. \code{y_var}
#'   is not required (and is not used) in \code{target_data}, since the
#'   outcome is by construction unobserved in the target sample. For any
#'   \code{x_vars} column that is a factor or character, every category
#'   observed in \code{target_data} must also be observed in
#'   \code{donor_data} (checked upfront and rejected with \code{stop()}
#'   otherwise, since a category never seen during fitting has no
#'   coefficient). The check uses the values present, not \code{levels()},
#'   so a declared but empty level does not hide a missing category. A
#'   category observed only in \code{donor_data} is harmless and not
#'   reported.
#' @param y_var Character string naming the outcome column in
#'   \code{donor_data}.
#' @param x_vars Character vector naming the predictor columns, present in
#'   both \code{donor_data} and \code{target_data}.
#' @param outcome_scale Either \code{"log"} or \code{"level"}; see Details.
#' @param n_grid Integer, number of interior quantile grid points in
#'   \eqn{(0,1)} used to estimate \eqn{\hat\eta(p)}. Default 200, matching
#'   the paper's applications.
#' @param donor_weights Optional numeric vector, length \code{nrow(donor_data)},
#'   of nonnegative weights for the donor sample, used in the first-stage
#'   fit, the weighted empirical quantiles and the empirical CDF of donor
#'   predictions (see Details). Defaults to \code{NULL}, i.e. uniform
#'   weights. Weights need not sum to any particular value: they are
#'   rescaled to average one internally, so any positive common scale gives
#'   the same result.
#' @param family A \code{family} object (see \code{\link[stats]{family}}),
#'   used as the \code{glm()} family when \code{outcome_scale = "level"}.
#'   Defaults to \code{stats::gaussian(link = "log")}, matching earlier
#'   versions of this function. Ignored (with a \code{warning()}) when
#'   \code{outcome_scale = "log"}, which always fits \code{lm(log(y) ~ X)}
#'   regardless of this argument.
#'
#' @return A list (class \code{"qa_fit"}) with components:
#'   \item{model}{The fitted first-stage model object (\code{lm} or \code{glm}).}
#'   \item{donor_resid}{Donor in-sample residuals on the model scale.}
#'   \item{eta_spline}{A callable function, \code{eta_spline(p)}, giving the
#'     estimated quantile-gap value at position(s) \code{p}, via the fitted
#'     smoothing spline (using its own extrapolation beyond the estimation
#'     grid; see Details).}
#'   \item{donor_ecdf}{A function giving the weighted empirical CDF of donor
#'     predicted values, used to assign target quantile positions.}
#'   \item{p_grid}{The interior quantile grid in \eqn{(0,1)} used to estimate
#'     \eqn{\hat\eta(p)}.}
#'   \item{Q_y_d}{Weighted empirical quantiles of the observed donor outcome
#'     (model scale) at \code{p_grid}.}
#'   \item{Q_yhat_d}{Weighted empirical quantiles of the donor's predicted
#'     outcome (model scale) at \code{p_grid}.}
#'   \item{p_target}{Quantile position \eqn{p_t} assigned to each target
#'     observation. Tied predictions share one position.}
#'   \item{eta_target}{Realised quantile-gap adjustment \eqn{\tilde\eta_t} for
#'     each target observation.}
#'   \item{y_hat_target}{First-stage predicted values in the target sample,
#'     on the model scale (log scale if \code{outcome_scale = "log"}, level
#'     scale if \code{"level"}).}
#'   \item{y_adjusted}{Final quantile-adjusted outcome for the target sample,
#'     always on the level (original) scale.}
#'   \item{share_outside_grid}{Share of target observations whose position
#'     lies below the first or above the last grid point, where the
#'     adjustment is extrapolated by the spline. Expected to be about
#'     \eqn{2/(n\_grid+1)} even under perfect common support.}
#'   \item{share_outside_range}{Share of target observations whose
#'     prediction lies outside the range of donor predictions (see
#'     Details).}
#'   \item{rank_reversals}{Number of adjacent pairs of target observations,
#'     ordered by prediction, whose adjusted values are in the opposite
#'     order. Zero when the estimated adjustment preserves ranks.}
#'   \item{rank_spearman}{Spearman correlation between the predicted and
#'     adjusted target values, on the model scale.}
#'
#' Use \code{plot()} on the returned object for the \eqn{\hat\eta(p)} curve,
#' and \code{print()} for a formatted one-line summary.
#'
#' @examples
#' \dontrun{
#' set.seed(123)
#' n <- 5000
#' X <- rnorm(n)
#' eps <- rnorm(n, sd = 1.5)
#' y <- exp(1 + 0.8 * X + eps)
#' donor <- data.frame(y = y[1:2500], X = X[1:2500])
#' target <- data.frame(X = X[2501:5000])
#' result <- qa_fit(donor, target, y_var = "y", x_vars = "X",
#'                                outcome_scale = "log")
#'
#' # Level-scale fit with a Gamma family instead of the Gaussian default,
#' # often a better fit for strictly positive, right-skewed outcomes.
#' result_gamma <- qa_fit(donor, target, y_var = "y", x_vars = "X",
#'                                outcome_scale = "level",
#'                                family = stats::Gamma(link = "log"))
#' }
#'
#' @importFrom rlang .data
#' @export
qa_fit <- function(donor_data, target_data, y_var, x_vars,
                                 outcome_scale = c("log", "level"),
                                 n_grid = 200,
                                 donor_weights = NULL,
                                 family = stats::gaussian(link = "log")) {

  outcome_scale <- match.arg(outcome_scale)

  # --- Input validation: family (only meaningful for outcome_scale = "level")
  # The "log" branch is always lm(log(y) ~ X): that specific OLS-on-log-scale
  # form is what the paper's variance-restoration derivation assumes, so it
  # is not a GLM family choice. `family` only ever reaches glm() below.
  if (!inherits(family, "family")) {
    stop("family must be a family object, e.g. stats::Gamma(link = \"log\") ",
         "or stats::gaussian(link = \"log\"). See ?family.")
  }
  # NOTE: comparing family objects with identical() would be wrong here --
  # two structurally identical calls to stats::gaussian(link = "log") are
  # NOT identical() to each other, since each call creates fresh closures
  # (linkfun, linkinv, etc.) with distinct environment pointers. Comparing
  # the two fields that actually identify a family avoids that trap.
  is_default_family <- identical(family$family, "gaussian") && identical(family$link, "log")
  if (outcome_scale == "log" && !is_default_family) {
    warning("family is ignored when outcome_scale = 'log': that branch always ",
            "fits lm(log(y) ~ X).")
  }

  # --- Input validation: basic types --------------------------------------
  if (!is.data.frame(donor_data)) {
    stop("donor_data must be a data frame.")
  }
  if (!is.data.frame(target_data)) {
    stop("target_data must be a data frame.")
  }
  if (!is.character(y_var) || length(y_var) != 1) {
    stop("y_var must be a single character string naming a column of donor_data.")
  }
  if (!is.character(x_vars) || length(x_vars) < 1) {
    stop("x_vars must be a character vector of at least one column name.")
  }

  # --- Input validation: required columns actually present ----------------
  # Referencing a nonexistent column would otherwise fail deep inside
  # reformulate()/lm()/glm() with a much less informative error.
  missing_in_donor <- setdiff(c(y_var, x_vars), names(donor_data))
  if (length(missing_in_donor) > 0) {
    stop(sprintf("donor_data is missing column(s): %s",
                 paste(missing_in_donor, collapse = ", ")))
  }
  missing_in_target <- setdiff(x_vars, names(target_data))
  if (length(missing_in_target) > 0) {
    stop(sprintf("target_data is missing column(s): %s",
                 paste(missing_in_target, collapse = ", ")))
  }
  if (!is.numeric(donor_data[[y_var]])) {
    stop(sprintf("donor_data[['%s']] must be numeric.", y_var))
  }

  # --- Input validation: n_grid --------------------------------------------
  # smooth.spline() requires at least 4 unique x values to fit a meaningful
  # curve; below that the "smoothing" spline is not doing anything sensible.
  if (!is.numeric(n_grid) || length(n_grid) != 1 || n_grid != round(n_grid) || n_grid < 4) {
    stop("n_grid must be a single integer of at least 4.")
  }

  # --- Input validation: missing values ---------------------------------
  # Silently dropping rows with NA would silently change the sample the
  # quantile gap is estimated on; we stop instead and tell the user where
  # the problem is.
  donor_cols_needed <- c(y_var, x_vars)
  donor_na <- !stats::complete.cases(donor_data[, donor_cols_needed, drop = FALSE])
  if (any(donor_na)) {
    stop(sprintf(
      "donor_data contains missing values in %d row(s) among columns: %s. ",
      sum(donor_na), paste(donor_cols_needed, collapse = ", ")
    ), "Remove or impute these before calling qa_fit().")
  }

  target_na <- !stats::complete.cases(target_data[, x_vars, drop = FALSE])
  if (any(target_na)) {
    stop(sprintf(
      "target_data contains missing values in %d row(s) among columns: %s. ",
      sum(target_na), paste(x_vars, collapse = ", ")
    ), "Remove or impute these before calling qa_fit().")
  }

  # --- Input validation: donor/target categorical level consistency -------
  # A level present in target but absent from donor is guaranteed to crash
  # predict() the moment that row is reached (R has no coefficient for a
  # level it never saw during fitting). Checked once, upfront, rather than
  # letting this surface as a cryptic error mid-computation.
  .check_factor_levels(donor_data, target_data, x_vars)

  # --- Input validation: outcome positivity under log scale --------------
  # log() of a non-positive value produces NaN/-Inf, which would silently
  # corrupt every downstream quantile and spline computation.
  if (outcome_scale == "log" && any(donor_data[[y_var]] <= 0)) {
    stop(sprintf(
      "outcome_scale = 'log' requires strictly positive values of '%s' in donor_data, ",
      y_var
    ), "but non-positive values were found. Use outcome_scale = 'level' instead, ",
    "or transform the outcome before calling this function.")
  }

  # --- Input validation: donor weights ------------------------------------
  if (is.null(donor_weights)) {
    donor_weights <- rep(1, nrow(donor_data))
  } else {
    if (length(donor_weights) != nrow(donor_data)) {
      stop(sprintf(
        "donor_weights has length %d but donor_data has %d rows; they must match.",
        length(donor_weights), nrow(donor_data)
      ))
    }
    if (any(donor_weights < 0)) {
      stop("donor_weights must be nonnegative.")
    }
    if (sum(donor_weights) == 0) {
      stop("donor_weights cannot be all zero.")
    }
  }

  # Rescale the weights to average one. Hmisc::wtd.quantile() treats weights
  # as frequencies by default, so its quantiles depend slightly on the scale
  # of the weights; with weights averaging one they are the same whatever
  # the scale supplied, and with equal weights they are the type-7 sample
  # quantiles. The first-stage coefficients and the empirical CDF do not
  # depend on the scale either way.
  donor_weights <- donor_weights / mean(donor_weights)

  # --- Step 1-2: fit first-stage model on the appropriate scale -----------
  # Log scale: ordinary least squares on log(y). Level scale: Gaussian GLM
  # with a log link, so predictions on the response scale directly target
  # E[y | X] in levels and the additive variance-restoration property holds
  # without a back-transform (see the paper's Appendix D.1).
  #
  # donor_weights IS passed to this fit. An earlier version deliberately
  # left the fit unweighted, on the grounds that the first stage is a
  # prediction device whose coefficients are never interpreted. That is
  # true as far as it goes, but it breaks a property the downstream
  # diagnostics rely on: OLS forces Cov(eps, X) = 0 only in the metric the
  # model was fit in, so an unweighted fit paired with weighted population
  # moments leaves Cov_weighted(eps, X) nonzero. In the CASEN application
  # that wedge drove the lambda = rho*/rho identity off by up to 14% for
  # the circumstance with the smallest |rho|. Fitting weighted restores the
  # orthogonality in the same metric the moments are computed in.
  #
  # donor_weights defaults to rep(1, n) above when NULL, and passing
  # uniform weights to lm()/glm() is identical to not passing weights at
  # all, so the unweighted path is unchanged.
  if (outcome_scale == "log") {
    y_model_d <- log(donor_data[[y_var]])
    fit_data <- cbind(donor_data, y_model_d)
    model_formula <- stats::reformulate(x_vars, response = "y_model_d")
    hat_f <- stats::lm(model_formula, data = fit_data, weights = donor_weights)
    y_hat_d <- stats::predict(hat_f, newdata = donor_data)
  } else {
    y_model_d <- donor_data[[y_var]]
    fit_data <- cbind(donor_data, y_model_d)
    model_formula <- stats::reformulate(x_vars, response = "y_model_d")
    hat_f <- stats::glm(model_formula, data = fit_data, family = family,
                        weights = donor_weights)
    y_hat_d <- stats::predict(hat_f, newdata = donor_data, type = "response")
  }

  # --- Step 3: quantile grid on the open interval (0, 1) -------------------
  # Interior-only (never exactly 0 or 1): including the literal sample
  # min/max as spline-fitting knots was tested and found to make things
  # worse (forcing the spline through a single noisy extreme point distorts
  # its shape trying to accommodate that one observation).
  p_grid <- seq(1 / (n_grid + 1), n_grid / (n_grid + 1), length.out = n_grid)

  # --- Step 4: weighted empirical quantile gap at each grid point ----------
  Q_y_d    <- Hmisc::wtd.quantile(y_model_d, weights = donor_weights, probs = p_grid)
  Q_yhat_d <- Hmisc::wtd.quantile(y_hat_d,   weights = donor_weights, probs = p_grid)
  eta_grid <- Q_y_d - Q_yhat_d

  # --- Step 5: smoothing spline over the grid (always unweighted) ---------
  eta_spline_raw <- stats::smooth.spline(p_grid, eta_grid)
  eta_spline <- .build_eta_function(eta_spline_raw)

  # --- Step 6: weighted empirical CDF of donor predicted values ------------
  # F(v) is the weighted share of donor predictions at or below v. Tied
  # predictions are collapsed to their last cumulative weight, so every tied
  # value maps to the share at the top of its tie and tied target
  # observations share one position (Section 4.3).
  ord      <- order(y_hat_d)
  y_sorted <- y_hat_d[ord]
  cum_w    <- cumsum(donor_weights[ord]) / sum(donor_weights)
  last_tie <- !duplicated(y_sorted, fromLast = TRUE)
  y_unique <- y_sorted[last_tie]
  F_unique <- cum_w[last_tie]

  if (length(y_unique) == 1) {
    # A constant prediction: every donor sits at the one value.
    F_yhat_d <- function(v) ifelse(v < y_unique, 0, 1)
  } else {
    F_yhat_d <- stats::approxfun(y_unique, F_unique,
                                  method = "constant", f = 0,
                                  yleft = 0, yright = 1)
  }

  # --- Step 7: apply to target sample --------------------------------------
  if (outcome_scale == "log") {
    y_hat_t <- stats::predict(hat_f, newdata = target_data)
  } else {
    y_hat_t <- stats::predict(hat_f, newdata = target_data, type = "response")
  }
  p_t <- F_yhat_d(y_hat_t)

  # Two separate boundary checks (see Details).
  #   outside_grid: the position lies beyond the first or last grid point,
  #     so eta_hat(p_t) is the spline's extrapolation. About 1/(n_grid + 1)
  #     of the target at each end falls here even under perfect common
  #     support, so this is recorded but does not warn.
  #   outside_range: the prediction lies beyond the smallest or largest donor
  #     prediction, so the observation is outside the donor's predicted
  #     support (Section 4.2) and its position sits at 0 or 1. This warns.
  outside_grid  <- p_t < min(p_grid) | p_t > max(p_grid)
  outside_range <- y_hat_t < min(y_hat_d) | y_hat_t > max(y_hat_d)
  if (any(outside_range)) {
    warning(sprintf(
      "%d target observation(s) (%.2f%%) have predictions outside the range of ",
      sum(outside_range), 100 * mean(outside_range)
    ), "the donor's predictions (common support, Section 4.2). Their ",
    "quantile-gap correction is extrapolated and may be unreliable.")
  }

  eta_t <- eta_spline(p_t)
  y_tilde_model <- y_hat_t + eta_t

  # Rank check. The population map from y_hat to y_hat + eta is
  # nondecreasing, but the smoothed estimate need not be. Ordering the target
  # by prediction, a reversal is an adjacent pair whose predictions rise but
  # whose adjusted values fall. Tied predictions share one position and one
  # adjustment, so they cannot produce a reversal.
  ord_t          <- order(y_hat_t)
  step_hat       <- diff(y_hat_t[ord_t])
  step_adjusted  <- diff(y_tilde_model[ord_t])
  tolerance      <- 1e-10 * max(1, abs(y_tilde_model))
  rank_reversals <- sum(step_hat > 0 & step_adjusted < -tolerance)
  rank_spearman  <- if (length(y_hat_t) > 1 && stats::sd(y_hat_t) > 0) {
    stats::cor(y_hat_t, y_tilde_model, method = "spearman")
  } else {
    NA_real_
  }

  # --- Step 8: back-transform only when estimation was done in log space --
  y_adjusted <- if (outcome_scale == "log") exp(y_tilde_model) else y_tilde_model

  structure(
    list(
      model        = hat_f,
      donor_resid  = y_model_d - y_hat_d,
      eta_spline   = eta_spline,
      donor_ecdf   = F_yhat_d,
      p_grid       = p_grid,
      Q_y_d        = Q_y_d,
      Q_yhat_d     = Q_yhat_d,
      p_target     = p_t,
      eta_target   = eta_t,
      y_hat_target = y_hat_t,
      y_adjusted   = y_adjusted,
      share_outside_grid  = mean(outside_grid),
      share_outside_range = mean(outside_range),
      rank_reversals      = rank_reversals,
      rank_spearman       = rank_spearman
    ),
    class = "qa_fit"
  )
}

#' Plot the Estimated Quantile Gap From a \code{qa_fit} Result
#'
#' Shows the raw (noisy) grid-point estimates of
#' \eqn{\hat\eta(p) = Q_y(p) - Q_{\hat y}(p)} as points, against the fitted
#' smoothing spline as a line -- this is the object that actually gets used
#' to adjust the target sample, so plotting it directly (rather than the two
#' underlying quantile-function curves) shows what the correction itself
#' looks like across the distribution. Built on demand from the components
#' already stored in \code{x} (\code{p_grid}, \code{Q_y_d}, \code{Q_yhat_d},
#' \code{eta_spline}), not computed inside \code{\link{qa_fit}} itself.
#'
#' @param x A list returned by \code{\link{qa_fit}}.
#' @param annotate_p Optional single numeric in \eqn{(0,1)}. If supplied,
#'   the plot marks \eqn{\hat\eta(\code{annotate\_p})} (read off the fitted
#'   spline) with a point, a dropline to zero, and a text label. Defaults to
#'   \code{NULL} (no annotation).
#' @param ... Ignored; present for S3 method consistency.
#'
#' @return A \code{ggplot} object. Requires the \code{ggplot2} package to be
#'   installed; \code{ggplot2} is listed under \code{Suggests} rather than
#'   \code{Imports} so it is not a hard dependency for users who never plot.
#'
#' @export
plot.qa_fit <- function(x, annotate_p = NULL, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("plot.qa_fit() requires the 'ggplot2' package. ",
         "Install it with install.packages('ggplot2').")
  }
  if (!is.null(annotate_p)) {
    if (!is.numeric(annotate_p) || length(annotate_p) != 1 ||
        annotate_p <= 0 || annotate_p >= 1) {
      stop("annotate_p must be a single numeric value strictly between 0 and 1.")
    }
  }

  p_grid <- x$p_grid
  eta_grid <- x$Q_y_d - x$Q_yhat_d
  eta_spline <- x$eta_spline

  raw_data <- data.frame(p = p_grid, eta = eta_grid)
  p_fine <- seq(min(p_grid), max(p_grid), length.out = 500)
  smooth_data <- data.frame(p = p_fine, eta = eta_spline(p_fine))

  eta_plot <- ggplot2::ggplot() +
    ggplot2::geom_point(data = raw_data, ggplot2::aes(x = .data$p, y = .data$eta),
                         alpha = 0.35, size = 1, color = "#4C72B0") +
    ggplot2::geom_line(data = smooth_data, ggplot2::aes(x = .data$p, y = .data$eta),
                        color = "#0072B2", linewidth = 1.1) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dotted", color = "gray60") +
    ggplot2::labs(x = "Quantile position p", y = expression(hat(eta)(p))) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   plot.background = ggplot2::element_rect(fill = "white", color = NA),
                   panel.background = ggplot2::element_rect(fill = "white", color = NA))

  if (!is.null(annotate_p)) {
    if (annotate_p < min(p_grid) || annotate_p > max(p_grid)) {
      warning(sprintf(
        "annotate_p = %.3f falls outside the estimated grid range [%.3f, %.3f]; ",
        annotate_p, min(p_grid), max(p_grid)
      ), "the annotated value relies on spline extrapolation and may be unreliable.")
    }
    eta_at_p <- eta_spline(annotate_p)
    point_data <- data.frame(p = annotate_p, eta = eta_at_p)

    eta_plot <- eta_plot +
      ggplot2::geom_segment(data = point_data,
                             ggplot2::aes(x = .data$p, xend = .data$p, y = 0, yend = .data$eta),
                             linetype = "dashed", color = "gray40") +
      ggplot2::geom_point(data = point_data, ggplot2::aes(x = .data$p, y = .data$eta),
                           color = "#D55E00", size = 2.8) +
      ggplot2::annotate("text", x = annotate_p, y = eta_at_p,
                         label = sprintf("eta(%.2f) = %.3f", annotate_p, eta_at_p),
                         vjust = -0.8, size = 3.6, color = "gray20")
  }

  eta_plot
}

#' Print a \code{qa_fit} Result
#'
#' A formatted summary: the fitted model's scale and predictors, the size
#' of the donor/target samples, and a brief description of the resulting
#' adjustment's spread on the target sample.
#'
#' @param x A list returned by \code{\link{qa_fit}}.
#' @param ... Ignored; present for S3 method consistency.
#'
#' @export
print.qa_fit <- function(x, ...) {
  outcome_scale <- if (identical(class(x$model)[1], "glm")) "level" else "log"
  cat("<qa_fit result>\n")
  cat(sprintf("  Outcome scale:      %s\n", outcome_scale))
  if (outcome_scale == "level") {
    cat(sprintf("  Family:             %s(link = \"%s\")\n",
                x$model$family$family, x$model$family$link))
  }
  cat(sprintf("  Predictors:         %s\n", paste(all.vars(stats::formula(x$model))[-1], collapse = ", ")))
  cat(sprintf("  Donor observations: %d\n", length(x$donor_resid)))
  cat(sprintf("  Target observations:%d\n", length(x$y_adjusted)))
  cat(sprintf("  y_adjusted range:   [%.4g, %.4g]\n",
              min(x$y_adjusted), max(x$y_adjusted)))
  if (!is.null(x$share_outside_range)) {
    cat(sprintf("  Outside donor predictions: %.2f%% of target\n",
                100 * x$share_outside_range))
    cat(sprintf("  Beyond the spline grid:    %.2f%% of target\n",
                100 * x$share_outside_grid))
    cat(sprintf("  Rank reversals:            %d (Spearman %.4f)\n",
                x$rank_reversals, x$rank_spearman))
  }
  cat("\nUse plot(x) for the eta(p) curve; see ?qa_fit for full component list.\n")
  invisible(x)
}
