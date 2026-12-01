# ============================================================================
# Shared internal helpers used by both qa_fit() and qa_diagnose().
# ============================================================================

# --- Small internal helper: format a duration in seconds as "Xs"/"Xm Ys"/
# "Xh Ym", for human-readable progress ETAs.
.format_duration <- function(secs) {
  if (is.na(secs) || !is.finite(secs)) return("--")
  secs <- max(0, secs)
  if (secs < 60) return(sprintf("%ds", round(secs)))
  mins <- secs %/% 60
  if (mins < 60) return(sprintf("%dm %ds", mins, round(secs %% 60)))
  hours <- mins %/% 60
  sprintf("%dh %dm", hours, round(mins %% 60))
}

# --- Small internal helper: print a fixed-width progress line over \r -----
# Left-justifies to a generous fixed width so a shorter message always
# fully overwrites a longer previous one -- \r only returns the cursor to
# the start of the line, it does not clear it, so without padding, trailing
# characters from a longer prior message can visually linger (e.g. a
# "Bootstrap 100/100" message leaving a stray "00" after a subsequent,
# shorter "Bootstrap 1/100").
.print_progress <- function(msg) {
  cat(sprintf("\r%-90s", msg))
}

# --- Check that donor and target agree on categorical levels for x_vars ---
# For every x_var that is a factor or character column, compares the
# categories actually observed in donor_data and target_data. Observed
# values are used rather than levels(), because a factor keeps its declared
# levels after subsampling: a category with no donor observations would
# still be listed, the check would pass, and the category would get no
# coefficient, so its target observations would be predicted silently as if
# they belonged to the reference category.
#   - a category observed in target but NOT in donor stops immediately,
#     before any (possibly expensive) fitting happens, rather than letting
#     the failure surface deep inside a bootstrap loop.
#   - a category observed in donor but NOT in target is harmless, since the
#     target never needs a prediction for it, and is not reported. With
#     observed values this happens routinely to rare categories in
#     subsamples, where a warning would be noise.
# Purely numeric x_vars are skipped entirely (nothing to compare).
.check_factor_levels <- function(donor_data, target_data, x_vars) {

  extra_in_target <- list()  # x_var -> categories in target but not donor (fatal)

  for (v in x_vars) {
    donor_col  <- donor_data[[v]]
    target_col <- target_data[[v]]

    donor_is_cat  <- is.factor(donor_col)  || is.character(donor_col)
    target_is_cat <- is.factor(target_col) || is.character(target_col)
    if (!donor_is_cat && !target_is_cat) next  # numeric predictor, nothing to check

    donor_levels  <- unique(as.character(donor_col[!is.na(donor_col)]))
    target_levels <- unique(as.character(target_col[!is.na(target_col)]))

    missing_from_donor <- setdiff(target_levels, donor_levels)
    if (length(missing_from_donor) > 0) extra_in_target[[v]] <- missing_from_donor
  }

  if (length(extra_in_target) > 0) {
    detail <- paste(sprintf("'%s' (target has: %s)", names(extra_in_target),
                             vapply(extra_in_target, paste, character(1), collapse = ", ")),
                     collapse = "; ")
    stop(sprintf(
      "target_data has categorical level(s) not present in donor_data, so a donor-trained model can never predict them: %s. ",
      detail
    ), "Recode, drop, or combine these levels before calling this function.")
  }


  invisible(NULL)
}

# --- Weighted covariance/variance, matching stats::cov.wt(method =
# "unbiased"). Defined here so every weighted moment in the package shares
# one normalisation: rho*'s numerator (target weights) and its two
# denominator terms (donor and target weights) would otherwise carry
# slightly different cov.wt normalising constants that do not cancel in
# the ratio.
.wcov <- function(x, y, w) {
  w <- w / sum(w)
  sum(w * (x - sum(w * x)) * (y - sum(w * y))) / (1 - sum(w^2))
}

.wvar <- function(x, w) .wcov(x, x, w)
