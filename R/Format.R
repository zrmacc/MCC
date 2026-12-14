# Purpose: Format input data.
# Updated: 2025-11-08

#' Format Data for a Single Subject
#' 
#' @param df Data.frame for a *single subject*.
#' @param cens_after_last Add censoring at the last recurrent event for subjects
#'   without a terminal row? If \code{FALSE}, a censoring or death row is required.
#' @return Data.frame with an added censoring event.
#' @noRd
FormatSubj <- function(df, cens_after_last = TRUE) {
  obs_end <- sum(df$obs_end)
  out <- df
  subject <- if (is.null(df$orig_idx)) df$idx[1L] else df$orig_idx[1L]

  # Check for multiple observation terminating events.
  if (obs_end > 1) {
    stop(glue::glue("Subject {subject} has multiple observation terminating events."), call. = FALSE)
  }
  if (obs_end == 1L && any(df$time > df$time[df$obs_end == 1L])) {
    stop("Subject ", subject, " has an event after the observation terminating time.", call. = FALSE)
  }
  
  # Add censoring if no observation terminating event is present.
  if (obs_end == 0) {
    if (!cens_after_last) {
      stop("Subject ", subject, " requires a terminal row (censoring or death) ",
           "when cens_after_last = FALSE.", call. = FALSE)
    }
    n_row <- nrow(df)
    last_row <- df[n_row, ]
    last_row$status <- 0
    last_row$obs_end <- 1
    out <- rbind(out, last_row)
  }
  
  return(out)
}


#' Normalize Data for Plotting
#'
#' Single helper for one- and two-sample plot data: select/rename columns,
#' convert index to integer, add jump_weights (and optional arm/strata).
#'
#' @param data Data.frame.
#' @param arm_name Name of arm column, or NULL for one-sample.
#' @param strata_name Name of stratum column, or NULL.
#' @param idx_name,status_name,time_name Column names.
#' @param jump_weights Optional jump weights vector.
#' @return Normalized data.frame (idx, status, time, jump_weights; and arm, strata if two-sample).
#' @noRd
.NormDataForPlot <- function(
  data,
  arm_name = NULL,
  strata_name = NULL,
  idx_name = "idx",
  status_name = "status",
  time_name = "time",
  jump_weights = NULL
) {
  if (is.null(arm_name)) {
    key_cols <- c(idx_name, status_name, time_name)
    data <- data %>%
      dplyr::select(dplyr::all_of(key_cols)) %>%
      dplyr::rename(
        "idx" = dplyr::all_of(idx_name),
        "status" = dplyr::all_of(status_name),
        "time" = dplyr::all_of(time_name)
      )
  } else {
    key_cols <- c(arm_name, idx_name, status_name, time_name)
    if (!is.null(strata_name)) key_cols <- c(key_cols, strata_name)
    data <- data %>%
      dplyr::select(dplyr::all_of(key_cols)) %>%
      dplyr::rename(
        "arm" = dplyr::all_of(arm_name),
        "idx" = dplyr::all_of(idx_name),
        "status" = dplyr::all_of(status_name),
        "time" = dplyr::all_of(time_name)
      )
    if (!is.null(strata_name)) {
      data <- data %>% dplyr::rename("strata" = dplyr::all_of(strata_name))
    } else {
      data$strata <- 1
    }
  }
  if (is.null(jump_weights)) {
    data$jump_weights <- 1
  } else {
    data$jump_weights <- jump_weights
  }
  data <- ConvertIdxToInt(data)
  return(data)
}

#' Map Original Index to an Integer
#' 
#' Data is expected to have an integer index. This function creates
#' an internal index in case the original index is provided in another
#' format.
#'
#' @param data Data.Frame.
#' @return Data frame with integer idx and original identifiers in orig_idx,
#'   in input order.
#' @noRd
ConvertIdxToInt <- function(data) {
  data$orig_idx <- data$idx
  data$idx <- match(data$orig_idx, unique(data$orig_idx))
  data[c("idx", setdiff(names(data), "idx"))]
}

.ValidateHistoryColumns <- function(data) {
  if (!nrow(data) || anyNA(data$idx)) {
    stop("Supply at least one observation and a non-missing subject index on every row.", call. = FALSE)
  }
  if (!is.numeric(data$time) || any(!is.finite(data$time) | data$time < 0)) {
    stop("Observation times must be finite and non-negative.", call. = FALSE)
  }
  if (!is.numeric(data$status) || any(!data$status %in% 0:2)) {
    stop("Status must be coded as 0 (censoring), 1 (event), or 2 (death).", call. = FALSE)
  }
  if ("arm" %in% names(data)) {
    if (anyNA(data$arm)) stop("Arm must be defined on every observation.", call. = FALSE)
    if (anyDuplicated(unique(data[c("idx", "arm")])$idx)) {
      stop("Each subject must belong to only one arm.", call. = FALSE)
    }
  }
}

.AttachCovariates <- function(data, covars, idx_name) {
  covars <- as.data.frame(covars, stringsAsFactors = FALSE)
  if (idx_name %in% names(covars)) {
    ids <- covars[[idx_name]]
    if (anyNA(ids) || anyDuplicated(ids) || !setequal(ids, data$idx)) {
      stop("Keyed covariates must contain exactly one row per subject in data.", call. = FALSE)
    }
    covars <- covars[match(data$idx, ids), setdiff(names(covars), idx_name), drop = FALSE]
  } else if (nrow(covars) != nrow(data)) {
    stop("Covariates must have one row per observation or be keyed by subject index.", call. = FALSE)
  }

  reserved <- c("idx", "orig_idx", "arm", "status", "time", "event_type",
                "strata", "jump_weights", "obs_end", "psi")
  if (!ncol(covars) || anyDuplicated(names(covars)) || any(names(covars) %in% reserved)) {
    stop("Covariates must have unique, non-reserved names.", call. = FALSE)
  }
  for (name in names(covars)) {
    values <- covars[[name]]
    if (!(is.numeric(values) || is.logical(values)) || any(!is.finite(values))) {
      stop("Covariate '", name, "' must be finite and numeric or logical.", call. = FALSE)
    }
    if (anyDuplicated(unique(data.frame(idx = data$idx, value = values))$idx)) {
      stop("Covariate '", name, "' must be constant within subject.", call. = FALSE)
    }
  }
  rownames(covars) <- NULL
  cbind(data, covars)
}


#' Format Data
#' 
#' Subsets the key columns for analysis, converts the index to an integer,
#' adds placeholders for `strata` and `jump_weights` if not specified, checks
#' that recurrent events fall within each subject's observation period.
#' 
#' @param data Data.frame.
#' @param arm_name Name of column containing treatment arm. Must be coded as 1
#'   for treatment, 0 for reference.
#' @param cens_after_last Add censoring at the last recurrent event for subjects
#'   without a terminal row? If \code{FALSE}, a censoring or death row is required.
#' @param covars Optional baseline covariates. Supply either one row per input
#'   observation in input order or a data frame with one row per subject keyed
#'   by `idx_name`. Expand factor and interaction terms before fitting.
#' @param idx_name Name of column containing a unique subject index.
#' @param keep_orig_idx Keep the original index? 
#' @param status_name Name of column containing the status. Must be coded as 0 for
#'   censoring, 1 for event, 2 for death. Each subject should have an 
#'   observation-terminating event, either censoring or death.
#' @param strata Optional stratum per input row, constant within subject.
#'   Supply either strata or covariates.
#' @param time_name Name of column containing the observation time.
#' @param jump_weights Optional column of jump weights.
#' @return Formatted data.frame.
#' @export 
FormatData <- function(
  data,
  arm_name = "arm",
  cens_after_last = TRUE,
  covars = NULL,
  idx_name = "idx",
  keep_orig_idx = FALSE,
  status_name = "status",
  strata = NULL,
  time_name = "time",
  jump_weights = NULL
) {
  
  # Rename columns as necessary.
  if (!is.null(arm_name)) {
    # Two-sample case.
    arm <- idx <- status <- time <- NULL
    key_cols <- c(arm_name, idx_name, status_name, time_name)
    data <- data %>%
      dplyr::select(dplyr::all_of(key_cols)) %>%
      dplyr::rename(
        arm = dplyr::all_of(arm_name),
        idx = dplyr::all_of(idx_name),
        status = dplyr::all_of(status_name),
        time = dplyr::all_of(time_name)
      )
  } else {
    # Single-sample case.
    idx <- status <- time <- NULL
    key_cols <- c(idx_name, status_name, time_name)
    data <- data %>%
      dplyr::select(dplyr::all_of(key_cols)) %>%
      dplyr::rename(
        idx = dplyr::all_of(idx_name),
        status = dplyr::all_of(status_name),
        time = dplyr::all_of(time_name)
      )
  }

  .ValidateHistoryColumns(data)
  if (!is.null(covars) && !is.null(strata)) {
    stop("Supply either covariates or strata.", call. = FALSE)
  }
  if (!is.null(covars)) {
    data <- .AttachCovariates(data, covars, idx_name)
  } else {
    if (is.null(strata)) strata <- 1L
    if (!length(strata) %in% c(1L, nrow(data)) || anyNA(strata)) {
      stop("Strata must supply a non-missing value per row.", call. = FALSE)
    }
    data$strata <- strata
    if (anyDuplicated(unique(data[c("idx", "strata")])$idx)) {
      stop("Strata must be constant within subject.", call. = FALSE)
    }
  }
  if (is.null(jump_weights)) jump_weights <- 1
  if (!is.numeric(jump_weights) || !length(jump_weights) %in% c(1L, nrow(data)) ||
      any(!is.finite(jump_weights))) {
    stop("Jump weights must be finite and have length one or nrow(data).", call. = FALSE)
  }
  data$jump_weights <- jump_weights
  data <- ConvertIdxToInt(data)

  # Sort by index > time > terminal indicator.
  data <- data %>%
    dplyr::mutate(obs_end = 1 * (status != 1)) %>%
    dplyr::arrange(idx, time, .data[["obs_end"]])
  
  # Complete ordered histories already have the required row structure.
  # Retain per-subject formatting for censoring and error diagnostics.
  last <- !duplicated(data$idx, fromLast = TRUE)
  if (!all((data$obs_end == 1L) == last)) {
    split_data <- split(x = data, f = data$idx)
    format_data <- lapply(split_data, function(x) {
      FormatSubj(x, cens_after_last = cens_after_last)
    })
    data <- do.call(rbind, format_data)
  }
  rownames(data) <- NULL
  
  data$obs_end <- NULL
  
  # Format.
  if (!keep_orig_idx) {
    data$orig_idx <- NULL
  }
  return(data)
}
