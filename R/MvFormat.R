# Purpose: Format multivariate recurrent events data.
# Updated: 2026-06-16

#' Format Multivariate Data
#'
#' Prepare long-format multivariate recurrent events data for analysis.
#'
#' @param data Data.frame.
#' @param arm_name Name of arm column.
#' @param cens_after_last Censor after last event if no terminal row?
#' @param covars Optional subject-level covariates.
#' @param event_type_name Name of event type column.
#' @param idx_name Name of subject index column.
#' @param status_name Name of status column.
#' @param time_name Name of time column.
#' @return List with formatted `data`, integer vector `event_types`, and
#'   integer `K`.
#' @noRd
FormatMvData <- function(
    data,
    arm_name = "arm",
    cens_after_last = TRUE,
    covars = NULL,
    event_type_name = "event_type",
    idx_name = "idx",
    status_name = "status",
    time_name = "time"
) {

  if (!event_type_name %in% names(data)) {
    data <- FormatData(data, arm_name = arm_name, cens_after_last = cens_after_last,
                       covars = covars, idx_name = idx_name, status_name = status_name,
                       time_name = time_name)
    data$event_type <- 1L
    return(list(data = data, event_types = 1L, K = 1L, univariate_path = TRUE))
  }

  key_cols <- c(arm_name, idx_name, status_name, time_name, event_type_name)
  data <- data %>%
    dplyr::select(dplyr::all_of(key_cols)) %>%
    dplyr::rename(
      arm = dplyr::all_of(arm_name),
      idx = dplyr::all_of(idx_name),
      status = dplyr::all_of(status_name),
      time = dplyr::all_of(time_name),
      event_type = dplyr::all_of(event_type_name)
    )
  .ValidateHistoryColumns(data)
  if (!is.null(covars)) data <- .AttachCovariates(data, covars, idx_name)
  data <- ConvertIdxToInt(data)
  data$jump_weights <- 1

  # Recurrent rows must have event_type; terminals may be NA (global).
  recurrent <- data[["status"]] == 1
  if (any(is.na(data[["event_type"]][recurrent]))) {
    stop("Recurrent events (status == 1) must have a non-missing event_type.")
  }

  typed_k <- data$event_type[!is.na(data$event_type)]
  if (!length(typed_k)) stop("Supply at least one event type.", call. = FALSE)
  if (!is.numeric(typed_k) || any(!is.finite(typed_k) | typed_k != trunc(typed_k) |
                                  abs(typed_k) > .Machine$integer.max)) {
    stop("Non-missing event types must be integer codes.", call. = FALSE)
  }
  event_types <- sort(unique(as.integer(typed_k)))
  K <- length(event_types)

  out <- list(
    data = data,
    event_types = event_types,
    K = K,
    univariate_path = FALSE,
    cens_after_last = cens_after_last
  )

  out$follow_up <- .MvFollowUp(
    data = data,
    event_types = event_types,
    cens_after_last = cens_after_last
  )

  return(out)
}


#' Subject indices at risk for one event process.
#'
#' A subject is at risk for process \eqn{k} if they have at least one row with
#' non-missing \code{event_type = k} (recurrent or typed terminal).
#'
#' @param data Formatted multivariate data.frame.
#' @param k Event type.
#' @return Integer vector of subject indices.
#' @noRd
.MvAtRiskIdx <- function(data, k) {
  idx_col <- data[["idx"]]
  et_col <- data[["event_type"]]
  at_risk <- !is.na(et_col) & et_col == k
  out <- unique(idx_col[at_risk])
  return(out)
}


#' Identify the observation-terminating row for one event process.
#'
#' @param subj Subject-level data.frame.
#' @param k Event type.
#' @return List with `terminal` (0 or 1 row) and `recurrent` data.frames.
#' @noRd
.TerminalForProcessK <- function(subj, k) {

  is_recurrent <- subj[["status"]] == 1L
  is_recurrent[is.na(is_recurrent)] <- FALSE
  match_type <- subj[["event_type"]] == k
  match_type[is.na(match_type)] <- FALSE
  recurrent <- subj[is_recurrent & match_type, , drop = FALSE]

  is_terminal <- subj[["status"]] %in% c(0L, 2L)
  typed_idx <- is_terminal & (subj[["event_type"]] == k)
  typed_idx[is.na(typed_idx)] <- FALSE
  typed_term <- subj[typed_idx, , drop = FALSE]

  global_idx <- is_terminal & is.na(subj[["event_type"]])
  global_term <- subj[global_idx, , drop = FALSE]

  if (NROW(typed_term) > 1) {
    sid <- subj[["idx"]][1]
    stop(
      "Subject ", sid, " has multiple observation terminating events ",
      "for event type ", k, ".",
      call. = FALSE
    )
  }
  if (NROW(global_term) > 1) {
    sid <- subj[["idx"]][1]
    stop(
      "Subject ", sid, " has multiple global observation terminating events.",
      call. = FALSE
    )
  }

  terminal <- NULL
  candidates <- rbind(typed_term, global_term)
  if (nrow(candidates)) {
    earliest <- which(candidates$time == min(candidates$time))
    terminal <- candidates[earliest[which.max(candidates$status[earliest])], , drop = FALSE]
    if (any(recurrent$time > terminal$time)) {
      sid <- if (is.null(subj$orig_idx)) subj$idx[1L] else subj$orig_idx[1L]
      stop("Subject ", sid, " has a recurrent event after the observation terminating time",
           " for event type ", k, ".", call. = FALSE)
    }
  }

  return(list(
    terminal = terminal,
    recurrent = recurrent
  ))
}


#' Validate and summarize follow-up per arm and at-risk event type.
#'
#' @param data Formatted multivariate data.
#' @param event_types Event type levels.
#' @param cens_after_last Add censoring after the last recurrent event?
#' @return Last follow-up time and whether the risk set ended in death, per arm and event type.
#' @noRd
.MvFollowUp <- function(
    data,
    event_types,
    cens_after_last
) {

  subjects <- split(data, data$idx)
  terminals <- lapply(event_types, function(k) {
    at_risk_idx <- .MvAtRiskIdx(data = data, k = k)
    rows <- lapply(subjects[as.character(at_risk_idx)], function(subj) {
      parts <- .TerminalForProcessK(subj = subj, k = k)
      terminal <- parts$terminal
      if (is.null(terminal)) {
        if (!cens_after_last) {
          stop("Subject ", subj$orig_idx[1L], " requires a terminal row (censoring or death) ",
               "for event type ", k, " when cens_after_last = FALSE.", call. = FALSE)
        }
        terminal <- parts$recurrent[which.max(parts$recurrent$time), , drop = FALSE]
        terminal$status <- 0L
      }
      terminal$event_type <- k
      terminal[c("arm", "event_type", "time", "status")]
    })
    do.call(rbind, rows)
  })
  .FollowUpByGroup(do.call(rbind, terminals), c("arm", "event_type"))
}


#' Subset and Format Data for a Single Event Process
#'
#' @param data Formatted multivariate data.frame.
#' @param k Event type.
#' @param cens_after_last Censor after last event if no terminal row?
#' @return Per-process data.frame with columns idx, status, time, jump_weights.
#' @noRd
.SubsetProcessK <- function(
    data,
    k,
    cens_after_last = TRUE
) {

  empty_proc <- function() {
    return(data.frame(
      idx = integer(),
      status = integer(),
      time = numeric(),
      jump_weights = numeric()
    ))
  }

  if (NROW(data) < 1) {
    return(empty_proc())
  }

  subjects <- unique(data[["idx"]])
  if (length(subjects) < 1) {
    return(empty_proc())
  }

  proc_rows <- list()

  for (sid in subjects) {
    subj <- data[data[["idx"]] == sid, , drop = FALSE]
    if (NROW(subj) < 1) {
      next
    }

    parts <- .TerminalForProcessK(subj = subj, k = k)
    recurrent <- parts$recurrent
    terminal <- parts$terminal

    if (!is.null(terminal)) {
      subj_proc <- rbind(recurrent, terminal)
    } else {
      subj_proc <- recurrent
    }

    if (NROW(subj_proc) > 0) {
      proc_rows[[as.character(sid)]] <- subj_proc
    }
  }

  if (length(proc_rows) < 1) {
    return(empty_proc())
  }

  proc <- do.call(rbind, proc_rows)
  rownames(proc) <- NULL

  keep_cols <- intersect(
    c("idx", "status", "time", "jump_weights", "orig_idx"),
    names(proc)
  )
  proc <- proc[, keep_cols, drop = FALSE]
  proc[["obs_end"]] <- 1L * (proc[["status"]] != 1L)
  ord <- order(proc[["idx"]], proc[["time"]], proc[["obs_end"]])
  proc <- proc[ord, , drop = FALSE]

  split_data <- split(x = proc, f = proc[["idx"]])
  format_data <- lapply(split_data, function(x) {
    FormatSubj(x, cens_after_last = cens_after_last)
  })
  proc_out <- do.call(rbind, format_data)

  if (is.null(proc_out) || NROW(proc_out) < 1) {
    return(empty_proc())
  }

  rownames(proc_out) <- NULL
  if ("obs_end" %in% names(proc_out)) {
    proc_out[["obs_end"]] <- NULL
  }

  return(proc_out)
}
