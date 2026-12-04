#' ============================================================================
#'            EEG Epoching Functions - Enhanced Trigger Detection
#' ============================================================================
#'
#' This module provides functions for epoching (segmenting) continuous EEG data
#' into time-locked segments around experimental events. This enhanced version
#' implements BioSemi-aware trigger detection that exploits the 24-bit file
#' structure to automatically separate experimental triggers (bits 0-15) from
#' system status codes (bits 16-23), ensuring robust epoching regardless of
#' hardware noise in the status channel.
#'
#' The module extracts epochs based on trigger codes/event markers, applies
#' baseline correction, and optionally rejects epochs with artifacts or missing
#' data. It supports flexible epoch windows, multiple event types, and various
#' baseline correction methods.
#'
#' Key Enhancement: Bitwise masking for BioSemi trigger isolation using the
#' 0xFFFF mask to filter experimental triggers from system triggers, following
#' industry standards. This approach eliminates the need for dataset-specific 
#' tuning and works universally across all BioSemi recordings.
#'
#' Author: Christos Dalamarinis
#' Date: Jan - 2026 
#' Status: Tested -  stable
#' ============================================================================
#'
#' ======================= INSPECT TRIGGERS FUNCTION ==========================
#' Inspect Event Triggers in EEG Data
#'
#' Provides a concise diagnostic summary of event triggers in EEG recordings.
#' Automatically distinguishes experimental triggers (bits 0-15) from system
#' status triggers (bits 16-23) using BioSemi's 24-bit file structure.
#'
#' @param eeg_obj An object of class 'eeg' containing EEG data with events
#' @param mode Character string: "auto" (default), "raw", or "manual"
#' @param trigger_threshold Numeric. Minimum trigger duration in seconds (default: 0.002)
#' @param min_iei Numeric. Minimum inter-event interval in seconds (default: 0.01)
#' @param exclude_types Character vector of event types to exclude (default: NULL)
#' @param plot Logical. Generate diagnostic plots (default: FALSE)
#' @param plot_timeline Logical. Show timeline plot (default: TRUE when plot=TRUE)
#' @param plot_frequencies Logical. Show frequency barplot (default: TRUE when plot=TRUE)
#' @param export_csv Character. Path to export cleaned events (default: NULL)
#'
#' @return List with diagnostic information (invisible)
#'
#' @export
inspect_triggers <- function(eeg_obj,                             # EEG object with events
                             mode = c("auto", "raw", "manual"),   # Filtering mode
                             trigger_threshold = 0.002,           # Numeric - specifies the minimum trigger duration in seconds. Events short than this are considered noise.
                             min_iei = 0.01,                      # Numeric value for minimum inter-event interval in seconds. Events occurring below this threshold are filtered out.
                             exclude_types = NULL,                # Vector of events to exclude from analysis. Use this to manually remove specific trigger codes from consideration.
                             plot = FALSE,                        # Logical - Controls whether to generate diagnostic plots. If enabled, it creates a trigger timeline and frequency distribution plot.
                             plot_timeline = TRUE,                # Logical - Show timeline plot of trigger occurrences over time. Only applies if plot=TRUE.
                             plot_frequencies = TRUE,             # Logical - Show barplot of trigger frequencies. Only applies if plot=TRUE.
                             export_csv = NULL) {                 # Specifies file path to export cleaned events as a CSV file. If provided, it saves the filtered event data to the specified locations
  
  mode <- match.arg(mode)
  
  if (!inherits(eeg_obj, "eeg")) {
    stop("Input must be an object of class 'eeg'", call. = FALSE)
  }
  
  if (is.null(eeg_obj$events) || nrow(eeg_obj$events) == 0) {
    cat("\n[WARN] No events found in EEG recording!\n")
    cat("Cannot epoch data without triggers.\n\n")
    return(invisible(list(n_events_raw = 0, n_events_cleaned = 0)))
  }
  
  events_raw <- eeg_obj$events
  n_events_raw <- nrow(events_raw)
  recording_duration <- max(eeg_obj$times)
  
  EXPERIMENTAL_TRIGGER_MASK <- 0xFFFF
  experimental_triggers <- bitwAnd(as.integer(events_raw$type), EXPERIMENTAL_TRIGGER_MASK)
  events_cleaned <- events_raw[experimental_triggers != 0, ]
  events_cleaned$type <- experimental_triggers[experimental_triggers != 0]
  
  n_system_triggers_removed <- n_events_raw - nrow(events_cleaned)
  
  filtering_notes <- character(0)
  if (n_system_triggers_removed > 0) {
    filtering_notes <- c(filtering_notes,
                         paste0("Removed ", format(n_system_triggers_removed, big.mark = ","),
                                " system status triggers (bits 16-23)"))
  }
  
  if (mode != "raw" && nrow(events_cleaned) > 0) {
    
    if (!is.null(exclude_types)) {
      n_before_exclude <- nrow(events_cleaned)
      events_cleaned <- events_cleaned[!events_cleaned$type %in% exclude_types, ]
      n_excluded <- n_before_exclude - nrow(events_cleaned)
      if (n_excluded > 0) {
        filtering_notes <- c(filtering_notes,
                             paste0("Excluded ", n_excluded, " events: ",
                                    paste(exclude_types, collapse = ", ")))
      }
    }
    
    if (mode == "auto" && nrow(events_cleaned) > 1) {
      n_before_merge <- nrow(events_cleaned)
      type_changes <- c(TRUE, events_cleaned$type[-1] != events_cleaned$type[-nrow(events_cleaned)])
      events_cleaned <- events_cleaned[type_changes, ]
      n_merged <- n_before_merge - nrow(events_cleaned)
      if (n_merged > 0) {
        filtering_notes <- c(filtering_notes,
                             paste0("Merged ", format(n_merged, big.mark = ","),
                                    " consecutive identical events"))
      }
      
      if (mode == "auto") {
        n_before_brief <- nrow(events_cleaned)
        durations <- c(diff(events_cleaned$onset_time), Inf)
        valid <- durations >= trigger_threshold
        events_cleaned <- events_cleaned[valid, ]
        n_brief <- n_before_brief - nrow(events_cleaned)
        if (n_brief > 0) {
          filtering_notes <- c(filtering_notes,
                               paste0("Removed ", n_brief, " brief events (< ",
                                      round(trigger_threshold * 1000, 1), " ms)"))
        }
      }
      
      if (mode == "auto") {
        n_before_iei <- nrow(events_cleaned)
        iei <- diff(events_cleaned$onset_time)
        keep <- c(TRUE, iei >= min_iei)
        events_cleaned <- events_cleaned[keep, ]
        n_removed_iei <- n_before_iei - nrow(events_cleaned)
        if (n_removed_iei > 0) {
          filtering_notes <- c(filtering_notes,
                               paste0("Removed ", n_removed_iei, " events with IEI < ",
                                      round(min_iei * 1000, 1), " ms"))
        }
      }
    }
  }
  
  n_events_cleaned <- nrow(events_cleaned)
  
  if (n_events_cleaned > 0) {
    event_types <- unique(events_cleaned$type)
    event_counts <- table(events_cleaned$type)
    
    if (n_events_cleaned > 1) {
      iei <- diff(events_cleaned$onset_time)
      mean_iei <- mean(iei)
      median_iei <- median(iei)
      event_rate <- (n_events_cleaned / recording_duration) * 60
    } else {
      mean_iei <- NA
      median_iei <- NA
      event_rate <- NA
    }
  } else {
    event_types <- character(0)
    event_counts <- integer(0)
    mean_iei <- NA
    median_iei <- NA
    event_rate <- NA
  }
  
  cat("\n")
  cat("======================================================================\n")
  cat("  TRIGGER INSPECTION (BioSemi Experimental Triggers: Bits 0-15)\n")
  cat("======================================================================\n\n")
  
  cat("Recording: ", round(recording_duration/60, 1), " min | ",
      eeg_obj$sampling_rate, " Hz | Mode: ", toupper(mode), "\n", sep = "")
  
  if (mode == "raw") {
    cat("Events: ", format(n_events_raw, big.mark = ","), " total = ",
        format(n_events_cleaned, big.mark = ","), " experimental triggers\n\n", sep = "")
  } else {
    reduction_pct <- round((1 - n_events_cleaned/n_events_raw)*100, 1)
    cat("Events: ", format(n_events_raw, big.mark = ","), " total = ",
        format(n_events_cleaned, big.mark = ","), " triggers (",
        reduction_pct, "% filtered)\n\n", sep = "")
  }
  
  if (length(filtering_notes) > 0) {
    cat("Filtering:\n")
    for (note in filtering_notes) {
      cat("  - ", note, "\n", sep = "")
    }
    cat("\n")
  }
  
  if (n_events_cleaned == 0) {
    cat("[WARN] No experimental triggers found!\n\n")
    cat("Possible issues:\n")
    cat("  - All events were system status triggers (bits 16-23)\n")
    cat("  - No experimental triggers sent during recording\n")
    cat("  - Try: inspect_triggers(eeg, mode=\"raw\") to see all events\n\n")
    cat("======================================================================\n\n")
    return(invisible(list(
      n_events_raw = n_events_raw,
      n_events_cleaned = 0,
      n_system_removed = n_system_triggers_removed,
      events_cleaned = data.frame()
    )))
  }
  
  cat("EXPERIMENTAL TRIGGERS:\n")
  cat(sprintf("  %-10s %8s %7s %9s %9s\n", "Code", "Count", "%", "First(s)", "Last(s)"))
  cat("  =====================================================\n")
  
  for (event_type in names(sort(event_counts, decreasing = TRUE))) {
    count <- event_counts[event_type]
    pct <- (count / n_events_cleaned) * 100
    type_events <- events_cleaned[events_cleaned$type == event_type, ]
    cat(sprintf("  %-10s %8s %6.1f%% %9.2f %9.2f\n",
                event_type,
                format(count, big.mark = ","),
                pct,
                min(type_events$onset_time),
                max(type_events$onset_time)))
  }
  
  cat("\n")
  
  if (!is.na(mean_iei)) {
    cat("Timing: Mean ITI = ", sprintf("%.3f", mean_iei), " s | ",
        "Median ITI = ", sprintf("%.3f", median_iei), " s | ",
        "Rate = ", round(event_rate, 1), "/min\n", sep = "")
    cat("\n")
  }
  
  cat("Recommended epoch parameters:\n")
  suggested_tmax <- if (!is.na(mean_iei) && mean_iei > 1.0) {
    min(0.8, mean_iei * 0.6)
  } else if (!is.na(mean_iei) && mean_iei > 0.5) {
    0.5
  } else {
    0.3
  }
  
  if (length(event_types) == 1) {
    cat("  epoch_eeg(eeg, events = \"all\", tmin = -0.2, tmax = ",
        round(suggested_tmax, 2), ")\n", sep = "")
  } else if (length(event_types) <= 3) {
    cat("  epoch_eeg(eeg, events = c(\"", paste(event_types, collapse = "\", \""),
        "\"), tmin = -0.2, tmax = ", round(suggested_tmax, 2), ")\n", sep = "")
  } else {
    cat("  epoch_eeg(eeg, events = c(\"", event_types[1], "\", \"", event_types[2],
        "\", ...), tmin = -0.2, tmax = ", round(suggested_tmax, 2), ")\n", sep = "")
  }
  
  cat("\n")
  cat("======================================================================\n\n")
  
  if (plot && n_events_cleaned > 0) {
    n_plots <- sum(plot_timeline, plot_frequencies)
    
    if (n_plots == 0) {
      cat("Note: No plots requested. Set plot_timeline=TRUE or plot_frequencies=TRUE\n\n")
    } else {
      tryCatch({
        if (n_plots == 2) {
          par(mfrow = c(1, 2), mar = c(4, 4, 3, 2))
        } else {
          par(mfrow = c(1, 1), mar = c(5, 4, 4, 2))
        }
        
        if (plot_timeline) {
          if (n_events_cleaned <= 5000) {
            plot(events_cleaned$onset_time, rep(1, n_events_cleaned),
                 type = "h", lwd = 2, col = "steelblue",
                 xlab = "Time (s)", ylab = "", yaxt = "n",
                 main = paste0("Trigger Timeline (n=", format(n_events_cleaned, big.mark = ","), ")"),
                 ylim = c(0, 1.2))
            abline(h = 0, col = "gray70")
          } else {
            bins <- hist(events_cleaned$onset_time, breaks = 100, plot = FALSE)
            plot(bins$mids, bins$counts, type = "h", lwd = 2, col = "steelblue",
                 xlab = "Time (s)", ylab = "Count per bin",
                 main = paste0("Trigger Timeline (n=", format(n_events_cleaned, big.mark = ","), ")"))
          }
        }
        
        if (plot_frequencies) {
          counts_sorted <- sort(event_counts, decreasing = TRUE)
          if (length(counts_sorted) > 15) counts_sorted <- counts_sorted[1:15]
          
          max_val <- max(counts_sorted)
          upper_lim <- ceiling(max_val * 1.2)
          
          bar_positions <- barplot(counts_sorted,
                                   col = rainbow(length(counts_sorted), alpha = 0.7),
                                   xlab = if (length(event_counts) > 15) "Trigger Code (Top 15)" else "Trigger Code",
                                   ylab = "Count",
                                   main = "Trigger Frequencies",
                                   las = 2, 
                                   cex.names = 0.8,
                                   ylim = c(0, upper_lim))
          
          text(x = bar_positions, 
               y = as.numeric(counts_sorted), 
               labels = format(counts_sorted, big.mark = ","), 
               pos = 3,
               cex = 0.8, 
               col = "black",
               font = 2)
        }
        
        par(mfrow = c(1, 1))
        
      }, error = function(e) {
        warning("Could not generate plots: ", e$message, call. = FALSE)
        par(mfrow = c(1, 1))
      })
    }
  }
  
  if (!is.null(export_csv)) {
    tryCatch({
      write.csv(events_cleaned, file = export_csv, row.names = FALSE)
      cat("[OK] Exported to:", export_csv, "\n\n")
    }, error = function(e) {
      warning("Could not export: ", e$message, call. = FALSE)
    })
  }
  
  invisible(list(
    n_events_raw = n_events_raw,
    n_events_cleaned = n_events_cleaned,
    n_system_removed = n_system_triggers_removed,
    event_types = event_types,
    event_counts = event_counts,
    mean_iei = mean_iei,
    median_iei = median_iei,
    event_rate = event_rate,
    events_cleaned = events_cleaned
  ))
}




#' ======================= EPOCH EEG FUNCTION ==========================
#' Epoch EEG Data Around Events
#'
#' Segments continuous EEG data into time-locked epochs (trials) centered on
#' experimental events or triggers. Uses BioSemi-aware trigger detection to
#' automatically filter experimental triggers from system status codes.
#'
#' @param eeg_obj An object of class 'eeg' containing continuous EEG data
#' @param events Character vector or numeric vector specifying which event types
#'   to epoch around. Can be trigger codes, event labels, or "all"
#' @param tmin Numeric value specifying epoch start time relative to event onset
#'   in seconds (default: -0.2)
#' @param tmax Numeric value specifying epoch end time relative to event onset
#'   in seconds (default: 0.8)
#' @param baseline Numeric vector c(start, end) specifying baseline correction
#'   window in seconds. Set to NULL to skip baseline correction (default: c(-0.2, 0)).
#'   The samples whose time lies from \code{start} to \code{end}, both included,
#'   make up the window; a window with no sample inside it is an error.
#'   The correction is applied to the rows of \code{eeg_obj$channel_types} that are
#'   \code{"eeg"}, \code{"eog"}, \code{"ecg"}, \code{"emg"} or \code{"bio"}. Rows of
#'   type \code{"resp"}, \code{"gsr"}, \code{"temp"}, \code{"misc"} and \code{"status"}
#'   are left exactly as recorded; in particular the trigger (\code{"status"}) row
#'   holds codes, not voltages, so subtracting an average from it would turn a code
#'   1 into a number such as 0.667. Without \code{channel_types} (e.g. a hand-built
#'   \code{eeg} object) every row is corrected.
#' @param baseline_method Character: "mean", "median", or "none" (default: "mean")
#' @param reject_threshold Numeric. Amplitude threshold in microV for epoch rejection.
#'   Only checked on channels classified \code{"eeg"} in \code{eeg_obj$channel_types},
#'   excluding any listed in \code{eeg_obj$bads}, so an EOG/ECG/EMG/status channel's
#'   own normal signal (e.g. a blink) never rejects a trial by itself, and a channel
#'   already marked bad cannot either. Falls back to every channel when
#'   \code{channel_types} is unavailable (e.g. a hand-built \code{eeg} object), or when
#'   the restriction would leave no channel eligible. Set to NULL to disable (default: NULL)
#' @param flat_threshold Numeric. Minimum peak-to-peak amplitude in microV. Epochs where
#'   any eligible channel (same \code{channel_types}/\code{bads} restriction as
#'   \code{reject_threshold}, see above) falls below this value are rejected
#'   as flat/dead. Set to NULL to disable (default: NULL)
#' @param reject_tmin Numeric. Start of the rejection window in seconds. Only the
#'   samples inside the window, from \code{reject_tmin} to \code{reject_tmax} with
#'   both ends included, are used when checking the rejection and flat
#'   thresholds. NULL (default), or a value equal to \code{tmin}, starts at the
#'   first sample of the epoch.
#' @param reject_tmax Numeric. End of the rejection window in seconds. NULL
#'   (default), or a value equal to \code{tmax}, ends at the last sample of the
#'   epoch. The last sample inside the window is checked; when
#'   \code{reject_tmax} is set, MNE-Python leaves that sample unchecked.
#' @param detrend Numeric or NULL. Detrending applied to each epoch per channel before baseline
#'   correction. NULL = off (default), 0 = mean removal, 1 = linear detrending.
#'   Only the rows of type \code{"eeg"} in \code{eeg_obj$channel_types} are detrended
#'   (channels listed in \code{eeg_obj$bads} included, as they stay in the data);
#'   every other row, the trigger (\code{"status"}) row and the eye
#'   (\code{"eog"}) row among them, is left exactly as recorded. Without
#'   \code{channel_types} (e.g. a hand-built \code{eeg} object) every row is
#'   detrended.
#' @param event_repeated Character. How to handle duplicate events at the same sample index.
#'   "warn" keeps the first and warns (default), "drop" keeps the first silently, "error" stops.
#' @param on_missing Character. What to do when requested event codes are not found in the data.
#'   "warn" continues with a warning (default), "error" stops, "ignore" continues silently.
#' @param reject_by_annotation Logical or character vector. If \code{TRUE} (default),
#'   an epoch whose time window overlaps a row in \code{eeg_obj$annotations} is
#'   rejected regardless of amplitude, but only when that row's \code{description}
#'   starts with \code{"bad"} in any letter case (so \code{"BAD_muscle"},
#'   \code{"bad_flat"} and \code{"Bad segment"} all count). A row with any other
#'   description, such as \code{"Block1"}, is only a label and never rejects an
#'   epoch. This is the same rule \code{\link{fit_ica}} uses for its bad stretches.
#'   If a character vector (e.g. \code{c("BAD_muscle", "BAD_flat")}), only
#'   annotations whose \code{description} is exactly one of those strings (the whole
#'   name, capital and small letters matter) trigger rejection; this is also the way
#'   to reject on a row whose description does not start with "bad".
#'   \code{FALSE} disables annotation-based rejection entirely. This is the primary
#'   fix for muscle artifacts that do not produce a large swing but were detected by
#'   \code{\link{annotate_muscle}}.
#' @param preload Logical. If TRUE, extract all epoch data into memory (default: TRUE).
#'   Must be TRUE for reject_threshold and flat_threshold to work. A warning is issued if
#'   thresholds are set but preload is FALSE.
#' @param verbose Logical. Print progress messages (default: TRUE)
#'
#' @return A list of class 'eeg_epochs' containing:
#'   \describe{
#'     \item{data}{3D array (channels TIMES timepoints TIMES trials) of epoched data}
#'     \item{channels}{Character vector of channel names}
#'     \item{times}{Time of each sample relative to the event (seconds): its number,
#'       counted from the event, divided by the sampling rate. \code{tmin} and
#'       \code{tmax} are rounded to the nearest sample, so the first and last time
#'       can differ from them by up to half a sample}
#'     \item{events}{Data frame with event information for each epoch}
#'     \item{sampling_rate}{Numeric sampling rate in Hz}
#'     \item{tmin}{Start of the epoch window that was asked for (see \code{times}
#'       for the time of the first sample)}
#'     \item{tmax}{End of the epoch window that was asked for}
#'     \item{baseline}{Baseline correction window used}
#'     \item{n_epochs}{Total number of epochs extracted}
#'     \item{rejected}{Logical vector indicating rejected epochs}
#'     \item{rejection_log}{Data frame with rejection reasons, including the channel name that triggered each rejection}
#'     \item{metadata}{List with experiment metadata, copied from the eeg object}
#'     \item{channel_types}{Channel types ("eeg", "eog", "misc", "status"), copied from the eeg object}
#'     \item{bads}{Channels marked bad, copied from the eeg object}
#'     \item{reference}{Reference scheme, copied from the eeg object}
#'     \item{preprocessing_history}{Processing log, copied from the eeg object}
#'     \item{montage}{Electrode positions, copied from the eeg object}
#'   }
#'
#' @export
epoch_eeg <- function(eeg_obj,                                           # Loaded data that will be epoched
                      events = "all",                                    # Which trigger(s) to epoch round
                      tmin = -0.2,                                       # Epoch start time (s) relative to event
                      tmax = 0.8,                                        # Epoch end time (s) relative to event
                      baseline = c(-0.2, 0),                             # Determines time window (range) that will be used as the baseline, in seconds.
                      baseline_method = c("mean", "median", "none"),     # Different ways to compute what gets subtracted. 
                      reject_threshold = NULL,                           # Automatically rejects trials with extreme voltages (artifacts)
                      flat_threshold = NULL,                             # Rejects trials where a channel is too flat (dead/disconnected electrode)
                      reject_tmin = NULL,                                # Start of the rejection window in seconds. NULL = use tmin
                      reject_tmax = NULL,                                # End of the rejection window in seconds. NULL = use tmax
                      detrend = NULL,                                    # Detrending mode: NULL = off, 0 = mean removal, 1 = linear detrend
                      event_repeated = c("warn", "error", "drop"),       # How to handle duplicate events at the same sample
                      on_missing = c("warn", "error", "ignore"),         # What to do when requested event codes are not found
                      reject_by_annotation = TRUE,                       # TRUE = reject on rows starting with "bad", FALSE = off, or a character vector of exact descriptions to reject on
                      preload = TRUE,                                    # Whether to load all epoch data into memory immediately
                      verbose = TRUE) {                                  # Shows you what's happening during epoching
  
  baseline_method <- match.arg(baseline_method)
  event_repeated  <- match.arg(event_repeated)
  on_missing      <- match.arg(on_missing)

  # ========== INPUT VALIDATION ==========
  if (!inherits(eeg_obj, "eeg")) {
    stop("Input must be an object of class 'eeg'", call. = FALSE)
  }
  
  if (is.null(eeg_obj$events) || nrow(eeg_obj$events) == 0) {
    stop("No events found in EEG object. Run inspect_triggers() first.", call. = FALSE)
  }
  
  if (tmin >= tmax) {
    stop("tmin (", tmin, ") must be less than tmax (", tmax, ")", call. = FALSE)
  }
  
  if (!is.null(baseline)) {
    if (length(baseline) != 2 || baseline[1] >= baseline[2]) {
      stop("baseline must be NULL or c(start, end) with start < end", call. = FALSE)
    }
    if (baseline[1] < tmin || baseline[2] > tmax) {
      stop("Baseline window must be within epoch window [", tmin, ", ", tmax, "]", call. = FALSE)
    }
  }
  
  if (baseline_method == "none") {
    baseline <- NULL
  }

  if (!is.null(detrend) && !detrend %in% c(0, 1)) {
    stop("detrend must be NULL, 0 (mean removal), or 1 (linear detrending)", call. = FALSE)
  }

  if (!preload && (!is.null(reject_threshold) || !is.null(flat_threshold))) {
    warning("reject_threshold and flat_threshold require preload = TRUE. ",
            "Rejection will be skipped.", call. = FALSE)
  }

  if (!is.null(reject_tmin) && (reject_tmin < tmin || reject_tmin >= tmax)) {
    stop("reject_tmin must be within the epoch window [", tmin, ", ", tmax, "]", call. = FALSE)
  }
  if (!is.null(reject_tmax) && (reject_tmax > tmax || reject_tmax <= tmin)) {
    stop("reject_tmax must be within the epoch window [", tmin, ", ", tmax, "]", call. = FALSE)
  }
  if (!is.null(reject_tmin) && !is.null(reject_tmax) && reject_tmin >= reject_tmax) {
    stop("reject_tmin (", reject_tmin, ") must be less than reject_tmax (", reject_tmax, ")", call. = FALSE)
  }
  
  # ========== FILTER EXPERIMENTAL TRIGGERS ==========
  if (verbose) cat("Filtering experimental triggers (bits 0-15)...\n")
  
  EXPERIMENTAL_TRIGGER_MASK <- 0xFFFF
  experimental_triggers <- bitwAnd(as.integer(eeg_obj$events$type), EXPERIMENTAL_TRIGGER_MASK)
  valid_events <- eeg_obj$events[experimental_triggers != 0, ]
  valid_events$type <- experimental_triggers[experimental_triggers != 0]
  
  if (nrow(valid_events) == 0) {
    stop("No experimental triggers found. All events were system triggers.", call. = FALSE)
  }
  
  # ========== SELECT EVENTS TO EPOCH ==========
  if (is.character(events) && length(events) == 1 && events == "all") {
    selected_events <- valid_events
  } else {
    missing_codes <- events[!events %in% valid_events$type]
    if (length(missing_codes) > 0) {
      msg <- paste0("Event code(s) not found in data: ", paste(missing_codes, collapse = ", "))
      if (on_missing == "error") {
        stop(msg, call. = FALSE)
      } else if (on_missing == "warn") {
        warning(msg, call. = FALSE)
      }
    }
    selected_events <- valid_events[valid_events$type %in% events, ]
  }

  if (nrow(selected_events) == 0) {
    stop("No events matched the selection criteria: ", paste(events, collapse = ", "), call. = FALSE)
  }

  # ========== HANDLE DUPLICATE EVENTS ==========
  duplicate_mask <- duplicated(selected_events$onset)
  if (any(duplicate_mask)) {
    n_duplicates <- sum(duplicate_mask)
    msg <- paste0(n_duplicates, " duplicate event(s) found at the same sample. ",
                  "Keeping first occurrence, dropping the rest.")
    if (event_repeated == "error") {
      stop(paste0(n_duplicates, " duplicate event(s) found at the same sample. ",
                  "Use event_repeated = 'drop' or 'warn' to handle them."), call. = FALSE)
    } else if (event_repeated == "warn") {
      warning(msg, call. = FALSE)
    }
    selected_events <- selected_events[!duplicate_mask, ]
  }

  if (verbose) {
    cat("Selected", nrow(selected_events), "events for epoching\n")
  }
  
  # ========== CALCULATE EPOCH PARAMETERS ==========
  smin <- round(tmin * eeg_obj$sampling_rate)
  smax <- round(tmax * eeg_obj$sampling_rate)
  n_samples_epoch <- smax - smin + 1
  
  # The time of each sample that is cut out. tmin and tmax are rounded to the
  # nearest sample above, so the first and last time can differ from them by up
  # to half a sample.
  epoch_times <- (smin:smax) / eeg_obj$sampling_rate

  n_channels <- length(eeg_obj$channels)
  n_timepoints <- ncol(eeg_obj$data)
  n_trials <- nrow(selected_events)
  
  # ========== CALCULATE BASELINE INDICES ==========
  if (!is.null(baseline)) {
    # every sample from baseline[1] to baseline[2], both ends included; the
    # 1e-8 s keeps a sample that sits on an end in spite of computer rounding
    baseline_indices <- which(epoch_times >= baseline[1] - 1e-8 &
                              epoch_times <= baseline[2] + 1e-8)
    if (length(baseline_indices) == 0L) {
      stop("No time point lies between ", baseline[1], " and ", baseline[2],
           " s. Make the baseline longer.", call. = FALSE)
    }
  } else {
    baseline_indices <- NULL
  }

  # ========== CALCULATE REJECTION WINDOW INDICES ==========
  # every sample from reject_tmin to reject_tmax, both ends included, as for the
  # baseline above. NULL, or a value equal to tmin (tmax), reaches to the first
  # (last) sample: because of the rounding to whole samples that sample's time
  # can lie just outside tmin (tmax).
  reject_from <- if (is.null(reject_tmin) || abs(reject_tmin - tmin) <= 1e-8) -Inf else reject_tmin
  reject_to   <- if (is.null(reject_tmax) || abs(reject_tmax - tmax) <= 1e-8)  Inf else reject_tmax
  rejection_indices <- which(epoch_times >= reject_from - 1e-8 &
                             epoch_times <= reject_to + 1e-8)
  if (length(rejection_indices) == 0L) {
    stop("No time point lies in the rejection window (reject_tmin to ",
         "reject_tmax). Make it longer.", call. = FALSE)
  }

  # ========== PRE-FILTER ANNOTATIONS FOR REJECTION ==========
  # TRUE: only a row whose description starts with "bad" (any letter case)
  # rejects - the same rule fit_ica() uses (.annotation_bad_mask()) and
  # annotate_break() uses for "ignore". Any other row (e.g. "Block1") is just a
  # label and must not cost epochs. A missing (NA) description never rejects.
  # Character vector: exact description match (whole name, case-sensitive).
  bad_anns <- NULL
  if (!isFALSE(reject_by_annotation)) {
    anns <- eeg_obj$annotations
    if (!is.null(anns) && nrow(anns) > 0) {
      if (is.character(reject_by_annotation)) {
        anns <- anns[anns$description %in% reject_by_annotation, , drop = FALSE]
      } else {
        starts_bad <- startsWith(tolower(as.character(anns$description)), "bad")
        anns       <- anns[!is.na(starts_bad) & starts_bad, , drop = FALSE]
      }
      if (nrow(anns) > 0) bad_anns <- anns
    }
  }

  # ========== CHANNELS ELIGIBLE FOR REJECT/FLAT THRESHOLD CHECKS ==========
  # Only real EEG channels get a vote on whether to reject a trial: an
  # EOG/ECG/EMG/status channel's own normal signal (e.g. a blink) is expected
  # to swing, and a channel already listed in eeg_obj$bads was already told
  # not to be trusted - letting either drive rejection would throw a trial
  # away for a reason that no longer reflects the channels actually kept.
  # Falls back to every channel when channel_types is unavailable (e.g. a
  # hand-built eeg object, as in this package's own test fixtures), so that
  # case behaves exactly as before this restriction existed.
  reject_ch_idx <- seq_len(n_channels)
  if (!is.null(eeg_obj$channel_types) &&
      length(eeg_obj$channel_types) == n_channels) {
    reject_ch_idx <- which(eeg_obj$channel_types == "eeg")
  }
  if (!is.null(eeg_obj$bads) && length(eeg_obj$bads) > 0) {
    reject_ch_idx <- setdiff(reject_ch_idx, which(eeg_obj$channels %in% eeg_obj$bads))
  }
  if (length(reject_ch_idx) == 0 &&
      (!is.null(reject_threshold) || !is.null(flat_threshold))) {
    warning("reject_threshold/flat_threshold: no channel is eligible after ",
            "restricting to channel_types == \"eeg\" and excluding ",
            "eeg_obj$bads - checking every channel instead.", call. = FALSE)
    reject_ch_idx <- seq_len(n_channels)
  }

  # ========== ROWS THAT GET DETREND / BASELINE CORRECTION ==========
  # Not every row of the data matrix is a voltage. Detrending subtracts a
  # fitted line and baseline correction subtracts an average, which only
  # means something for a measured signal. The trigger ("status") row holds
  # codes (0, 1, 2, ...): subtracting an average from it turns a code 1 into
  # a number such as 0.667. So, by channel type:
  #   detrend  : "eeg" only (bad channels included - they stay in the data);
  #   baseline : "eeg" plus the extra recordings "eog", "ecg", "emg" and
  #              "bio", and NOT "resp", "gsr", "temp", "misc", "status".
  # Falls back to every row when channel_types is unavailable (e.g. a
  # hand-built eeg object, as in this package's own test fixtures), so that
  # case behaves exactly as before this restriction existed.
  detrend_idx  <- seq_len(n_channels)
  baseline_idx <- seq_len(n_channels)
  if (!is.null(eeg_obj$channel_types) &&
      length(eeg_obj$channel_types) == n_channels) {
    detrend_idx  <- which(eeg_obj$channel_types == "eeg")
    baseline_idx <- which(eeg_obj$channel_types %in%
                            c("eeg", "eog", "ecg", "emg", "bio"))
  }

  # ========== EXTRACT EPOCHS ==========
  if (verbose) cat("Extracting epochs...\n")
  
  if (preload) {
    epoch_array <- array(NA, dim = c(n_channels, n_samples_epoch, n_trials))
    dimnames(epoch_array)[[1]] <- eeg_obj$channels
  } else {
    epoch_array <- NULL
  }
  
  valid_epochs <- rep(TRUE, n_trials)
  rejection_log <- data.frame(
    epoch_id = integer(0),
    event_type = character(0),
    event_time = numeric(0),
    channel = character(0),
    reason = character(0),
    stringsAsFactors = FALSE
  )

  for (i in seq_len(n_trials)) {
    event_onset <- selected_events$onset[i]
    epoch_start <- event_onset + smin
    epoch_end <- event_onset + smax

    # Check boundaries
    if (epoch_start < 1 || epoch_end > n_timepoints) {
      valid_epochs[i] <- FALSE
      rejection_log <- rbind(rejection_log, data.frame(
        epoch_id = i,
        event_type = selected_events$type[i],
        event_time = selected_events$onset_time[i],
        channel = NA_character_,
        reason = "Extends beyond data boundaries",
        stringsAsFactors = FALSE
      ))
      next
    }

    # Check annotation overlap
    if (!is.null(bad_anns)) {
      epoch_t_start <- selected_events$onset_time[i] + tmin
      epoch_t_end   <- selected_events$onset_time[i] + tmax
      overlaps <- bad_anns$onset < epoch_t_end &
                  (bad_anns$onset + bad_anns$duration) > epoch_t_start
      if (any(overlaps)) {
        hit <- which(overlaps)[1L]
        valid_epochs[i] <- FALSE
        rejection_log <- rbind(rejection_log, data.frame(
          epoch_id   = i,
          event_type = as.character(selected_events$type[i]),
          event_time = selected_events$onset_time[i],
          channel    = bad_anns$channel[hit],
          reason     = paste0("Overlaps annotation: ", bad_anns$description[hit]),
          stringsAsFactors = FALSE
        ))
        next
      }
    }

    # Extract epoch data
    if (preload) {
      epoch_data <- eeg_obj$data[, epoch_start:epoch_end, drop = FALSE]

      # Apply detrending
      if (!is.null(detrend)) {
        for (ch in detrend_idx) {
          if (detrend == 0) {
            epoch_data[ch, ] <- epoch_data[ch, ] - mean(epoch_data[ch, ], na.rm = TRUE)
          } else if (detrend == 1) {
            x <- seq_len(n_samples_epoch)
            x_c <- x - mean(x)
            slope <- sum(x_c * epoch_data[ch, ], na.rm = TRUE) / sum(x_c^2)
            intercept <- mean(epoch_data[ch, ], na.rm = TRUE) - slope * mean(x)
            epoch_data[ch, ] <- epoch_data[ch, ] - (intercept + slope * x)
          }
        }
      }

      # Apply baseline correction
      if (!is.null(baseline)) {
        for (ch in baseline_idx) {
          if (baseline_method == "mean") {
            baseline_value <- mean(epoch_data[ch, baseline_indices], na.rm = TRUE)
          } else if (baseline_method == "median") {
            baseline_value <- median(epoch_data[ch, baseline_indices], na.rm = TRUE)
          }
          epoch_data[ch, ] <- epoch_data[ch, ] - baseline_value
        }
      }

      # Check rejection and flat thresholds (peak-to-peak per channel),
      # restricted to reject_ch_idx (good EEG channels - see above)
      if (!is.null(reject_threshold) || !is.null(flat_threshold)) {
        rejected_epoch <- FALSE
        for (ch in reject_ch_idx) {
          ch_p2p <- max(epoch_data[ch, rejection_indices], na.rm = TRUE) - min(epoch_data[ch, rejection_indices], na.rm = TRUE)

          if (!is.null(reject_threshold) && ch_p2p > reject_threshold) {
            valid_epochs[i] <- FALSE
            rejection_log <- rbind(rejection_log, data.frame(
              epoch_id = i,
              event_type = selected_events$type[i],
              event_time = selected_events$onset_time[i],
              channel = eeg_obj$channels[ch],
              reason = paste0("Peak-to-peak amplitude exceeds threshold (", round(ch_p2p, 1), " microV)"),
              stringsAsFactors = FALSE
            ))
            rejected_epoch <- TRUE
            break
          }

          if (!is.null(flat_threshold) && ch_p2p < flat_threshold) {
            valid_epochs[i] <- FALSE
            rejection_log <- rbind(rejection_log, data.frame(
              epoch_id = i,
              event_type = selected_events$type[i],
              event_time = selected_events$onset_time[i],
              channel = eeg_obj$channels[ch],
              reason = paste0("Flat signal detected (", round(ch_p2p, 2), " microV peak-to-peak)"),
              stringsAsFactors = FALSE
            ))
            rejected_epoch <- TRUE
            break
          }
        }
        if (rejected_epoch) next
      }
      
      epoch_array[, , i] <- epoch_data
    }
  }
  
  # ========== FILTER VALID EPOCHS ==========
  n_rejected <- sum(!valid_epochs)
  n_accepted <- sum(valid_epochs)
  
  if (n_accepted == 0) {
    stop("All epochs were rejected. Check data quality and rejection criteria.", call. = FALSE)
  }
  
  if (preload) {
    epoch_array <- epoch_array[, , valid_epochs, drop = FALSE]
  }
  
  selected_events <- selected_events[valid_epochs, ]
  selected_events$epoch_id <- seq_len(n_accepted)
  
  # ========== CREATE EPOCHS OBJECT ==========
  epochs_obj <- structure(
    list(
      data = epoch_array,
      channels = eeg_obj$channels,
      times = epoch_times,
      events = selected_events,
      sampling_rate = eeg_obj$sampling_rate,
      tmin = tmin,
      tmax = tmax,
      baseline = baseline,
      baseline_method = if (!is.null(baseline)) baseline_method else "none",
      n_epochs = n_accepted,
      rejected = !valid_epochs,
      rejection_log = rejection_log,
      metadata = eeg_obj$metadata,
      channel_types = eeg_obj$channel_types,
      bads = eeg_obj$bads,
      reference = eeg_obj$reference,
      preprocessing_history = eeg_obj$preprocessing_history,
      montage = eeg_obj$montage
    ),
    class = "eeg_epochs"
  )
  
  # ========== SUMMARY ==========
  if (verbose) {
    cat("\n")
    cat(strrep("=", 70), "\n")
    cat("Epoching Complete\n")
    cat(strrep("=", 70), "\n")
    cat("  Epoch window:     [", round(tmin, 3), ", ", round(tmax, 3), "] s\n", sep = "")
    cat("  Channels:         ", n_channels, "\n")
    cat("  Epochs extracted: ", n_accepted, "\n")
    cat("  Epochs rejected:  ", n_rejected, "\n")
    if (!is.null(baseline)) {
      cat("  Baseline:         ", baseline_method, " [", 
          round(baseline[1], 3), ", ", round(baseline[2], 3), "] s\n", sep = "")
    }
    cat(strrep("=", 70), "\n\n")
  }
  
  return(epochs_obj)
}


#' ======================= PLOT EPOCHS FUNCTION (OPTIMIZED) ==========================
#' Plot Epoched EEG Data
#'
#' Visualize epoched data for quality control and inspection. Optimized for
#' large datasets with many trials and channels.
#'
#' @param epochs_obj An object of class 'eeg_epochs' from epoch_eeg()
#' @param plot_type Character. Type of plot: "butterfly", "image", "trials", or "evoked"
#'   (default: "butterfly")
#' @param channels Character vector of channel names to plot. NULL = all channels
#'   (default: NULL)
#' @param events Numeric vector of event types to plot. NULL = all events
#'   (default: NULL)
#' @param max_trials Numeric. Maximum number of trials to plot (default: 50)
#' @param n_trials Numeric. For "trials" plot only (default: 20)
#' @param color_by Character. Color by "channel" or "event_type" (default: "channel")
#' @param add_legend Logical. Add legend (default: TRUE)
#' @param alpha Numeric. Transparency for individual trials (0-1, default: 0.1)
#'
#' @return None (generates plot)
#'
#' @export
plot_epochs <- function(epochs_obj,
                        plot_type = c("butterfly", "image", "trials", "evoked"),
                        channels = NULL,
                        events = NULL, # Which events to plot. NULL = all
                        max_trials = 50,
                        n_trials = 20,
                        color_by = c("channel", "event_type"),
                        add_legend = TRUE,
                        alpha = 0.1) {
  
  plot_type <- match.arg(plot_type)
  color_by <- match.arg(color_by)
  
  # ========== VALIDATION ==========
  if (!inherits(epochs_obj, "eeg_epochs")) {
    stop("Input must be an object of class 'eeg_epochs'", call. = FALSE)
  }
  
  if (is.null(epochs_obj$data)) {
    stop("Epoch data not loaded. Set preload = TRUE in epoch_eeg()", call. = FALSE)
  }
  
  # ========== SELECT CHANNELS ==========
  if (is.null(channels)) {
    channel_indices <- seq_along(epochs_obj$channels)
    channel_names <- epochs_obj$channels
  } else {
    channel_indices <- which(epochs_obj$channels %in% channels)
    if (length(channel_indices) == 0) {
      stop("No matching channels found", call. = FALSE)
    }
    channel_names <- epochs_obj$channels[channel_indices]
  }
  
  # ========== SELECT EVENTS ==========
  if (is.null(events)) {
    trial_indices <- seq_len(epochs_obj$n_epochs)
  } else {
    trial_indices <- which(epochs_obj$events$type %in% events)
    if (length(trial_indices) == 0) {
      stop("No matching events found", call. = FALSE)
    }
  }
  
  # LIMIT TRIALS FOR BUTTERFLY PLOT
  if (plot_type == "butterfly" && length(trial_indices) > max_trials) {
    cat("Note: Plotting", max_trials, "of", length(trial_indices), 
        "trials for speed. Use max_trials to adjust.\n")
    trial_indices <- sample(trial_indices, max_trials)
  }
  
  plot_data <- epochs_obj$data[channel_indices, , trial_indices, drop = FALSE]
  
  # ========== BUTTERFLY PLOT (OPTIMIZED) ==========
  if (plot_type == "butterfly") {
    
    # Compute average first (faster)
    avg_data <- apply(plot_data, c(1, 2), mean, na.rm = TRUE)
    
    plot(range(epochs_obj$times), range(plot_data, na.rm = TRUE),
         type = "n",
         xlab = "Time (s)",
         ylab = "Amplitude (microV)",
         main = paste("Butterfly Plot -", length(trial_indices), "trials,",
                      length(channel_indices), "channels"))
    abline(h = 0, col = "gray70", lty = 2)
    abline(v = 0, col = "red", lty = 2, lwd = 2)
    
    # Plot individual trials (semi-transparent)
    trial_colors <- adjustcolor("gray30", alpha.f = alpha)
    for (ch_idx in seq_along(channel_indices)) {
      for (trial in seq_len(dim(plot_data)[3])) {
        lines(epochs_obj$times, plot_data[ch_idx, , trial],
              col = trial_colors, lwd = 0.3)
      }
    }
    
    # Plot channel averages (bold, colored)
    colors <- rainbow(length(channel_indices))
    for (ch_idx in seq_along(channel_indices)) {
      lines(epochs_obj$times, avg_data[ch_idx, ],
            col = colors[ch_idx], lwd = 2)
    }
    
    if (add_legend && length(channel_indices) <= 15) {
      legend("topright", legend = channel_names,
             col = colors, lty = 1, lwd = 2,
             bg = "white", cex = 0.7, ncol = 2)
    }
  }
  
  # ========== IMAGE PLOT ==========
  else if (plot_type == "image") {
    # Average across channels
    trial_data <- apply(plot_data, c(2, 3), mean, na.rm = TRUE)
    
    image(epochs_obj$times,
          seq_len(ncol(trial_data)),
          trial_data,
          xlab = "Time (s)",
          ylab = "Trial Number",
          main = paste("Epoch Image -", length(channel_indices), "channels averaged"),
          col = colorRampPalette(c("blue", "white", "red"))(100))
    abline(v = 0, col = "black", lwd = 2)
    contour(epochs_obj$times, seq_len(ncol(trial_data)), trial_data,
            add = TRUE, col = "black", lwd = 0.5, labcex = 0)
  }
  
  # ========== TRIAL-BY-TRIAL PLOT ==========
  else if (plot_type == "trials") {
    n_plot <- min(n_trials, length(trial_indices))
    n_rows <- ceiling(sqrt(n_plot))
    n_cols <- ceiling(n_plot / n_rows)
    
    par(mfrow = c(n_rows, n_cols), mar = c(2, 2, 2, 1))
    
    for (i in seq_len(n_plot)) {
      trial_idx <- trial_indices[i]
      trial_data <- plot_data[, , i]
      
      plot(range(epochs_obj$times), range(trial_data, na.rm = TRUE),
           type = "n",
           xlab = "", ylab = "",
           main = paste("Trial", trial_idx))
      abline(h = 0, col = "gray70", lty = 2)
      abline(v = 0, col = "red", lty = 2)
      
      colors <- rainbow(length(channel_indices), alpha = 0.5)
      for (ch in seq_along(channel_indices)) {
        lines(epochs_obj$times, trial_data[ch, ],
              col = colors[ch], lwd = 0.8)
      }
    }
    
    par(mfrow = c(1, 1))
  }
  
  # ========== EVOKED PLOT ==========
  else if (plot_type == "evoked") {
    # Compute average and SE
    avg_data <- apply(plot_data, c(1, 2), mean, na.rm = TRUE)
    se_data <- apply(plot_data, c(1, 2), function(x) {
      sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))
    })
    
    plot(range(epochs_obj$times), 
         range(c(avg_data - 1.96*se_data, avg_data + 1.96*se_data), na.rm = TRUE),
         type = "n",
         xlab = "Time (s)",
         ylab = "Amplitude (microV)",
         main = paste("Evoked Response -", length(trial_indices), "trials averaged"))
    abline(h = 0, col = "gray70", lty = 2)
    abline(v = 0, col = "red", lty = 2, lwd = 2)
    
    colors <- rainbow(length(channel_indices))
    for (ch_idx in seq_along(channel_indices)) {
      # Plot 95% confidence interval
      polygon(c(epochs_obj$times, rev(epochs_obj$times)),
              c(avg_data[ch_idx, ] + 1.96*se_data[ch_idx, ],
                rev(avg_data[ch_idx, ] - 1.96*se_data[ch_idx, ])),
              col = adjustcolor(colors[ch_idx], alpha.f = 0.2),
              border = NA)
      
      # Plot mean
      lines(epochs_obj$times, avg_data[ch_idx, ],
            col = colors[ch_idx], lwd = 2)
    }
    
    if (add_legend && length(channel_indices) <= 10) {
      legend("topright", legend = channel_names,
             col = colors, lty = 1, lwd = 2,
             bg = "white", cex = 0.8)
    }
  }
}

