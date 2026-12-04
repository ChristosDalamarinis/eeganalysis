# ============================================================================
#                         Test File for epoch2.R
# ============================================================================
#
# This test file provides comprehensive testing for the epoch2.R script, which
# contains the core EEG epoching pipeline for the eeganalysis package.
#
# Functions tested:
#   1. inspect_triggers()  - Diagnostic summary of event triggers in EEG data
#   2. epoch_eeg()         - Segments continuous EEG data into time-locked epochs
#   3. plot_epochs()       - Visualises epoched EEG data
#
# Author: Christos Dalamarinis
# Date: February 2026
# Updated: 5/5/2026
# ============================================================================

library(testthat)
library(eeganalysis)

# ============================================================================
#                         SHARED HELPER FUNCTIONS
# ============================================================================
#
# These helpers create minimal but realistic mock objects that are reused
# throughout the test suites, keeping individual tests focused and concise.
# ----------------------------------------------------------------------------

#' Build a minimal mock `eeg` object.
#'
#' @param n_channels  Number of EEG channels (rows in data matrix).
#' @param n_timepoints Number of time samples (columns in data matrix).
#' @param sr Sampling rate in Hz.
#' @param event_onsets Integer sample indices where events occur.
#' @param event_types  Corresponding trigger codes (stored as character,
#'   matching the real new_eeg() output convention).
#' @param data_values  Optional numeric matrix to use as the data payload.
#'   If NULL, random Gaussian noise is generated.
#' @return An S3 object of class "eeg".
make_mock_eeg <- function(n_channels   = 2,
                          n_timepoints = 1000,
                          sr           = 256,
                          event_onsets = c(200L, 500L, 800L),
                          event_types  = c("1", "2", "1"),
                          data_values  = NULL) {
  
  if (is.null(data_values)) {
    data_values <- matrix(rnorm(n_channels * n_timepoints),
                          nrow = n_channels, ncol = n_timepoints)
  }
  
  channels <- paste0("Ch", seq_len(n_channels))
  times    <- seq(0, (n_timepoints - 1) / sr, length.out = n_timepoints)
  
  # Guard against empty event inputs
  if (length(event_onsets) == 0) {
    events <- data.frame(
      onset        = integer(0),
      onset_time   = numeric(0),
      type         = character(0),
      description  = character(0),
      stringsAsFactors = FALSE
    )
  } else {
    events <- data.frame(
      onset        = as.integer(event_onsets),
      onset_time   = event_onsets / sr,
      type         = as.character(event_types),
      description  = paste0("Trigger: ", event_types),
      stringsAsFactors = FALSE
    )
  }
  
  structure(
    list(
      data                  = data_values,
      channels              = channels,
      sampling_rate         = sr,
      times                 = times,
      events                = events,
      metadata              = list(),
      reference             = "original",
      preprocessing_history = list()
    ),
    class = "eeg"
  )
}

#' Build a minimal mock `eeg_epochs` object for plot_epochs() tests.
#'
#' @param n_channels   Number of channels.
#' @param n_samples    Number of time samples per epoch.
#' @param n_epochs     Number of epochs (trials).
#' @param tmin         Epoch start time (s).
#' @param tmax         Epoch end time (s).
#' @return An S3 object of class "eeg_epochs".
make_mock_epochs <- function(n_channels = 2,
                             n_samples  = 129,
                             n_epochs   = 5,
                             tmin       = -0.1,
                             tmax       =  0.4) {
  
  data_array <- array(rnorm(n_channels * n_samples * n_epochs),
                      dim = c(n_channels, n_samples, n_epochs))
  dimnames(data_array)[[1]] <- paste0("Ch", seq_len(n_channels))
  
  events <- data.frame(
    onset       = as.integer(seq(200, by = 300, length.out = n_epochs)),
    onset_time  = seq(200, by = 300, length.out = n_epochs) / 256,
    type        = rep(1L, n_epochs),
    description = rep("Trigger: 1", n_epochs),
    epoch_id    = seq_len(n_epochs),
    stringsAsFactors = FALSE
  )
  
  structure(
    list(
      data             = data_array,
      channels         = paste0("Ch", seq_len(n_channels)),
      times            = seq(tmin, tmax, length.out = n_samples),
      events           = events,
      sampling_rate    = 256,
      tmin             = tmin,
      tmax             = tmax,
      baseline         = c(-0.1, 0),
      baseline_method  = "mean",
      n_epochs         = n_epochs,
      rejected         = rep(FALSE, n_epochs),
      rejection_log    = data.frame(epoch_id   = integer(0),
                                    event_type = character(0),
                                    event_time = numeric(0),
                                    channel    = character(0),
                                    reason     = character(0),
                                    stringsAsFactors = FALSE),
      metadata         = list()
    ),
    class = "eeg_epochs"
  )
}


# ============================================================================
# TEST SUITE 1: inspect_triggers() — Trigger Inspection
# ============================================================================

# ----------------------------------------------------------------------------
# Test 1.1: Input validation — wrong class
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: inspect_triggers() must only accept objects of class "eeg".
# Passing any other object (list, data.frame, etc.) must throw an error with
# a clear message before touching any downstream logic.
test_that("inspect_triggers rejects non-eeg objects", {
  expect_error(
    inspect_triggers(list(a = 1)),
    "Input must be an object of class 'eeg'"
  )
  expect_error(
    inspect_triggers(data.frame(onset = 1)),
    "Input must be an object of class 'eeg'"
  )
  expect_error(
    inspect_triggers("not_an_eeg"),
    "Input must be an object of class 'eeg'"
  )
})

# ----------------------------------------------------------------------------
# Test 1.2: No events in EEG object — graceful warning, not a crash
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: When an "eeg" object has an empty events data frame,
# inspect_triggers() must return early with an invisible list containing
# n_events_raw = 0, rather than crashing or producing unintelligible output.
test_that("inspect_triggers handles eeg with no events gracefully", {
  eeg_no_events <- make_mock_eeg(event_onsets = integer(0),
                                 event_types  = character(0))
  
  result <- suppressWarnings(
    inspect_triggers(eeg_no_events, plot = FALSE)
  )
  
  expect_equal(result$n_events_raw, 0)
  expect_equal(result$n_events_cleaned, 0)
})

# ----------------------------------------------------------------------------
# Test 1.3: System trigger removal via 0xFFFF bitmask
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: The core BioSemi-aware feature of inspect_triggers() is the
# bitwAnd(type, 0xFFFF) mask. Events whose trigger code is PURELY in bits 16-23
# (i.e., bitwAnd(type, 0xFFFF) == 0) must be counted as system triggers and
# removed from events_cleaned. Events with bits 0-15 set must be retained.
#
# 65536 = 2^16 → bitwAnd(65536, 0xFFFF) = 0 (system-only trigger → removed)
# 1     = 2^0  → bitwAnd(1,     0xFFFF) = 1 (experimental trigger → kept)
# 65537 = 2^16 + 2^0 → bitwAnd = 1           (both bits → kept, code becomes 1)
test_that("inspect_triggers removes system triggers via 0xFFFF bitmask", {
  eeg_mixed <- make_mock_eeg(
    n_timepoints = 2000,
    event_onsets = c(200L, 400L, 600L, 800L),
    event_types  = c("65536", "1", "65536", "2")   # two system, two experimental
  )
  
  result <- inspect_triggers(eeg_mixed, mode = "raw", plot = FALSE)
  
  expect_equal(result$n_events_raw, 4)
  expect_equal(result$n_system_removed, 2)
  expect_equal(result$n_events_cleaned, 2)
  # Only type 1 and type 2 remain
  expect_true(all(result$events_cleaned$type %in% c(1, 2)))
})

# ----------------------------------------------------------------------------
# Test 1.4: mode = "raw" returns all experimental triggers unfiltered
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: In "raw" mode, no auto-filtering is applied beyond the
# 0xFFFF bitmask. Consecutive identical events, brief events, and IEI
# violations are NOT removed. The n_events_cleaned count should equal the
# total number of events that pass the bitmask.
test_that("inspect_triggers mode='raw' skips all auto-filtering", {
  # 5 events: all experimental, some consecutive identical, tiny IEI
  eeg <- make_mock_eeg(
    n_timepoints = 2000,
    sr           = 256,
    event_onsets = c(100L, 101L, 102L, 500L, 501L),   # consecutive; IEI < min_iei
    event_types  = c("1",  "1",  "1",  "2",  "2")
  )
  
  result <- inspect_triggers(eeg, mode = "raw", plot = FALSE)
  
  # All 5 pass the mask (none are system triggers)
  expect_equal(result$n_events_cleaned, 5)
  expect_equal(result$n_system_removed, 0)
})

# ----------------------------------------------------------------------------
# Test 1.5: mode = "auto" merges consecutive identical events
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: In "auto" mode, consecutive events of the same type
# (indicating a sustained trigger signal rather than distinct events) are
# collapsed to a single event. The function detects type changes and only
# keeps the first occurrence of each run.
test_that("inspect_triggers mode='auto' merges consecutive identical events", {
  # Three consecutive type-1 events, then one type-2 event = 2 unique events
  eeg <- make_mock_eeg(
    n_timepoints = 2000,
    sr           = 256,
    event_onsets = c(200L, 202L, 204L, 800L),
    event_types  = c("1",  "1",  "1",  "2")
  )
  
  result <- inspect_triggers(eeg, mode = "auto", plot = FALSE)
  
  # After merging: only 1 + 1 = 2 events should remain
  expect_lte(result$n_events_cleaned, 2)
})

# ----------------------------------------------------------------------------
# Test 1.6: mode = "auto" removes brief events below trigger_threshold
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: After merging, "auto" mode removes events whose duration
# (defined as time to the next event) is less than trigger_threshold seconds.
# This filters hardware glitches that produce very short spurious triggers.
test_that("inspect_triggers mode='auto' removes brief events", {
  sr <- 1000   # 1 kHz for easy ms arithmetic
  # Event at 500 ms, then another at 501 ms (1 ms apart = 0.001 s < 0.002 s threshold)
  # Then a legitimate event at 600 ms (99 ms later)
  eeg <- make_mock_eeg(
    n_timepoints = 2000,
    sr           = sr,
    event_onsets = c(500L, 501L, 600L),
    event_types  = c("1",  "2",  "1")
  )
  
  result_auto <- inspect_triggers(
    eeg, mode = "auto", trigger_threshold = 0.002, plot = FALSE
  )
  result_raw  <- inspect_triggers(eeg, mode = "raw", plot = FALSE)
  
  # Raw keeps all 3; auto should remove at least one brief event
  expect_lt(result_auto$n_events_cleaned, result_raw$n_events_cleaned)
})

# ----------------------------------------------------------------------------
# Test 1.7: mode = "auto" enforces minimum inter-event interval (min_iei)
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: After brief-event removal, "auto" mode additionally drops
# events that occur within min_iei seconds of the preceding event. This guards
# against double-triggers or closely spaced noise bursts.
test_that("inspect_triggers mode='auto' enforces min_iei", {
  sr <- 1000
  # First two events are 5 ms apart (0.005 s) — below default min_iei of 0.01 s
  # Third event is 200 ms after the second — above min_iei
  eeg <- make_mock_eeg(
    n_timepoints = 2000,
    sr           = sr,
    event_onsets = c(100L, 105L, 305L),
    event_types  = c("1",  "2",  "1")
  )
  
  result <- inspect_triggers(eeg, mode = "auto", min_iei = 0.01, plot = FALSE)
  
  # The event at 105 ms should be removed (IEI = 0.005 < 0.01)
  expect_lte(result$n_events_cleaned, 2)
})

# ----------------------------------------------------------------------------
# Test 1.8: exclude_types removes specified trigger codes
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: In both "auto" and "manual" modes, the exclude_types
# argument explicitly removes events whose type matches. This allows the user
# to drop known nuisance triggers (e.g., response codes) from the analysis.
test_that("inspect_triggers exclude_types removes specified codes", {
  eeg <- make_mock_eeg(
    n_timepoints = 2000,
    event_onsets = c(200L, 500L, 800L),
    event_types  = c("1",  "99", "1")    # trigger 99 should be excluded
  )
  
  result_with_exclude <- inspect_triggers(
    eeg, mode = "manual", exclude_types = 99, plot = FALSE
  )
  result_without_exclude <- inspect_triggers(
    eeg, mode = "raw", plot = FALSE
  )
  
  # With exclusion: 2 events; without: 3
  expect_equal(result_without_exclude$n_events_cleaned, 3)
  expect_equal(result_with_exclude$n_events_cleaned, 2)
  expect_false(99 %in% result_with_exclude$events_cleaned$type)
})

# ----------------------------------------------------------------------------
# Test 1.9: Return value has the expected structure
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: inspect_triggers() returns an invisible list. This test
# confirms all documented fields are present in the returned object so
# downstream code can rely on them.
test_that("inspect_triggers returns list with all documented fields", {
  eeg <- make_mock_eeg()
  
  result <- inspect_triggers(eeg, mode = "raw", plot = FALSE)
  
  expected_fields <- c("n_events_raw", "n_events_cleaned", "n_system_removed",
                       "event_types", "event_counts",
                       "mean_iei", "median_iei", "event_rate", "events_cleaned")
  expect_true(all(expected_fields %in% names(result)))
})

# ----------------------------------------------------------------------------
# Test 1.10: Return value — events_cleaned is a data frame
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: The events_cleaned component of the returned list must be a
# data frame (not a list or matrix) so it can be used directly in downstream
# analysis and CSV export.
test_that("inspect_triggers events_cleaned is a data frame", {
  eeg    <- make_mock_eeg()
  result <- inspect_triggers(eeg, mode = "raw", plot = FALSE)
  
  expect_true(is.data.frame(result$events_cleaned))
})

# ----------------------------------------------------------------------------
# Test 1.11: CSV export writes a readable file
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: When export_csv is set to a valid file path, inspect_triggers()
# must write the cleaned events data frame as a CSV. The file should exist and
# be readable as a data frame with the expected number of rows.
test_that("inspect_triggers exports cleaned events to CSV when requested", {
  eeg      <- make_mock_eeg()
  tmp_file <- tempfile(fileext = ".csv")
  on.exit(unlink(tmp_file), add = TRUE)
  
  inspect_triggers(eeg, mode = "raw", plot = FALSE, export_csv = tmp_file)
  
  expect_true(file.exists(tmp_file))
  exported <- read.csv(tmp_file, stringsAsFactors = FALSE)
  expect_true(is.data.frame(exported))
  expect_gt(nrow(exported), 0)
})

# ----------------------------------------------------------------------------
# Test 1.12: Timing statistics are computed correctly
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: The returned mean_iei, median_iei, and event_rate values
# must be numeric (not NA) when more than one event is present, and must
# reflect the actual spacing between the cleaned events.
test_that("inspect_triggers computes timing statistics for multiple events", {
  sr  <- 256
  # Two events exactly 1 second apart
  eeg <- make_mock_eeg(
    n_timepoints = 2000,
    sr           = sr,
    event_onsets = c(256L, 512L),    # 1 s apart at sr=256
    event_types  = c("1", "1")
  )
  
  result <- inspect_triggers(eeg, mode = "raw", plot = FALSE)
  
  expect_false(is.na(result$mean_iei))
  expect_false(is.na(result$median_iei))
  expect_false(is.na(result$event_rate))
  expect_true(is.numeric(result$mean_iei))
})

# ----------------------------------------------------------------------------
# Test 1.13: Single event yields NA timing statistics
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: With only one event there is no inter-event interval to
# compute, so mean_iei, median_iei, and event_rate must be NA. This prevents
# division-by-zero or misleading statistics.
test_that("inspect_triggers returns NA timing stats for single event", {
  eeg <- make_mock_eeg(
    n_timepoints = 1000,
    event_onsets = c(300L),
    event_types  = c("1")
  )
  
  result <- inspect_triggers(eeg, mode = "raw", plot = FALSE)
  
  expect_true(is.na(result$mean_iei))
  expect_true(is.na(result$median_iei))
})

# ----------------------------------------------------------------------------
# Test 1.14: Mixed experimental and system triggers — counts are correct
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: A realistic scenario where some events are pure system
# triggers (bits 16-23 only) and some are experimental (bits 0-15). The raw
# count must equal total input events, and n_system_removed must accurately
# reflect how many were masked out.
test_that("inspect_triggers correctly counts system vs experimental triggers", {
  eeg <- make_mock_eeg(
    n_timepoints = 3000,
    event_onsets = c(200L, 400L, 600L, 800L, 1000L),
    event_types  = c("65536", "65536", "65536", "1", "2")
  )
  
  result <- inspect_triggers(eeg, mode = "raw", plot = FALSE)
  
  expect_equal(result$n_events_raw,     5)
  expect_equal(result$n_system_removed, 3)
  expect_equal(result$n_events_cleaned, 2)
})


# ============================================================================
# TEST SUITE 2: epoch_eeg() — Core Epoching Function
# ============================================================================

# ----------------------------------------------------------------------------
# Test 2.1: Input validation — non-eeg class is rejected
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: epoch_eeg() must validate that its first argument is an
# object of class "eeg". Passing any other type must raise a descriptive error
# before any computation occurs.
test_that("epoch_eeg rejects non-eeg input", {
  expect_error(
    epoch_eeg(list(data = matrix(1:10, 2, 5))),
    "Input must be an object of class 'eeg'"
  )
  expect_error(
    epoch_eeg("not_an_eeg"),
    "Input must be an object of class 'eeg'"
  )
})

# ----------------------------------------------------------------------------
# Test 2.2: Input validation — eeg with no events is rejected
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: epoch_eeg() requires events to define the locking points.
# An eeg object with an empty events table must produce an informative error
# telling the user to run inspect_triggers() first.
test_that("epoch_eeg rejects eeg object with no events", {
  eeg_no_events <- make_mock_eeg(event_onsets = integer(0),
                                 event_types  = character(0))
  expect_error(
    epoch_eeg(eeg_no_events, verbose = FALSE),
    "No events found"
  )
})

# ----------------------------------------------------------------------------
# Test 2.3: Input validation — tmin >= tmax is rejected
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: An epoch window where the start time equals or exceeds the
# end time is physically meaningless. epoch_eeg() must detect this and error
# out with a message referencing both the offending tmin and tmax values.
test_that("epoch_eeg rejects tmin >= tmax", {
  eeg <- make_mock_eeg()
  expect_error(epoch_eeg(eeg, tmin = 0.5, tmax = 0.2, verbose = FALSE),
               "tmin")
  expect_error(epoch_eeg(eeg, tmin = 0.3, tmax = 0.3, verbose = FALSE),
               "tmin")
})

# ----------------------------------------------------------------------------
# Test 2.4: Input validation — invalid baseline is rejected
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: The baseline argument must be either NULL or a two-element
# numeric vector with start < end. Malformed inputs (wrong length, reversed
# order, or baseline extending outside the epoch window) must each be caught
# with a dedicated error message.
test_that("epoch_eeg rejects invalid baseline specifications", {
  eeg <- make_mock_eeg()
  
  # baseline[1] >= baseline[2]
  expect_error(
    epoch_eeg(eeg, tmin = -0.2, tmax = 0.5,
              baseline = c(0, -0.1), verbose = FALSE),
    "baseline"
  )
  
  # baseline extends before tmin
  expect_error(
    epoch_eeg(eeg, tmin = -0.1, tmax = 0.5,
              baseline = c(-0.3, 0), verbose = FALSE),
    "Baseline window must be within epoch window"
  )
  
  # baseline extends after tmax
  expect_error(
    epoch_eeg(eeg, tmin = -0.2, tmax = 0.5,
              baseline = c(-0.2, 0.8), verbose = FALSE),
    "Baseline window must be within epoch window"
  )
})

# ----------------------------------------------------------------------------
# Test 2.5: baseline_method = "none" disables baseline correction
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: When baseline_method is "none", the function internally
# sets baseline to NULL, so no baseline correction is performed. The returned
# object should reflect this: baseline_method should be "none" and the baseline
# field should be NULL.
test_that("epoch_eeg disables baseline when baseline_method='none'", {
  eeg    <- make_mock_eeg()
  epochs <- epoch_eeg(eeg,
                      tmin             = -0.1, tmax = 0.4,
                      baseline         = c(-0.1, 0),
                      baseline_method  = "none",
                      verbose          = FALSE)
  
  expect_equal(epochs$baseline_method, "none")
  expect_null(epochs$baseline)
})

# ----------------------------------------------------------------------------
# Test 2.6: System triggers are filtered via 0xFFFF bitmask before epoching
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: epoch_eeg() applies the same BioSemi-aware bitmask as
# inspect_triggers(). Events whose type is purely in bits 16-23 (e.g., 65536)
# must not be used as epoch centres — only experimental events survive the mask.
# If ALL events are system triggers, the function must stop with an informative
# message.
test_that("epoch_eeg strips system triggers and errors when none remain", {
  eeg_system_only <- make_mock_eeg(
    event_onsets = c(200L, 500L),
    event_types  = c("65536", "65536")   # both purely system triggers
  )
  
  expect_error(
    epoch_eeg(eeg_system_only, events = "all", verbose = FALSE),
    "No experimental triggers found"
  )
})

# ----------------------------------------------------------------------------
# Test 2.7: events = "all" epochs around every experimental trigger
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: When events = "all", epoch_eeg() must use every event that
# survives the 0xFFFF bitmask. The resulting n_epochs must equal the number of
# experimental events in the input (assuming no boundary rejections).
test_that("epoch_eeg with events='all' extracts epochs for every valid event", {
  eeg <- make_mock_eeg(
    n_timepoints = 2000,
    sr           = 256,
    event_onsets = c(200L, 500L, 800L),
    event_types  = c("1", "2", "3")
  )
  
  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = -0.1, tmax = 0.4,
                      baseline = NULL, verbose = FALSE)
  
  expect_equal(epochs$n_epochs, 3)
})

# ----------------------------------------------------------------------------
# Test 2.8: Selecting a specific event type
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: When events is a numeric vector of trigger codes, only
# events matching those codes are used as epoch centres. The returned n_epochs
# must equal exactly the number of matching events (again, excluding boundary
# rejections).
test_that("epoch_eeg selects only specified event types", {
  eeg <- make_mock_eeg(
    n_timepoints = 2000,
    sr           = 256,
    event_onsets = c(200L, 500L, 800L),
    event_types  = c("1", "2", "1")
  )
  
  # Only epoch around trigger code 1 (appears at onsets 200 and 800)
  epochs <- epoch_eeg(eeg, events = 1,
                      tmin = -0.1, tmax = 0.4,
                      baseline = NULL, verbose = FALSE)
  
  expect_equal(epochs$n_epochs, 2)
})

# ----------------------------------------------------------------------------
# Test 2.9: No matching events — informative error
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: When the requested event codes don't match any experimental
# triggers in the data, epoch_eeg() must raise an error explaining which codes
# were requested but not found, rather than returning silently empty output.
test_that("epoch_eeg errors when requested event types are absent", {
  eeg <- make_mock_eeg(event_types = c("1", "2", "1"))
  
  expect_error(
    epoch_eeg(eeg, events = 99, verbose = FALSE),
    "No events matched"
  )
})

# ----------------------------------------------------------------------------
# Test 2.10: Output has class "eeg_epochs"
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: The returned object must carry the S3 class "eeg_epochs"
# so that downstream methods (plot_epochs(), average_epochs(), etc.) can
# perform class-based dispatch on it.
test_that("epoch_eeg returns an object of class 'eeg_epochs'", {
  eeg    <- make_mock_eeg(n_timepoints = 2000)
  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = -0.1, tmax = 0.4,
                      baseline = NULL, verbose = FALSE)
  expect_s3_class(epochs, "eeg_epochs")
})

# ----------------------------------------------------------------------------
# Test 2.11: Output has all documented fields
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: The "eeg_epochs" object must contain every field listed in
# the function's @return documentation. Missing fields would break downstream
# code that accesses these components by name.
test_that("epoch_eeg output contains all documented fields", {
  eeg    <- make_mock_eeg(n_timepoints = 2000)
  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = -0.1, tmax = 0.4,
                      baseline = NULL, verbose = FALSE)
  
  expected_fields <- c("data", "channels", "times", "events", "sampling_rate",
                       "tmin", "tmax", "baseline", "baseline_method",
                       "n_epochs", "rejected", "rejection_log", "metadata")
  expect_true(all(expected_fields %in% names(epochs)))
})

# ----------------------------------------------------------------------------
# Test 2.12: Data array has correct dimensions
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: The data component of the returned "eeg_epochs" object must
# be a 3-D array with dimensions [n_channels × n_samples_epoch × n_epochs].
# n_samples_epoch is derived from tmin/tmax and sampling_rate via:
#   smin = round(tmin * sr), smax = round(tmax * sr)
#   n_samples_epoch = smax - smin + 1
test_that("epoch_eeg data array has correct [channels × samples × epochs] dimensions", {
  sr           <- 256
  tmin         <- -0.1
  tmax         <-  0.4
  n_channels   <- 2
  n_epochs_exp <- 3
  
  smin             <- round(tmin * sr)    # -26
  smax             <- round(tmax * sr)    # 102
  n_samples_epoch  <- smax - smin + 1    # 129
  
  eeg <- make_mock_eeg(
    n_channels   = n_channels,
    n_timepoints = 2000,
    sr           = sr,
    event_onsets = c(200L, 500L, 800L),
    event_types  = c("1", "2", "1")
  )
  
  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = tmin, tmax = tmax,
                      baseline = NULL, verbose = FALSE)
  
  expect_equal(dim(epochs$data), c(n_channels, n_samples_epoch, n_epochs_exp))
})

# ----------------------------------------------------------------------------
# Test 2.13: Channel names are preserved in the data array
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: epoch_eeg() sets dimnames on the first dimension of the
# data array from eeg_obj$channels. This allows downstream code to index
# channels by name rather than position.
test_that("epoch_eeg preserves channel names as first-dimension dimnames", {
  eeg    <- make_mock_eeg(n_channels = 3, n_timepoints = 2000,
                          event_onsets = c(300L, 700L), event_types = c("1", "1"))
  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = -0.1, tmax = 0.4,
                      baseline = NULL, verbose = FALSE)
  
  expect_equal(dimnames(epochs$data)[[1]], c("Ch1", "Ch2", "Ch3"))
})

# ----------------------------------------------------------------------------
# Test 2.14: Times vector has correct range and length
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: The times vector must have length n_samples_epoch and hold
# the times of the samples that are cut out. tmin and tmax are rounded to the
# nearest sample, so the first and last time can differ from them.
test_that("epoch_eeg times are those of the samples cut out, with correct length", {
  sr   <- 256
  tmin <- -0.1
  tmax <-  0.4
  
  smin            <- round(tmin * sr)
  smax            <- round(tmax * sr)
  n_samples_epoch <- smax - smin + 1
  
  eeg    <- make_mock_eeg(n_timepoints = 2000)
  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = tmin, tmax = tmax,
                      baseline = NULL, verbose = FALSE)
  
  expect_equal(length(epochs$times), n_samples_epoch)
  # -0.1 s and 0.4 s fall between two samples at 256 Hz (-25.6 and 102.4), so
  # the first and last time are those of samples -26 and 102
  expect_equal(epochs$times[1],               -26 / 256)
  expect_equal(epochs$times[n_samples_epoch], 102 / 256)
})

# ----------------------------------------------------------------------------
# Test 2.15: Epochs extending beyond the data boundaries are rejected
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: When an event is too close to the start or end of the
# recording such that the requested epoch window would fall outside the data
# array, the epoch must be marked as rejected (valid_epochs[i] = FALSE) and
# logged in rejection_log with reason "Extends beyond data boundaries".
# The event must NOT appear in the returned epochs$events data frame.
test_that("epoch_eeg rejects epochs that extend beyond data boundaries", {
  sr   <- 256
  tmin <- -0.2   # needs 51 samples pre-stimulus
  tmax <-  0.4
  
  smin <- round(tmin * sr)   # -51
  
  # Place one event too early for the pre-stimulus window to fit
  # onset=10 → epoch_start = 10 + (-51) = -41 < 1 → must be rejected
  # Place another event safely in the middle
  eeg <- make_mock_eeg(
    n_timepoints = 2000,
    sr           = sr,
    event_onsets = c(10L, 600L),
    event_types  = c("1", "1")
  )
  
  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = tmin, tmax = tmax,
                      baseline = NULL, verbose = FALSE)
  
  # Only the safe epoch should be extracted
  expect_equal(epochs$n_epochs, 1)
  
  # Rejection log must record the boundary violation
  expect_gt(nrow(epochs$rejection_log), 0)
  expect_true(any(grepl("boundaries", epochs$rejection_log$reason,
                        ignore.case = TRUE)))
})

# ----------------------------------------------------------------------------
# Test 2.16: Amplitude rejection removes epochs above the threshold
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: When reject_threshold is set, any epoch whose peak
# absolute amplitude exceeds that value must be flagged as rejected. The
# rejection_log must record the reason and the offending peak value. Only
# clean epochs must appear in epochs$data.
test_that("epoch_eeg rejects epochs with amplitude exceeding threshold", {
  sr   <- 256
  tmin <- -0.1
  tmax <-  0.4
  
  smin <- round(tmin * sr)   # -26
  smax <- round(tmax * sr)   #  102
  
  n_samples <- smax - smin + 1   # 129
  
  # Build data so that the epoch centred at onset=300 contains an artifact
  data_clean    <- matrix(rnorm(2 * 2000, mean = 0, sd = 1), nrow = 2)
  # Inject a large swing into the window of the first event (onset=300)
  # peak-to-peak requires a swing (max - min), not a constant value
  epoch_start   <- 300 + smin   # 300 - 26 = 274
  epoch_end     <- 300 + smax   # 300 + 102 = 402
  data_clean[1, epoch_start] <-  500   # large positive spike
  data_clean[1, epoch_end]   <- -500   # large negative spike → p2p = 1000
  
  eeg <- make_mock_eeg(
    n_channels   = 2,
    n_timepoints = 2000,
    sr           = sr,
    event_onsets = c(300L, 700L),
    event_types  = c("1", "1"),
    data_values  = data_clean
  )
  
  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = tmin, tmax = tmax,
                      baseline = NULL,
                      reject_threshold = 200,
                      verbose = FALSE)
  
  # Epoch 1 (the artifact) must be rejected; epoch 2 must survive
  expect_equal(epochs$n_epochs, 1)
  expect_true(any(grepl("Peak-to-peak", epochs$rejection_log$reason)))
})

# ----------------------------------------------------------------------------
# Test 2.17: All epochs rejected raises an error
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: If every candidate epoch is rejected (either by boundary
# or amplitude criteria), the function must stop with a clear error message
# rather than returning an empty or malformed object.
test_that("epoch_eeg stops when all epochs are rejected", {
  sr   <- 256
  tmin <- -0.2
  tmax <-  0.4
  
  # Both events too close to the data boundaries
  eeg <- make_mock_eeg(
    n_timepoints = 500,
    sr           = sr,
    event_onsets = c(5L, 498L),
    event_types  = c("1", "1")
  )
  
  expect_error(
    epoch_eeg(eeg, events = "all",
              tmin = tmin, tmax = tmax,
              baseline = NULL, verbose = FALSE),
    "All epochs were rejected"
  )
})

# ----------------------------------------------------------------------------
# Test 2.18: Mean baseline correction makes the baseline window mean ~0
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: The fundamental correctness of mean baseline correction.
# For each channel, epoch_eeg() subtracts the channel's mean amplitude in the
# baseline window from the entire epoch. After correction the mean of the
# baseline window for each channel should be numerically zero (within floating-
# point tolerance).
test_that("epoch_eeg mean baseline correction drives baseline mean to zero", {
  sr    <- 256
  tmin  <- -0.2
  tmax  <-  0.5
  n_ch  <- 2
  
  # Use a constant non-zero signal so the baseline effect is predictable
  # Channel 1: all 5.0; Channel 2: all -3.0
  n_tp <- 2000
  data_const        <- matrix(0, nrow = n_ch, ncol = n_tp)
  data_const[1, ]   <- 5.0
  data_const[2, ]   <- -3.0
  
  eeg <- make_mock_eeg(
    n_channels   = n_ch,
    n_timepoints = n_tp,
    sr           = sr,
    event_onsets = c(400L, 900L),
    event_types  = c("1", "1"),
    data_values  = data_const
  )
  
  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = tmin, tmax = tmax,
                      baseline        = c(-0.2, 0),
                      baseline_method = "mean",
                      verbose         = FALSE)
  
  # Identify baseline sample indices in the epochs$times vector
  bl_idx <- which(epochs$times >= -0.2 & epochs$times <= 0)
  
  for (ep in seq_len(epochs$n_epochs)) {
    for (ch in seq_len(n_ch)) {
      bl_mean <- mean(epochs$data[ch, bl_idx, ep])
      expect_lt(abs(bl_mean), 1e-9,
                label = sprintf("baseline mean for ch%d epoch%d", ch, ep))
    }
  }
})

# ----------------------------------------------------------------------------
# Test 2.19: Median baseline correction makes the baseline window median ~0
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: Same logic as Test 2.18 but for "median" baseline_method.
# epoch_eeg() subtracts the channel's median in the baseline window; the
# median of the corrected baseline window must be numerically zero.
test_that("epoch_eeg median baseline correction drives baseline median to zero", {
  sr   <- 256
  tmin <- -0.2
  tmax <-  0.5
  n_ch <- 2
  n_tp <- 2000
  
  data_const        <- matrix(0, nrow = n_ch, ncol = n_tp)
  data_const[1, ]   <- 7.0
  data_const[2, ]   <- -2.5
  
  eeg <- make_mock_eeg(
    n_channels   = n_ch,
    n_timepoints = n_tp,
    sr           = sr,
    event_onsets = c(400L, 900L),
    event_types  = c("1", "1"),
    data_values  = data_const
  )
  
  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = tmin, tmax = tmax,
                      baseline        = c(-0.2, 0),
                      baseline_method = "median",
                      verbose         = FALSE)
  
  bl_idx <- which(epochs$times >= -0.2 & epochs$times <= 0)
  
  for (ep in seq_len(epochs$n_epochs)) {
    for (ch in seq_len(n_ch)) {
      bl_median <- median(epochs$data[ch, bl_idx, ep])
      expect_lt(abs(bl_median), 1e-9,
                label = sprintf("baseline median for ch%d epoch%d", ch, ep))
    }
  }
})

# ----------------------------------------------------------------------------
# Test 2.20: No baseline correction preserves original signal values
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: When baseline = NULL (no baseline correction), the extracted
# epoch data must exactly match the corresponding slice of the original EEG
# data matrix — no values should be modified.
test_that("epoch_eeg with no baseline leaves data values unchanged", {
  sr   <- 256
  tmin <- -0.1
  tmax <-  0.4
  
  smin <- round(tmin * sr)   # -26
  smax <- round(tmax * sr)   # 102
  
  n_tp <- 2000
  set.seed(42)
  raw_data <- matrix(rnorm(2 * n_tp), nrow = 2)
  
  eeg <- make_mock_eeg(
    n_channels   = 2,
    n_timepoints = n_tp,
    sr           = sr,
    event_onsets = c(400L),
    event_types  = c("1"),
    data_values  = raw_data
  )
  
  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = tmin, tmax = tmax,
                      baseline = NULL, verbose = FALSE)
  
  onset       <- 400L
  ep_start    <- onset + smin    # 374
  ep_end      <- onset + smax    # 502
  
  expected_ch1 <- raw_data[1, ep_start:ep_end]
  expect_equal(as.vector(epochs$data[1, , 1]), expected_ch1)
})

# ----------------------------------------------------------------------------
# Test 2.21: events metadata in output matches the selected events
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: The events field of the returned "eeg_epochs" object must
# contain exactly one row per accepted epoch, with epoch_id re-assigned
# consecutively from 1. The onset_time values must correspond to the original
# events that were used.
test_that("epoch_eeg events metadata matches accepted epochs", {
  eeg <- make_mock_eeg(
    n_timepoints = 2000,
    sr           = 256,
    event_onsets = c(200L, 500L, 800L),
    event_types  = c("1", "2", "1")
  )
  
  # Epoch around type 1 only (two events)
  epochs <- epoch_eeg(eeg, events = 1,
                      tmin = -0.1, tmax = 0.4,
                      baseline = NULL, verbose = FALSE)
  
  expect_equal(nrow(epochs$events), 2)
  expect_equal(epochs$events$epoch_id, c(1L, 2L))
})

# ----------------------------------------------------------------------------
# Test 2.22: rejected vector length matches original number of candidate epochs
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: The "rejected" logical vector in the returned object records
# which of the ORIGINAL n_trials epochs were rejected, before subsetting to
# valid ones. Its length must equal the total number of events that matched the
# selection criteria, including rejected ones.
test_that("epoch_eeg rejected vector has correct length", {
  sr   <- 256
  tmin <- -0.2
  tmax <-  0.4
  
  # 3 events: onset=5 will be rejected (boundary), the other two accepted
  eeg <- make_mock_eeg(
    n_timepoints = 2000,
    sr           = sr,
    event_onsets = c(5L, 500L, 900L),
    event_types  = c("1", "1", "1")
  )
  
  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = tmin, tmax = tmax,
                      baseline = NULL, verbose = FALSE)
  
  # rejected must have one entry per original trial (3 total)
  expect_equal(length(epochs$rejected), 3)
  # Exactly one rejection (the boundary violation)
  expect_equal(sum(epochs$rejected), 1)
})

# ----------------------------------------------------------------------------
# Test 2.23: preload = FALSE returns NULL data
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: When preload = FALSE, epoch data is NOT loaded into memory.
# The data field of the returned "eeg_epochs" object must be NULL, while all
# other metadata (times, events, n_epochs, etc.) must still be populated.
test_that("epoch_eeg with preload=FALSE returns NULL data", {
  eeg <- make_mock_eeg(n_timepoints = 2000)
  
  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = -0.1, tmax = 0.4,
                      baseline = NULL,
                      preload  = FALSE,
                      verbose  = FALSE)
  
  expect_null(epochs$data)
  expect_equal(epochs$n_epochs, 3)   # metadata still populated
})

# ----------------------------------------------------------------------------
# Test 2.24: Multiple event types are handled independently
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: When events contain multiple trigger codes and we request
# all of them, the returned epochs$events must correctly record the type for
# each accepted epoch so that downstream condition-based averaging works.
test_that("epoch_eeg preserves event type labels for multiple conditions", {
  eeg <- make_mock_eeg(
    n_timepoints = 2000,
    sr           = 256,
    event_onsets = c(200L, 500L, 800L),
    event_types  = c("1", "2", "1")
  )
  
  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = -0.1, tmax = 0.4,
                      baseline = NULL, verbose = FALSE)
  
  # The type column in epochs$events must reflect original codes after bitmask
  expect_equal(sort(unique(epochs$events$type)), c(1L, 2L))
})

# ----------------------------------------------------------------------------
# Test 2.25: tmin and tmax are correctly stored in output
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: The returned object's tmin and tmax fields must exactly
# match the values passed by the user, preserving them for inspection and
# reproducibility.
test_that("epoch_eeg stores tmin and tmax in output object", {
  eeg    <- make_mock_eeg(n_timepoints = 2000)
  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = -0.15, tmax = 0.55,
                      baseline = NULL, verbose = FALSE)
  
  expect_equal(epochs$tmin, -0.15)
  expect_equal(epochs$tmax,  0.55)
})

# ----------------------------------------------------------------------------
# Test 2.26: sampling_rate is correctly carried through to output
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: The output object must record the same sampling rate as the
# input eeg object so downstream calculations (frequency-domain, plotting) use
# the correct rate.
test_that("epoch_eeg carries sampling_rate through to output", {
  eeg    <- make_mock_eeg(sr = 512, n_timepoints = 4000,
                          event_onsets = c(400L, 1200L), event_types = c("1", "1"))
  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = -0.1, tmax = 0.4,
                      baseline = NULL, verbose = FALSE)
  
  expect_equal(epochs$sampling_rate, 512)
})

# ----------------------------------------------------------------------------
# Test 2.27: rejection_log is a data frame with the expected columns
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: The rejection_log must always be a data frame (even when
# empty) with columns epoch_id, event_type, event_time, and reason. Downstream
# quality-control code relies on this structure.
test_that("epoch_eeg rejection_log is a data frame with correct columns", {
  eeg    <- make_mock_eeg(n_timepoints = 2000)
  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = -0.1, tmax = 0.4,
                      baseline = NULL, verbose = FALSE)
  
  expect_true(is.data.frame(epochs$rejection_log))
  expected_cols <- c("epoch_id", "event_type", "event_time", "channel", "reason")
  expect_true(all(expected_cols %in% names(epochs$rejection_log)))
})


# ============================================================================
# TEST SUITE 2B: New features — rejection, detrending, event handling
# ============================================================================

# ----------------------------------------------------------------------------
# Test 2.28: flat_threshold rejects epochs with flat channels
# ----------------------------------------------------------------------------
test_that("epoch_eeg rejects epochs with flat signal below flat_threshold", {
  sr   <- 256
  tmin <- -0.1
  tmax <-  0.4
  smin <- round(tmin * sr)
  smax <- round(tmax * sr)

  data_clean <- matrix(rnorm(2 * 2000, mean = 0, sd = 10), nrow = 2)
  # Inject a flat signal (near zero) into epoch 1, channel 1
  epoch_start <- 300 + smin
  epoch_end   <- 300 + smax
  data_clean[1, epoch_start:epoch_end] <- 0.001   # essentially flat

  eeg <- make_mock_eeg(
    n_channels   = 2,
    n_timepoints = 2000,
    sr           = sr,
    event_onsets = c(300L, 700L),
    event_types  = c("1", "1"),
    data_values  = data_clean
  )

  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = tmin, tmax = tmax,
                      baseline = NULL,
                      flat_threshold = 1,
                      verbose = FALSE)

  expect_equal(epochs$n_epochs, 1)
  expect_true(any(grepl("Flat signal", epochs$rejection_log$reason)))
})

# ----------------------------------------------------------------------------
# Test 2.29: rejection_log records the channel that caused rejection
# ----------------------------------------------------------------------------
test_that("epoch_eeg rejection_log records the offending channel name", {
  sr   <- 256
  tmin <- -0.1
  tmax <-  0.4
  smin <- round(tmin * sr)
  smax <- round(tmax * sr)

  data_clean <- matrix(rnorm(2 * 2000, mean = 0, sd = 1), nrow = 2)
  epoch_start <- 300 + smin
  epoch_end   <- 300 + smax
  data_clean[1, epoch_start] <-  500   # large positive spike
  data_clean[1, epoch_end]   <- -500   # large negative spike → p2p = 1000

  eeg <- make_mock_eeg(
    n_channels   = 2,
    n_timepoints = 2000,
    sr           = sr,
    event_onsets = c(300L, 700L),
    event_types  = c("1", "1"),
    data_values  = data_clean
  )

  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = tmin, tmax = tmax,
                      baseline = NULL,
                      reject_threshold = 200,
                      verbose = FALSE)

  expect_true("channel" %in% names(epochs$rejection_log))
  expect_equal(epochs$rejection_log$channel[1], "Ch1")
})

# ----------------------------------------------------------------------------
# Test 2.30: boundary rejection logs NA for channel
# ----------------------------------------------------------------------------
test_that("epoch_eeg boundary rejection logs NA in channel column", {
  eeg <- make_mock_eeg(
    n_timepoints = 2000,
    sr           = 256,
    event_onsets = c(5L, 500L),
    event_types  = c("1", "1")
  )

  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = -0.2, tmax = 0.4,
                      baseline = NULL, verbose = FALSE)

  boundary_rows <- epochs$rejection_log[grepl("boundaries", epochs$rejection_log$reason), ]
  expect_true(is.na(boundary_rows$channel[1]))
})

# ----------------------------------------------------------------------------
# Test 2.31: reject_tmin/reject_tmax validation
# ----------------------------------------------------------------------------
test_that("epoch_eeg rejects invalid reject_tmin/reject_tmax", {
  eeg <- make_mock_eeg(n_timepoints = 2000)

  expect_error(
    epoch_eeg(eeg, tmin = -0.2, tmax = 0.5,
              reject_tmin = -0.5, verbose = FALSE),
    "reject_tmin"
  )
  expect_error(
    epoch_eeg(eeg, tmin = -0.2, tmax = 0.5,
              reject_tmax = 1.0, verbose = FALSE),
    "reject_tmax"
  )
  expect_error(
    epoch_eeg(eeg, tmin = -0.2, tmax = 0.5,
              reject_tmin = 0.3, reject_tmax = 0.1, verbose = FALSE),
    "reject_tmin"
  )
})

# ----------------------------------------------------------------------------
# Test 2.32: reject_tmin/reject_tmax restricts the rejection window
# ----------------------------------------------------------------------------
test_that("epoch_eeg reject_tmin/reject_tmax only checks specified window", {
  sr   <- 256
  tmin <- -0.2
  tmax <-  0.5
  smin <- round(tmin * sr)
  smax <- round(tmax * sr)

  data_clean <- matrix(rnorm(2 * 2000, mean = 0, sd = 1), nrow = 2)
  # Inject artifact ONLY in the baseline window of epoch 1
  epoch_start <- 400 + smin
  epoch_end   <- 400 + round(-0.05 * sr)   # only in pre-stimulus
  data_clean[1, epoch_start:epoch_end] <- 1000

  eeg <- make_mock_eeg(
    n_channels   = 2,
    n_timepoints = 2000,
    sr           = sr,
    event_onsets = c(400L, 900L),
    event_types  = c("1", "1"),
    data_values  = data_clean
  )

  # Checking only post-stimulus: artifact in baseline should NOT trigger rejection
  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = tmin, tmax = tmax,
                      baseline = NULL,
                      reject_threshold = 200,
                      reject_tmin = 0, reject_tmax = 0.5,
                      verbose = FALSE)

  expect_equal(epochs$n_epochs, 2)
})

# ----------------------------------------------------------------------------
# Test 2.33: preload = FALSE with thresholds issues a warning
# ----------------------------------------------------------------------------
test_that("epoch_eeg warns when thresholds set but preload = FALSE", {
  eeg <- make_mock_eeg(n_timepoints = 2000)

  expect_warning(
    epoch_eeg(eeg, events = "all",
              tmin = -0.1, tmax = 0.4,
              baseline = NULL,
              reject_threshold = 150,
              preload = FALSE,
              verbose = FALSE),
    "Rejection will be skipped"
  )
})

# ----------------------------------------------------------------------------
# Test 2.34: event_repeated = "error" stops on duplicate events
# ----------------------------------------------------------------------------
test_that("epoch_eeg stops on duplicate events when event_repeated = 'error'", {
  eeg <- make_mock_eeg(
    n_timepoints = 2000,
    event_onsets = c(300L, 300L, 700L),   # onset 300 is duplicated
    event_types  = c("1", "1", "1")
  )

  expect_error(
    epoch_eeg(eeg, events = "all",
              tmin = -0.1, tmax = 0.4,
              baseline = NULL,
              event_repeated = "error",
              verbose = FALSE),
    "duplicate"
  )
})

# ----------------------------------------------------------------------------
# Test 2.35: event_repeated = "warn" warns and drops duplicates
# ----------------------------------------------------------------------------
test_that("epoch_eeg warns and drops duplicates when event_repeated = 'warn'", {
  eeg <- make_mock_eeg(
    n_timepoints = 2000,
    event_onsets = c(300L, 300L, 700L),
    event_types  = c("1", "1", "1")
  )

  expect_warning(
    epochs <- epoch_eeg(eeg, events = "all",
                        tmin = -0.1, tmax = 0.4,
                        baseline = NULL,
                        event_repeated = "warn",
                        verbose = FALSE),
    "duplicate"
  )
  expect_equal(epochs$n_epochs, 2)
})

# ----------------------------------------------------------------------------
# Test 2.36: event_repeated = "drop" silently drops duplicates
# ----------------------------------------------------------------------------
test_that("epoch_eeg silently drops duplicates when event_repeated = 'drop'", {
  eeg <- make_mock_eeg(
    n_timepoints = 2000,
    event_onsets = c(300L, 300L, 700L),
    event_types  = c("1", "1", "1")
  )

  expect_no_warning(
    epochs <- epoch_eeg(eeg, events = "all",
                        tmin = -0.1, tmax = 0.4,
                        baseline = NULL,
                        event_repeated = "drop",
                        verbose = FALSE)
  )
  expect_equal(epochs$n_epochs, 2)
})

# ----------------------------------------------------------------------------
# Test 2.37: on_missing = "error" stops when event code not found
# ----------------------------------------------------------------------------
test_that("epoch_eeg stops when event code missing and on_missing = 'error'", {
  eeg <- make_mock_eeg(event_types = c("1", "2", "1"))

  expect_error(
    epoch_eeg(eeg, events = 99,
              tmin = -0.1, tmax = 0.4,
              baseline = NULL,
              on_missing = "error",
              verbose = FALSE),
    "not found"
  )
})

# ----------------------------------------------------------------------------
# Test 2.38: on_missing = "warn" warns but continues with available events
# ----------------------------------------------------------------------------
test_that("epoch_eeg warns but continues when on_missing = 'warn'", {
  eeg <- make_mock_eeg(
    n_timepoints = 2000,
    event_onsets = c(200L, 500L, 800L),
    event_types  = c("1", "2", "1")
  )

  expect_warning(
    epochs <- epoch_eeg(eeg, events = c(1, 99),
                        tmin = -0.1, tmax = 0.4,
                        baseline = NULL,
                        on_missing = "warn",
                        verbose = FALSE),
    "not found"
  )
  expect_equal(epochs$n_epochs, 2)
})

# ----------------------------------------------------------------------------
# Test 2.39: on_missing = "ignore" continues silently
# ----------------------------------------------------------------------------
test_that("epoch_eeg continues silently when on_missing = 'ignore'", {
  eeg <- make_mock_eeg(
    n_timepoints = 2000,
    event_onsets = c(200L, 500L, 800L),
    event_types  = c("1", "2", "1")
  )

  expect_no_warning(
    epochs <- epoch_eeg(eeg, events = c(1, 99),
                        tmin = -0.1, tmax = 0.4,
                        baseline = NULL,
                        on_missing = "ignore",
                        verbose = FALSE)
  )
  expect_equal(epochs$n_epochs, 2)
})

# ----------------------------------------------------------------------------
# Test 2.40: detrend = NULL leaves signal unchanged
# ----------------------------------------------------------------------------
test_that("epoch_eeg detrend = NULL does not modify signal", {
  sr   <- 256
  tmin <- -0.1
  tmax <-  0.4
  smin <- round(tmin * sr)
  smax <- round(tmax * sr)

  set.seed(42)
  raw_data <- matrix(rnorm(2 * 2000), nrow = 2)

  eeg <- make_mock_eeg(
    n_channels   = 2,
    n_timepoints = 2000,
    sr           = sr,
    event_onsets = c(400L),
    event_types  = c("1"),
    data_values  = raw_data
  )

  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = tmin, tmax = tmax,
                      baseline = NULL,
                      detrend = NULL,
                      verbose = FALSE)

  expected <- raw_data[1, (400 + smin):(400 + smax)]
  expect_equal(as.vector(epochs$data[1, , 1]), expected)
})

# ----------------------------------------------------------------------------
# Test 2.41: detrend = 0 drives epoch mean to zero
# ----------------------------------------------------------------------------
test_that("epoch_eeg detrend = 0 drives each channel epoch mean to zero", {
  sr   <- 256
  tmin <- -0.1
  tmax <-  0.4
  n_tp <- 2000

  data_const      <- matrix(0, nrow = 2, ncol = n_tp)
  data_const[1, ] <- 8.0
  data_const[2, ] <- -4.0

  eeg <- make_mock_eeg(
    n_channels   = 2,
    n_timepoints = n_tp,
    sr           = sr,
    event_onsets = c(400L),
    event_types  = c("1"),
    data_values  = data_const
  )

  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = tmin, tmax = tmax,
                      baseline = NULL,
                      detrend = 0,
                      verbose = FALSE)

  for (ch in 1:2) {
    expect_lt(abs(mean(epochs$data[ch, , 1])), 1e-9)
  }
})

# ----------------------------------------------------------------------------
# Test 2.42: detrend = 1 removes linear trend
# ----------------------------------------------------------------------------
test_that("epoch_eeg detrend = 1 removes linear drift leaving near-zero trend", {
  sr      <- 256
  tmin    <- -0.1
  tmax    <-  0.4
  smin    <- round(tmin * sr)
  smax    <- round(tmax * sr)
  n_samp  <- smax - smin + 1
  n_tp    <- 2000

  # Build a purely linear signal so after detrending residual should be ~0
  raw_data      <- matrix(0, nrow = 2, ncol = n_tp)
  onset         <- 400L
  epoch_cols    <- (onset + smin):(onset + smax)
  raw_data[1, epoch_cols] <- seq(0, 50, length.out = n_samp)   # linear ramp

  eeg <- make_mock_eeg(
    n_channels   = 2,
    n_timepoints = n_tp,
    sr           = sr,
    event_onsets = c(onset),
    event_types  = c("1"),
    data_values  = raw_data
  )

  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = tmin, tmax = tmax,
                      baseline = NULL,
                      detrend = 1,
                      verbose = FALSE)

  # After removing a linear trend from a linear signal, residual should be ~0
  expect_lt(max(abs(epochs$data[1, , 1])), 1e-6)
})

# ----------------------------------------------------------------------------
# Test 2.43: detrend validation rejects invalid values
# ----------------------------------------------------------------------------
test_that("epoch_eeg rejects invalid detrend values", {
  eeg <- make_mock_eeg(n_timepoints = 2000)

  expect_error(
    epoch_eeg(eeg, events = "all",
              tmin = -0.1, tmax = 0.4,
              baseline = NULL,
              detrend = 2,
              verbose = FALSE),
    "detrend"
  )
})


# ============================================================================
# TEST SUITE 3: plot_epochs() — Epoch Visualisation
# ============================================================================

# ============================================================================
# TEST SUITE 2C: reject_by_annotation — Annotation-Based Epoch Rejection
# ============================================================================
#
# sr = 256, event onsets at 300 and 700 samples:
#   epoch 1 time window (tmin=-0.1, tmax=0.4): [1.0719, 1.5719] s
#   epoch 2 time window:                        [2.6344, 3.1344] s
# Annotations are placed to overlap one or both windows as needed.
# ----------------------------------------------------------------------------

# ----------------------------------------------------------------------------
# Test 2.43b: channel_types, bads, reference, preprocessing_history are
#             carried from the eeg object into the eeg_epochs object; and
#             the function does not crash when those fields are absent (as
#             in the bare mock objects used throughout this test file).
# ----------------------------------------------------------------------------
test_that("epoch_eeg carries channel_types, bads, reference, preprocessing_history to output", {
  eeg <- make_mock_eeg(n_timepoints = 2000,
                       event_onsets = c(300L, 700L),
                       event_types  = c("1", "1"))

  # Bare mock has no channel_types or bads but does have reference and
  # preprocessing_history — all must round-trip as-is without crashing
  epochs_bare <- epoch_eeg(eeg, events = "all",
                           tmin = -0.1, tmax = 0.4,
                           baseline = NULL, verbose = FALSE)
  expect_null(epochs_bare$channel_types)
  expect_null(epochs_bare$bads)
  expect_equal(epochs_bare$reference, "original")
  expect_equal(epochs_bare$preprocessing_history, list())

  # Now add them and verify round-trip
  eeg$channel_types        <- c("eeg", "eeg")
  eeg$bads                 <- "Ch2"
  eeg$reference            <- "average"
  eeg$preprocessing_history <- list("bandpass 1-40 Hz")

  epochs_full <- epoch_eeg(eeg, events = "all",
                           tmin = -0.1, tmax = 0.4,
                           baseline = NULL, verbose = FALSE)

  expect_equal(epochs_full$channel_types,        c("eeg", "eeg"))
  expect_equal(epochs_full$bads,                 "Ch2")
  expect_equal(epochs_full$reference,            "average")
  expect_equal(epochs_full$preprocessing_history, list("bandpass 1-40 Hz"))
})

# ----------------------------------------------------------------------------
# Test 2.43c: montage is carried from the eeg object into the eeg_epochs
#             object; NULL when the eeg object has no montage.
# ----------------------------------------------------------------------------
test_that("epoch_eeg carries montage to output and is NULL when absent", {
  eeg <- make_mock_eeg(n_timepoints = 2000,
                       event_onsets = c(300L, 700L),
                       event_types  = c("1", "1"))

  # No montage on bare mock
  epochs_no_montage <- epoch_eeg(eeg, events = "all",
                                  tmin = -0.1, tmax = 0.4,
                                  baseline = NULL, verbose = FALSE)
  expect_null(epochs_no_montage$montage)

  # With a montage it round-trips unchanged
  fake_montage <- list(ch_pos = matrix(rnorm(6), nrow = 2,
                                       dimnames = list(c("Ch1", "Ch2"), NULL)))
  eeg$montage <- fake_montage

  epochs_with_montage <- epoch_eeg(eeg, events = "all",
                                    tmin = -0.1, tmax = 0.4,
                                    baseline = NULL, verbose = FALSE)
  expect_identical(epochs_with_montage$montage, fake_montage)
})

# ----------------------------------------------------------------------------
# Test 2.44: reject_by_annotation = TRUE (default) rejects an epoch that
#            overlaps a bad annotation, regardless of amplitude
# ----------------------------------------------------------------------------
test_that("epoch_eeg rejects epoch overlapping annotation when reject_by_annotation = TRUE", {
  sr   <- 256
  tmin <- -0.1
  tmax <-  0.4

  eeg <- make_mock_eeg(
    n_timepoints = 2000,
    sr           = sr,
    event_onsets = c(300L, 700L),
    event_types  = c("1", "1")
  )

  # Annotation overlapping epoch 1 only: [1.1, 1.3] s
  eeg$annotations <- data.frame(
    onset       = 1.1,
    duration    = 0.2,
    description = "BAD_muscle",
    channel     = NA_character_,
    stringsAsFactors = FALSE
  )

  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = tmin, tmax = tmax,
                      baseline = NULL,
                      reject_by_annotation = TRUE,
                      verbose = FALSE)

  expect_equal(epochs$n_epochs, 1)
  expect_true(any(grepl("Overlaps annotation", epochs$rejection_log$reason)))
})

# ----------------------------------------------------------------------------
# Test 2.45: reject_by_annotation = FALSE disables annotation-based rejection
# ----------------------------------------------------------------------------
test_that("epoch_eeg keeps all epochs when reject_by_annotation = FALSE", {
  sr   <- 256
  tmin <- -0.1
  tmax <-  0.4

  eeg <- make_mock_eeg(
    n_timepoints = 2000,
    sr           = sr,
    event_onsets = c(300L, 700L),
    event_types  = c("1", "1")
  )

  eeg$annotations <- data.frame(
    onset       = 1.1,
    duration    = 0.2,
    description = "BAD_muscle",
    channel     = NA_character_,
    stringsAsFactors = FALSE
  )

  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = tmin, tmax = tmax,
                      baseline = NULL,
                      reject_by_annotation = FALSE,
                      verbose = FALSE)

  expect_equal(epochs$n_epochs, 2)
  expect_equal(nrow(epochs$rejection_log), 0)
})

# ----------------------------------------------------------------------------
# Test 2.46: reject_by_annotation as character vector only rejects epochs
#            whose overlapping annotation matches one of the listed descriptions
# ----------------------------------------------------------------------------
test_that("epoch_eeg character reject_by_annotation filters by description", {
  sr   <- 256
  tmin <- -0.1
  tmax <-  0.4

  eeg <- make_mock_eeg(
    n_timepoints = 2000,
    sr           = sr,
    event_onsets = c(300L, 700L),
    event_types  = c("1", "1")
  )

  # BAD_muscle overlaps epoch 1 ([1.07, 1.57] s)
  # BAD_flat   overlaps epoch 2 ([2.63, 3.13] s)
  eeg$annotations <- data.frame(
    onset       = c(1.1, 2.7),
    duration    = c(0.2, 0.2),
    description = c("BAD_muscle", "BAD_flat"),
    channel     = NA_character_,
    stringsAsFactors = FALSE
  )

  # Only reject on BAD_muscle: epoch 1 out, epoch 2 survives
  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = tmin, tmax = tmax,
                      baseline = NULL,
                      reject_by_annotation = "BAD_muscle",
                      verbose = FALSE)

  expect_equal(epochs$n_epochs, 1)
  expect_true(all(grepl("BAD_muscle", epochs$rejection_log$reason)))
})

# ----------------------------------------------------------------------------
# Test 2.47: reject_by_annotation = TRUE with no annotations does not crash
# ----------------------------------------------------------------------------
test_that("epoch_eeg with reject_by_annotation = TRUE and no annotations runs cleanly", {
  eeg <- make_mock_eeg(n_timepoints = 2000,
                       event_onsets = c(300L, 700L),
                       event_types  = c("1", "1"))
  # eeg$annotations is NULL — the default for make_mock_eeg

  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = -0.1, tmax = 0.4,
                      baseline = NULL,
                      reject_by_annotation = TRUE,
                      verbose = FALSE)

  expect_equal(epochs$n_epochs, 2)
})

# ----------------------------------------------------------------------------
# Test 2.48: rejection log records the annotation description in the reason
#            and the channel name when the annotation is channel-specific
# ----------------------------------------------------------------------------
test_that("epoch_eeg annotation rejection log records description and channel", {
  sr   <- 256
  tmin <- -0.1
  tmax <-  0.4

  eeg <- make_mock_eeg(
    n_timepoints = 2000,
    sr           = sr,
    event_onsets = c(300L, 700L),
    event_types  = c("1", "1")
  )

  # Channel-specific annotation (like BAD_NAN)
  eeg$annotations <- data.frame(
    onset       = 1.1,
    duration    = 0.2,
    description = "BAD_NAN",
    channel     = "Ch1",
    stringsAsFactors = FALSE
  )

  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = tmin, tmax = tmax,
                      baseline = NULL,
                      reject_by_annotation = TRUE,
                      verbose = FALSE)

  expect_equal(epochs$n_epochs, 1)
  log_row <- epochs$rejection_log[grepl("Overlaps annotation", epochs$rejection_log$reason), ]
  expect_true(grepl("BAD_NAN", log_row$reason[1]))
  expect_equal(log_row$channel[1], "Ch1")
})

# ----------------------------------------------------------------------------
# Test 2.49: empty annotations data frame does not trigger rejection
# ----------------------------------------------------------------------------
test_that("epoch_eeg with empty annotations data frame keeps all epochs", {
  eeg <- make_mock_eeg(n_timepoints = 2000,
                       event_onsets = c(300L, 700L),
                       event_types  = c("1", "1"))

  eeg$annotations <- data.frame(
    onset = numeric(0), duration = numeric(0),
    description = character(0), channel = character(0),
    stringsAsFactors = FALSE
  )

  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = -0.1, tmax = 0.4,
                      baseline = NULL,
                      reject_by_annotation = TRUE,
                      verbose = FALSE)

  expect_equal(epochs$n_epochs, 2)
})

# ----------------------------------------------------------------------------
# Tests 2.49b - 2.49i: which annotations reject an epoch
#
# reject_by_annotation = TRUE rejects only on a note whose description starts
# with "bad" (any letter case) - the rule fit_ica() uses too. Any other note
# (e.g. "Block1") is just a label. A character vector keeps matching the whole
# description exactly.
#
# Helper: four events (sr = 256) at samples 300, 700, 1100 and 1500, epochs
# cut with tmin = -0.1 and tmax = 0.4, so the four epoch windows are
#   epoch 1 [1.07, 1.57] s    epoch 2 [2.63, 3.13] s
#   epoch 3 [4.20, 4.70] s    epoch 4 [5.76, 6.26] s
# Every note is 0.2 s long; one that starts at 1.1 s lies inside epoch 1,
# at 2.7 s inside epoch 2, at 4.3 s inside epoch 3 and at 5.85 s inside
# epoch 4. So the expected number of kept epochs can be counted by hand.
# ----------------------------------------------------------------------------
.epoch_with_notes <- function(descriptions, onsets,
                              reject_by_annotation = TRUE,
                              channel = NA_character_) {
  eeg <- make_mock_eeg(n_timepoints = 2000, sr = 256,
                       event_onsets = c(300L, 700L, 1100L, 1500L),
                       event_types  = rep("1", 4))
  eeg$annotations <- data.frame(
    onset       = onsets,
    duration    = 0.2,
    description = descriptions,
    channel     = channel,
    stringsAsFactors = FALSE
  )
  epoch_eeg(eeg, events = "all",
            tmin = -0.1, tmax = 0.4,
            baseline = NULL,
            reject_by_annotation = reject_by_annotation,
            verbose = FALSE)
}

# Test 2.49b: a note that does not start with "bad" never rejects an epoch
test_that("reject_by_annotation = TRUE ignores a note that does not start with 'bad'", {
  epochs <- .epoch_with_notes("Block1", 1.1)

  expect_equal(epochs$n_epochs, 4)
  expect_equal(nrow(epochs$rejection_log), 0)
})

# Test 2.49c: a "BAD_" note and a "Block1" note in one recording - only the
#             "BAD_" one costs an epoch (the case from the diagnostic report)
test_that("reject_by_annotation = TRUE rejects only on the BAD_ note when both kinds are present", {
  epochs <- .epoch_with_notes(c("BAD_test", "Block1"), c(1.1, 2.7))

  expect_equal(epochs$n_epochs, 3)
  expect_equal(epochs$rejection_log$epoch_id, 1)
  expect_equal(epochs$rejection_log$reason, "Overlaps annotation: BAD_test")
})

# Test 2.49d: "bad" counts in any letter case and only as the start of the
#             description (so "badminton" also counts; "Block1" still does not)
test_that("reject_by_annotation = TRUE matches the 'bad' prefix in any letter case", {
  epochs <- .epoch_with_notes(c("bad_x", "Bad Segment", "badminton", "Block1"),
                              c(1.1, 2.7, 4.3, 5.85))

  expect_equal(epochs$n_epochs, 1)
  expect_equal(sort(epochs$rejection_log$epoch_id), c(1, 2, 3))
  expect_equal(sort(epochs$rejection_log$reason),
               sort(c("Overlaps annotation: bad_x",
                      "Overlaps annotation: Bad Segment",
                      "Overlaps annotation: badminton")))
})

# Test 2.49e: "bad" in the middle of a description is not enough, and a start
#             that is only close to it ("Baseline" starts with "ba") is not either
test_that("reject_by_annotation = TRUE needs 'bad' at the start of the description", {
  epochs <- .epoch_with_notes(c("xBAD_test", "Not_bad", "Baseline"),
                              c(1.1, 2.7, 4.3))

  expect_equal(epochs$n_epochs, 4)
  expect_equal(nrow(epochs$rejection_log), 0)
})

# Test 2.49f: a character vector still matches the whole description exactly
#             (capital and small letters matter) and can name a note that does
#             not start with "bad"
test_that("a character reject_by_annotation matches whole descriptions exactly", {
  notes  <- c("Block1", "BAD_test", "block2")
  onsets <- c(1.1, 2.7, 4.3)

  # naming a note that does not start with "bad" rejects it ...
  one <- .epoch_with_notes(notes, onsets, reject_by_annotation = "Block1")
  expect_equal(one$n_epochs, 3)
  expect_equal(one$rejection_log$epoch_id, 1)

  # ... and the BAD_ note is then NOT rejected, because it was not named
  two <- .epoch_with_notes(notes, onsets,
                           reject_by_annotation = c("Block1", "BAD_test"))
  expect_equal(two$n_epochs, 2)
  expect_equal(sort(two$rejection_log$epoch_id), c(1, 2))

  # a part of a name is not enough, and neither is another letter case
  expect_equal(.epoch_with_notes(notes, onsets, reject_by_annotation = "BAD")$n_epochs, 4)
  expect_equal(.epoch_with_notes(notes, onsets, reject_by_annotation = "block1")$n_epochs, 4)

  # a lower-case note that does not start with "bad" is matched when named
  three <- .epoch_with_notes(notes, onsets, reject_by_annotation = "block2")
  expect_equal(three$n_epochs, 3)
  expect_equal(three$rejection_log$epoch_id, 3)
})

# Test 2.49g: a note without a description (NA) neither crashes nor rejects
test_that("reject_by_annotation = TRUE does not reject on a note with an NA description", {
  epochs <- .epoch_with_notes(c(NA_character_, "BAD_x"), c(1.1, 2.7))

  expect_equal(epochs$n_epochs, 3)
  expect_equal(epochs$rejection_log$epoch_id, 2)
})

# Test 2.49h: when a label and a BAD_ note both touch one epoch, the log names
#             the BAD_ note and its channel (not the label that comes first)
test_that("rejection log names the BAD_ note when a label overlaps the same epoch", {
  epochs <- .epoch_with_notes(c("Block1", "BAD_test"), c(1.1, 1.2),
                              channel = c(NA_character_, "Ch1"))

  expect_equal(epochs$n_epochs, 3)
  expect_equal(nrow(epochs$rejection_log), 1)
  expect_equal(epochs$rejection_log$reason, "Overlaps annotation: BAD_test")
  expect_equal(epochs$rejection_log$channel, "Ch1")
})

# Test 2.49i: every description this package writes itself still rejects
#             (annotate_amplitude/muscle/nan/break and the join of recordings)
test_that("reject_by_annotation = TRUE still rejects on every BAD_ description the package writes", {
  for (nm in c("BAD_flat", "BAD_peak", "BAD_muscle", "BAD_NAN",
               "BAD_break", "BAD_boundary")) {
    epochs <- .epoch_with_notes(nm, 1.1)
    expect_equal(epochs$n_epochs, 3, info = nm)
  }
})


# ============================================================================
# TEST SUITE 2D: Type-aware rejection — reject_threshold/flat_threshold skip
#                non-"eeg" channels and eeg_obj$bads
# ============================================================================
#
# reject_threshold/flat_threshold are restricted to channels classified "eeg"
# in eeg_obj$channel_types, minus anything listed in eeg_obj$bads (see
# R/epoch2.R, "CHANNELS ELIGIBLE FOR REJECT/FLAT THRESHOLD CHECKS"): an
# EOG/ECG/EMG/status channel is expected to swing on its own normal signal
# (e.g. a blink), and a bad channel was already told not to be trusted, so
# neither should be able to throw a trial away by itself. make_mock_eeg()
# builds objects with no channel_types/bads at all, so Tests 2.28/2.29 above
# already cover the fallback (every channel checked, unchanged from before
# this restriction existed); the tests below add channel_types/bads on top
# of that same helper to exercise the restriction itself.
# ----------------------------------------------------------------------------

# ----------------------------------------------------------------------------
# Test 2.50: a big swing confined to a non-"eeg" (EOG) channel does not
#            reject the trial
# ----------------------------------------------------------------------------
test_that("reject_threshold ignores a big swing in a non-eeg (EOG) channel", {
  sr   <- 256
  tmin <- -0.1
  tmax <-  0.4
  smin <- round(tmin * sr)
  smax <- round(tmax * sr)

  data_clean <- matrix(rnorm(3 * 2000, mean = 0, sd = 1), nrow = 3)
  epoch_start <- 300 + smin
  epoch_end   <- 300 + smax
  data_clean[3, epoch_start] <-  500   # Ch3 = EOG, blink-sized spike
  data_clean[3, epoch_end]   <- -500   # p2p = 1000, far above threshold

  eeg <- make_mock_eeg(
    n_channels   = 3,
    n_timepoints = 2000,
    sr           = sr,
    event_onsets = c(300L, 700L),
    event_types  = c("1", "1"),
    data_values  = data_clean
  )
  eeg$channel_types <- c("eeg", "eeg", "external")

  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = tmin, tmax = tmax,
                      baseline = NULL,
                      reject_threshold = 200,
                      verbose = FALSE)

  expect_equal(epochs$n_epochs, 2)
  expect_equal(nrow(epochs$rejection_log), 0)
})

# ----------------------------------------------------------------------------
# Test 2.51: the same size spike on an "eeg"-type channel still rejects
#            (the restriction narrows which channels vote, it does not
#            weaken detection on real EEG channels)
# ----------------------------------------------------------------------------
test_that("reject_threshold still rejects on a real eeg-type channel", {
  sr   <- 256
  tmin <- -0.1
  tmax <-  0.4
  smin <- round(tmin * sr)
  smax <- round(tmax * sr)

  data_clean <- matrix(rnorm(3 * 2000, mean = 0, sd = 1), nrow = 3)
  epoch_start <- 300 + smin
  epoch_end   <- 300 + smax
  data_clean[1, epoch_start] <-  500   # Ch1 = eeg
  data_clean[1, epoch_end]   <- -500

  eeg <- make_mock_eeg(
    n_channels   = 3,
    n_timepoints = 2000,
    sr           = sr,
    event_onsets = c(300L, 700L),
    event_types  = c("1", "1"),
    data_values  = data_clean
  )
  eeg$channel_types <- c("eeg", "eeg", "external")

  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = tmin, tmax = tmax,
                      baseline = NULL,
                      reject_threshold = 200,
                      verbose = FALSE)

  expect_equal(epochs$n_epochs, 1)
  expect_equal(epochs$rejection_log$channel[1], "Ch1")
})

# ----------------------------------------------------------------------------
# Test 2.52: a big swing in a channel marked bad does not reject the trial,
#            even though it is typed "eeg"
# ----------------------------------------------------------------------------
test_that("reject_threshold ignores a big swing in a channel marked bad", {
  sr   <- 256
  tmin <- -0.1
  tmax <-  0.4
  smin <- round(tmin * sr)
  smax <- round(tmax * sr)

  data_clean <- matrix(rnorm(2 * 2000, mean = 0, sd = 1), nrow = 2)
  epoch_start <- 300 + smin
  epoch_end   <- 300 + smax
  data_clean[2, epoch_start] <-  500   # Ch2 marked bad
  data_clean[2, epoch_end]   <- -500

  eeg <- make_mock_eeg(
    n_channels   = 2,
    n_timepoints = 2000,
    sr           = sr,
    event_onsets = c(300L, 700L),
    event_types  = c("1", "1"),
    data_values  = data_clean
  )
  eeg$channel_types <- c("eeg", "eeg")
  eeg$bads          <- "Ch2"

  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = tmin, tmax = tmax,
                      baseline = NULL,
                      reject_threshold = 200,
                      verbose = FALSE)

  expect_equal(epochs$n_epochs, 2)
  expect_equal(nrow(epochs$rejection_log), 0)
})

# ----------------------------------------------------------------------------
# Test 2.53: flat_threshold follows the same restriction as reject_threshold
# ----------------------------------------------------------------------------
test_that("flat_threshold ignores a flat non-eeg (EOG) channel", {
  sr   <- 256
  tmin <- -0.1
  tmax <-  0.4
  smin <- round(tmin * sr)
  smax <- round(tmax * sr)

  data_clean <- matrix(rnorm(3 * 2000, mean = 0, sd = 10), nrow = 3)
  epoch_start <- 300 + smin
  epoch_end   <- 300 + smax
  data_clean[3, epoch_start:epoch_end] <- 0.001   # Ch3 = EOG, essentially flat

  eeg <- make_mock_eeg(
    n_channels   = 3,
    n_timepoints = 2000,
    sr           = sr,
    event_onsets = c(300L, 700L),
    event_types  = c("1", "1"),
    data_values  = data_clean
  )
  eeg$channel_types <- c("eeg", "eeg", "external")

  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = tmin, tmax = tmax,
                      baseline = NULL,
                      flat_threshold = 1,
                      verbose = FALSE)

  expect_equal(epochs$n_epochs, 2)
})

# ----------------------------------------------------------------------------
# Test 2.54: without channel_types, every channel is still checked - the
#            restriction never changes behaviour for objects that predate it
# ----------------------------------------------------------------------------
test_that("reject_threshold checks every channel when channel_types is absent", {
  sr   <- 256
  tmin <- -0.1
  tmax <-  0.4
  smin <- round(tmin * sr)
  smax <- round(tmax * sr)

  data_clean <- matrix(rnorm(2 * 2000, mean = 0, sd = 1), nrow = 2)
  epoch_start <- 300 + smin
  epoch_end   <- 300 + smax
  data_clean[2, epoch_start] <-  500
  data_clean[2, epoch_end]   <- -500

  eeg <- make_mock_eeg(
    n_channels   = 2,
    n_timepoints = 2000,
    sr           = sr,
    event_onsets = c(300L, 700L),
    event_types  = c("1", "1"),
    data_values  = data_clean
  )
  # eeg$channel_types left NULL, as make_mock_eeg() always builds it

  epochs <- epoch_eeg(eeg, events = "all",
                      tmin = tmin, tmax = tmax,
                      baseline = NULL,
                      reject_threshold = 200,
                      verbose = FALSE)

  expect_equal(epochs$n_epochs, 1)
})

# ----------------------------------------------------------------------------
# Test 2.55: falls back to every channel (with a warning) when channel_types
#            has no "eeg" channel at all
# ----------------------------------------------------------------------------
test_that("falls back to every channel, with a warning, when none is typed eeg", {
  sr   <- 256
  tmin <- -0.1
  tmax <-  0.4
  smin <- round(tmin * sr)
  smax <- round(tmax * sr)

  data_clean <- matrix(rnorm(2 * 2000, mean = 0, sd = 1), nrow = 2)
  epoch_start <- 300 + smin
  epoch_end   <- 300 + smax
  data_clean[1, epoch_start] <-  500
  data_clean[1, epoch_end]   <- -500

  eeg <- make_mock_eeg(
    n_channels   = 2,
    n_timepoints = 2000,
    sr           = sr,
    event_onsets = c(300L, 700L),
    event_types  = c("1", "1"),
    data_values  = data_clean
  )
  eeg$channel_types <- c("external", "external")   # no "eeg" channel at all

  expect_warning(
    epochs <- epoch_eeg(eeg, events = "all",
                        tmin = tmin, tmax = tmax,
                        baseline = NULL,
                        reject_threshold = 200,
                        verbose = FALSE),
    "no channel is eligible"
  )
  expect_equal(epochs$n_epochs, 1)
})

# ----------------------------------------------------------------------------
# Test 2.56: falls back to every channel, with a warning, when every
#            "eeg"-type channel is marked bad
# ----------------------------------------------------------------------------
test_that("falls back to every channel, with a warning, when every eeg channel is bad", {
  sr   <- 256
  tmin <- -0.1
  tmax <-  0.4
  smin <- round(tmin * sr)
  smax <- round(tmax * sr)

  data_clean <- matrix(rnorm(2 * 2000, mean = 0, sd = 1), nrow = 2)
  epoch_start <- 300 + smin
  epoch_end   <- 300 + smax
  data_clean[1, epoch_start] <-  500
  data_clean[1, epoch_end]   <- -500

  eeg <- make_mock_eeg(
    n_channels   = 2,
    n_timepoints = 2000,
    sr           = sr,
    event_onsets = c(300L, 700L),
    event_types  = c("1", "1"),
    data_values  = data_clean
  )
  eeg$channel_types <- c("eeg", "eeg")
  eeg$bads          <- c("Ch1", "Ch2")

  expect_warning(
    epochs <- epoch_eeg(eeg, events = "all",
                        tmin = tmin, tmax = tmax,
                        baseline = NULL,
                        reject_threshold = 200,
                        verbose = FALSE),
    "no channel is eligible"
  )
  expect_equal(epochs$n_epochs, 1)
})


# ----------------------------------------------------------------------------
# Tests 2.57 - 2.63: detrend and baseline touch only the right rows
# ----------------------------------------------------------------------------
# Detrending subtracts a fitted line and baseline correction subtracts an
# average. That only means something for a measured signal, so by channel
# type (see R/epoch2.R, "ROWS THAT GET DETREND / BASELINE CORRECTION"):
#   detrend  : "eeg" rows only;
#   baseline : "eeg", "eog", "ecg", "emg", "bio" rows; NOT "resp", "gsr",
#              "temp", "misc", "status" (the trigger row holds codes).
# The data below are straight lines, so every expected number can be worked
# out by hand: row k holds 100 * k + k * i at sample i (slope k per sample),
# except the trigger row, which is 0 with code 1 at sample 300 and code 2 at
# sample 700. At 100 Hz, tmin = -0.2 and tmax = 0.4 give 61 samples per epoch;
# sample j = 21 is time 0, and the baseline window c(-0.2, 0) is j = 1..21.
# ----------------------------------------------------------------------------

make_mixed_type_eeg <- function(with_types = TRUE) {
  chan_names <- c("Fz", "Cz", "VEOG", "ECG", "EMG", "BIO1",
                  "RESP", "GSR", "TEMP", "MISC", "Status")
  chan_types <- c("eeg", "eeg", "eog", "ecg", "emg", "bio",
                  "resp", "gsr", "temp", "misc", "status")
  n_time <- 1000
  data   <- t(sapply(seq_along(chan_names),
                     function(k) 100 * k + k * seq_len(n_time)))
  data[11, ]    <- 0
  data[11, 300] <- 1
  data[11, 700] <- 2

  eeg <- make_mock_eeg(n_channels   = 11,
                       n_timepoints = n_time,
                       sr           = 100,
                       event_onsets = c(300L, 700L),
                       event_types  = c("1", "2"),
                       data_values  = data)
  eeg$channels <- chan_names
  if (with_types) eeg$channel_types <- chan_types
  eeg
}

epoch_mixed <- function(eeg, ...) {
  epoch_eeg(eeg, events = "all", tmin = -0.2, tmax = 0.4, verbose = FALSE, ...)
}

# ----------------------------------------------------------------------------
# Test 2.57: detrend = 1 flattens the "eeg" rows and leaves every other row,
#            the trigger row and the eye row included, exactly as recorded
# ----------------------------------------------------------------------------
test_that("detrend = 1 changes only the eeg rows", {
  eeg  <- make_mixed_type_eeg()
  raw  <- epoch_mixed(eeg, baseline = NULL, detrend = NULL)
  det  <- epoch_mixed(eeg, baseline = NULL, detrend = 1)

  # straight lines -> exactly flat after removing the line
  expect_true(max(abs(det$data[1:2, , ])) < 1e-8)

  # rows 3..11 (eog ... status) are bit-for-bit what was recorded
  expect_identical(det$data[3:11, , ], raw$data[3:11, , ])

  # the trigger codes survive: code 1 at time 0 of epoch 1, code 2 of epoch 2
  expect_identical(unname(det$data[11, 21, 1]), 1)
  expect_identical(unname(det$data[11, 21, 2]), 2)
})

# ----------------------------------------------------------------------------
# Test 2.58: detrend = 0 (mean removal) follows the same rule
# ----------------------------------------------------------------------------
test_that("detrend = 0 changes only the eeg rows", {
  eeg  <- make_mixed_type_eeg()
  raw  <- epoch_mixed(eeg, baseline = NULL, detrend = NULL)
  det  <- epoch_mixed(eeg, baseline = NULL, detrend = 0)

  # row k is a line with slope k: after removing the mean it is k * (j - 31)
  expect_equal(unname(det$data[1, , 1]), 1 * (seq_len(61) - 31), tolerance = 1e-10)
  expect_equal(unname(det$data[2, , 2]), 2 * (seq_len(61) - 31), tolerance = 1e-10)
  expect_identical(det$data[3:11, , ], raw$data[3:11, , ])
})

# ----------------------------------------------------------------------------
# Test 2.59: baseline correction reaches eeg/eog/ecg/emg/bio rows and skips
#            resp/gsr/temp/misc/status rows (mean and median)
# ----------------------------------------------------------------------------
test_that("baseline correction skips resp, gsr, temp, misc and status rows", {
  eeg <- make_mixed_type_eeg()
  raw <- epoch_mixed(eeg, baseline = NULL)

  for (method in c("mean", "median")) {
    corr <- epoch_mixed(eeg, baseline = c(-0.2, 0), baseline_method = method)

    # rows 1..6: value at sample j is k * (j - 11) once the baseline average
    # is gone (the mean and the median of a straight line over j = 1..21 are
    # both its value at j = 11, the middle sample)
    for (k in 1:6) {
      for (ep in 1:2) {
        expect_equal(unname(corr$data[k, , ep]), k * (seq_len(61) - 11),
                     tolerance = 1e-9,
                     label = sprintf("row %d, epoch %d, %s", k, ep, method))
      }
    }

    # rows 7..11 (resp, gsr, temp, misc, status) are what was recorded
    expect_identical(corr$data[7:11, , ], raw$data[7:11, , ],
                     label = paste("untouched rows,", method))
  }
})

# ----------------------------------------------------------------------------
# Test 2.60: a channel listed in eeg_obj$bads is still detrended and
#            baseline corrected (it stays in the data)
# ----------------------------------------------------------------------------
test_that("a bad eeg channel is still detrended and baseline corrected", {
  eeg      <- make_mixed_type_eeg()
  eeg$bads <- "Fz"

  det <- epoch_mixed(eeg, baseline = NULL, detrend = 1)
  expect_true(max(abs(det$data[1, , ])) < 1e-8)

  corr <- epoch_mixed(eeg, baseline = c(-0.2, 0))
  expect_equal(unname(corr$data[1, , 1]), 1 * (seq_len(61) - 11), tolerance = 1e-9)
})

# ----------------------------------------------------------------------------
# Test 2.61: without channel_types every row is cleaned, as before (a
#            hand-built object cannot say which row is the trigger row)
# ----------------------------------------------------------------------------
test_that("without channel_types detrend and baseline reach every row", {
  eeg <- make_mixed_type_eeg(with_types = FALSE)
  expect_null(eeg$channel_types)

  det <- epoch_mixed(eeg, baseline = NULL, detrend = 1)
  expect_true(max(abs(det$data[1:10, , ])) < 1e-8)     # every line flattened
  expect_false(isTRUE(all.equal(unname(det$data[11, , 1]),
                                c(rep(0, 20), 1, rep(0, 40)))))

  corr <- epoch_mixed(eeg, baseline = c(-0.2, 0))
  # trigger row: the average of the baseline window is 1/21 (one code in 21 samples)
  expect_equal(unname(corr$data[11, 1, 1]), -1 / 21, tolerance = 1e-10)
  expect_equal(unname(corr$data[11, 21, 1]), 1 - 1 / 21, tolerance = 1e-10)
})

# ----------------------------------------------------------------------------
# Test 2.62: the "eeg" rows come out bit-for-bit the same with and without
#            channel_types, so the brain data never depend on this rule
# ----------------------------------------------------------------------------
test_that("eeg rows are identical with and without channel_types", {
  with_types    <- make_mixed_type_eeg(with_types = TRUE)
  without_types <- make_mixed_type_eeg(with_types = FALSE)

  a <- epoch_mixed(with_types,    baseline = c(-0.2, 0), detrend = 1)
  b <- epoch_mixed(without_types, baseline = c(-0.2, 0), detrend = 1)
  expect_identical(a$data[1:2, , ], b$data[1:2, , ])
})

# ----------------------------------------------------------------------------
# Test 2.63: a type that is not in either list (here "external") is left
#            alone by both detrend and baseline
# ----------------------------------------------------------------------------
test_that("an unlisted channel type is left as recorded", {
  eeg <- make_mixed_type_eeg()
  eeg$channel_types[3] <- "external"                  # row 3 was "eog"
  raw  <- epoch_mixed(eeg, baseline = NULL)
  both <- epoch_mixed(eeg, baseline = c(-0.2, 0), detrend = 1)

  expect_identical(both$data[3, , ], raw$data[3, , ])
})

# ----------------------------------------------------------------------------
# Test 2.64: a channel_types vector that does not have one entry per row is
#            not trusted: every row is cleaned, as without channel_types
# ----------------------------------------------------------------------------
test_that("channel_types of the wrong length is ignored", {
  eeg <- make_mixed_type_eeg()
  eeg$channel_types <- c("eeg", "eeg", "status")      # 3 entries for 11 rows

  det <- epoch_mixed(eeg, baseline = NULL, detrend = 1)
  expect_true(max(abs(det$data[1:10, , ])) < 1e-8)    # rows 3..10 flattened too
})


# ============================================================================
# TEST SUITE 3: plot_epochs() — Epoch Visualisation
# ============================================================================

# ----------------------------------------------------------------------------
# Test 3.1: Input validation — non-eeg_epochs is rejected
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: plot_epochs() requires an object of class "eeg_epochs".
# Any other class must trigger an informative error, preventing cryptic
# downstream failures.
test_that("plot_epochs rejects non-eeg_epochs input", {
  expect_error(
    plot_epochs(list(data = array(1:10, c(2, 5, 1)))),
    class = "error"
  )
  expect_error(
    plot_epochs("not_epochs"),
    class = "error"
  )
})

# ----------------------------------------------------------------------------
# Test 3.2: plot_type = "butterfly" produces a plot without error
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: The butterfly plot (default) overlays all channel traces for
# all (or up to max_trials) epochs. This test confirms the complete plotting
# pipeline executes without throwing an error for well-formed input.
test_that("plot_epochs butterfly plot runs without error", {
  epochs <- make_mock_epochs(n_channels = 3, n_epochs = 5)
  
  expect_no_error(
    plot_epochs(epochs, plot_type = "butterfly", add_legend = FALSE)
  )
})

# ----------------------------------------------------------------------------
# Test 3.3: plot_type = "image" produces a plot without error
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: The image plot averages across channels and displays a
# colour-coded time × trial matrix. This test confirms the averaging and
# image() call complete successfully.
test_that("plot_epochs image plot runs without error", {
  epochs <- make_mock_epochs(n_channels = 2, n_epochs = 4)
  
  expect_no_error(
    plot_epochs(epochs, plot_type = "image")
  )
})

# ----------------------------------------------------------------------------
# Test 3.4: plot_type = "evoked" produces a plot without error
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: The evoked plot averages across trials and draws the mean
# waveform with a 95% confidence interval shading. This test exercises the
# apply(…, mean) and polygon() calls.
test_that("plot_epochs evoked plot runs without error", {
  epochs <- make_mock_epochs(n_channels = 2, n_epochs = 10)
  
  expect_no_error(
    plot_epochs(epochs, plot_type = "evoked", add_legend = FALSE)
  )
})

# ----------------------------------------------------------------------------
# Test 3.5: plot_type = "trials" produces a plot without error
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: The trial-by-trial plot creates a grid of mini-panels,
# one per trial. This test confirms the grid layout (par(mfrow = ...)) and
# per-trial line drawing work correctly.
test_that("plot_epochs trials plot runs without error", {
  epochs <- make_mock_epochs(n_channels = 2, n_epochs = 6)
  
  expect_no_error(
    plot_epochs(epochs, plot_type = "trials", n_trials = 4)
  )
})

# ----------------------------------------------------------------------------
# Test 3.6: Subsetting channels by name
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: When channels is a character vector, plot_epochs() must
# restrict the plotted data to those channels. This test verifies that passing
# a valid channel name does not raise an error, confirming the channel-lookup
# logic works correctly.
test_that("plot_epochs accepts a subset of channels by name", {
  epochs <- make_mock_epochs(n_channels = 4, n_epochs = 5)
  
  expect_no_error(
    plot_epochs(epochs, plot_type = "butterfly",
                channels = c("Ch1", "Ch3"), add_legend = FALSE)
  )
})

# ----------------------------------------------------------------------------
# Test 3.7: Subsetting events by type
# ----------------------------------------------------------------------------
# WHAT THIS TESTS: When events is specified, plot_epochs() must filter to only
# the epochs that belong to those event types. This test checks the filter path
# does not crash for well-formed input.
test_that("plot_epochs accepts event-type filter without error", {
  epochs <- make_mock_epochs(n_channels = 2, n_epochs = 5)
  # All mock epochs have type = 1 so this should run without error
  expect_no_error(
    plot_epochs(epochs, plot_type = "butterfly",
                events = 1, add_legend = FALSE)
  )
})

# ============================================================================
# TEST SUITE 4: the time of every sample, and which samples make the baseline
# ============================================================================
#
# One channel whose value is the number of the sample counted from the event
# (..., -2, -1, 0, 1, ...), so the values show which samples were cut out and
# which of them were averaged for the baseline.

ramp_eeg <- function(sr) {
  event <- as.integer(round(3 * sr))
  n     <- as.integer(round(8 * sr))
  make_mock_eeg(n_channels = 1, n_timepoints = n, sr = sr,
                event_onsets = event, event_types = "1",
                data_values = matrix(as.numeric(seq_len(n) - event), nrow = 1))
}

# What was subtracted from every sample, read at the event, where the recorded
# value is 0.
subtracted <- function(sr, tmin, tmax, baseline, ...) {
  ep <- epoch_eeg(ramp_eeg(sr), tmin = tmin, tmax = tmax,
                  baseline = baseline, verbose = FALSE, ...)
  -unname(ep$data[1, which.min(abs(ep$times)), 1])
}

# ----------------------------------------------------------------------------
# Test 4.1: every time is the sample's number divided by the sampling rate
# ----------------------------------------------------------------------------
test_that("epoch_eeg gives every sample its own time at any sampling rate", {
  windows <- list(c(-0.2, 0.8), c(-0.1, 0.3), c(-0.5, 1), c(-0.2, 2),
                  c(0.1, 0.4), c(-0.9, -0.3))
  for (sr in c(128, 256, 500, 512, 600.614990234375, 1000, 2048)) {
    for (w in windows) {
      ep <- epoch_eeg(ramp_eeg(sr), tmin = w[1], tmax = w[2], baseline = NULL,
                      verbose = FALSE)
      number <- ep$data[1, , 1]
      label  <- paste(sr, "Hz,", w[1], "to", w[2], "s")
      expect_equal(number, round(w[1] * sr):round(w[2] * sr), info = label)
      expect_equal(ep$times, number / sr, tolerance = 1e-12, info = label)
      # the sample at the event, where there is one, is at exactly 0 s
      expect_true(all(ep$times[number == 0] == 0), info = label)
    }
  }
})

# ----------------------------------------------------------------------------
# Test 4.2: only the samples inside the baseline window are averaged
# ----------------------------------------------------------------------------
test_that("the baseline leaves out a sample before it, however close", {
  # 256 Hz: -0.1 s lies between samples -26 and -25, closer to -26. Inside the
  # window are -25 to 0, whose mean is -12.5.
  expect_equal(subtracted(256, -0.1, 0.3, c(-0.1, 0)), -12.5)
})

test_that("the baseline leaves out a sample after it, however close", {
  # 256 Hz: 0.1 s lies between samples 25 and 26, closer to 26. Inside the
  # window are -51 to 25, whose mean is -13.
  expect_equal(subtracted(256, -0.2, 0.3, c(-0.2, 0.1)), -13)
})

test_that("the baseline leaves out samples outside it at both ends", {
  # -0.3 s and -0.1 s fall between samples: inside are -76 to -26
  expect_equal(subtracted(256, -0.4, 0.3, c(-0.3, -0.1)), -51)
})

test_that("a sample sitting on an end of the baseline is part of it", {
  # 1000 Hz: -0.2 s and 0 s are samples -200 and 0
  expect_equal(subtracted(1000, -0.3, 0.3, c(-0.2, 0)), -100)
})

test_that("computer rounding does not drop a sample on an end of the baseline", {
  # 0.12 - 0.1 is a hair below 0.02, the time of sample 20 at 1000 Hz
  end <- 0.12 - 0.1
  expect_lt(end, 0.02)
  expect_equal(subtracted(1000, -0.1, 0.3, c(0, end)), 10)       # samples 0..20
  expect_equal(subtracted(1000, -0.1, 0.3, c(-end, 0)), -10)     # samples -20..0
})

test_that("the median baseline uses the same samples as the mean", {
  expect_equal(subtracted(256, -0.1, 0.3, c(-0.1, 0),
                          baseline_method = "median"), -12.5)
})

test_that("a baseline with no sample inside it stops with a message", {
  # 100 Hz: there is no sample between 0.001 s and 0.004 s
  expect_error(
    epoch_eeg(ramp_eeg(100), tmin = -0.2, tmax = 0.5,
              baseline = c(0.001, 0.004), verbose = FALSE),
    "No time point lies between 0.001 and 0.004 s"
  )
})

# ----------------------------------------------------------------------------
# Test 4.3: reference numbers
# ----------------------------------------------------------------------------
# Measured with the reference implementation on a wave, 10 * sin(1.2345 * number),
# at settings where tmin falls between two samples. Nudging the input by 1e-16
# to 1e-14 moved them by at most 3.4e-13.
test_that("times and baseline-corrected values match reference numbers", {
  cases <- list(
    list(sr = 128, tmin = -0.2, tmax = 0.8, base = c(-0.2, 0), n = 129L,
         times = c(-0.203125, -0.1953125, 0, 0.796875),
         values = c(-6.35690711510638, 5.19542007082731,
                    -0.0606335353913156, 2.46466398260742),
         squares = 6411.05521931056),
    list(sr = 256, tmin = -0.1, tmax = 0.3, base = c(-0.1, 0), n = 104L,
         times = c(-0.1015625, -0.09765625, 0, 0.30078125),
         values = c(-6.35690711510638, 5.19542007082731,
                    -0.0606335353913156, 7.17340940599794),
         squares = 5178.95912464706),
    list(sr = 1024, tmin = -0.2, tmax = 0.5, base = c(-0.2, 0), n = 718L,
         times = c(-0.2001953125, -0.19921875, 0, 0.5),
         values = c(-9.8321945536714, -4.87059873921024,
                    0.0163021175530019, -5.66207530364404),
         squares = 35909.520679465)
  )
  for (p in cases) {
    eeg <- ramp_eeg(p$sr)
    eeg$data <- 10 * sin(1.2345 * eeg$data)
    ep <- epoch_eeg(eeg, tmin = p$tmin, tmax = p$tmax, baseline = p$base,
                    verbose = FALSE)
    pick <- c(1L, 2L, which.min(abs(ep$times)), p$n)
    expect_length(ep$times, p$n)
    expect_equal(ep$times[pick], p$times, tolerance = 1e-12)
    expect_equal(ep$data[1, pick, 1], p$values, tolerance = 1e-9)
    expect_equal(sum(ep$data^2), p$squares, tolerance = 1e-9)
  }
})

# ============================================================================
# TEST SUITE 5: which samples reject_tmin and reject_tmax look at
# ============================================================================

# One event for every entry of 'at', and one more with no spike. The epoch of
# event k has a single large sample, at[k] samples after its event. Returns the
# entries of 'at' whose epoch was thrown out.
thrown_out <- function(sr, at, tmin, tmax, ...) {
  gap    <- as.integer(ceiling((tmax - tmin) * sr)) + 10L
  events <- gap * seq_len(length(at) + 1L)
  x <- matrix(0, 1, gap * (length(at) + 3L))
  x[1, events[seq_along(at)] + at] <- 500
  eeg <- make_mock_eeg(n_channels = 1, n_timepoints = ncol(x), sr = sr,
                       event_onsets = events,
                       event_types = rep("1", length(events)), data_values = x)
  ep <- epoch_eeg(eeg, tmin = tmin, tmax = tmax, baseline = NULL,
                  reject_threshold = 100, verbose = FALSE, ...)
  at[!(events[seq_along(at)] %in% ep$events$onset)]
}

# ----------------------------------------------------------------------------
# Test 5.1: the closest sample outside the rejection window is not looked at
# ----------------------------------------------------------------------------
test_that("epoch_eeg ignores a sample just outside the rejection window", {
  # at 256 Hz, -0.1 s lies between samples -26 and -25, and 0.3 s between
  # samples 76 and 77; -26 and 77 are the closest ones, and both are outside
  expect_equal(thrown_out(256, c(-26L, -25L, 76L, 77L), -0.2, 0.5,
                          reject_tmin = -0.1, reject_tmax = 0.3),
               c(-25L, 76L))
})

# ----------------------------------------------------------------------------
# Test 5.2: both ends belong to the rejection window
# ----------------------------------------------------------------------------
test_that("epoch_eeg looks at a sample sitting on an end of the window", {
  at <- c(-65L, -64L, 64L, 65L)
  expect_equal(thrown_out(256, at, -0.5, 0.5,
                          reject_tmin = -0.25, reject_tmax = 0.25),
               c(-64L, 64L))
  # -0.35 + 0.1 and 0.35 - 0.1 miss -0.25 and 0.25 by computer rounding
  expect_equal(thrown_out(256, at, -0.5, 0.5,
                          reject_tmin = -0.35 + 0.1, reject_tmax = 0.35 - 0.1),
               c(-64L, 64L))
})

# ----------------------------------------------------------------------------
# Test 5.3: the same rule at any sampling rate
# ----------------------------------------------------------------------------
test_that("the rejection window holds the samples inside it at any rate", {
  for (sr in c(128, 250, 256, 500, 512, 600.614990234375, 1000, 2048)) {
    at <- as.integer(c(round(-0.1 * sr) + (-3:3), round(0.2991 * sr) + (-3:3)))
    inside <- at[at / sr >= -0.1 - 1e-8 & at / sr <= 0.2991 + 1e-8]
    expect_equal(thrown_out(sr, at, -0.2, 0.5,
                            reject_tmin = -0.1, reject_tmax = 0.2991),
                 inside, info = paste("sampling rate", sr))
  }
})

# ----------------------------------------------------------------------------
# Test 5.4: the whole epoch, also where its ends lie outside tmin and tmax
# ----------------------------------------------------------------------------
test_that("a rejection limit equal to tmin or tmax reaches the end sample", {
  # at 256 Hz the epoch from -0.1 to 0.3 s starts at sample -26 (-0.1016 s)
  # and ends at sample 77 (0.3008 s)
  ends <- c(-26L, 77L)
  expect_equal(thrown_out(256, ends, -0.1, 0.3), ends)
  expect_equal(thrown_out(256, ends, -0.1, 0.3, reject_tmin = -0.1), ends)
  expect_equal(thrown_out(256, ends, -0.1, 0.3, reject_tmax = 0.3), ends)
  expect_equal(thrown_out(256, ends, -0.1, 0.3,
                          reject_tmin = -0.1, reject_tmax = 0.3), ends)
})

# ----------------------------------------------------------------------------
# Test 5.5: the flat check uses the same window
# ----------------------------------------------------------------------------
test_that("flat_threshold looks at the samples inside the rejection window", {
  x <- matrix(0, 1, 1500)
  x[1, 400 - 26] <- 50   # event 1 moves only just before the window
  x[1, 900]      <- 50   # event 2 moves inside it
  eeg <- make_mock_eeg(n_channels = 1, n_timepoints = 1500, sr = 256,
                       event_onsets = c(400L, 900L), event_types = c("1", "1"),
                       data_values = x)
  ep <- epoch_eeg(eeg, tmin = -0.2, tmax = 0.5, baseline = NULL,
                  flat_threshold = 1, reject_tmin = -0.1, reject_tmax = 0.3,
                  verbose = FALSE)
  expect_equal(ep$events$onset, 900L)
})

# ----------------------------------------------------------------------------
# Test 5.6: a window that holds no sample
# ----------------------------------------------------------------------------
test_that("a rejection window without a sample is an error", {
  eeg <- make_mock_eeg(n_timepoints = 2000)
  # at 256 Hz there is no sample between 0.001 and 0.003 s
  expect_error(
    epoch_eeg(eeg, tmin = -0.2, tmax = 0.5, reject_threshold = 100,
              reject_tmin = 0.001, reject_tmax = 0.003, verbose = FALSE),
    "rejection window"
  )
})