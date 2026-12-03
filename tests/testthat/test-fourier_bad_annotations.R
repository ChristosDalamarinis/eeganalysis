# ============================================================================
#   Test File for "bad" annotations in eeg_multitaper() and eeg_fft()
# ============================================================================
#
# For continuous 'eeg' input, eeg_psd_welch() leaves out every sample covered
# by an annotation whose description starts with "bad" (any case). The other
# two spectral functions used to ignore such annotations without a word:
#
#   eeg_multitaper()  now does the same (reject_by_annotation = TRUE by
#                     default). The recording is split into the clean
#                     stretches between the bad ones, segments of
#                     segment_length seconds (with overlap) are laid out
#                     inside each clean stretch, and every segment counts the
#                     same in the average. A clean stretch shorter than one
#                     segment holds no whole segment and is not used.
#   eeg_fft()         makes one FFT of all the samples it is given, so it
#                     cannot leave a stretch out. It uses every sample, as
#                     before, and gives a warning (class
#                     "eeganalysis_fft_bad_annotation") when some of the
#                     samples used lie inside "bad" annotations.
#
# Layout used by most tests: 12 s at 512 Hz = 6144 samples, 2 channels,
# multitaper segments of 2 s (1024 samples) with 50 percent overlap (a step of
# 512 samples).
#   bad  4.0 - 4.5 s  = samples 2049 .. 2304
#   bad  5.0 - 5.5 s  = samples 2561 .. 2816
#   clean stretches: 1 .. 2048     (2048 samples: 3 segments)
#                    2305 .. 2560  ( 256 samples: shorter than one segment,
#                                    not used)
#                    2817 .. 6144  (3328 samples: 5 segments)
# 8 segments in all. Without a bad annotation there are 11 segments.
#
# The main test rebuilds the result by hand: cut the clean stretches out as
# separate recordings, run eeg_multitaper() on each, and take the average
# weighted by the number of segments of each.
#
# Test suites:
#   1. eeg_multitaper() uses only the clean stretches
#   2. What does not count as "bad"
#   3. Edge cases (all bad, no stretch long enough, epochs, wrong values)
#   4. Band power with a movement artefact marked as bad
#   5. eeg_fft() warns and uses every sample
#
# Author: Christos Dalamarinis
# Date: Dec 2026
# ============================================================================

library(testthat)
library(eeganalysis)

BA_SR <- 512   # sampling rate (Hz)

ba_ann <- function(onset, duration, description = "BAD_test",
                   channel = NA_character_) {
  data.frame(onset = onset, duration = duration, description = description,
             channel = channel, stringsAsFactors = FALSE)
}

ba_eeg <- function(X, ann = NULL) {
  new_eeg(X, paste0("Ch", seq_len(nrow(X))), BA_SR, annotations = ann)
}

ba_two_bad <- function(description = "BAD_test", channel = NA_character_) {
  ba_ann(c(4.0, 5.0), c(0.5, 0.5), description, channel)
}

# 12 s, 2 channels, built without random numbers: an offset, a 10 Hz wave and
# 40 more waves (7.6 to 237.7 Hz) whose phases differ from channel to channel
ba_signal <- function(ch) {
  tt <- (0:6143) / BA_SR
  s  <- 4 * ch + (10 + 5 * ch) * sin(2 * pi * 10 * tt + 0.3 * ch)
  for (k in 1:40) {
    s <- s + (0.5 + (k %% 5) / 5) *
      sin(2 * pi * (1.7 + 5.9 * k) * tt + 0.37 * k + 0.9 * ch + 0.11 * k^2)
  }
  s
}
X_BA <- rbind(ba_signal(1), ba_signal(2))

mt_of <- function(X, ann = NULL, ...) {
  eeg_multitaper(ba_eeg(X, ann), verbose = FALSE, ...)
}


# ============================================================================
# TEST SUITE 1: eeg_multitaper() uses only the clean stretches
# ============================================================================

test_that("the result is the average of the segments inside the clean stretches", {
  full <- mt_of(X_BA, ba_two_bad())
  expect_equal(full$n_segments, 8)

  # each clean stretch on its own (same 2 s segments, same overlap), weighted
  # by its number of segments; the 256-sample stretch holds no segment
  s1 <- mt_of(X_BA[, 1:2048])
  s3 <- mt_of(X_BA[, 2817:6144])
  expect_equal(c(s1$n_segments, s3$n_segments), c(3, 5))
  expected <- (3 * s1$power + 5 * s3$power) / 8
  expect_equal(full$power, expected, tolerance = 1e-12)
  expect_equal(full$segment_length, 2)
})

test_that("without a bad annotation the segments are the ones laid out from the first sample", {
  plain <- mt_of(X_BA)
  starts <- seq(1L, 6144L - 1024L + 1L, by = 512L)
  expect_equal(plain$n_segments, length(starts))      # 11
  expected <- Reduce(`+`, lapply(starts, function(s) {
    mt_of(X_BA[, s:(s + 1023L)])$power
  })) / length(starts)
  expect_equal(plain$power, expected, tolerance = 1e-12)
})

test_that("what is inside a bad stretch does not matter", {
  X_big <- X_BA
  X_big[, 2049:2304] <- 5000                     # huge artefact
  X_nan <- X_BA
  X_nan[1L, 2600:2700] <- NaN                    # missing samples
  ref <- mt_of(X_BA, ba_two_bad())$power
  expect_identical(mt_of(X_big, ba_two_bad())$power, ref)
  expect_no_warning(nan_res <- mt_of(X_nan, ba_two_bad())$power)
  expect_identical(nan_res, ref)
})

test_that("reject_by_annotation = FALSE uses every sample", {
  plain <- mt_of(X_BA)
  off   <- mt_of(X_BA, ba_two_bad(), reject_by_annotation = FALSE)
  expect_identical(off$power, plain$power)
  expect_equal(off$n_segments, 11)
})

test_that("a bad stretch is left out for every channel, whatever the channel column says", {
  ref <- mt_of(X_BA, ba_two_bad())$power
  expect_identical(mt_of(X_BA, ba_two_bad(channel = "Ch1"))$power, ref)
})

test_that("a clean stretch exactly as long as one segment is used", {
  # 4 s, 1 s segments (512 samples): bad 1.0-1.5 s and 2.5-3.0 s leave three
  # clean stretches of exactly 512 samples, one segment each
  X4  <- X_BA[, 1:2048]
  ann <- ba_ann(c(1.0, 2.5), c(0.5, 0.5))
  res <- mt_of(X4, ann, segment_length = 1)
  expect_equal(res$n_segments, 3)
  expected <- (mt_of(X4[, 1:512], segment_length = 1)$power +
               mt_of(X4[, 769:1280], segment_length = 1)$power +
               mt_of(X4[, 1537:2048], segment_length = 1)$power) / 3
  expect_equal(res$power, expected, tolerance = 1e-12)
})


# ============================================================================
# TEST SUITE 2: What does not count as "bad"
# ============================================================================

test_that("only descriptions starting with 'bad' count, in any case", {
  no_ann <- mt_of(X_BA)$power
  expect_identical(mt_of(X_BA, ba_two_bad("eyes_closed"))$power, no_ann)
  expect_identical(mt_of(X_BA, ba_two_bad("my_BAD_note"))$power, no_ann)
  lower <- mt_of(X_BA, ba_two_bad("bad_blink"))$power
  expect_false(isTRUE(all.equal(lower, no_ann)))   # it does leave something out
  expect_identical(lower, mt_of(X_BA, ba_two_bad("BAD_test"))$power)
})


# ============================================================================
# TEST SUITE 3: Edge cases
# ============================================================================

test_that("a recording that is bad everywhere is an error", {
  expect_error(mt_of(X_BA, ba_ann(0, 12)), "Every sample")
})

test_that("no clean stretch as long as one segment is an error that says what to do", {
  # 4 s, 2 s segments: bad 1.0-1.5 s and 2.5-3.0 s leave three clean stretches
  # of 1 s, 1 s and 1 s
  ann <- ba_ann(c(1.0, 2.5), c(0.5, 0.5))
  expect_error(mt_of(X_BA[, 1:2048], ann),
               "No clean stretch is as long as one segment (2 s)", fixed = TRUE)
  expect_error(mt_of(X_BA[, 1:2048], ann), "shorter segment_length")
  # a segment as long as the whole recording: any bad stretch is too much
  expect_error(mt_of(X_BA, ba_two_bad(), segment_length = 100),
               "No clean stretch is as long as one segment")
  # ... unless the annotations are not used
  expect_no_error(mt_of(X_BA, ba_two_bad(), segment_length = 100,
                        reject_by_annotation = FALSE))
})

test_that("epochs and evoked input are not affected", {
  ep <- structure(list(data = array(X_BA[, 1:512], c(2L, 512L, 1L)),
                       channels = c("Ch1", "Ch2"), sampling_rate = BA_SR),
                  class = "eeg_epochs")
  expect_identical(eeg_multitaper(ep, verbose = FALSE),
                   eeg_multitaper(ep, reject_by_annotation = FALSE, verbose = FALSE))
  ev <- structure(list(evoked = list(a = X_BA[, 1:512]), conditions = "a",
                       channels = c("Ch1", "Ch2"), sampling_rate = BA_SR,
                       times = (0:511) / BA_SR), class = "eeg_evoked")
  expect_identical(eeg_multitaper(ev, verbose = FALSE),
                   eeg_multitaper(ev, reject_by_annotation = FALSE, verbose = FALSE))
})

test_that("reject_by_annotation must be TRUE or FALSE", {
  for (bad in list(NA, "yes", c(TRUE, FALSE), 1L)) {
    expect_error(mt_of(X_BA, reject_by_annotation = bad),
                 "reject_by_annotation must be TRUE or FALSE")
  }
})


# ============================================================================
# TEST SUITE 4: Band power with a movement artefact marked as bad
# ============================================================================

# A 3 Hz wave of 400 uV in the two bad stretches: a big slow artefact that
# lands in delta (0-4 Hz)
ba_dirty <- function() {
  X <- X_BA
  for (idx in list(2049:2304, 2561:2816)) {
    X[, idx] <- X[, idx] + rep(400 * sin(2 * pi * 3 * (seq_along(idx) - 1) / BA_SR),
                               each = 2L)
  }
  X
}

test_that("the delta total with the artefact marked bad is about that of the clean recording", {
  al    <- list(delta = c(0, 4))
  clean <- eeg_band_power(ba_eeg(X_BA), bands = al, method = "multitaper",
                          verbose = FALSE)$delta
  left  <- eeg_band_power(ba_eeg(ba_dirty(), ba_two_bad()), bands = al,
                          method = "multitaper", verbose = FALSE)$delta
  kept  <- eeg_band_power(ba_eeg(ba_dirty(), ba_two_bad()), bands = al,
                          method = "multitaper", reject_by_annotation = FALSE,
                          verbose = FALSE)$delta
  # the artefact stays out: the delta total is about the clean one (the two
  # recordings use different segments, so not exactly)
  expect_true(all(left < 2 * clean))
  # with every sample used it is hundreds of times larger
  expect_true(all(kept > 100 * clean))
})


# ============================================================================
# TEST SUITE 5: eeg_fft() warns and uses every sample
# ============================================================================

test_that("eeg_fft() warns when samples inside bad annotations are used, naming how many", {
  e <- ba_eeg(X_BA, ba_two_bad())
  expect_warning(eeg_fft(e, verbose = FALSE),
                 "512 of the 6144 samples used (8.3 percent) lie inside 'bad' annotations",
                 fixed = TRUE)
  expect_warning(eeg_fft(e, verbose = FALSE),
                 class = "eeganalysis_fft_bad_annotation")
})

test_that("eeg_fft() gives one warning, and the same result with or without the annotations", {
  w <- NULL
  res <- withCallingHandlers(
    eeg_fft(ba_eeg(X_BA, ba_two_bad()), verbose = FALSE),
    warning = function(cnd) { w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning") })
  expect_length(w, 1L)
  expect_identical(res, eeg_fft(ba_eeg(X_BA), verbose = FALSE))
})

test_that("eeg_fft() counts only the samples it uses when n_fft is shorter than the signal", {
  e <- ba_eeg(X_BA, ba_two_bad())
  # the first 2048 samples are clean (the first bad sample is 2049)
  expect_no_warning(eeg_fft(e, n_fft = 2048L, verbose = FALSE))
  # 2400 samples hold the first bad stretch (256 samples), not the second
  # (it starts at sample 2561)
  expect_warning(eeg_fft(e, n_fft = 2400L, verbose = FALSE),
                 "256 of the 2400 samples used", fixed = TRUE)
})

test_that("eeg_fft() does not warn without a bad annotation", {
  expect_no_warning(eeg_fft(ba_eeg(X_BA), verbose = FALSE))
  expect_no_warning(eeg_fft(ba_eeg(X_BA, ba_two_bad("eyes_closed")), verbose = FALSE))
  # epochs: nothing to warn about
  ep <- structure(list(data = array(X_BA[, 1:512], c(2L, 512L, 1L)),
                       channels = c("Ch1", "Ch2"), sampling_rate = BA_SR),
                  class = "eeg_epochs")
  expect_no_warning(eeg_fft(ep, verbose = FALSE))
})

test_that("the warning can be muted by its class", {
  e <- ba_eeg(X_BA, ba_two_bad())
  expect_no_warning(withCallingHandlers(
    eeg_fft(e, verbose = FALSE),
    eeganalysis_fft_bad_annotation = function(cnd) invokeRestart("muffleWarning")))
})

test_that("eeg_band_power(method = 'fft') warns, 'welch' and 'multitaper' do not", {
  e <- ba_eeg(X_BA, ba_two_bad())
  al <- list(alpha = c(8, 12))
  expect_warning(eeg_band_power(e, bands = al, method = "fft", verbose = FALSE),
                 class = "eeganalysis_fft_bad_annotation")
  expect_no_warning(eeg_band_power(e, bands = al, method = "welch", verbose = FALSE))
  expect_no_warning(eeg_band_power(e, bands = al, method = "multitaper", verbose = FALSE))
})
