# ============================================================================
#        Test File for the tapers and taper weights of eeg_multitaper()
# ============================================================================
#
# eeg_multitaper() multiplies every segment by several Slepian windows
# (tapers), takes the spectrum of each copy and averages those spectra. Two
# details decide the exact numbers:
#
#   1. The windows are periodic: the symmetric window of n + 1 points with
#      its last point dropped (built by .dpss_tapers() in filter1.R).
#   2. The average is weighted: every window counts in proportion to its
#      concentration ratio, the share of its energy inside the half-bandwidth
#      (1.000, 1.000, 1.000, 1.000, 0.999, 0.993, 0.937 for NW = 4).
#
# eeg_multitaper() used to build symmetric windows of n points and give every
# window the same weight. That changed single-epoch values by about 0.6 %
# (up to 6 %) and averaged values by up to 0.25 %. These tests compare with
# reference numbers from the reference implementation, computed on a signal
# that is rebuilt here exactly (no random numbers), so they fail if either
# detail goes back to the old way.
#
# Test suites:
#   1. .dpss_tapers(ratios = TRUE): the concentration ratios
#   2. eeg_multitaper(): the weighted PSD against reference numbers, and
#      low_bias dropping the poorly concentrated 8th window
#   3. eeg_multitaper(): segments that are too short
#   4. eeg_multitaper(): the default number of tapers, floor(2 * NW), as in
#      the reference implementation
#   5. eeg_multitaper() on 'eeg': one segment over the whole recording, and
#      the segment length that is reported
#
# Author: Christos Dalamarinis
# Date: Nov 2026
# ============================================================================

library(testthat)
library(eeganalysis)

SR_W <- 200   # sampling rate (Hz) of the test signal

# A fixed test signal: a 20 uV, 10 Hz sine plus 99 smaller sines (1 to 99 Hz,
# amplitudes between 1 and 3 uV), so that every frequency has some power.
weights_signal <- function(n) {
  t <- (seq_len(n) - 1) / SR_W
  x <- 20 * sin(2 * pi * 10 * t)
  for (f in 1:99) x <- x + (1 + (f %% 7) / 3) * sin(2 * pi * f * t + 0.7 * f)
  x
}

# The same signal as a one-channel 'eeg_epochs' object with a single epoch
weights_epochs <- function(n) {
  structure(list(data = array(weights_signal(n), dim = c(1L, n, 1L)),
                 channels = "Cz", sampling_rate = SR_W), class = "eeg_epochs")
}

# The frequency bins that are checked (0-based: 3, 10, 14, 23, 50, 99)
CHECK_BINS <- c(3, 10, 14, 23, 50, 99) + 1


# ============================================================================
# TEST SUITE 1: .dpss_tapers(ratios = TRUE) - the concentration ratios
# ============================================================================

# The ratios of the 8 windows for N = 512, NW = 4, as given by the reference
# implementation for periodic windows.
test_that(".dpss_tapers() ratios match the reference numbers (N = 512, NW = 4)", {
  ref <- c(0.999999999706062, 0.9999999723663267, 0.9999987915304568,
           0.9999675876778547, 0.9994104926863624, 0.9925077093668997,
           0.9366648852585224, 0.6988487167923637)
  dp <- .dpss_tapers(512L, 4, 8L, ratios = TRUE)
  expect_equal(dp$ratios, ref, tolerance = 1e-12)
})

# A second, independent check: the windows are eigenvectors of the band
# concentration matrix B[i, j] = sin(2 pi W (i - j)) / (pi (i - j)) of the full
# N + 1 points, so the ratios must be its largest eigenvalues.
test_that(".dpss_tapers() ratios are the largest eigenvalues of the concentration matrix", {
  N  <- 64L
  NW <- 3
  M  <- N + 1L
  W  <- NW / M
  lag <- outer(seq_len(M), seq_len(M), "-")
  B   <- sin(2 * pi * W * lag) / (pi * lag)
  diag(B) <- 2 * W
  top <- eigen(B, symmetric = TRUE, only.values = TRUE)$values[1:6]
  expect_equal(.dpss_tapers(N, NW, 6L, ratios = TRUE)$ratios, top,
               tolerance = 1e-10)
})

# ratios = TRUE must not change the windows themselves (the notch filter uses
# .dpss_tapers() without ratios).
test_that(".dpss_tapers() returns the same windows with and without ratios", {
  expect_identical(.dpss_tapers(300L, 4, 7L, ratios = TRUE)$tapers,
                   .dpss_tapers(300L, 4, 7L))
})


# ============================================================================
# TEST SUITE 2: eeg_multitaper() - the weighted PSD against reference numbers
# ============================================================================

# 1 s epoch (200 samples), NW = 4, low_bias = TRUE: 7 windows are kept.
test_that("eeg_multitaper() matches the reference numbers (200 samples, 7 tapers)", {
  ref <- c(1.9963604688784713, 35.481654571026574, 8.181636182269015,
           2.3868136304925813, 2.3525100071020195, 1.2753900388135684)
  spec <- eeg_multitaper(weights_epochs(200L), per_epoch = TRUE,
                         verbose = FALSE)
  expect_equal(spec$n_tapers, 7L)
  expect_equal(spec$frequencies[CHECK_BINS], c(3, 10, 14, 23, 50, 99))
  expect_equal(unname(spec$power[1L, CHECK_BINS]), ref, tolerance = 1e-9)
})

# low_bias = FALSE with 8 windows: the 8th window has a ratio of only about
# 0.70, so it must count clearly less than the others.
test_that("eeg_multitaper() matches the reference numbers (low_bias = FALSE, 8 tapers)", {
  ref <- c(2.541384167848102, 32.38392621734332, 12.482985042323499,
           2.2418145524284783, 2.172084941117447, 1.3145767990679704)
  spec <- suppressWarnings(
    eeg_multitaper(weights_epochs(200L), n_tapers = 8L, low_bias = FALSE,
                   per_epoch = TRUE, verbose = FALSE))
  expect_equal(spec$n_tapers, 8L)
  expect_equal(unname(spec$power[1L, CHECK_BINS]), ref, tolerance = 1e-9)
})

# Asking for 8 windows with low_bias = TRUE: the 8th (ratio about 0.70) is
# dropped, so the result is the same 7-window PSD as in the first test.
test_that("eeg_multitaper() with low_bias = TRUE drops the 8th taper (ratio 0.70)", {
  ref <- c(1.9963604688784713, 35.481654571026574, 8.181636182269015,
           2.3868136304925813, 2.3525100071020195, 1.2753900388135684)
  spec <- suppressWarnings(
    eeg_multitaper(weights_epochs(200L), n_tapers = 8L, low_bias = TRUE,
                   per_epoch = TRUE, verbose = FALSE))
  expect_equal(spec$n_tapers, 7L)
  expect_equal(unname(spec$power[1L, CHECK_BINS]), ref, tolerance = 1e-9)
})

# An odd number of samples (201): the periodic window then has 202 points.
test_that("eeg_multitaper() matches the reference numbers (201 samples)", {
  ref <- c(1.974851953482126, 35.55820242553374, 9.57706301019047,
           2.430181088189848, 2.3689211281610785, 1.326424866684116)
  spec <- eeg_multitaper(weights_epochs(201L), per_epoch = TRUE,
                         verbose = FALSE)
  expect_equal(unname(spec$power[1L, CHECK_BINS]), ref, tolerance = 1e-9)
})

# The three kinds of input share the same tapers and weights: one 1 s
# recording, one 1 s epoch and one 1 s evoked response give the same PSD.
test_that("eeg_multitaper() gives the same PSD for eeg, eeg_epochs and eeg_evoked", {
  x   <- weights_signal(200L)
  eeg <- structure(list(data = matrix(x, nrow = 1L), channels = "Cz",
                        sampling_rate = SR_W), class = "eeg")
  evk <- structure(list(evoked = list(cond1 = matrix(x, nrow = 1L)),
                        conditions = "cond1", channels = "Cz",
                        sampling_rate = SR_W), class = "eeg_evoked")
  p_eeg <- eeg_multitaper(eeg, segment_length = 1, verbose = FALSE)$power
  p_ep  <- eeg_multitaper(weights_epochs(200L), verbose = FALSE)$power
  p_evk <- eeg_multitaper(evk, verbose = FALSE)$power$cond1
  expect_equal(p_eeg, p_ep, tolerance = 1e-12)
  expect_equal(p_evk, p_ep, tolerance = 1e-12)
})


# ============================================================================
# TEST SUITE 3: eeg_multitaper() - segments that are too short
# ============================================================================

# A segment needs more than 2 * time_bandwidth - 1 samples (and at least 4):
# with NW = 4, 8 samples are enough and 7 are not.
test_that("eeg_multitaper() stops with a clear message when segments are too short", {
  expect_error(eeg_multitaper(weights_epochs(7L), verbose = FALSE),
               "too short for time_bandwidth = 4")
  expect_error(eeg_multitaper(weights_epochs(3L), time_bandwidth = 1,
                              verbose = FALSE),
               "at least 4 samples")
  expect_no_error(eeg_multitaper(weights_epochs(8L), verbose = FALSE))
})


# ============================================================================
# TEST SUITE 4: eeg_multitaper() - the default number of tapers
# ============================================================================

# By default eeg_multitaper() asks for floor(2 * NW) tapers, as the reference
# implementation does (it used to ask for floor(2 * NW - 1), one fewer). With
# low_bias = FALSE all of them are used, so the 8th taper of NW = 4 (ratio
# about 0.70) is now in the average without asking for it.
test_that("eeg_multitaper() asks for floor(2 * NW) tapers by default (low_bias = FALSE)", {
  ref_nw4 <- c(2.541384167848102, 32.38392621734332, 12.482985042323499,
               2.2418145524284783, 2.172084941117447, 1.3145767990679704)
  spec <- eeg_multitaper(weights_epochs(200L), low_bias = FALSE,
                         per_epoch = TRUE, verbose = FALSE)
  expect_equal(spec$n_tapers, 8L)
  expect_equal(unname(spec$power[1L, CHECK_BINS]), ref_nw4, tolerance = 1e-9)

  # NW = 2.5: floor(5) = 5 tapers (it used to be floor(4) = 4)
  ref_nw25 <- c(1.668421537587152, 49.90496471755405, 2.6338296135609305,
                1.8154032485753708, 2.131107885206318, 1.1832608572922927)
  spec <- eeg_multitaper(weights_epochs(200L), time_bandwidth = 2.5,
                         low_bias = FALSE, per_epoch = TRUE, verbose = FALSE)
  expect_equal(spec$n_tapers, 5L)
  expect_equal(unname(spec$power[1L, CHECK_BINS]), ref_nw25, tolerance = 1e-9)
})

# NW = 1.25 with 200 samples: the two ratios are 0.995 and 0.903. The second
# taper is above 0.9, so low_bias = TRUE keeps it. Before, only
# floor(2 * 1.25 - 1) = 1 taper was asked for, so the second one was missing.
test_that("eeg_multitaper() keeps the second taper of NW = 1.25 (ratio 0.903)", {
  ref <- c(0.8758075747026318, 97.18876863739992, 1.3236692936545937,
           1.4694406974241772, 1.210828734223259, 0.5380936987759433)
  spec <- eeg_multitaper(weights_epochs(200L), time_bandwidth = 1.25,
                         per_epoch = TRUE, verbose = FALSE)
  expect_equal(spec$n_tapers, 2L)
  expect_equal(unname(spec$power[1L, CHECK_BINS]), ref, tolerance = 1e-9)

  # low_bias = FALSE: still floor(2.5) = 2 tapers (not 3), the same numbers
  spec <- eeg_multitaper(weights_epochs(200L), time_bandwidth = 1.25,
                         low_bias = FALSE, per_epoch = TRUE, verbose = FALSE)
  expect_equal(spec$n_tapers, 2L)
  expect_equal(unname(spec$power[1L, CHECK_BINS]), ref, tolerance = 1e-9)
})

# floor(2 * NW) tapers is now the limit for the warning: asking for 8 with
# NW = 4 is fine, asking for 9 warns.
test_that("eeg_multitaper() warns only above floor(2 * NW) tapers", {
  expect_no_warning(eeg_multitaper(weights_epochs(200L), n_tapers = 8L,
                                   verbose = FALSE))
  expect_warning(eeg_multitaper(weights_epochs(200L), n_tapers = 9L,
                                verbose = FALSE),
                 "floor[(]2 [*] time_bandwidth[)] = 8")
})


# ============================================================================
# TEST SUITE 5: eeg_multitaper() on 'eeg' - one segment over the whole recording
# ============================================================================

# The test signal as a one-channel 'eeg' object (continuous recording)
weights_eeg <- function(n) {
  structure(list(data = matrix(weights_signal(n), nrow = 1L), channels = "Cz",
                 sampling_rate = SR_W), class = "eeg")
}

# segment_length = the length of the recording (5 s, 1000 samples): one set of
# tapers over the whole recording. Reference numbers: the multitaper PSD of
# the reference implementation for the same 5 s in one piece (NW = 4, in
# uV^2 per Hz). The frequency points are now 0.2 Hz apart.
test_that("eeg_multitaper() with segment_length = recording length matches the whole-recording reference", {
  ref <- c(1.3058457633927087, 161.39172448079557, 0.32521670677577197,
           0.9168598746211181, 0.5865542307273427, 0.6169266161195859)
  bins <- c(3, 10, 14, 23, 50, 99) * 5 + 1
  spec <- eeg_multitaper(weights_eeg(1000L), segment_length = 5,
                         verbose = FALSE)
  expect_equal(length(spec$frequencies), 501L)
  expect_equal(spec$frequencies[bins], c(3, 10, 14, 23, 50, 99))
  expect_equal(unname(spec$power[1L, bins]), ref, tolerance = 1e-9)
  expect_equal(spec$segment_length, 5)
})

# A segment_length longer than the recording also uses the whole recording,
# and the result reports the 5 s that were used, not the 1000 s asked for.
test_that("eeg_multitaper() reports the segment length that was actually used", {
  whole <- eeg_multitaper(weights_eeg(1000L), segment_length = 5,
                          verbose = FALSE)
  long  <- eeg_multitaper(weights_eeg(1000L), segment_length = 1000,
                          verbose = FALSE)
  expect_equal(long$power, whole$power)
  expect_equal(long$segment_length, 5)
  expect_output(eeg_multitaper(weights_eeg(1000L), segment_length = 1000),
                "Segment length: +5 s")

  # The default 2 s on a 1 s recording: the whole 1 s is used
  expect_equal(eeg_multitaper(weights_eeg(200L), verbose = FALSE)$segment_length,
               1)
})
