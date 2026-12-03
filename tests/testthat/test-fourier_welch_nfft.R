# ============================================================================
#             Test File for how n_fft sets the segments of eeg_psd_welch()
# ============================================================================
#
# n_fft is the number of samples the FFT of one segment uses. It used to be
# raised silently to the segment length when it was smaller, so a call like
# eeg_psd_welch(eeg, n_fft = 512) still used 2048-sample segments, and the
# 512 the user asked for was thrown away.
#
# The rules now:
#   - window_length NULL: n_fft also sets the segment length, so the
#     segments are n_fft samples long (the whole signal when it is shorter,
#     zero-padded to n_fft).
#   - window_length given, n_fft larger: each segment is zero-padded to
#     n_fft (unchanged).
#   - window_length given, n_fft smaller: each segment is shortened to n_fft
#     samples, and a message says so.
#
# Test suites:
#   1. n_fft sets the segment when window_length is NULL
#   2. n_fft shorter than a given window_length
#   3. Together with "bad" annotations
#   4. Argument checks
#
# Author: Christos Dalamarinis
# Date: Nov 2026
# ============================================================================

library(testthat)
library(eeganalysis)

SR_N <- 512   # sampling rate (Hz)

# A small 'eeg' object with one channel
nfft_eeg <- function(x, sr = SR_N, ann = NULL) {
  new_eeg(matrix(x, nrow = 1L), "Cz", sr, annotations = ann)
}

# Welch by hand: Hann pieces of seg_len samples side by side, mean removed,
# |FFT|^2 / (sr * sum(w^2)), mirror bins doubled (seg_len is even here, so
# not the first bin and not the last one), averaged over the pieces.
hand_welch_n <- function(x, sr, seg_len) {
  n_seg  <- length(x) %/% seg_len
  w      <- 0.5 * (1 - cos(2 * pi * (0:(seg_len - 1)) / seg_len))
  n_half <- seg_len %/% 2 + 1
  pieces <- sapply(seq_len(n_seg), function(j) {
    seg <- x[(j - 1) * seg_len + seq_len(seg_len)]
    seg <- (seg - mean(seg)) * w
    p   <- Mod(fft(seg)[seq_len(n_half)])^2 / (sr * sum(w^2))
    p[2:(n_half - 1)] <- 2 * p[2:(n_half - 1)]
    p
  })
  rowMeans(as.matrix(pieces))
}

set.seed(20L)
X_N <- 20 * sin(2 * pi * 10 * (0:(10 * SR_N - 1)) / SR_N) + rnorm(10 * SR_N, sd = 5)

welch_n <- function(x = X_N, ...) {
  eeg_psd_welch(nfft_eeg(x), verbose = FALSE, ...)
}


# ============================================================================
# Suite 1: n_fft sets the segment when window_length is NULL
# ============================================================================

test_that("n_fft = 512 gives 512-sample segments, not 2048", {
  expect_no_message(s <- welch_n(n_fft = 512))
  expect_equal(s$n_fft, 512)
  expect_equal(s$window_length, 1)                    # 512 samples = 1 s
  expect_equal(s$n_segments, 10)                      # 5120 %/% 512
  expect_equal(s$frequencies, 0:256, tolerance = 1e-12)   # a dot every 1 Hz
  expect_equal(unname(s$power[1L, ]), hand_welch_n(X_N, SR_N, 512),
               tolerance = 1e-12)
})

test_that("n_fft = 4096 gives one 4096-sample segment, not a padded 2048", {
  s <- welch_n(n_fft = 4096)
  expect_equal(s$n_fft, 4096)
  expect_equal(s$window_length, 8)                    # 4096 samples = 8 s
  expect_equal(s$n_segments, 1)
  expect_equal(unname(s$power[1L, ]), hand_welch_n(X_N, SR_N, 4096),
               tolerance = 1e-12)
})

test_that("a signal shorter than n_fft is one segment, zero-padded", {
  set.seed(21L)
  expect_no_condition(
    s <- welch_n(rnorm(1000), n_fft = 2048)
  )
  expect_equal(s$window_length, 1000 / SR_N)          # the whole signal
  expect_equal(s$n_fft, 2048)                         # padded to n_fft
  expect_equal(s$n_segments, 1)
})

test_that("epochs: n_fft = 256 gives 256-sample segments", {
  set.seed(22L)
  ep <- structure(list(data = array(rnorm(513 * 3), c(1L, 513L, 3L)),
                       channels = "Cz", sampling_rate = SR_N),
                  class = "eeg_epochs")
  s <- eeg_psd_welch(ep, per_epoch = TRUE, n_fft = 256, verbose = FALSE)
  expect_equal(s$window_length, 256 / SR_N)
  expect_equal(s$n_fft, 256)
  expect_equal(s$frequencies, (0:128) * 2, tolerance = 1e-12)  # every 2 Hz
})


# ============================================================================
# Suite 2: n_fft shorter than a given window_length
# ============================================================================

test_that("a shorter n_fft shortens the segment and says so", {
  expect_message(s <- welch_n(window_length = 2, n_fft = 512),
                 "shortened to 512 samples")
  expect_equal(s$window_length, 1)
  expect_equal(s$n_fft, 512)
  # the same as asking for 1 s segments directly
  expect_identical(s$power, welch_n(window_length = 1, n_fft = 512)$power)
})

test_that("no message when n_fft is not shorter than the segment", {
  expect_no_message(s_eq  <- welch_n(window_length = 1, n_fft = 512))
  expect_no_message(s_pad <- welch_n(window_length = 1, n_fft = 1024))
  # a larger n_fft still zero-pads: 512-sample segments, 1024-point FFT
  expect_equal(s_pad$window_length, 1)
  expect_equal(s_pad$n_fft, 1024)
  expect_equal(length(s_pad$frequencies), 513)
})

test_that("overlap is a share of the shortened segment", {
  # 512-sample segments, 50 % overlap -> a new segment every 256 samples
  expect_message(s <- welch_n(window_length = 2, overlap = 0.5, n_fft = 512),
                 "shortened")
  expect_equal(s$n_segments, (5120 - 512) / 256 + 1)  # 19
})


# ============================================================================
# Suite 3: together with "bad" annotations
# ============================================================================

test_that("with bad stretches, n_fft = 512 works like 1 s segments", {
  ann <- data.frame(onset = c(4.0, 5.0), duration = c(0.5, 0.5),
                    description = "BAD_test", channel = NA_character_,
                    stringsAsFactors = FALSE)
  x   <- rep(X_N, length.out = 12 * SR_N)
  by_nfft <- eeg_psd_welch(nfft_eeg(x, ann = ann), n_fft = 512,
                           verbose = FALSE)
  by_len  <- eeg_psd_welch(nfft_eeg(x, ann = ann), window_length = 1,
                           verbose = FALSE)
  expect_identical(by_nfft$power, by_len$power)
  expect_equal(by_nfft$window_length, 1)
})


# ============================================================================
# Suite 4: argument checks
# ============================================================================

test_that("n_fft must be NULL or a positive whole number", {
  expect_no_error(welch_n(n_fft = NULL))
  for (bad in list(0, -1, 512.5, "512", c(256, 512), NA_real_)) {
    expect_error(welch_n(n_fft = bad), "n_fft", info = deparse(bad))
  }
})
