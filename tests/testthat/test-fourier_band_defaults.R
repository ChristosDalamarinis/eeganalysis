# ============================================================================
#        Test File for the default bands of eeg_band_power()
# ============================================================================
#
# The default bands of eeg_band_power() are the default bands of the band
# maps of the reference implementation (delta 0-4, theta 4-8, alpha 8-12,
# beta 12-30, gamma 30-45 Hz). Before, they were delta 0.5-4, theta 4-8,
# alpha 8-13, beta 13-30 and gamma 30-100 Hz. Two things follow from the new
# bands:
#   - gamma stops at 45 Hz, below the 50 (or 60) Hz hum of the mains, so the
#     hum no longer ends up in gamma
#   - delta starts at 0 Hz, so very slow drift in the signal counts in delta
#
# The reference numbers below are the ones of test-fourier_band_average.R:
# from the band-map code of the reference implementation (version 1.12.1)
# with its default bands, computed on data that is rebuilt here exactly (no
# random numbers).
#
# Test suites:
#   1. The default bands are the five bands above
#   2. The default call gives the reference numbers
#   3. Every default band edge sits on a frequency point at 256, 512, 1024
#      and 2048 Hz (Welch with its default pieces)
#   4. A flat PSD: every band gives its full width
#   5. A 50 Hz hum is not in the default gamma, and is in gamma 30-100 Hz
#   6. Slow drift is in the default delta, and not in delta 0.5-4 Hz
#   7. Relative power of a flat PSD with the default bands
#
# Author: Christos Dalamarinis
# Date: Dec 2026
# ============================================================================

library(testthat)
library(eeganalysis)

BD_BANDS <- list(delta = c(0, 4), theta = c(4, 8), alpha = c(8, 12),
                 beta = c(12, 30), gamma = c(30, 45))
BD_NAMES <- names(BD_BANDS)

# A fixed 6-channel signal: 20 s at 256 Hz, an offset of 4 uV, a 10 Hz sine
# that grows with the channel number, waves at 6.3 and 21.7 Hz and 60 small
# sines, so that every band has power.
bd_eeg <- function() {
  sr <- 256
  tt <- (0:(20 * sr - 1)) / sr
  x  <- t(sapply(1:6, function(c) {
    s <- 4 + (2 + c) * sin(2 * pi * 10 * tt + 0.3 * c) +
      3 * sin(2 * pi * 6.3 * tt + 0.5 * c) +
      1.5 * cos(2 * pi * 21.7 * tt + 0.1 * c)
    for (fr in 1:60) {
      s <- s + (0.2 + ((fr + c) %% 5) / 10) * sin(2 * pi * fr * 0.97 * tt + 0.3 * fr)
    }
    s
  }))
  ch <- c("Fz", "Cz", "Pz", "C3", "C4", "Oz")
  rownames(x) <- ch
  structure(list(data = x, channels = ch, sampling_rate = sr, times = tt,
                 events = data.frame()), class = "eeg")
}

# One channel, one sine: amplitude `amp` (uV) at `freq` Hz, `secs` seconds
bd_sine <- function(freq, amp, secs, sr) {
  tt <- (0:(secs * sr - 1)) / sr
  structure(list(data = matrix(amp * sin(2 * pi * freq * tt), 1L,
                               dimnames = list("Cz", NULL)),
                 channels = "Cz", sampling_rate = sr, times = tt,
                 events = data.frame()), class = "eeg")
}

# A flat PSD of 1 uV^2/Hz, one channel, points every `step` Hz up to 250 Hz
bd_flat <- function(step) {
  f <- seq(0, 250, by = step)
  structure(list(power = matrix(1, 1L, length(f), dimnames = list("Cz", NULL)),
                 frequencies = f, channels = "Cz", input_class = "eeg"),
            class = "eeg_spectrum")
}


# ============================================================================
# TEST SUITE 1: The default bands
# ============================================================================

test_that("the default bands are delta 0-4, theta 4-8, alpha 8-12, beta 12-30 and gamma 30-45 Hz", {
  expect_equal(eval(formals(eeg_band_power)$bands), BD_BANDS)
  bp <- eeg_band_power(bd_eeg(), verbose = FALSE)
  expect_equal(names(bp), c("channel", BD_NAMES))
  # the default call is the same as giving these bands
  expect_identical(bp, eeg_band_power(bd_eeg(), bands = BD_BANDS, verbose = FALSE))
})


# ============================================================================
# TEST SUITE 2: The default call gives the reference numbers
# ============================================================================

# Welch with the Hamming window and the other defaults (pieces of 2048
# samples, no overlap); the average of the PSD strictly inside each band.
test_that("eeg_band_power(measure = 'average') with the default bands equals the reference numbers", {
  ref <- list(
    delta = c(0.10390457906812575, 0.0936895223071738, 0.08054925161432679,
              0.06447079302120522, 0.10351339175896329, 0.10363184405631135),
    theta = c(1.2719956299281894, 1.2653496080636346, 1.2562577342122403,
              1.2446452011301283, 1.2303766424532994, 1.2717221351821617),
    alpha = c(1.2345735979940766, 2.181622624331968, 3.339005809322888,
              4.750899447097282, 6.409387422616844, 8.329877663049114),
    beta  = c(0.15202973522517585, 0.14645340999890752, 0.1524478095814632,
              0.1599321031921161, 0.1565756604835615, 0.15210565909490975),
    gamma = c(0.09367675677649819, 0.09536089062367152, 0.09741709985265147,
              0.09146553764860814, 0.0923942620034948, 0.09368828329333116)
  )
  bp <- eeg_band_power(bd_eeg(), measure = "average", window = "hamming",
                       verbose = FALSE)
  for (b in BD_NAMES) {
    expect_equal(bp[[b]], ref[[b]], tolerance = 1e-10, info = b)
  }
})


# ============================================================================
# TEST SUITE 3: Band edges on frequency points
# ============================================================================

# The points of the default Welch spectrum are sampling rate / 2048 apart, so
# 0.125, 0.25, 0.5 and 1 Hz at 256, 512, 1024 and 2048 Hz: every edge (0, 4,
# 8, 12, 30 and 45 Hz) is a whole number of steps from 0 Hz.
test_that("every default band edge sits on a frequency point at 256, 512, 1024 and 2048 Hz", {
  edges <- c(0, 4, 8, 12, 30, 45)
  for (sr in c(256, 512, 1024, 2048)) {
    f <- eeg_psd_welch(bd_sine(10, 1, 4096 / sr, sr), verbose = FALSE)$frequencies
    expect_equal(diff(f[1:2]), sr / 2048, tolerance = 1e-12, info = sr)
    on_point <- vapply(edges, function(e) any(abs(f - e) < 1e-9), logical(1))
    expect_true(all(on_point), info = paste(sr, "Hz"))
  }
})


# ============================================================================
# TEST SUITE 4: A flat PSD
# ============================================================================

test_that("a flat PSD of 1 uV^2/Hz gives every default band its full width", {
  widths <- c(delta = 4, theta = 4, alpha = 4, beta = 18, gamma = 15)
  for (step in c(0.25, 1)) {
    bp <- eeg_band_power(bd_flat(step), verbose = FALSE)
    expect_equal(unlist(bp[, BD_NAMES]), widths, tolerance = 1e-12,
                 info = paste("step", step))
  }
})


# ============================================================================
# TEST SUITE 5: Mains hum
# ============================================================================

# A 3 uV sine at 50 Hz has a power of 3^2 / 2 = 4.5 uV^2. It sits on a
# frequency point (Welch, 4 s pieces at 512 Hz), so all of it is at 49.75 to
# 50.25 Hz.
test_that("a 50 Hz hum is not in the default gamma (30-45 Hz) but is in gamma 30-100 Hz", {
  e <- bd_sine(50, 3, 4, 512)
  expect_lt(eeg_band_power(e, verbose = FALSE)$gamma, 1e-9)
  expect_equal(eeg_band_power(e, bands = list(gamma = c(30, 100)),
                              verbose = FALSE)$gamma, 4.5, tolerance = 1e-9)
})


# ============================================================================
# TEST SUITE 6: Slow drift
# ============================================================================

# A 40 uV sine at 0.1 Hz (power 800 uV^2) with Welch pieces of 20 s: exactly
# 2 cycles per piece, so the sine lies on points 0.05 Hz apart at 0.05, 0.1
# and 0.15 Hz.
test_that("a slow drift at 0.1 Hz is in the default delta (0-4 Hz) and not in delta 0.5-4 Hz", {
  e <- bd_sine(0.1, 40, 60, 100)
  expect_equal(eeg_band_power(e, window_length = 20, verbose = FALSE)$delta,
               800, tolerance = 1e-9)
  expect_lt(eeg_band_power(e, bands = list(delta = c(0.5, 4)),
                           window_length = 20, verbose = FALSE)$delta, 1e-9)
})


# ============================================================================
# TEST SUITE 7: Relative power of a flat PSD
# ============================================================================

# Flat PSD of 1 from 0 to 250 Hz: the five bands hold 4 + 4 + 4 + 18 + 15 =
# 45 uV^2 of the 250 uV^2 in all.
test_that("relative power of a flat PSD with the default bands: the shares of the widths", {
  widths <- c(delta = 4, theta = 4, alpha = 4, beta = 18, gamma = 15)
  sp <- bd_flat(0.25)
  by_bands <- eeg_band_power(sp, relative = TRUE, verbose = FALSE)
  by_all   <- eeg_band_power(sp, relative = TRUE, relative_to = "spectrum",
                             verbose = FALSE)
  expect_equal(unlist(by_bands[, BD_NAMES]), widths / 45, tolerance = 1e-12)
  expect_equal(unlist(by_all[, BD_NAMES]), widths / 250, tolerance = 1e-12)
})
