# ============================================================================
#                      Test File for time_frequency.R
# ============================================================================
#
# time_frequency.R will say WHEN each frequency appears in a signal. So far it
# holds one internal helper, .morlet_wavelets(), which makes the wavelets: a
# wave of one frequency multiplied by a bell curve, so that it fades in and out.
#
# Functions tested:
#   1. .morlet_wavelets()
#
# Test suites:
#   1. Input checks
#   2. Shape: one wavelet per frequency, and its length
#   3. Known answers: what every wavelet must look like
#   4. zero_mean
#   5. The number of cycles
#   6. Reference numbers
#
# The reference numbers in suite 6 (and the lengths in suite 2) were measured
# with the reference implementation in Python, so no test needs Python.
#
# Author: Christos Dalamarinis
# Date: Dec 2026
# ============================================================================

library(testthat)
library(eeganalysis)

# ============================================================================
# Shared test helpers
# ============================================================================

# The internal helper, reached through the package namespace.
morlet <- eeganalysis:::.morlet_wavelets

# The position of time 0 in a wavelet.
middle <- function(w) (length(w) + 1) / 2

# The biggest difference between two sets of complex numbers.
gap <- function(a, b) max(Mod(a - b))

# Chosen samples of one wavelet against the reference numbers.
expect_reference <- function(w, n, at, re, im) {
  expect_length(w, n)
  expect_lt(max(abs(Re(w[at]) - re)), 1e-12)
  expect_lt(max(abs(Im(w[at]) - im)), 1e-12)
}

# ============================================================================
# 1. Input checks
# ============================================================================

test_that("a sampling rate that is not one positive number is refused", {
  for (bad in list(0, -256, c(256, 512), NA_real_, Inf, "256")) {
    expect_error(morlet(bad, 10), "'sfreq'")
  }
})

test_that("frequencies of 0 or less, or no frequencies, are refused", {
  for (bad in list(0, -10, c(10, 0), numeric(0), NA_real_, Inf, "10")) {
    expect_error(morlet(256, bad), "'freqs'")
  }
})

test_that("a number of cycles of 0 or less is refused", {
  for (bad in list(0, -7, numeric(0), NA_real_, Inf, "7")) {
    expect_error(morlet(256, 10, n_cycles = bad), "'n_cycles'")
  }
})

test_that("the number of cycles must be one, or one for each frequency", {
  expect_error(morlet(256, c(8, 10, 12), n_cycles = c(3, 5)),
               "one number for each")
})

test_that("zero_mean must be TRUE or FALSE", {
  for (bad in list(NA, "yes", 1, c(TRUE, FALSE))) {
    expect_error(morlet(256, 10, zero_mean = bad), "'zero_mean'")
  }
})

# ============================================================================
# 2. Shape: one wavelet per frequency, and its length
# ============================================================================

test_that("one wavelet comes back for each frequency, in the order given", {
  ws <- morlet(256, c(30, 4, 10))
  expect_length(ws, 3)
  expect_identical(lengths(ws), c(95L, 713L, 285L))
  expect_identical(ws[[1]], morlet(256, 30)[[1]])
  expect_identical(ws[[3]], morlet(256, 10)[[1]])
})

test_that("one frequency gives a list holding one complex vector", {
  ws <- morlet(256, 10)
  expect_type(ws, "list")
  expect_length(ws, 1)
  expect_true(is.complex(ws[[1]]))
})

test_that("the length is odd and reaches 5 widths on each side", {
  for (sfreq in c(128, 500, 2048)) {
    for (f in c(2, 10, 45)) {
      sigma_t <- 7 / (2 * pi * f)
      one_side <- ceiling(5 * sigma_t * sfreq)      # samples, with time 0
      expect_length(morlet(sfreq, f)[[1]], 2 * one_side - 1)
    }
  }
})

# ============================================================================
# 3. Known answers: what every wavelet must look like
# ============================================================================

test_that("the middle sample is the largest and has no imaginary part", {
  w <- morlet(1000, 10)[[1]]
  expect_equal(which.max(Mod(w)), middle(w))
  expect_identical(Im(w[middle(w)]), 0)
  expect_gt(Re(w[middle(w)]), 0)
})

test_that("the two halves mirror each other", {
  for (nc in c(2, 7)) {
    w <- morlet(1000, 10, n_cycles = nc)[[1]]
    expect_lt(gap(rev(w), Conj(w)), 1e-12)
  }
})

test_that("the squared sizes of the samples add up to 2", {
  ws <- c(morlet(256, c(4, 10, 30)),
          morlet(1000, 10, n_cycles = 2),
          morlet(512, 30, n_cycles = 3, zero_mean = FALSE))
  for (w in ws) expect_equal(sum(Mod(w)^2), 2, tolerance = 1e-12)
})

test_that("without the shift, the size of the wavelet is the bell curve", {
  w <- morlet(1000, 10, zero_mean = FALSE)[[1]]
  t <- (seq_along(w) - middle(w)) / 1000
  sigma_t <- 7 / (2 * pi * 10)
  expect_lt(max(abs(Mod(w) / Mod(w[middle(w)]) - exp(-t^2 / (2 * sigma_t^2)))),
            1e-12)
})

test_that("the wave turns once in 1 / f seconds", {
  # 10 Hz at 1000 Hz sampling: one turn is 100 samples
  w <- morlet(1000, 10, zero_mean = FALSE)[[1]]
  m <- middle(w)
  expect_equal(Arg(w[m + 25]), pi / 2, tolerance = 1e-12)     # a quarter turn
  expect_equal(Re(w[m + 50]) / Mod(w[m + 50]), -1,
               tolerance = 1e-12)                             # half a turn
  expect_lt(abs(Arg(w[m + 100])), 1e-12)                      # a whole turn
})

test_that("the bell has practically died away at both ends", {
  w <- morlet(1000, 10)[[1]]
  expect_lt(Mod(w[1]) / Mod(w[middle(w)]), 1e-5)
  expect_lt(Mod(w[length(w)]) / Mod(w[middle(w)]), 1e-5)
})

# ============================================================================
# 4. zero_mean
# ============================================================================

test_that("with zero_mean the samples add up to nearly nothing", {
  share <- function(w) Mod(sum(w)) / sum(Mod(w))
  expect_lt(share(morlet(1000, 10, n_cycles = 2)[[1]]), 1e-5)
  expect_gt(share(morlet(1000, 10, n_cycles = 2, zero_mean = FALSE)[[1]]), 0.1)
})

test_that("zero_mean is TRUE unless it is switched off", {
  default <- morlet(512, 30, n_cycles = 2)[[1]]
  expect_identical(default,
                   morlet(512, 30, n_cycles = 2, zero_mean = TRUE)[[1]])
  expect_gt(gap(default,
                morlet(512, 30, n_cycles = 2, zero_mean = FALSE)[[1]]), 0.01)
})

test_that("at 7 cycles the shift is far too small to see", {
  expect_lt(gap(morlet(512, 30)[[1]],
                morlet(512, 30, zero_mean = FALSE)[[1]]), 1e-9)
})

# ============================================================================
# 5. The number of cycles
# ============================================================================

test_that("each frequency can have its own number of cycles", {
  ws <- morlet(250, c(8, 13), n_cycles = c(3, 5))
  expect_identical(ws[[1]], morlet(250, 8, n_cycles = 3)[[1]])
  expect_identical(ws[[2]], morlet(250, 13, n_cycles = 5)[[1]])
})

test_that("one number of cycles is used for every frequency", {
  expect_identical(morlet(250, c(8, 13), n_cycles = 3),
                   c(morlet(250, 8, n_cycles = 3),
                     morlet(250, 13, n_cycles = 3)))
})

# ============================================================================
# 6. Reference numbers
# ============================================================================
# For each setting: the length, and the samples at the first position, further
# in, just before the middle, the middle, just after it, and the last position.

test_that("reference: 256 Hz sampling, 10 Hz, 7 cycles", {
  expect_reference(
    morlet(256, 10)[[1]], 285,
    at = c(1, 72, 140, 143, 148, 285),
    re = c(-7.8822993190388376e-07, 0.0013165843338866761, 0.14656674001355099,
           0.19890626442470824, 0.065987627980949273, -7.8822993190388376e-07),
    im = c(2.3910693575736114e-07, 0.0088756906259971503, -0.1328403498877524,
           0, 0.1844230655200417, -2.3910693575736114e-07))
})

test_that("reference: 1000 Hz sampling, 4 Hz, 3 cycles", {
  expect_reference(
    morlet(1000, 4, n_cycles = 3)[[1]], 1193,
    at = c(1, 299, 594, 597, 602, 1193),
    re = c(-2.8432832567204919e-07, 0.0014896213242475617, 0.095946869335900575,
           0.096253715236390994, 0.095402466480514189, -2.8432832567204919e-07),
    im = c(-2.5013671968203013e-07, -0.0040306536330607318,
           -0.0073296200731786335, 0, 0.012188613741793043,
           2.5013671968203013e-07))
})

test_that("reference: 512 Hz sampling, 30 Hz, 2 cycles, without the shift", {
  expect_reference(
    morlet(512, 30, n_cycles = 2, zero_mean = FALSE)[[1]], 55,
    at = c(1, 14, 25, 28, 33, 55),
    re = c(-1.7153293097357252e-06, 0.0070398370666485766, 0.17593159388764984,
           0.45575150647379797, -0.079583535760829965, -1.7153293097357252e-06),
    im = c(9.7172205134355656e-07, 0.014884484903514756, -0.34951604784788154,
           0, 0.28757794611636484, -9.7172205134355656e-07))
})

test_that("reference: 512 Hz sampling, 30 Hz, 2 cycles, with the shift", {
  expect_reference(
    morlet(512, 30, n_cycles = 2)[[1]], 55,
    at = c(1, 14, 25, 28, 33, 55),
    re = c(-2.0679339720845095e-06, 0.0050197664313656291, 0.12829838938940197,
           0.4111300139407541, -0.12515860767146045, -2.0679339720845095e-06),
    im = c(1.0137839020472354e-06, 0.015528773031943211, -0.36464515992554886,
           0, 0.30002601253462963, -1.0137839020472354e-06))
})

test_that("reference: two frequencies with their own numbers of cycles", {
  ws <- morlet(250, c(8, 13), n_cycles = c(3, 5))
  expect_reference(ws[[1]], 149, at = c(75, 79),
                   re = c(0.2722466190322092, 0.1812754214855512),
                   im = c(0, 0.19130526811538681))
  expect_reference(ws[[2]], 153, at = c(77, 81),
                   re = c(0.27153918998183674, 0.068449326866363597),
                   im = c(0, 0.25333647387780794))
})
