# ============================================================================
#        Test File for the band edges of eeg_band_power(measure = "total")
# ============================================================================
#
# A PSD has values only at fixed frequency points (for example every 1.25 Hz).
# A band edge often falls between two points. eeg_band_power() lets each
# point stand for the stretch of frequencies around it (from half way to the
# point below to half way to the point above) and adds up, for every point,
# its PSD value x the part of its stretch that lies inside the band.
#
# Example, points every 1.25 Hz, theta 4-8 Hz:
#   point 3.75 Hz  stands for 3.125-4.375 Hz  ->  0.375 Hz inside theta
#   point 5    Hz  stands for 4.375-5.625 Hz  ->  1.25  Hz inside
#   point 6.25 Hz  stands for 5.625-6.875 Hz  ->  1.25  Hz inside
#   point 7.5  Hz  stands for 6.875-8.125 Hz  ->  1.125 Hz inside
#                                                 together 4 Hz, the whole band
# Adding up only from the first point inside the band (5 Hz) to the last one
# (7.5 Hz) would cover 5-7.5 Hz: theta 2.5 instead of 4 for a flat PSD of 1.
#
# Test suites:
#   1. A flat PSD: every band gives its full width
#   2. The theta example above, value by value
#   3. Bands that touch add up to the joined band (nothing lost or doubled)
#   4. Edges on frequency points: the same numbers as the trapezoids
#   5. Uneven frequency points, narrow bands, bands outside the PSD
#   6. From a signal: a 20 uV sine at 7.5 Hz, points every 1.25 Hz
#   7. Relative power of a flat PSD: the shares of the band widths
#
# Author: Christos Dalamarinis
# Date: Dec 2026
# ============================================================================

library(testthat)
library(eeganalysis)

# A spectrum object made from given frequencies and PSD values (one channel)
band_edge_spectrum <- function(f, p) {
  structure(list(power = matrix(p, 1L, dimnames = list("Cz", NULL)),
                 frequencies = f, channels = "Cz", input_class = "eeg"),
            class = "eeg_spectrum")
}

# Points every 1.25 Hz from 0 to 125 Hz, so of the default band edges (0, 4,
# 8, 12, 30 and 45 Hz) only 0, 30 and 45 Hz sit on a point; 4, 8 and 12 Hz
# fall between two points
BE_F <- seq(0, 125, by = 1.25)

# A wavy PSD on those points, so that every point has a different value
BE_P <- 1 + 0.5 * cos(0.37 * seq_along(BE_F))

BE_BANDS <- c("delta", "theta", "alpha", "beta", "gamma")


# ============================================================================
# TEST SUITE 1: A flat PSD
# ============================================================================

test_that("eeg_band_power(): a flat PSD gives every band its full width", {
  # 1 uV^2/Hz everywhere: the total of a band is its width in Hz
  bp <- eeg_band_power(band_edge_spectrum(BE_F, rep(1, length(BE_F))),
                       verbose = FALSE)
  expect_equal(unlist(bp[, BE_BANDS]),
               c(delta = 4, theta = 4, alpha = 4, beta = 18, gamma = 15),
               tolerance = 1e-12)

  # Points every 1 Hz (Welch with its default pieces at 2048 Hz) and a band
  # edge between two points: delta from 0.5 Hz (the band that was the default
  # before) starts between the points at 0 and 1 Hz
  f1 <- 0:120
  bp1 <- eeg_band_power(band_edge_spectrum(f1, rep(1, length(f1))),
                        bands = list(delta = c(0.5, 4)), verbose = FALSE)
  expect_equal(bp1$delta, 3.5, tolerance = 1e-12)
})


# ============================================================================
# TEST SUITE 2: The theta example, value by value
# ============================================================================

test_that("eeg_band_power(): theta 4-8 Hz with points every 1.25 Hz uses 0.375, 1.25, 1.25 and 1.125 Hz", {
  p_at <- function(f0) BE_P[abs(BE_F - f0) < 1e-9]
  by_hand <- 0.375 * p_at(3.75) + 1.25 * p_at(5) + 1.25 * p_at(6.25) +
    1.125 * p_at(7.5)
  bp <- eeg_band_power(band_edge_spectrum(BE_F, BE_P),
                       bands = list(theta = c(4, 8)), verbose = FALSE)
  expect_equal(bp$theta, by_hand, tolerance = 1e-14)

  # not the area from the first point inside (5 Hz) to the last (7.5 Hz)
  inside <- BE_F >= 4 & BE_F <= 8
  ff <- BE_F[inside]
  pp <- BE_P[inside]
  old_way <- sum(diff(ff) * (head(pp, -1L) + tail(pp, -1L)) / 2)
  expect_false(isTRUE(all.equal(bp$theta, old_way)))
})


# ============================================================================
# TEST SUITE 3: Bands that touch add up
# ============================================================================

test_that("eeg_band_power(): bands that touch add up to the joined band", {
  spec <- band_edge_spectrum(BE_F, BE_P)

  # the five default bands together = one band from 0 to 45 Hz
  bp  <- eeg_band_power(spec, verbose = FALSE)
  joined <- eeg_band_power(spec, bands = list(all = c(0, 45)),
                           verbose = FALSE)$all
  expect_equal(sum(unlist(bp[, BE_BANDS])), joined, tolerance = 1e-13)

  # a split between two points (10.6 Hz): low + high = the whole alpha band
  split <- eeg_band_power(spec, bands = list(low = c(8, 10.6),
                                             high = c(10.6, 12),
                                             alpha = c(8, 12)),
                          verbose = FALSE)
  expect_equal(split$low + split$high, split$alpha, tolerance = 1e-13)
})


# ============================================================================
# TEST SUITE 4: Edges on frequency points
# ============================================================================

# Points every 0.25 Hz (Welch with its default pieces at 512 Hz): every
# default band edge sits on a point, and the total equals the area made of
# trapezoids between neighbouring points, from edge to edge.
test_that("eeg_band_power(): with edges on frequency points the total equals the trapezoids", {
  f <- seq(0, 120, by = 0.25)
  p <- 1 + 0.5 * cos(0.37 * seq_along(f)) + 5 * exp(-(f - 10)^2 / 2)
  trapezoids <- function(lo, hi) {
    inside <- f >= lo & f <= hi
    ff <- f[inside]
    pp <- p[inside]
    sum(diff(ff) * (head(pp, -1L) + tail(pp, -1L)) / 2)
  }
  bp <- eeg_band_power(band_edge_spectrum(f, p), verbose = FALSE)
  expect_equal(unlist(bp[, BE_BANDS]),
               c(delta = trapezoids(0, 4), theta = trapezoids(4, 8),
                 alpha = trapezoids(8, 12), beta = trapezoids(12, 30),
                 gamma = trapezoids(30, 45)),
               tolerance = 1e-13)
})


# ============================================================================
# TEST SUITE 5: Uneven points, narrow bands, bands outside the PSD
# ============================================================================

test_that("eeg_band_power(): uneven frequency points use half way to each neighbour", {
  # points 0, 1, 2, 4, 5, 6 Hz: the point at 2 Hz stands for 1.5-3 Hz, the
  # point at 4 Hz for 3-4.5 Hz; the band 1.5-4.5 Hz gets 1.5 Hz of each
  f <- c(0, 1, 2, 4, 5, 6)
  p <- c(3, 5, 7, 11, 13, 17)
  bp <- eeg_band_power(band_edge_spectrum(f, p),
                       bands = list(b = c(1.5, 4.5)), verbose = FALSE)
  expect_equal(bp$b, 1.5 * 7 + 1.5 * 11, tolerance = 1e-14)
})

test_that("eeg_band_power(): a band between two points gets the nearest point's value x its width", {
  # 10.1-10.2 Hz lies inside the stretch of the point at 10 Hz (9.375-10.625)
  bp <- eeg_band_power(band_edge_spectrum(BE_F, BE_P),
                       bands = list(narrow = c(10.1, 10.2)), verbose = FALSE)
  expect_equal(bp$narrow, 0.1 * BE_P[BE_F == 10], tolerance = 1e-12)
})

test_that("eeg_band_power(): bands outside the PSD give NA, bands past its end stop there", {
  f <- seq(0, 50, by = 0.25)
  p <- 1 + 0.5 * cos(0.37 * seq_along(f))
  spec <- band_edge_spectrum(f, p)
  bp <- eeg_band_power(spec, bands = list(outside = c(60, 80),
                                          touch = c(50, 60),
                                          past = c(30, 100),
                                          to_end = c(30, 50)),
                       verbose = FALSE)
  expect_true(is.na(bp$outside))
  # 50-60 Hz only touches the last point (50 Hz), whose stretch ends at
  # 50 Hz: nothing of the band is covered, so NA (not 0)
  expect_true(is.na(bp$touch))
  expect_equal(bp$past, bp$to_end, tolerance = 1e-14)

  # a missing value outside the band does not reach the band
  p_na <- p
  p_na[f == 40] <- NA
  bp_na <- eeg_band_power(band_edge_spectrum(f, p_na),
                          bands = list(theta = c(4, 8)), verbose = FALSE)
  bp_ok <- eeg_band_power(spec, bands = list(theta = c(4, 8)), verbose = FALSE)
  expect_equal(bp_na$theta, bp_ok$theta, tolerance = 1e-14)
})


# ============================================================================
# TEST SUITE 6: From a signal
# ============================================================================

# A 20 uV sine at 7.5 Hz (power 20^2 / 2 = 200 uV^2), 500 Hz, Welch pieces of
# 0.8 s (400 samples, points every 1.25 Hz, Hann window). Each piece holds
# exactly 6 cycles, so the sine lands on the points at 6.25, 7.5 and 8.75 Hz
# with 1/6, 2/3 and 1/6 of its power. The 7.5 Hz point stands for
# 6.875-8.125 Hz: 1.125 Hz of it lies in theta (4-8), 0.125 Hz in alpha
# (8-13). So theta = 200/6 + 0.9 x 400/3 = 460/3 and alpha = 0.1 x 400/3 +
# 200/6 = 140/3, together the whole 200 uV^2.
test_that("eeg_band_power(): a sine next to a band edge is shared between the bands and nothing is lost", {
  sr <- 500
  tt <- (0:(60 * sr - 1)) / sr
  e  <- structure(list(data = matrix(20 * sin(2 * pi * 7.5 * tt), 1L,
                                     dimnames = list("Cz", NULL)),
                       channels = "Cz", sampling_rate = sr, times = tt,
                       events = data.frame()), class = "eeg")
  bp <- eeg_band_power(e, bands = list(theta = c(4, 8), alpha = c(8, 13)),
                       window_length = 0.8, verbose = FALSE)
  expect_equal(bp$theta, 460 / 3, tolerance = 1e-9)
  expect_equal(bp$alpha, 140 / 3, tolerance = 1e-9)
  expect_equal(bp$theta + bp$alpha, 200, tolerance = 1e-9)
})


# ============================================================================
# TEST SUITE 7: Relative power of a flat PSD
# ============================================================================

test_that("eeg_band_power(relative = TRUE): a flat PSD gives the shares of the band widths", {
  bp <- eeg_band_power(band_edge_spectrum(BE_F, rep(1, length(BE_F))),
                       relative = TRUE, verbose = FALSE)
  widths <- c(delta = 4, theta = 4, alpha = 4, beta = 18, gamma = 15)
  expect_equal(unlist(bp[, BE_BANDS]), widths / sum(widths),
               tolerance = 1e-12)
})
