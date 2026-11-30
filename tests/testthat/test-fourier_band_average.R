# ============================================================================
#        Test File for eeg_band_power(measure = "average")
# ============================================================================
#
# eeg_band_power() can turn a band into one number in two ways:
#
#   measure = "total"   (default) the area under the PSD between the band
#                       edges, in uV^2: how much power the band holds.
#   measure = "average" the plain average of the PSD values at the frequency
#                       points strictly inside the band (a point exactly on an
#                       edge is left out), in uV^2/Hz: how high the PSD is,
#                       on average, inside the band. This is the number the
#                       reference implementation colours its band maps with.
#
# The reference numbers below come from the band-map code of the reference
# implementation (version 1.12.1, the step that turns a PSD into one number
# per band and channel, with its defaults: no dB, no normalisation), computed
# on data that is rebuilt here exactly (no random numbers).
#
# Test suites:
#   1. A PSD written by hand: the averages equal the reference numbers
#   2. From a signal (Welch, Hamming window): the averages equal the
#      reference numbers
#   3. Which frequency points are used: strictly inside the band only
#   4. Total and average of a 20 uV sine: the total stays 200 uV^2, the
#      average depends on the width of the band
#   5. The default is still the total; errors; printed units; evoked input
#
# Author: Christos Dalamarinis
# Date: Nov 2026
# ============================================================================

library(testthat)
library(eeganalysis)

# A PSD written by hand: 4 channels, 0 to 50 Hz in steps of 0.25 Hz, a wavy
# floor plus a peak at 10 Hz that grows with the channel number.
band_avg_spectrum <- function() {
  k <- 0:200
  f <- k * 0.25
  p <- t(sapply(1:4, function(c) {
    c * (1 + 0.5 * cos(0.37 * k + c)) + 5 * c * exp(-(f - 10)^2 / 2)
  }))
  rownames(p) <- c("A1", "A2", "A3", "A4")
  structure(list(power = p, frequencies = f, channels = rownames(p),
                 input_class = "eeg"), class = "eeg_spectrum")
}

# A fixed 6-channel signal: 20 s at 256 Hz, an offset of 4 uV, a 10 Hz sine
# that grows with the channel number, waves at 6.3 and 21.7 Hz and 60 small
# sines, so that every band has power.
BA_SR <- 256
band_avg_eeg <- function() {
  n  <- 20 * BA_SR
  tt <- (0:(n - 1)) / BA_SR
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
  structure(list(data = x, channels = ch, sampling_rate = BA_SR, times = tt,
                 events = data.frame()), class = "eeg")
}

# 60 s of a 20 uV sine at 10 Hz (512 Hz): its power is 20^2 / 2 = 200 uV^2
band_avg_sine <- function() {
  sr <- 512
  tt <- (0:(60 * sr - 1)) / sr
  structure(list(data = matrix(20 * sin(2 * pi * 10 * tt), 1L,
                               dimnames = list("Cz", NULL)),
                 channels = "Cz", sampling_rate = sr, times = tt,
                 events = data.frame()), class = "eeg")
}


# ============================================================================
# TEST SUITE 1: A PSD written by hand
# ============================================================================

# Band edges on frequency points (8 and 13 Hz are points of the 0.25 Hz grid)
# and between them (8.1 and 12.9 Hz); "mid" uses the same points as "alpha",
# because the points exactly on 8 and 13 Hz are left out.
test_that("eeg_band_power(measure = 'average') equals the reference numbers on a hand-made PSD", {
  bands <- list(delta = c(0.5, 4), theta = c(4, 8), alpha = c(8, 13),
                beta = c(13, 30), gamma = c(30, 100), mid = c(8.1, 12.9))
  ref <- list(
    delta = c(0.9475888548932858, 2.1626783128599483, 3.4209198423476477,
              4.281107277187804),
    theta = c(0.9970181754653803, 2.095732834769796, 3.316803343741098,
              4.468565010829875),
    alpha = c(3.5891755447610487, 7.081109774122456, 10.512980225015303,
              14.055196393556358),
    beta  = c(0.9994988973747354, 2.01153537632301, 3.0219857185460817,
              4.010985925013154),
    gamma = c(0.9794250215881235, 2.006622072289117, 3.0724586980179365,
              4.091154793073217),
    mid   = c(3.5891755447610487, 7.081109774122456, 10.512980225015303,
              14.055196393556358)
  )
  bp <- eeg_band_power(band_avg_spectrum(), bands = bands,
                       measure = "average", verbose = FALSE)
  expect_equal(bp$channel, c("A1", "A2", "A3", "A4"))
  for (b in names(bands)) {
    expect_equal(bp[[b]], ref[[b]], tolerance = 1e-12, info = b)
  }
})


# ============================================================================
# TEST SUITE 2: From a signal
# ============================================================================

# Welch with the Hamming window and the other defaults (pieces of 2048
# samples, no overlap), bands 0-4, 4-8, 8-12, 12-30 and 30-45 Hz.
test_that("eeg_band_power(measure = 'average') equals the reference numbers from a signal", {
  bands <- list(delta = c(0, 4), theta = c(4, 8), alpha = c(8, 12),
                beta = c(12, 30), gamma = c(30, 45))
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
  bp <- eeg_band_power(band_avg_eeg(), bands = bands, measure = "average",
                       window = "hamming", verbose = FALSE)
  for (b in names(bands)) {
    expect_equal(bp[[b]], ref[[b]], tolerance = 1e-10, info = b)
  }
})


# ============================================================================
# TEST SUITE 3: Which frequency points are used
# ============================================================================

test_that("eeg_band_power(measure = 'average') uses only the points strictly inside the band", {
  spec <- band_avg_spectrum()
  f    <- spec$frequencies
  p    <- spec$power[1L, ]
  bp   <- eeg_band_power(spec, bands = list(alpha = c(8, 13)),
                         measure = "average", verbose = FALSE)
  # 8.25, 8.5, ..., 12.75 Hz: 19 points, 8 and 13 Hz left out
  inside <- f > 8 & f < 13
  expect_equal(sum(inside), 19L)
  expect_equal(bp$alpha[1L], mean(p[inside]), tolerance = 1e-14)
  expect_false(isTRUE(all.equal(bp$alpha[1L], mean(p[f >= 8 & f <= 13]))))
})

test_that("eeg_band_power(measure = 'average') gives NA for a band with no point inside it", {
  bp <- eeg_band_power(band_avg_spectrum(),
                       bands = list(none = c(10.1, 10.2), one = c(10.1, 10.3)),
                       measure = "average", verbose = FALSE)
  expect_true(all(is.na(bp$none)))
  # one point inside (10.25 Hz): the average is that point's value
  expect_equal(bp$one, unname(band_avg_spectrum()$power[, 42L]),
               tolerance = 1e-14)
})


# ============================================================================
# TEST SUITE 4: Total and average of a 20 uV sine
# ============================================================================

# The sine sits on a frequency point (Welch, 4 s pieces, points 0.25 Hz
# apart), so its whole power, 200 uV^2, is inside the band. The total is
# 200 uV^2 for 8-13 and for 8-12 Hz; the average is that power shared over
# the points strictly inside: 200 / (19 x 0.25) = 800 / 19 for 8-13 Hz and
# 200 / (15 x 0.25) = 800 / 15 for 8-12 Hz.
test_that("eeg_band_power(): the total of a sine stays 200 uV^2, the average depends on the band width", {
  e <- band_avg_sine()
  for (b in list(c(8, 13), c(8, 12))) {
    tot <- eeg_band_power(e, bands = list(a = b), verbose = FALSE)$a
    expect_equal(tot, 200, tolerance = 1e-9, info = paste(b, collapse = "-"))
  }
  avg13 <- eeg_band_power(e, bands = list(a = c(8, 13)), measure = "average",
                          verbose = FALSE)$a
  avg12 <- eeg_band_power(e, bands = list(a = c(8, 12)), measure = "average",
                          verbose = FALSE)$a
  expect_equal(avg13, 800 / 19, tolerance = 1e-9)
  expect_equal(avg12, 800 / 15, tolerance = 1e-9)
})


# ============================================================================
# TEST SUITE 5: Default, errors, printed units, evoked input
# ============================================================================

test_that("eeg_band_power(): the default is still the total", {
  e <- band_avg_eeg()
  expect_identical(eeg_band_power(e, verbose = FALSE),
                   eeg_band_power(e, measure = "total", verbose = FALSE))
})

test_that("eeg_band_power(): relative = TRUE with measure = 'average' stops with a clear message", {
  expect_error(
    eeg_band_power(band_avg_spectrum(), relative = TRUE, measure = "average",
                   verbose = FALSE),
    "relative = TRUE needs measure = \"total\"", fixed = TRUE)
  expect_error(
    eeg_band_power(band_avg_spectrum(), measure = "mean", verbose = FALSE),
    "should be one of")
})

test_that("eeg_band_power(): the printed table names the measure and its unit", {
  spec <- band_avg_spectrum()
  out_avg <- capture.output(
    eeg_band_power(spec, bands = list(alpha = c(8, 13)), measure = "average"))
  out_tot <- capture.output(
    eeg_band_power(spec, bands = list(alpha = c(8, 13))))
  expect_true(any(grepl("(average, uV^2/Hz)", out_avg, fixed = TRUE)))
  expect_true(any(grepl("(total, uV^2)", out_tot, fixed = TRUE)))
})

test_that("eeg_band_power(measure = 'average') works for eeg_evoked input", {
  e  <- band_avg_sine()
  ev <- structure(list(evoked = list(cond1 = e$data), conditions = "cond1",
                       channels = "Cz", sampling_rate = e$sampling_rate,
                       times = e$times), class = "eeg_evoked")
  bp <- eeg_band_power(ev, bands = list(a = c(8, 13)), measure = "average",
                       verbose = FALSE)
  expect_named(bp, "cond1")
  expect_equal(bp$cond1$a, 800 / 19, tolerance = 1e-9)
})
