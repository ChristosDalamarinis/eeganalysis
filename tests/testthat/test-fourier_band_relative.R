# ============================================================================
#        Test File for eeg_band_power(relative = TRUE, relative_to = ...)
# ============================================================================
#
# A relative band power is the total of a band divided by another total.
# relative_to says which other total:
#   "bands"    (default) the sum of the totals of the bands that were asked
#              for, so the shares of the bands add up to 1
#   "spectrum" the total power of the whole spectrum, from its first to its
#              last frequency, so the power outside the bands counts too and
#              the shares add up to less than 1
#
# The made-up round numbers used in the help of eeg_band_power() (one channel,
# how much of all the power sits in each place, out of 100):
#   below 0.5 Hz 3 | delta 17 | theta 6 | alpha 48 | beta 7 | gamma 11 |
#   above 100 Hz 8
#   "bands":    17 + 6 + 48 + 7 + 11 = 89, alpha = 48 / 89  = about 0.54
#   "spectrum": the total is 100,          alpha = 48 / 100 = 0.48
#
# Test suites:
#   1. The made-up numbers above, band by band
#   2. The total of "bands" depends on the bands asked for; "spectrum" does not
#   3. Slow drift below 0.5 Hz: "bands" barely moves, "spectrum" drops
#   4. The whole spectrum is the range of the spectrum (fmax limits it)
#   5. Bands that overlap give a warning with "bands" only
#   6. relative_to without relative = TRUE is ignored, with a warning
#   7. From signals: Welch spectra, and evoked input (power outside the bands)
#   8. The printed table says which total was used
#
# Author: Christos Dalamarinis
# Date: Dec 2026
# ============================================================================

library(testthat)
library(eeganalysis)

# Points every 0.5 Hz from 0.25 to 249.75 Hz. Every default band edge (0.5, 4,
# 8, 13, 30, 100 Hz) lies half way between two points, so the stretch that each
# point stands for lies wholly inside one place, and the total of each place is
# exactly the number given for it.
REL_F      <- seq(0.25, 249.75, by = 0.5)
REL_EDGES  <- c(0.25, 0.5, 4, 8, 13, 30, 100, 249.75)   # the 7 places
REL_BANDS  <- c("delta", "theta", "alpha", "beta", "gamma")
REL_TOTALS <- c(3, 17, 6, 48, 7, 11, 8)                  # below ... above

# A spectrum object (one channel) whose power in the 7 places is `totals`;
# fmax cuts the spectrum off (points at or above it are left out)
rel_spectrum <- function(totals = REL_TOTALS, fmax = Inf) {
  place <- cut(REL_F, c(0, 0.5, 4, 8, 13, 30, 100, Inf), labels = FALSE)
  p     <- (totals / diff(REL_EDGES))[place]
  keep  <- REL_F < fmax
  structure(list(power = matrix(p[keep], 1L, dimnames = list("Cz", NULL)),
                 frequencies = REL_F[keep], channels = "Cz",
                 input_class = "eeg"),
            class = "eeg_spectrum")
}

# The area under a PSD made of trapezoids between neighbouring points (the
# total of the whole spectrum, worked out in another way)
rel_trapezoids <- function(f, p) sum(diff(f) * (head(p, -1L) + tail(p, -1L)) / 2)

# The relative band powers of one channel, as a named vector (one per band)
shares <- function(spec, ...) {
  unlist(eeg_band_power(spec, relative = TRUE, verbose = FALSE, ...)[, -1L, drop = FALSE])
}


# ============================================================================
# TEST SUITE 1: The made-up numbers, band by band
# ============================================================================

test_that("eeg_band_power(): the made-up spectrum gives the totals 17, 6, 48, 7 and 11", {
  bp <- eeg_band_power(rel_spectrum(), verbose = FALSE)
  expect_equal(unlist(bp[, REL_BANDS]),
               c(delta = 17, theta = 6, alpha = 48, beta = 7, gamma = 11),
               tolerance = 1e-12)
  # and the whole spectrum holds 100, worked out as trapezoids
  sp <- rel_spectrum()
  expect_equal(rel_trapezoids(sp$frequencies, sp$power[1L, ]), 100,
               tolerance = 1e-12)
})

test_that("relative_to = 'bands' divides by 89, so alpha is 48 / 89 and the shares add up to 1", {
  sh <- shares(rel_spectrum(), relative_to = "bands")
  expect_equal(sh, c(delta = 17, theta = 6, alpha = 48, beta = 7, gamma = 11) / 89,
               tolerance = 1e-12)
  expect_equal(sh[["alpha"]], 0.5393, tolerance = 1e-4)
  expect_equal(sum(sh), 1, tolerance = 1e-12)
})

test_that("relative_to = 'spectrum' divides by 100, so alpha is 0.48 and the shares add up to 0.89", {
  sh <- shares(rel_spectrum(), relative_to = "spectrum")
  expect_equal(sh, c(delta = 0.17, theta = 0.06, alpha = 0.48, beta = 0.07,
                     gamma = 0.11), tolerance = 1e-12)
  expect_equal(sum(sh), 0.89, tolerance = 1e-12)
})

test_that("relative = TRUE without relative_to is the same as relative_to = 'bands'", {
  expect_identical(eeg_band_power(rel_spectrum(), relative = TRUE, verbose = FALSE),
                   eeg_band_power(rel_spectrum(), relative = TRUE,
                                  relative_to = "bands", verbose = FALSE))
})

test_that("if the bands cover the whole spectrum, both choices give the same shares", {
  # 0-100 Hz holds 3 + 17 + 6 + 48 + 7 + 11 = 92, above 100 Hz holds 8
  # (a band reaching past the last frequency of the spectrum stops there)
  two <- list(low = c(0, 100), high = c(100, 300))
  by_bands    <- shares(rel_spectrum(), bands = two, relative_to = "bands")
  by_spectrum <- shares(rel_spectrum(), bands = two, relative_to = "spectrum")
  expect_equal(by_bands, c(low = 0.92, high = 0.08), tolerance = 1e-12)
  expect_equal(by_spectrum, by_bands, tolerance = 1e-12)
})


# ============================================================================
# TEST SUITE 2: Which bands are asked for
# ============================================================================

test_that("only alpha and beta: 'bands' gives 48 / 55 = 0.87, 'spectrum' still 0.48", {
  ab <- list(alpha = c(8, 13), beta = c(13, 30))
  b  <- eeg_band_power(rel_spectrum(), bands = ab, relative = TRUE,
                       verbose = FALSE)
  s  <- eeg_band_power(rel_spectrum(), bands = ab, relative = TRUE,
                       relative_to = "spectrum", verbose = FALSE)
  expect_equal(b$alpha, 48 / 55, tolerance = 1e-12)
  expect_equal(b$beta, 7 / 55, tolerance = 1e-12)
  expect_equal(s$alpha, 0.48, tolerance = 1e-12)
  expect_equal(s$beta, 0.07, tolerance = 1e-12)
})

test_that("one band alone: 'bands' always gives 1, 'spectrum' gives its share of all power", {
  one <- list(alpha = c(8, 13))
  expect_equal(eeg_band_power(rel_spectrum(), bands = one, relative = TRUE,
                              verbose = FALSE)$alpha, 1, tolerance = 1e-12)
  expect_equal(eeg_band_power(rel_spectrum(), bands = one, relative = TRUE,
                              relative_to = "spectrum", verbose = FALSE)$alpha,
               0.48, tolerance = 1e-12)
})


# ============================================================================
# TEST SUITE 3: Slow drift below 0.5 Hz
# ============================================================================

test_that("300 instead of 3 below 0.5 Hz: 'bands' does not move, 'spectrum' drops to 48 / 397", {
  drift <- rel_spectrum(c(300, 17, 6, 48, 7, 11, 8))
  expect_equal(shares(drift, relative_to = "bands")[["alpha"]], 48 / 89,
               tolerance = 1e-12)
  expect_equal(shares(drift, relative_to = "spectrum")[["alpha"]], 48 / 397,
               tolerance = 1e-12)
})


# ============================================================================
# TEST SUITE 4: The whole spectrum is the range of the spectrum
# ============================================================================

test_that("a spectrum cut off at 45 Hz: the whole is what is left (power up to 45 Hz)", {
  sp    <- rel_spectrum(fmax = 45)
  whole <- rel_trapezoids(sp$frequencies, sp$power[1L, ])
  expect_lt(whole, 100)
  sh <- shares(sp, relative_to = "spectrum")
  expect_equal(sh[["alpha"]], 48 / whole, tolerance = 1e-12)
  expect_equal(sh[["delta"]], 17 / whole, tolerance = 1e-12)
  # gamma 30-100 Hz is counted up to the last frequency (44.75 Hz) only
  expect_equal(sh[["gamma"]],
               eeg_band_power(sp, bands = list(gamma = c(30, 100)),
                              verbose = FALSE)$gamma / whole,
               tolerance = 1e-12)
  # "bands" is not affected by the range: the five bands still add up to 1
  expect_equal(sum(shares(sp, relative_to = "bands")), 1, tolerance = 1e-12)
})

test_that("a missing value in the PSD makes every share of that channel missing with 'spectrum'", {
  sp <- rel_spectrum()
  sp$power[1L, 100L] <- NA
  expect_true(all(is.na(shares(sp, relative_to = "spectrum"))))
})


# ============================================================================
# TEST SUITE 5: Bands that overlap
# ============================================================================

test_that("overlapping bands give a warning with 'bands' that names them", {
  ov <- list(alpha = c(8, 13), upper_alpha = c(10, 13), beta = c(13, 30))
  expect_warning(
    res <- eeg_band_power(rel_spectrum(), bands = ov, relative = TRUE,
                          verbose = FALSE),
    "alpha (8-13 Hz) and upper_alpha (10-13 Hz)", fixed = TRUE)
  # the overlapping part (10-13 Hz holds 28.8) is counted twice in the total
  expect_equal(res$alpha, 48 / (48 + 28.8 + 7), tolerance = 1e-12)
  expect_equal(res$upper_alpha, 28.8 / (48 + 28.8 + 7), tolerance = 1e-12)
})

test_that("one warning names every pair of overlapping bands", {
  ov <- list(a = c(4, 8), b = c(6, 12), c = c(10, 20), d = c(30, 40))
  w <- NULL
  withCallingHandlers(
    eeg_band_power(rel_spectrum(), bands = ov, relative = TRUE, verbose = FALSE),
    warning = function(cnd) { w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning") })
  expect_length(w, 1L)
  expect_match(w, "a (4-8 Hz) and b (6-12 Hz); b (6-12 Hz) and c (10-20 Hz)",
               fixed = TRUE)
  expect_false(grepl("d (30-40 Hz)", w, fixed = TRUE))
})

test_that("a band that holds other bands overlaps each of them, also when they are not next to it in the list", {
  # wide (4-30 Hz) holds alpha (8-13 Hz) and beta (13-30 Hz); alpha and beta
  # only touch each other. wide and beta are not neighbours in the list.
  nested <- list(wide = c(4, 30), alpha = c(8, 13), beta = c(13, 30))
  expect_warning(
    eeg_band_power(rel_spectrum(), bands = nested, relative = TRUE,
                   verbose = FALSE),
    "wide (4-30 Hz) and alpha (8-13 Hz); wide (4-30 Hz) and beta (13-30 Hz)",
    fixed = TRUE)
})

test_that("bands that only touch, the default bands, give no warning", {
  expect_no_warning(eeg_band_power(rel_spectrum(), relative = TRUE,
                                   verbose = FALSE))
  expect_no_warning(eeg_band_power(rel_spectrum(), relative = TRUE,
                                   relative_to = "bands", verbose = FALSE))
})

test_that("no warning for overlapping bands with 'spectrum', without relative, or for one band", {
  ov <- list(alpha = c(8, 13), upper_alpha = c(10, 13))
  expect_no_warning(eeg_band_power(rel_spectrum(), bands = ov, relative = TRUE,
                                   relative_to = "spectrum", verbose = FALSE))
  expect_no_warning(eeg_band_power(rel_spectrum(), bands = ov, verbose = FALSE))
  expect_no_warning(eeg_band_power(rel_spectrum(), bands = ov["alpha"],
                                   relative = TRUE, verbose = FALSE))
  # with 'spectrum' every band is divided by the same total: harmless
  s <- eeg_band_power(rel_spectrum(), bands = ov, relative = TRUE,
                      relative_to = "spectrum", verbose = FALSE)
  expect_equal(s$alpha, 0.48, tolerance = 1e-12)
  expect_equal(s$upper_alpha, 0.288, tolerance = 1e-12)
})


# ============================================================================
# TEST SUITE 6: relative_to without relative = TRUE
# ============================================================================

test_that("relative_to without relative = TRUE is ignored, with a warning", {
  expect_warning(
    res <- eeg_band_power(rel_spectrum(), relative_to = "spectrum",
                          verbose = FALSE),
    "relative_to is only used with relative = TRUE", fixed = TRUE)
  # the numbers are the totals in uV^2
  expect_equal(unlist(res[, REL_BANDS]),
               c(delta = 17, theta = 6, alpha = 48, beta = 7, gamma = 11),
               tolerance = 1e-12)
  expect_warning(eeg_band_power(rel_spectrum(), relative_to = "bands",
                                verbose = FALSE),
                 "only used with relative = TRUE", fixed = TRUE)
})

test_that("relative = TRUE with measure = 'average' still stops, whatever relative_to", {
  expect_error(eeg_band_power(rel_spectrum(), relative = TRUE,
                              measure = "average", relative_to = "spectrum",
                              verbose = FALSE),
               "relative = TRUE needs measure = \"total\"", fixed = TRUE)
})

test_that("a wrong relative_to value stops", {
  expect_error(eeg_band_power(rel_spectrum(), relative = TRUE,
                              relative_to = "everything", verbose = FALSE))
})


# ============================================================================
# TEST SUITE 7: From signals
# ============================================================================

# A fixed 6-channel signal: 20 s at 256 Hz (an offset, a 10 Hz sine that
# grows with the channel number, waves at 6.3 and 21.7 Hz and 60 small sines)
rel_eeg <- function() {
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

test_that("from a Welch spectrum: 'spectrum' divides by the area under the whole PSD", {
  e   <- rel_eeg()
  psd <- eeg_psd_welch(e, verbose = FALSE)
  tot <- eeg_band_power(psd, verbose = FALSE)
  whole <- apply(psd$power, 1L, function(p) rel_trapezoids(psd$frequencies, p))
  sp  <- eeg_band_power(psd, relative = TRUE, relative_to = "spectrum",
                        verbose = FALSE)
  bd  <- eeg_band_power(psd, relative = TRUE, relative_to = "bands",
                        verbose = FALSE)
  for (b in REL_BANDS) {
    expect_equal(sp[[b]], tot[[b]] / whole, tolerance = 1e-12, ignore_attr = TRUE)
    expect_equal(bd[[b]], tot[[b]] / rowSums(tot[, REL_BANDS]), tolerance = 1e-12,
                 ignore_attr = TRUE)
  }
  # the bands (0.5-100 Hz) leave out 0-0.5 Hz and 100-128 Hz: less than 1
  expect_true(all(rowSums(sp[, REL_BANDS]) < 1))
  expect_equal(unname(rowSums(bd[, REL_BANDS])), rep(1, 6), tolerance = 1e-12)
  # from the raw signal it is the same as from the spectrum
  expect_equal(eeg_band_power(e, relative = TRUE, relative_to = "spectrum",
                              verbose = FALSE), sp)
})

# Two evoked conditions, 4 s at 512 Hz, each a 20 uV sine at 10 Hz (power
# 200 uV^2) plus a 10 uV sine (power 50 uV^2) at 40 Hz (inside the gamma band)
# in the first and at 150 Hz (above all the bands) in the second. Every sine has
# a whole number of cycles in the 4 s, so the totals are exact.
test_that("evoked input: power above the bands is in the total with 'spectrum' only", {
  sr <- 512
  tt <- (0:(4 * sr - 1)) / sr
  ev <- structure(
    list(evoked = list(
           a = matrix(20 * sin(2 * pi * 10 * tt) + 10 * sin(2 * pi * 40 * tt),
                      1L, dimnames = list("Cz", NULL)),
           b = matrix(20 * sin(2 * pi * 10 * tt) + 10 * sin(2 * pi * 150 * tt),
                      1L, dimnames = list("Cz", NULL))),
         conditions = c("a", "b"), channels = "Cz", sampling_rate = sr,
         times = tt), class = "eeg_evoked")
  al <- list(alpha = c(8, 13))
  b  <- eeg_band_power(ev, bands = c(al, list(gamma = c(30, 100))),
                       relative = TRUE, verbose = FALSE)
  s  <- eeg_band_power(ev, bands = c(al, list(gamma = c(30, 100))),
                       relative = TRUE, relative_to = "spectrum",
                       verbose = FALSE)
  # a: alpha 200, gamma 50 -> bands 200 / 250
  expect_equal(b$a$alpha, 0.8, tolerance = 1e-6)
  expect_equal(b$a$gamma, 0.2, tolerance = 1e-6)
  # b: the 150 Hz sine lies in no band -> bands: alpha alone is everything
  expect_equal(b$b$alpha, 1, tolerance = 1e-6)
  expect_equal(b$b$gamma, 0, tolerance = 1e-6)
  # spectrum: both conditions hold 250 uV^2 in all
  expect_equal(s$a$alpha, 0.8, tolerance = 1e-6)
  expect_equal(s$b$alpha, 0.8, tolerance = 1e-6)
  expect_equal(s$a$gamma, 0.2, tolerance = 1e-6)
  expect_equal(s$b$gamma, 0, tolerance = 1e-6)
})


# ============================================================================
# TEST SUITE 8: The printed table
# ============================================================================

test_that("the printed table says which total was used", {
  out <- function(...) capture.output(
    eeg_band_power(rel_spectrum(), relative = TRUE, ...))
  expect_true(any(grepl("(relative to the sum of the bands)", out(),
                        fixed = TRUE)))
  expect_true(any(grepl("(relative to the sum of the bands)",
                        out(relative_to = "bands"), fixed = TRUE)))
  expect_true(any(grepl("(relative to the whole spectrum)",
                        out(relative_to = "spectrum"), fixed = TRUE)))
})
