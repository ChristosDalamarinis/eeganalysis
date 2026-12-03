# ============================================================================
#                      Test File for time_frequency.R
# ============================================================================
#
# time_frequency.R says WHEN each frequency appears in a signal. The user calls
# eeg_tfr(). It rests on two internal helpers: .morlet_wavelets(), which makes
# the wavelets (a wave of one frequency multiplied by a bell curve, so that it
# fades in and out), and .convolve_wavelets(), which slides them along the
# signal.
#
# Functions tested:
#   1. .morlet_wavelets()
#   2. .convolve_wavelets()
#   3. eeg_tfr() and print.eeg_tfr()
#
# Test suites for .morlet_wavelets():
#   1. Input checks
#   2. Shape: one wavelet per frequency, and its length
#   3. Known answers: what every wavelet must look like
#   4. zero_mean
#   5. The number of cycles
#   6. Reference numbers
# Test suites for .convolve_wavelets():
#   7. Input checks
#   8. The result that comes back
#   9. Known answers
#  10. Reference numbers
# Test suites for eeg_tfr():
#  11. Input checks
#  12. The result
#  13. Which channels
#  14. Bad stretches and missing values
#  15. What is printed
#  16. Reference numbers
#
# The reference numbers in suites 6, 10 and 16 (and the lengths in suite 2) were
# measured with the reference implementation in Python, so no test needs Python.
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

# ============================================================================
# .convolve_wavelets()
# ============================================================================

convolve <- eeganalysis:::.convolve_wavelets

# A made-up recording of 2 channels, 3 s at 200 Hz.
t600 <- (0:599) / 200
sig2 <- rbind(
  A = 3 * sin(2 * pi * 7 * t600) + cos(2 * pi * 23 * t600 + 1),
  B = 5 * cos(2 * pi * 5 * t600) + 2 * t600)
ws3  <- morlet(200, c(5, 7, 23), n_cycles = 5)

# ============================================================================
# 7. Input checks
# ============================================================================

test_that("data that is not a numeric matrix is refused", {
  expect_error(convolve(matrix("a", 2, 600), ws3), "'data'")
  expect_error(convolve(array(0, c(2, 600, 3)), ws3), "'data'")
  expect_error(convolve(numeric(0), ws3), "'data'")
  expect_error(convolve(as.data.frame(sig2), ws3), "'data'")
})

test_that("missing or infinite values are refused", {
  for (bad in c(NA, NaN, Inf, -Inf)) {
    x <- sig2
    x[2, 300] <- bad
    expect_error(convolve(x, ws3), "NA, NaN or Inf")
  }
})

test_that("wavelets that are not a list of wavelets are refused", {
  for (bad in list(ws3[[1]], list(), list("a"), list(ws3[[1]], complex(0)))) {
    expect_error(convolve(sig2, bad), "'wavelets'")
  }
})

test_that("decim must be a whole number of 1 or more", {
  for (bad in list(0, -1, 1.5, NA_real_, Inf, "2", c(1, 2))) {
    expect_error(convolve(sig2, ws3, decim = bad), "'decim'")
  }
})

test_that("a wavelet longer than the signal is refused, wherever it stands", {
  # at 256 Hz the 4 Hz wavelet has 713 samples, the 30 Hz wavelet 95
  x <- sin(2 * pi * 10 * (0:255) / 256)
  expect_error(convolve(x, morlet(256, c(4, 30))), "longer than the signal")
  expect_error(convolve(x, morlet(256, c(30, 4))), "longer than the signal")
})

test_that("a wavelet exactly as long as the signal is allowed", {
  w <- morlet(256, 10)                                   # 285 samples
  expect_identical(dim(convolve(numeric(285) + 1, w)), c(1L, 1L, 285L))
  expect_error(convolve(numeric(284) + 1, w), "longer than the signal")
})

# ============================================================================
# 8. The result that comes back
# ============================================================================

test_that("the result is channels x wavelets x time points, and complex", {
  r <- convolve(sig2, ws3)
  expect_identical(dim(r), c(2L, 3L, 600L))
  expect_true(is.complex(r))
  expect_identical(dimnames(r)[[1]], c("A", "B"))
})

test_that("a vector is taken as one channel", {
  r <- convolve(sig2[1, ], ws3)
  expect_identical(dim(r), c(1L, 3L, 600L))
  expect_lt(gap(r[1, , ], convolve(sig2, ws3)[1, , ]), 1e-10)
})

test_that("each channel and each wavelet is worked out on its own", {
  r <- convolve(sig2, ws3)
  for (ch in 1:2) {
    for (k in 1:3) {
      alone <- convolve(sig2[ch, ], ws3[k])
      expect_lt(gap(r[ch, k, ], alone[1, 1, ]), 1e-10)
    }
  }
})

test_that("decim keeps time points 1, 1 + decim, 1 + 2 * decim, ...", {
  full <- convolve(sig2, ws3)
  for (d in c(2, 3, 7, 1000)) {
    r    <- convolve(sig2, ws3, decim = d)
    kept <- seq(1, 600, by = d)
    expect_identical(dim(r), c(2L, 3L, length(kept)))
    expect_identical(unname(r), unname(full[, , kept, drop = FALSE]))
  }
})

# ============================================================================
# 9. Known answers
# ============================================================================

test_that("a single spike gives back the wavelet, sitting at the spike", {
  w <- morlet(200, 10)[[1]]
  half <- (length(w) - 1) / 2
  x <- numeric(600)
  x[300] <- 1
  r <- convolve(x, list(w))[1, 1, ]
  expect_lt(gap(r[300 + (-half:half)], w), 1e-12)
  expect_lt(max(Mod(r[-(300 + (-half:half))])), 1e-12)   # nothing elsewhere
})

test_that("a spike at either end gives half of the wavelet, and nothing else", {
  w <- morlet(200, 10)[[1]]
  half <- (length(w) - 1) / 2
  first <- numeric(600)
  first[1] <- 1
  r <- convolve(first, list(w))[1, 1, ]
  expect_lt(gap(r[1:(half + 1)], w[(half + 1):length(w)]), 1e-12)
  expect_lt(max(Mod(r[(half + 2):600])), 1e-12)
  last <- numeric(600)
  last[600] <- 1
  r <- convolve(last, list(w))[1, 1, ]
  expect_lt(gap(r[(600 - half):600], w[1:(half + 1)]), 1e-12)
  expect_lt(max(Mod(r[1:(599 - half)])), 1e-12)
})

test_that("a wave at the wavelet's frequency keeps its phase and its size", {
  tt <- (0:3999) / 1000
  x  <- 4 * cos(2 * pi * 10 * tt + 0.7)
  r  <- convolve(x, morlet(1000, 10))[1, 1, ]
  mid <- 1001:3000                                       # away from the ends
  # the angle of the result is the angle of the wave at that moment
  expect_lt(max(abs(Arg(r[mid] * exp(-1i * (2 * pi * 10 * tt[mid] + 0.7))))),
            1e-5)
  # the size stays the same, and doubles when the wave is doubled
  expect_lt(diff(range(Mod(r[mid]))) / mean(Mod(r[mid])), 1e-5)
  r2 <- convolve(2 * x, morlet(1000, 10))[1, 1, ]
  expect_lt(max(abs(Mod(r2[mid]) / Mod(r[mid]) - 2)), 1e-10)
})

test_that("the result says WHEN: 10 Hz first, then 20 Hz", {
  t2 <- (0:511) / 256                                    # 2 s
  x  <- c(sin(2 * pi * 10 * t2), sin(2 * pi * 20 * t2))
  power <- Mod(convolve(x, morlet(256, c(10, 20))))^2
  at_1s <- power[1, , 257]
  at_3s <- power[1, , 769]
  expect_gt(at_1s[1], 1000 * at_1s[2])                   # 10 Hz, not 20 Hz
  expect_gt(at_3s[2], 1000 * at_3s[1])                   # 20 Hz, not 10 Hz
})

test_that("adding two signals adds their results", {
  both <- convolve(sig2[1, ] + sig2[2, ], ws3)[1, , ]
  sep  <- convolve(sig2, ws3)
  expect_lt(gap(both, sep[1, , ] + sep[2, , ]), 1e-10)
})

# ============================================================================
# 10. Reference numbers
# ============================================================================
# The 2-channel recording "sig2" with 5, 7 and 23 Hz wavelets of 5 cycles, at
# the first sample, sample 40, sample 301 and the last sample.

reference_re <- list(
  A = rbind(
    c(6.3271726961196322, 4.085650933070915, -9.6497720913172685e-07,
      -6.5726281885481583),
    c(0.53930472567580612, 13.609768903840843, -5.4352629301016955e-08,
      -2.6901993883279887),
    c(0.24309645842383543, -2.1425692587940977, -1.8922132691830451,
      2.4725601928137997)),
  B = rbind(
    c(19.160465109248086, 32.997604812940921, -37.556265429797207,
      19.429209646589459),
    c(6.2239542421034342, 12.657588658146331, -11.440913739387488,
      8.1937101035944941),
    c(1.0043479863181319, 0.0081030763774998064, -0.0082129020953300262,
      2.3427536865738823)))
reference_im <- list(
  A = rbind(
    c(-1.4911121242607275, 2.9377086437971656, 3.0496202201107816,
      -0.45599292705590128),
    c(-9.4633111129967418, 12.150901612304924, 19.044500950876564,
      -9.5626050398491422),
    c(1.3984483498580516, -2.7394042172442137, -2.9221604091182134,
      0.15669115278429757)),
  B = rbind(
    c(-1.5014289241739751, -5.9127093139266425, -8.2788891798675956e-05,
      6.0421964178119989),
    c(-11.099032506723207, -1.8953063745004501, -5.0067736353298642e-05,
      16.391485802982746),
    c(-2.9986410244918451, -0.0013054273954990962, -8.3801163736766282e-06,
      6.3163009551684262)))

test_that("reference: two channels, three frequencies, ends included", {
  r  <- convolve(sig2, ws3)
  at <- c(1, 40, 301, 600)
  for (ch in c("A", "B")) {
    expect_lt(max(abs(Re(r[ch, , at]) - reference_re[[ch]])), 1e-10)
    expect_lt(max(abs(Im(r[ch, , at]) - reference_im[[ch]])), 1e-10)
  }
})

test_that("reference: the same with every 7th time point kept", {
  r <- convolve(sig2, ws3, decim = 7)
  expect_identical(dim(r), c(2L, 3L, 86L))
  expect_lt(gap(r["B", 2, c(1, 10, 86)],
                complex(real = c(6.2239542421034342, -10.156090325530846,
                                 18.576731401493948),
                        imaginary = c(-11.099032506723207, -5.2817413023626081,
                                      5.3140390923657659))),
            1e-10)
})

# ============================================================================
# eeg_tfr()
# ============================================================================

# The same made-up recording as an 'eeg' object, with an eye channel added.
make_tfr_eeg <- function(bads = NULL) {
  new_eeg(rbind(sig2, 7 * sin(2 * pi * 11 * t600)),
          c("A", "B", "EOG1"), 200,
          channel_types = c("eeg", "eeg", "eog"), bads = bads)
}

# eeg_tfr() without its printout.
tfr <- function(...) eeg_tfr(..., verbose = FALSE)

# Marks samples first..last (counted from 1) of a recording as a stretch.
mark <- function(eeg, first, last, description = "BAD_x") {
  eeg$annotations <- data.frame(onset = (first - 1) / eeg$sampling_rate,
                                duration = (last - first + 1) /
                                  eeg$sampling_rate,
                                description = description,
                                channel = NA_character_)
  eeg
}

# Which time points of a frequency must be missing: those whose wavelet
# reaches a sample between first and last.
touched <- function(freq, first, last, n = 600, sfreq = 200, n_cycles = 7) {
  half <- (length(morlet(sfreq, freq, n_cycles)[[1]]) - 1) / 2
  vapply(seq_len(n), function(i) i + half >= first && i - half <= last,
         logical(1))
}

# ============================================================================
# 11. Input checks
# ============================================================================

test_that("only continuous data is taken", {
  eeg <- make_tfr_eeg()
  for (bad in list(eeg$data, list(), structure(list(), class = "eeg_epochs"),
                   structure(list(), class = "eeg_evoked"))) {
    expect_error(eeg_tfr(bad, freqs = 10), "continuous data")
  }
})

test_that("the frequencies must be given, and be usable", {
  eeg <- make_tfr_eeg()
  expect_error(eeg_tfr(eeg), "Give the frequencies")
  for (bad in list(0, -3, "10", NA_real_, numeric(0))) {
    expect_error(tfr(eeg, freqs = bad), "frequencies")
  }
})

test_that("no frequency may go above half the sampling rate", {
  eeg <- make_tfr_eeg()
  expect_error(tfr(eeg, freqs = c(10, 100.5)), "half the sampling rate")
  expect_s3_class(tfr(eeg, freqs = 100), "eeg_tfr")    # exactly half is fine
})

test_that("wrong settings are refused", {
  eeg <- make_tfr_eeg()
  for (bad in list(0, 1.5, "2", c(1, 2), NA_real_)) {
    expect_error(tfr(eeg, freqs = 10, decim = bad), "'decim'")
  }
  for (bad in list(NA, 1, c(TRUE, FALSE))) {
    expect_error(tfr(eeg, freqs = 10, reject_by_annotation = bad),
                 "reject_by_annotation")
  }
  expect_error(tfr(eeg, freqs = 10, n_cycles = c(3, 5)), "'n_cycles'")
})

test_that("a wavelet longer than the recording is refused", {
  # at 200 Hz the 1 Hz wavelet is far longer than 600 samples
  expect_error(tfr(make_tfr_eeg(), freqs = c(10, 1)),
               "longer than the signal")
})

# ============================================================================
# 12. The result
# ============================================================================

test_that("the result holds power, channels x frequencies x time points", {
  r <- tfr(make_tfr_eeg(), freqs = c(23, 5, 7))
  expect_s3_class(r, "eeg_tfr")
  expect_identical(dim(r$power), c(2L, 3L, 600L))
  expect_identical(rownames(r$power), c("A", "B"))
  expect_identical(r$channels, c("A", "B"))
  expect_identical(r$frequencies, c(23, 5, 7))              # the order given
  expect_identical(r$times, t600)
  expect_identical(r$n_cycles, c(7, 7, 7))
  expect_identical(r$sampling_rate, 200)
  expect_identical(r$decim, 1)
  expect_identical(r$method, "morlet")
  expect_identical(r$input_class, "eeg")
})

test_that("the power is the squared size of the convolution", {
  r    <- tfr(make_tfr_eeg(), freqs = c(5, 7, 23), n_cycles = 5)
  want <- Mod(convolve(sig2, ws3))^2
  expect_lt(max(abs(unname(r$power) - unname(want))), 1e-9)
})

test_that("one frequency still gives three dimensions", {
  expect_identical(dim(tfr(make_tfr_eeg(), freqs = 10)$power),
                   c(2L, 1L, 600L))
})

test_that("n_cycles can differ from frequency to frequency", {
  eeg  <- make_tfr_eeg()
  both <- tfr(eeg, freqs = c(10, 20), n_cycles = c(3, 9))
  expect_identical(both$n_cycles, c(3, 9))
  a <- tfr(eeg, freqs = 10, n_cycles = 3)
  b <- tfr(eeg, freqs = 20, n_cycles = 9)
  expect_lt(max(abs(both$power[, 1, ] - a$power[, 1, ])), 1e-9)
  expect_lt(max(abs(both$power[, 2, ] - b$power[, 1, ])), 1e-9)
})

test_that("decim keeps every decim-th value and its time", {
  eeg       <- make_tfr_eeg()
  eeg$times <- eeg$times + 12.5              # a recording that starts later
  full <- tfr(eeg, freqs = c(5, 23))
  r    <- tfr(eeg, freqs = c(5, 23), decim = 7)
  kept <- seq(1, 600, by = 7)
  expect_identical(r$decim, 7)
  expect_identical(r$times, eeg$times[kept])
  expect_identical(r$power, full$power[, , kept])
})

test_that("doubling the signal gives four times the power", {
  eeg  <- make_tfr_eeg()
  once <- tfr(eeg, freqs = c(5, 7))
  eeg$data <- 2 * eeg$data
  twice <- tfr(eeg, freqs = c(5, 7))
  expect_lt(max(abs(twice$power - 4 * once$power)) / max(once$power), 1e-12)
})

test_that("the power says WHEN: 10 Hz first, then 20 Hz", {
  t2  <- (0:511) / 256
  eeg <- new_eeg(matrix(c(sin(2 * pi * 10 * t2), sin(2 * pi * 20 * t2)), 1),
                 "Cz", 256)
  r <- tfr(eeg, freqs = c(10, 20))
  expect_gt(r$power["Cz", 1, 257], 1000 * r$power["Cz", 2, 257])    # at 1 s
  expect_gt(r$power["Cz", 2, 769], 1000 * r$power["Cz", 1, 769])    # at 3 s
})

# ============================================================================
# 13. Which channels
# ============================================================================

test_that("only the EEG channels are used unless asked otherwise", {
  eeg <- make_tfr_eeg(bads = "B")
  expect_message(capture.output(eeg_tfr(eeg, freqs = 10)), "Left out: EOG1")
  expect_identical(tfr(eeg, freqs = 10)$channels, c("A", "B"))     # bad stays
  expect_identical(tfr(eeg, freqs = 10, channels = "all")$channels,
                   c("A", "B", "EOG1"))
  expect_identical(tfr(eeg, freqs = 10, exclude = "bads")$channels, "A")
})

test_that("named channels come out in the order they are written", {
  eeg <- make_tfr_eeg()
  all <- tfr(eeg, freqs = 10, channels = "all")
  r   <- tfr(eeg, freqs = 10, channels = c("EOG1", "A"))
  expect_identical(rownames(r$power), c("EOG1", "A"))
  expect_identical(r$power["EOG1", , ], all$power["EOG1", , ])
  expect_identical(r$power["A", , ], all$power["A", , ])
})

# ============================================================================
# 14. Bad stretches and missing values
# ============================================================================

test_that("a value is missing exactly when its wavelet reaches a bad sample", {
  eeg   <- make_tfr_eeg()
  clean <- tfr(eeg, freqs = c(5, 23))
  r     <- tfr(mark(eeg, 301, 320), freqs = c(5, 23))
  for (k in 1:2) {
    miss <- touched(c(5, 23)[k], 301, 320)
    for (ch in c("A", "B")) {
      expect_identical(is.na(r$power[ch, k, ]), miss)
      # every other value is what it was without the stretch
      expect_lt(max(abs(r$power[ch, k, !miss] - clean$power[ch, k, !miss])),
                1e-9)
    }
  }
  # the slow wave, with the long wavelet, loses more
  expect_gt(sum(is.na(r$power["A", 1, ])), sum(is.na(r$power["A", 2, ])))
})

test_that("bad stretches work with decim", {
  r <- tfr(mark(make_tfr_eeg(), 301, 320), freqs = c(5, 23), decim = 7)
  kept <- seq(1, 600, by = 7)
  expect_identical(is.na(r$power["B", 1, ]), touched(5, 301, 320)[kept])
  expect_identical(is.na(r$power["B", 2, ]), touched(23, 301, 320)[kept])
})

test_that("a bad stretch at the start or the end of the recording", {
  eeg <- make_tfr_eeg()
  r <- tfr(mark(eeg, 1, 5), freqs = 23)
  expect_identical(is.na(r$power["A", 1, ]), touched(23, 1, 5))
  r <- tfr(mark(eeg, 596, 600), freqs = 23)
  expect_identical(is.na(r$power["A", 1, ]), touched(23, 596, 600))
})

test_that("reject_by_annotation = FALSE and other notes change nothing", {
  eeg   <- make_tfr_eeg()
  clean <- tfr(eeg, freqs = 23)
  expect_identical(tfr(mark(eeg, 301, 320), freqs = 23,
                         reject_by_annotation = FALSE)$power, clean$power)
  expect_identical(tfr(mark(eeg, 301, 320, "blink"), freqs = 23)$power,
                   clean$power)
  # a join, as eeg_concatenate() marks it, has no length
  join <- mark(eeg, 301, 320, "BAD_boundary")
  join$annotations$duration <- 0
  expect_identical(tfr(join, freqs = 23)$power, clean$power)
})

test_that("what is inside a bad stretch does not matter", {
  eeg  <- mark(make_tfr_eeg(), 301, 320)
  ref  <- tfr(eeg, freqs = c(5, 23))
  for (junk in list(1e9, NA_real_, NaN, Inf)) {
    x <- eeg
    x$data[1:2, 301:320] <- junk
    r <- expect_silent(tfr(x, freqs = c(5, 23)))
    expect_identical(is.na(r$power), is.na(ref$power))
    expect_lt(max(abs(r$power - ref$power), na.rm = TRUE), 1e-9)
  }
})

test_that("a missing value outside bad stretches empties its channel only", {
  eeg   <- make_tfr_eeg()
  clean <- tfr(eeg, freqs = 23)
  eeg$data["B", 100] <- NA
  expect_warning(r <- tfr(eeg, freqs = 23), "NaN/Inf.*B")
  expect_true(all(is.na(r$power["B", , ])))
  expect_identical(r$power["A", , ], clean$power["A", , ])
})

test_that("a recording that is bad everywhere is refused", {
  expect_error(tfr(mark(make_tfr_eeg(), 1, 600), freqs = 23),
               "Every sample")
})

test_that("a frequency with no value left gives a warning", {
  # the 5 Hz wavelet of 9 cycles (573 samples, 286 on each side) reaches the
  # stretch of samples 100 to 500 from every time point
  expect_warning(r <- tfr(mark(make_tfr_eeg(), 100, 500),
                          freqs = c(5, 23), n_cycles = c(9, 7)),
                 "No value is left for 5 Hz")
  expect_true(all(is.na(r$power[, 1, ])))
  expect_false(all(is.na(r$power[, 2, ])))
})

# ============================================================================
# 15. What is printed
# ============================================================================

test_that("verbose prints a summary, verbose = FALSE prints nothing", {
  eeg <- mark(make_tfr_eeg(), 301, 320)
  expect_silent(tfr(eeg, freqs = 23, channels = "all"))
  out <- capture.output(eeg_tfr(eeg, freqs = c(5, 23), channels = "all"))
  expect_true(any(grepl("Time-frequency, Morlet wavelets", out)))
  expect_true(any(grepl("Longest wavelet: +445 samples", out)))
  expect_true(any(grepl("Bad annotations: +20 of 600", out)))
  expect_true(any(grepl("Result: +3 x 2 x 600", out)))
})

test_that("printing the result gives a summary, not the numbers", {
  r <- tfr(make_tfr_eeg(), freqs = c(5, 7, 23), decim = 2)
  out <- capture.output(back <- print(r))
  expect_identical(back, r)
  expect_lt(length(out), 20)
  expect_true(any(grepl("EEG Time-Frequency Object", out)))
  expect_true(any(grepl("Frequencies: +3 \\(5 to 23 Hz\\)", out)))
  expect_true(any(grepl("Cycles: +7 *$", out)))
  expect_true(any(grepl("Time points: +300 \\(0 to 2.99 s\\)", out)))
  expect_true(any(grepl("2 x 3 x 300", out)))
  expect_true(any(grepl("Missing values: +no", out)))
  holes <- tfr(mark(make_tfr_eeg(), 301, 320), freqs = 23,
               channels = "all")
  expect_true(any(grepl("Missing values: +yes", capture.output(print(holes)))))
})

# ============================================================================
# 16. Reference numbers
# ============================================================================
# The recording "sig2" at the first sample, sample 40, sample 301 and the last
# sample, with the default 7 cycles.

test_that("reference: power with the default settings", {
  r  <- tfr(make_tfr_eeg(), freqs = c(5, 7, 23))
  at <- c(1, 40, 301, 600)
  want <- list(
    A = rbind(
      c(25.849254209554427, 11.973083717985576, 0.27985163842113947,
        26.005385088572613),
      c(126.03541732105035, 402.33548203666345, 507.76998191787453,
        134.77445839273804),
      c(3.2089343324824773, 17.169695082346266, 17.170410807167407,
        6.8466271481128791)),
    B = rbind(
      c(509.97665372240891, 1306.2535682817695, 1974.6611448693084,
        530.33230025178011),
      c(126.08890797247419, 70.741963876456197, 25.83382294943069,
        264.66865782030033),
      c(6.6951198334996365, 2.6032111247940403e-07, 5.6504849721535948e-11,
        30.719595913976736)))
  for (ch in c("A", "B")) {
    expect_lt(max(abs(r$power[ch, , at] - want[[ch]])), 1e-9)
  }
})

test_that("reference: cycles per frequency, and every 7th time point", {
  r <- tfr(make_tfr_eeg(), freqs = c(23, 5), n_cycles = c(9, 3), decim = 7)
  expect_identical(dim(r$power), c(2L, 2L, 86L))
  at <- c(1, 10, 86)
  want <- list(
    A = rbind(
      c(4.4012313956280202, 22.076972325767699, 11.482994636959262),
      c(53.934841265078674, 72.352760539019798, 71.901131272093963)),
    B = rbind(
      c(5.0956501783820132, 4.4088805910169667e-11, 20.582945548923863),
      c(228.77402677684981, 848.90082327319931, 378.91390205956208)))
  for (ch in c("A", "B")) {
    expect_lt(max(abs(r$power[ch, , at] - want[[ch]])), 1e-9)
  }
})
