# ============================================================================
#                      Test File for time_frequency.R
# ============================================================================
#
# time_frequency.R says WHEN each frequency appears in a signal. The user calls
# eeg_tfr(). It rests on two internal helpers: .morlet_wavelets(), which makes
# the wavelets (a wave of one frequency multiplied by a bell curve, so that it
# fades in and out), and .convolve_wavelets(), which slides them along the
# signal. eeg_tfr_baseline() then compares the power with the power in a stretch
# of time called the baseline. plot() draws a result as a picture.
#
# A second method is multitaper. Its wavelets are made by
# .multitaper_wavelets(), and eeg_tfr(method = "multitaper") uses them, on all
# three kinds of data.
#
# Functions tested:
#   1. .morlet_wavelets()
#   2. .convolve_wavelets()
#   3. eeg_tfr() and print.eeg_tfr()
#   4. eeg_tfr_baseline()
#   5. plot.eeg_tfr()
#   6. .multitaper_wavelets()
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
# Test suites for eeg_tfr() on epochs:
#  17. Input checks
#  18. The result
#  19. Inter-trial coherence
#  20. Missing values and what is printed
#  21. Reference numbers
# Test suites for eeg_tfr() on averaged data:
#  22. Input checks
#  23. The result
#  24. Missing values and what is printed
#  25. Reference numbers
# Test suites for eeg_tfr_baseline():
#  26. Input checks
#  27. What each mode computes
#  28. Which time points make the baseline
#  29. The result
#  30. Missing values, a baseline of zero, and what is printed
#  31. Reference numbers
# Test suites for plot() of a result:
#  32. Input checks
#  33. The values that are drawn
#  34. Colours and their limits
#  35. Axes, marks and the page
#  36. Reference numbers
# Test suites for .multitaper_wavelets():
#  37. Input checks
#  38. The result that comes back
#  39. Known answers
#  40. zero_mean
#  41. The number of cycles
#  42. Reference numbers
# Test suites for eeg_tfr() with method = "multitaper", continuous data:
#  43. Input checks
#  44. The result
#  45. Bad stretches and missing values
#  46. What is printed
#  47. Reference numbers
# Test suites for eeg_tfr() with method = "multitaper", epochs and averages:
#  48. The result
#  49. Power and inter-trial coherence of epochs
#  50. Averaged data
#  51. Missing values, printing, baseline correction and plot()
#  52. Reference numbers
# Test suites for the faster way of sliding the wavelets:
#  53. The Fourier transform and its length
#  54. The sums of a group of trials
#  55. Epochs against the plain sum
#
# The reference numbers in suites 6, 10, 16, 21, 25, 31, 36, 42, 47 and 52 (and
# the lengths in suite 2) were measured with the reference implementation in
# Python, so no test needs Python. Suites 53 to 55 compare with the convolution
# worked out the slow, plain way in R, which shares no code with the transform.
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

test_that("only continuous data, epochs and averaged data are taken", {
  eeg <- make_tfr_eeg()
  for (bad in list(eeg$data, list(),
                   structure(list(), class = "eeg_tfr"))) {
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
  # kept in r, so that only the summary is printed and not the result as well
  out <- capture.output(r <- eeg_tfr(eeg, freqs = c(5, 23), channels = "all"))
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

# ============================================================================
# eeg_tfr() on epochs
# ============================================================================

# Five made-up trials of 3 s at 200 Hz, of the types 2, 1, 2, 1, 2: channels A
# and B, whose phases differ from trial to trial, and an eye channel.
make_trials <- function(n = 5) {
  vapply(seq_len(n), function(k) {
    rbind(A    = 3 * sin(2 * pi * 7 * t600 + k) + cos(2 * pi * 23 * t600 + k * k),
          B    = 5 * cos(2 * pi * 5 * t600 + 0.3 * k) + 2 * t600,
          EOG1 = sin(2 * pi * 11 * t600))
  }, matrix(0, 3, 600))
}

# An 'eeg_epochs' object around an array channels x time points x trials.
as_epochs <- function(data, types = rep(c(2L, 1L), length.out = dim(data)[3L])) {
  names_ch <- c("A", "B", "EOG1")[seq_len(dim(data)[1L])]
  dimnames(data) <- list(names_ch, NULL, NULL)
  structure(list(data = data, channels = names_ch, times = t600 - 1,
                 events = data.frame(type = types), sampling_rate = 200,
                 channel_types = c("eeg", "eeg", "eog")[seq_len(dim(data)[1L])],
                 bads = character(0)),
            class = "eeg_epochs")
}

make_tfr_epochs <- function() as_epochs(make_trials())

# The power of one channel in one trial, frequencies x time points.
one_power <- function(x, wavelets = ws3) Mod(convolve(x, wavelets))[1, , ]^2

# ============================================================================
# 17. Epochs: input checks
# ============================================================================

test_that("epochs whose data were not loaded are refused", {
  ep <- make_tfr_epochs()
  ep$data <- NULL
  expect_error(tfr(ep, freqs = 10), "preload")
})

test_that("without an event type for every trial, only by = \"all\" works", {
  for (events in list(NULL, data.frame(type = c(1, 2)),
                      data.frame(type = c(1, 2, NA, 1, 2)))) {
    ep <- make_tfr_epochs()
    ep$events <- events
    expect_error(tfr(ep, freqs = 10, channels = "all"), "by = \"all\"")
    expect_identical(tfr(ep, freqs = 10, channels = "all", by = "all")$n_trials,
                     5L)
  }
})

test_that("a wrong 'by' is refused", {
  expect_error(tfr(make_tfr_epochs(), freqs = 10, by = "trial"), "should be")
})

test_that("a wavelet longer than an epoch is refused", {
  # at 200 Hz and 7 cycles the 2 Hz wavelet is longer than the 600 samples
  expect_error(tfr(make_tfr_epochs(), freqs = c(10, 2), channels = "all"),
               "longer than an epoch")
})

# ============================================================================
# 18. Epochs: the result
# ============================================================================

test_that("one array for each condition, in the order they first appear", {
  r <- tfr(make_tfr_epochs(), freqs = c(5, 7, 23), channels = c("A", "B"))
  expect_s3_class(r, "eeg_tfr")
  expect_identical(r$input_class, "eeg_epochs")
  expect_identical(r$conditions, c("2", "1"))
  expect_identical(r$n_trials, c(3L, 2L))
  expect_identical(names(r$power), c("2", "1"))
  expect_identical(names(r$itc), c("2", "1"))
  for (part in c(r$power, r$itc)) {
    expect_identical(dim(part), c(2L, 3L, 600L))
    expect_identical(rownames(part), c("A", "B"))
  }
  expect_identical(r$times, t600 - 1)                  # counted from the event
  expect_identical(r$frequencies, c(5, 7, 23))
})

test_that("the power is the mean over the trials of each trial's power", {
  ep <- make_tfr_epochs()
  r  <- tfr(ep, freqs = c(5, 7, 23), n_cycles = 5)
  for (ch in c("A", "B")) {
    for (cond in c("2", "1")) {
      trials <- which(ep$events$type == cond)
      want <- Reduce(`+`, lapply(trials, function(k) {
        one_power(ep$data[ch, , k])
      })) / length(trials)
      expect_lt(max(abs(r$power[[cond]][ch, , ] - want)), 1e-9)
    }
  }
})

test_that("by = \"all\" averages every trial together", {
  ep   <- make_tfr_epochs()
  each <- tfr(ep, freqs = c(5, 23))
  all  <- tfr(ep, freqs = c(5, 23), by = "all")
  expect_identical(all$conditions, "all")
  expect_identical(all$n_trials, 5L)
  want <- (3 * each$power[["2"]] + 2 * each$power[["1"]]) / 5
  expect_lt(max(abs(all$power$all - want)), 1e-9)
})

test_that("many trials are all counted", {
  # more than two groups of 50
  ep <- as_epochs(make_trials(120)[1, , , drop = FALSE], types = rep(1L, 120))
  r  <- tfr(ep, freqs = c(5, 7, 23), n_cycles = 5)
  coefs <- convolve(t(ep$data[1, , ]), ws3)            # all trials in one go
  want_power <- colMeans(Mod(coefs)^2)
  want_itc   <- Mod(colMeans(coefs / Mod(coefs)))
  expect_identical(r$n_trials, 120L)
  expect_lt(max(abs(r$power[["1"]][1, , ] - want_power)), 1e-9)
  expect_lt(max(abs(r$itc[["1"]][1, , ] - want_itc)), 1e-9)
})

test_that("decim keeps every decim-th value for epochs too", {
  ep   <- make_tfr_epochs()
  full <- tfr(ep, freqs = c(5, 23))
  r    <- tfr(ep, freqs = c(5, 23), decim = 7)
  kept <- seq(1, 600, by = 7)
  expect_identical(r$times, ep$times[kept])
  for (cond in r$conditions) {
    expect_identical(r$power[[cond]], full$power[[cond]][, , kept])
    expect_identical(r$itc[[cond]], full$itc[[cond]][, , kept])
  }
})

test_that("channels and exclude work for epochs", {
  ep <- make_tfr_epochs()
  ep$bads <- "B"
  expect_identical(suppressMessages(tfr(ep, freqs = 10))$channels, c("A", "B"))
  r <- suppressMessages(tfr(ep, freqs = 10, exclude = "bads"))
  expect_identical(rownames(r$power[["2"]]), "A")
  all <- tfr(ep, freqs = 10, channels = "all")
  two <- suppressMessages(tfr(ep, freqs = 10, channels = c("EOG1", "A")))
  expect_identical(two$power[["1"]], all$power[["1"]][c("EOG1", "A"), , ,
                                                      drop = FALSE])
})

test_that("it works on what epoch_eeg() gives, like average_epochs()", {
  eeg <- new_eeg(matrix(sin(2 * pi * 10 * (0:3999) / 200), 1), "Cz", 200)
  eeg$events <- data.frame(onset = c(500, 1200, 2000, 2800),
                           onset_time = c(500, 1200, 2000, 2800) / 200,
                           type = c(7, 3, 7, 7), description = "")
  invisible(capture.output(
    ep <- epoch_eeg(eeg, tmin = -1, tmax = 2, baseline = NULL,
                    verbose = FALSE)))
  r <- tfr(ep, freqs = 10)
  erp <- average_epochs(ep, verbose = FALSE)
  expect_identical(r$conditions, erp$conditions)
  expect_identical(r$n_trials, erp$n_trials)
  expect_identical(r$times, ep$times)
  expect_identical(dim(r$power[["3"]]), c(1L, 1L, 601L))
})

test_that("continuous data gives no ITC and no conditions", {
  r <- tfr(make_tfr_eeg(), freqs = 10, channels = "all")
  expect_null(r$itc)
  expect_null(r$conditions)
  expect_null(r$n_trials)
})

# ============================================================================
# 19. Inter-trial coherence
# ============================================================================

test_that("ITC is 1 when every trial is the same, and with one trial", {
  trial <- make_trials(1)
  same  <- as_epochs(trial[, , rep(1, 4), drop = FALSE], types = rep(1L, 4))
  r     <- tfr(same, freqs = c(5, 23), channels = c("A", "B"))
  expect_lt(max(abs(r$itc[["1"]] - 1)), 1e-12)
  alone <- tfr(as_epochs(trial, types = 1L), freqs = c(5, 23),
               channels = c("A", "B"))
  expect_lt(max(abs(alone$itc[["1"]] - 1)), 1e-12)
  expect_lt(max(abs(alone$power[["1"]] - r$power[["1"]])), 1e-9)
})

test_that("a trial and its mirror image give ITC 0 and the same power", {
  trial <- make_trials(1)[, , 1]
  pair  <- array(c(trial, -trial), c(3, 600, 2))
  r     <- tfr(as_epochs(pair, types = c(1L, 1L)), freqs = c(5, 23))
  alone <- tfr(as_epochs(pair[, , 1, drop = FALSE], types = 1L),
               freqs = c(5, 23))
  expect_lt(max(r$itc[["1"]]), 1e-12)
  expect_lt(max(abs(r$power[["1"]] - alone$power[["1"]])), 1e-9)
})

test_that("ITC looks at the phase only, not at the size of a trial", {
  ep    <- make_tfr_epochs()
  louder <- ep
  louder$data[, , 2] <- 100 * louder$data[, , 2]
  a <- tfr(ep, freqs = c(5, 23), by = "all")
  b <- tfr(louder, freqs = c(5, 23), by = "all")
  expect_lt(max(abs(a$itc$all - b$itc$all)), 1e-10)
  expect_gt(max(b$power$all / a$power$all), 100)
  expect_true(all(a$itc$all >= 0 & a$itc$all <= 1 + 1e-12))
})

test_that("random phases keep their power but have a low ITC", {
  set.seed(5)
  tt <- t600
  wave <- function(phase) {
    array(vapply(phase, function(p) 5 * sin(2 * pi * 10 * tt + p),
                 numeric(600)), c(1, 600, length(phase)))
  }
  locked <- tfr(as_epochs(wave(rep(0, 50)), rep(1L, 50)), freqs = 10)
  random <- tfr(as_epochs(wave(runif(50, 0, 2 * pi)), rep(1L, 50)), freqs = 10)
  mid <- 301
  expect_gt(locked$itc[["1"]][1, 1, mid], 0.999)
  expect_lt(random$itc[["1"]][1, 1, mid], 0.3)
  expect_lt(abs(random$power[["1"]][1, 1, mid] /
                  locked$power[["1"]][1, 1, mid] - 1), 1e-3)
})

test_that("a flat channel has no power and no ITC", {
  ep <- make_tfr_epochs()
  ep$data["B", , ] <- 0
  r <- tfr(ep, freqs = 10)
  expect_identical(max(r$power[["2"]]["B", , ]), 0)
  expect_true(all(is.na(r$itc[["2"]]["B", , ])))
  expect_false(anyNA(r$itc[["2"]]["A", , ]))
})

# ============================================================================
# 20. Epochs: missing values and what is printed
# ============================================================================

test_that("a missing value empties its channel in its condition only", {
  ep    <- make_tfr_epochs()
  clean <- tfr(ep, freqs = c(5, 23))
  for (junk in c(NA, NaN, Inf)) {
    x <- ep
    x$data["B", 100, 3] <- junk                       # trial 3 is of type 2
    expect_warning(r <- tfr(x, freqs = c(5, 23)), "B in condition 2")
    expect_true(all(is.na(r$power[["2"]]["B", , ])))
    expect_true(all(is.na(r$itc[["2"]]["B", , ])))
    expect_identical(r$power[["2"]]["A", , ], clean$power[["2"]]["A", , ])
    expect_identical(r$power[["1"]], clean$power[["1"]])
    expect_identical(r$itc[["1"]], clean$itc[["1"]])
  }
})

test_that("verbose prints a summary of the epochs", {
  ep <- make_tfr_epochs()
  out <- capture.output(r <- eeg_tfr(ep, freqs = c(5, 23), channels = "all"))
  expect_true(any(grepl("\\[eeg_epochs\\]", out)))
  expect_true(any(grepl("Conditions: +2 \\(3 trials\\), 1 \\(2 trials\\)", out)))
  expect_true(any(grepl("Longest wavelet: +445 samples", out)))
  expect_true(any(grepl("up to 1.11 s at each end", out)))
  expect_true(any(grepl("power and ITC, 2 x 3 x 2 x 600", out)))
  expect_silent(tfr(ep, freqs = 5, channels = "all"))
})

test_that("printing a result of epochs gives a summary", {
  r <- tfr(make_tfr_epochs(), freqs = c(5, 7, 23), channels = "all")
  out <- capture.output(back <- print(r))
  expect_identical(back, r)
  expect_lt(length(out), 22)
  expect_true(any(grepl("Conditions: +2 \\(3 trials\\), 1 \\(2 trials\\)", out)))
  expect_true(any(grepl("one array per condition, 3 x 3 x 600", out)))
  expect_true(any(grepl("Missing values: +no", out)))
  r$power[["1"]][1, 1, 1] <- NA
  expect_true(any(grepl("Missing values: +yes", capture.output(print(r)))))
})

# ============================================================================
# 21. Epochs: reference numbers
# ============================================================================
# The five trials at the first sample, sample 40, sample 301 and the last
# sample, with the default 7 cycles. Rows are 5, 7 and 23 Hz.

test_that("reference: power and ITC of two conditions", {
  r  <- tfr(make_tfr_epochs(), freqs = c(5, 7, 23))
  at <- c(1, 40, 301, 600)
  power <- list(
    "2" = list(
      A = rbind(
        c(21.391222756474924, 10.051787960836844, 0.27985620708675085,
          21.466903031331132),
        c(128.04796176313505, 402.55470201782714, 507.77010340931594,
          133.28849257969225),
        c(2.7531869598994634, 17.168960922510895, 17.170819234987484,
          9.6345324811113766)),
      B = rbind(
        c(469.73344837158078, 1267.1455153643149, 1974.661793937313,
          767.0147396401386),
        c(95.969086798372587, 68.015446344696798, 25.833890816680135,
          217.16417794516801),
        c(3.3979182596939514, 1.5326631011190116e-07, 2.975501911257882e-10,
          21.314386278539086))),
    "1" = list(
      A = rbind(
        c(19.45108297332461, 8.7370297282445879, 0.27985791532662124,
          19.297998029731858),
        c(134.23156884782568, 407.35368222744881, 507.77012962754378,
          126.90569087630568),
        c(7.0585059310523919, 17.170428348824288, 17.170850639166986,
          6.1093528721687207)),
      B = rbind(
        c(455.29284742460425, 1251.629235808688, 1974.6618262809377,
          796.87606422056581),
        c(93.906282011032232, 69.45836695744643, 25.833894818780955,
          225.26059054574756),
        c(3.3421756579529163, 1.5943131626103107e-07, 3.0978561994694133e-10,
          22.000886464587925))))
  itc <- list(
    "2" = list(
      A = rbind(
        c(0.032093806662241361, 0.015566798506562802, 0.05590563277138734,
          0.024697759094381232),
        c(0.07606047434500178, 0.059247209067060075, 0.055902156368148027,
          0.054147617920411957),
        c(0.52347808009424568, 0.42716193641994604, 0.42714342696310875,
          0.28262233364357786)),
      B = rbind(
        c(0.86193875273697218, 0.87494613455555914, 0.88355710879795724,
          0.93354477764004185),
        c(0.8690436937701449, 0.89875022635470381, 0.8835572995329195,
          0.9547852530840949),
        c(0.92353816295893565, 0.97806289365225685, 0.94848919793736286,
          0.99828379892583863))),
    "1" = list(
      A = rbind(
        c(0.61826896212108395, 0.6418846572804352, 0.54029638909012789,
          0.62540635552837909),
        c(0.51168880079685175, 0.53395472949340805, 0.54030224059176457,
          0.56773948108029915),
        c(0.68300763276556353, 0.96015407199703728, 0.96016670309631513,
          0.95377693856022716)),
      B = rbind(
        c(0.94463687056798606, 0.95117954265703808, 0.9553365018910619,
          0.97564948059018086),
        c(0.95007278160258257, 0.96260652250340883, 0.95533658109650021,
          0.98376866488371228),
        c(0.98889393013160842, 0.99628907462809591, 0.98635075815089013,
          0.99938491801427243))))
  for (cond in c("2", "1")) {
    for (ch in c("A", "B")) {
      expect_lt(max(abs(r$power[[cond]][ch, , at] - power[[cond]][[ch]])), 1e-9)
      expect_lt(max(abs(r$itc[[cond]][ch, , at] - itc[[cond]][[ch]])), 1e-7)
    }
  }
})

# ============================================================================
# eeg_tfr() on averaged data
# ============================================================================

# The averages of the two conditions of the five made-up trials, as
# average_epochs() gives them.
make_tfr_evoked <- function(ep = make_tfr_epochs()) {
  average_epochs(ep, return_se = FALSE, verbose = FALSE)
}

# ============================================================================
# 22. Averaged data: input checks
# ============================================================================

test_that("averaged data without one matrix for each condition is refused", {
  ev <- make_tfr_evoked()
  unnamed <- ev
  names(unnamed$evoked) <- NULL
  shorter <- ev
  shorter$evoked[["1"]] <- shorter$evoked[["1"]][, 1:500]
  flat <- ev
  flat$evoked <- list("1" = 1:600)
  none <- ev
  none$evoked <- list()
  for (bad in list(structure(list(), class = "eeg_evoked"), unnamed, shorter,
                   flat, none)) {
    expect_error(tfr(bad, freqs = 10), "named list")
  }
})

test_that("a wavelet longer than the averaged data is refused", {
  expect_error(tfr(make_tfr_evoked(), freqs = c(10, 2), channels = "all"),
               "longer than the averaged data")
})

# ============================================================================
# 23. Averaged data: the result
# ============================================================================

test_that("one power array for each condition, and no ITC", {
  r <- tfr(make_tfr_evoked(), freqs = c(5, 7, 23), channels = c("A", "B"))
  expect_s3_class(r, "eeg_tfr")
  expect_identical(r$input_class, "eeg_evoked")
  expect_identical(r$conditions, c("2", "1"))
  expect_identical(r$n_trials, c(3L, 2L))
  expect_identical(names(r$power), c("2", "1"))
  expect_false("itc" %in% names(r))
  for (part in r$power) {
    expect_identical(dim(part), c(2L, 3L, 600L))
    expect_identical(rownames(part), c("A", "B"))
  }
  expect_identical(r$times, t600 - 1)                  # counted from the event
  expect_identical(r$frequencies, c(5, 7, 23))
})

test_that("it is the power of the average, not the average of the powers", {
  ep       <- make_tfr_epochs()
  r        <- tfr(make_tfr_evoked(ep), freqs = c(5, 7, 23), n_cycles = 5)
  by_trial <- tfr(ep, freqs = c(5, 7, 23), n_cycles = 5)
  for (ch in c("A", "B")) {
    for (cond in c("2", "1")) {
      trials <- which(ep$events$type == cond)
      want <- one_power(rowMeans(ep$data[ch, , trials]))
      expect_lt(max(abs(r$power[[cond]][ch, , ] - want)), 1e-9)
    }
  }
  expect_gt(max(abs(r$power[["2"]] - by_trial$power[["2"]])), 10)
})

test_that("an average gives what the same signal gives as a recording", {
  ev  <- make_tfr_evoked()
  eeg <- new_eeg(ev$evoked[["1"]], ev$channels, 200,
                 channel_types = ev$channel_types)
  a <- tfr(ev, freqs = c(5, 23), channels = "all")
  b <- tfr(eeg, freqs = c(5, 23), channels = "all")
  expect_lt(max(abs(a$power[["1"]] - b$power)), 1e-9)
})

test_that("what differs in phase from trial to trial cancels in the average", {
  # 50 trials of a 10 Hz wave: all alike, or with phases spread evenly
  waves <- function(phase) {
    as_epochs(array(vapply(phase, function(p) 5 * sin(2 * pi * 10 * t600 + p),
                           numeric(600)), c(1, 600, 50)), rep(1L, 50))
  }
  alike  <- waves(rep(0, 50))
  spread <- waves(2 * pi * (0:49) / 50)
  at <- function(x) tfr(x, freqs = 10)$power[["1"]][1, 1, 301]
  expect_gt(at(make_tfr_evoked(alike)), 100)
  expect_lt(abs(at(make_tfr_evoked(alike)) / at(alike) - 1), 1e-9)
  expect_lt(at(make_tfr_evoked(spread)), 1e-12)
  expect_lt(abs(at(spread) / at(alike) - 1), 1e-3)   # still there trial by trial
})

test_that("by changes nothing for averaged data", {
  ev <- make_tfr_evoked()
  expect_identical(tfr(ev, freqs = 10, by = "all", channels = "all"),
                   tfr(ev, freqs = 10, channels = "all"))
})

test_that("decim keeps every decim-th value for averaged data too", {
  ev   <- make_tfr_evoked()
  full <- tfr(ev, freqs = c(5, 23), channels = "all")
  r    <- tfr(ev, freqs = c(5, 23), channels = "all", decim = 7)
  kept <- seq(1, 600, by = 7)
  expect_identical(r$times, ev$times[kept])
  for (cond in r$conditions) {
    expect_identical(r$power[[cond]], full$power[[cond]][, , kept])
  }
})

test_that("channels and exclude work for averaged data", {
  ev <- make_tfr_evoked()
  ev$bads <- "B"
  expect_identical(suppressMessages(tfr(ev, freqs = 10))$channels, c("A", "B"))
  r <- suppressMessages(tfr(ev, freqs = 10, exclude = "bads"))
  expect_identical(rownames(r$power[["2"]]), "A")
  all <- tfr(ev, freqs = 10, channels = "all")
  two <- suppressMessages(tfr(ev, freqs = 10, channels = c("EOG1", "A")))
  expect_identical(two$power[["1"]], all$power[["1"]][c("EOG1", "A"), , ,
                                                      drop = FALSE])
})

test_that("the number of trials goes with its condition", {
  ev <- make_tfr_evoked()
  turned <- ev
  turned$evoked <- ev$evoked[c("1", "2")]
  expect_identical(tfr(turned, freqs = 10)$n_trials, c(2L, 3L))
  one <- ev
  one$evoked <- ev$evoked["1"]
  r <- tfr(one, freqs = 10)
  expect_identical(r$conditions, "1")
  expect_identical(r$n_trials, 2L)
})

test_that("averaged data without a count of trials still works", {
  ev <- make_tfr_evoked()
  ev$n_trials <- NULL
  out <- capture.output(r <- eeg_tfr(ev, freqs = 10, channels = "all"))
  expect_null(r$n_trials)
  expect_true(any(grepl("Conditions: +2, 1 *$", out)))
  expect_true(any(grepl("Conditions: +2, 1 *$", capture.output(print(r)))))
})

# ============================================================================
# 24. Averaged data: missing values and what is printed
# ============================================================================

test_that("a missing value empties its channel in that average only", {
  ev    <- make_tfr_evoked()
  clean <- tfr(ev, freqs = c(5, 23))
  for (junk in c(NA, NaN, Inf)) {
    x <- ev
    x$evoked[["2"]]["B", 100] <- junk
    expect_warning(r <- tfr(x, freqs = c(5, 23)), "B in condition 2")
    expect_true(all(is.na(r$power[["2"]]["B", , ])))
    expect_identical(r$power[["2"]]["A", , ], clean$power[["2"]]["A", , ])
    expect_identical(r$power[["1"]], clean$power[["1"]])
  }
})

test_that("verbose prints a summary of the averaged data", {
  ev <- make_tfr_evoked()
  out <- capture.output(r <- eeg_tfr(ev, freqs = c(5, 23), channels = "all"))
  expect_true(any(grepl("\\[eeg_evoked\\]", out)))
  expect_true(any(grepl(
    "Conditions: +2 \\(average of 3 trials\\), 1 \\(average of 2 trials\\)",
    out)))
  expect_true(any(grepl("Signal length: +600 samples", out)))
  expect_true(any(grepl("Longest wavelet: +445 samples", out)))
  expect_true(any(grepl("up to 1.11 s at each end *$", out)))
  expect_true(any(grepl("power, 2 x 3 x 2 x 600 \\(0.0576 MB\\)", out)))
  expect_true(any(grepl("only what is locked to the event", out)))
  expect_false(any(grepl("ITC", out)))
  expect_silent(tfr(ev, freqs = 5, channels = "all"))
})

test_that("printing a result of averaged data gives a summary", {
  r <- tfr(make_tfr_evoked(), freqs = c(5, 7, 23), channels = "all")
  out <- capture.output(back <- print(r))
  expect_identical(back, r)
  expect_lt(length(out), 22)
  expect_true(any(grepl("Input class: +eeg_evoked", out)))
  expect_true(any(grepl(
    "Conditions: +2 \\(average of 3 trials\\), 1 \\(average of 2 trials\\)",
    out)))
  expect_true(any(grepl("Power: +one array per condition, 3 x 3 x 600", out)))
  expect_false(any(grepl("ITC", out)))
  expect_true(any(grepl("Missing values: +no", out)))
  r$power[["1"]][1, 1, 1] <- NA
  expect_true(any(grepl("Missing values: +yes", capture.output(print(r)))))
})

# ============================================================================
# 25. Averaged data: reference numbers
# ============================================================================
# The averages of the five trials at the first sample, sample 40, sample 301 and
# the last sample, with the default 7 cycles. Rows are 5, 7 and 23 Hz.

test_that("reference: power of the averages of two conditions", {
  r  <- tfr(make_tfr_evoked(), freqs = c(5, 7, 23))
  at <- c(1, 40, 301, 600)
  power <- list(
    "2" = list(
      A = rbind(
        c(0.1267591436042258, 0.058560383126071425, 0.00087453675567054998,
          0.12766803106431518),
        c(0.40714262971195608, 1.2551605683977951, 1.5868034744907804,
          0.43406956742277392),
        c(0.76315399633575387, 3.1326328272844104, 3.1328365740033211,
          0.94161518794534915)),
      B = rbind(
        c(347.39512773064359, 968.53969584028835, 1541.5654741262249,
          668.1953092249264),
        c(72.118039091815589, 54.997699674180744, 20.167834337521487,
          195.89510985708824),
        c(2.5773660197980131, 1.2762122021348677e-07, 2.5246759020116203e-10,
          20.488436342598174))),
    "1" = list(
      A = rbind(
        c(7.4691273698167029, 3.600059717766257, 0.081696175273595781,
          7.5720507001205641),
        c(35.233457626675659, 116.15776497445403, 148.2315624278931,
          40.976369298627596),
        c(3.3020679479341331, 15.829346473170082, 15.830152296172225,
          5.4919591473010154)),
      B = rbind(
        c(406.27130772441683, 1132.3970001954387, 1802.210327619799,
          757.83643069051504),
        c(84.365820780415987, 64.306224806742378, 23.577768681967299,
          216.81597516659295),
        c(3.0142667507696346, 1.4935594379117264e-07, 2.9204590701918137e-10,
          21.670686662939005))))
  for (cond in c("2", "1")) {
    for (ch in c("A", "B")) {
      expect_lt(max(abs(r$power[[cond]][ch, , at] - power[[cond]][[ch]])), 1e-9)
    }
  }
})

# ============================================================================
# eeg_tfr_baseline()
# ============================================================================

MODES <- c("mean", "ratio", "logratio", "percent", "zscore", "zlogratio")

# The power of a result made by hand, so that every number can be worked out:
# channels A and B, two frequencies, five time points.
make_power <- function() {
  p <- array(0, c(2, 2, 5), dimnames = list(c("A", "B"), NULL, NULL))
  p["A", 1, ] <- c(1, 2, 6, 12, 3)
  p["A", 2, ] <- c(10, 30, 20, 40, 5)
  p["B", 1, ] <- c(4, 4, 10, 1, 100)
  p["B", 2, ] <- c(2, 8, 5, 50, 0.5)
  p
}

# That power as a result of eeg_tfr(): 10 Hz sampling, from -0.2 to 0.2 s.
make_result <- function(power = make_power(), times = (-2:2) / 10) {
  structure(list(power = power, frequencies = c(8, 12), times = times,
                 channels = c("A", "B"), n_cycles = c(7, 7),
                 sampling_rate = 10, decim = 1, method = "morlet",
                 input_class = "eeg"),
            class = "eeg_tfr")
}

# eeg_tfr_baseline() without its printout.
bl <- function(...) eeg_tfr_baseline(..., verbose = FALSE)

# The same correction done the long way, one channel and frequency at a time.
# 'inside' says which time points are the baseline.
by_hand <- function(power, inside, mode) {
  spread <- function(v) sqrt(mean((v - mean(v))^2))
  out <- power
  for (i in seq_len(dim(power)[1L])) {
    for (k in seq_len(dim(power)[2L])) {
      v <- power[i, k, ]
      b <- v[inside]
      m <- mean(b)
      out[i, k, ] <- switch(mode,
        mean      = v - m,
        ratio     = v / m,
        logratio  = log10(v / m),
        percent   = (v - m) / m,
        zscore    = (v - m) / spread(b),
        zlogratio = log10(v / m) / spread(log10(b / m)))
    }
  }
  out
}

# Five trials whose strength changes over time, so that every baseline has a
# spread to divide by.
make_swelling <- function() {
  w <- 2 * pi
  x <- vapply(1:5, function(k) {
    rbind(
      A = (2 + sin(w * 1.3 * t600 + k)) * sin(w * 7 * t600 + k) +
        (1 + 0.5 * cos(w * 2.1 * t600 + k)) * cos(w * 23 * t600 + k * k) +
        cos(w * 5 * t600),
      B = (3 + 2 * cos(w * 0.9 * t600 + 2 * k)) * cos(w * 5 * t600 + 0.3 * k) +
        sin(w * (7 + k / 10) * t600) +
        (0.5 + 0.4 * sin(w * 1.7 * t600 + k)) * sin(w * 23 * t600 + 3 * k))
  }, matrix(0, 2, 600))
  as_epochs(x)
}

# ============================================================================
# 26. Baseline: input checks
# ============================================================================

test_that("only a result of eeg_tfr() can be baseline corrected", {
  for (bad in list(make_tfr_eeg(), make_power(), list(), make_tfr_epochs())) {
    expect_error(bl(bad, c(-0.2, 0)), "takes the result of eeg_tfr")
  }
})

test_that("the baseline must be given, as a start and an end in seconds", {
  r <- make_result()
  expect_error(bl(r), "Give the baseline")
  for (bad in list(0, c(-0.2, -0.1, 0), "a", c("-0.2", "0"), NULL,
                   list(-0.2, 0))) {
    expect_error(bl(r, bad), "c\\(start, end\\)")
  }
  expect_error(bl(r, c(0.1, -0.1)), "must not start")
})

test_that("a baseline that reaches outside the data is refused", {
  r <- make_result()
  for (bad in list(c(-0.31, 0), c(0, 0.31), c(-5, 0), c(-Inf, 0), c(0, Inf))) {
    expect_error(bl(r, bad), "outside the data")
  }
})

test_that("a baseline with no time point, or too few, is refused", {
  r <- make_result()
  expect_error(bl(r, c(0.02, 0.08)), "No time point")
  for (m in c("zscore", "zlogratio")) {
    expect_error(bl(r, c(0, 0), m), "at least 2 time points")
  }
  # one time point is enough for the other modes
  expect_equal(bl(r, c(0, 0), "ratio")$power,
               by_hand(r$power, 3, "ratio"), tolerance = 1e-12)
})

test_that("an unknown mode, and a second correction, are refused", {
  r <- make_result()
  expect_error(bl(r, c(-0.2, 0), "decibel"))
  once <- bl(r, c(-0.2, 0), "logratio")
  expect_error(bl(once, c(-0.2, 0)), "already baseline corrected \\('logratio")
})

# ============================================================================
# 27. Baseline: what each mode computes
# ============================================================================

test_that("every mode computes what it says, channel by channel", {
  r <- make_result()
  for (m in MODES) {
    got <- bl(r, c(-0.2, 0), m)$power
    expect_equal(got, by_hand(r$power, 1:3, m), tolerance = 1e-12)
  }
})

test_that("the standard deviation divides by the number of values", {
  r <- make_result()
  # channel A at the first frequency: baseline 1, 2, 6, with mean 3
  expect_equal(bl(r, c(-0.2, 0))$power["A", 1, ], c(-2, -1, 3, 9, 0))
  expect_equal(bl(r, c(-0.2, 0), "zscore")$power["A", 1, ],
               c(-2, -1, 3, 9, 0) / sqrt((4 + 1 + 9) / 3))
})

test_that("the default mode is 'mean'", {
  r <- bl(make_result(), c(-0.2, 0))
  expect_identical(r$baseline_mode, "mean")
  expect_identical(r$power, bl(make_result(), c(-0.2, 0), "mean")$power)
})

# ============================================================================
# 28. Baseline: which time points
# ============================================================================

test_that("the time points at both ends are included", {
  r <- make_result()
  expect_equal(bl(r, c(-0.1, 0.1), "ratio")$power,
               by_hand(r$power, 2:4, "ratio"), tolerance = 1e-12)
  # ends between two time points: only what lies between them
  expect_equal(bl(r, c(-0.15, 0.05), "ratio")$power,
               by_hand(r$power, 2:3, "ratio"), tolerance = 1e-12)
})

test_that("NA stands for the first or the last time point", {
  r <- make_result()
  cases <- list(list(c(NA, 0), c(-0.2, 0)),
                list(c(0, NA), c(0, 0.2)),
                list(c(NA, NA), c(-0.2, 0.2)))
  for (case in cases) {
    got <- bl(r, case[[1]], "percent")
    expect_identical(got$power, bl(r, case[[2]], "percent")$power)
    expect_identical(got$baseline, case[[2]])
  }
})

test_that("a baseline may reach one time step beyond the data", {
  r <- make_result()
  early <- bl(r, c(-0.3, 0), "ratio")
  expect_identical(early$power, bl(r, c(-0.2, 0), "ratio")$power)
  expect_identical(early$baseline, c(-0.3, 0))
  expect_identical(bl(r, c(0, 0.3), "ratio")$power,
                   bl(r, c(0, 0.2), "ratio")$power)
  # the step is that of the kept time points: 'decim' samples
  r$sampling_rate <- 100
  r$decim <- 10
  expect_identical(bl(r, c(-0.3, 0), "ratio")$power, early$power)
  expect_error(bl(r, c(-0.31, 0)), "outside the data")
})

test_that("rounding in the stored times does not lose a time point", {
  r <- make_result(times = c(-0.2, -0.1 - 1e-12, 1e-12, 0.1, 0.2))
  expect_equal(bl(r, c(-0.1, 0), "ratio")$power,
               by_hand(r$power, 2:3, "ratio"), tolerance = 1e-12)
})

# ============================================================================
# 29. Baseline: the result
# ============================================================================

test_that("only the power changes, and the baseline is written down", {
  before <- make_result()
  after  <- bl(before, c(-0.2, 0), "logratio")
  expect_s3_class(after, "eeg_tfr")
  expect_identical(dim(after$power), dim(before$power))
  expect_identical(dimnames(after$power), dimnames(before$power))
  expect_identical(after$baseline, c(-0.2, 0))
  expect_identical(after$baseline_mode, "logratio")
  same <- setdiff(names(before), "power")
  expect_identical(after[same], before[same])
  expect_identical(names(after), c(names(before), "baseline", "baseline_mode"))
})

test_that("each condition of epochs has its own baseline, and ITC stays", {
  r <- tfr(make_swelling(), freqs = c(7, 23), n_cycles = 3)
  after  <- bl(r, c(-0.5, -0.1), "percent")
  inside <- r$times >= -0.5 - 1e-9 & r$times <= -0.1 + 1e-9
  expect_identical(names(after$power), c("2", "1"))
  for (cond in c("2", "1")) {
    expect_equal(after$power[[cond]],
                 by_hand(r$power[[cond]], inside, "percent"),
                 tolerance = 1e-12)
  }
  expect_identical(after$itc, r$itc)
  expect_identical(after$n_trials, r$n_trials)
})

test_that("averaged data can be baseline corrected", {
  r <- tfr(make_tfr_evoked(make_swelling()), freqs = c(7, 23), n_cycles = 3)
  after  <- bl(r, c(-0.5, -0.1), "logratio")
  inside <- r$times >= -0.5 - 1e-9 & r$times <= -0.1 + 1e-9
  expect_equal(after$power[["1"]],
               by_hand(r$power[["1"]], inside, "logratio"), tolerance = 1e-12)
  expect_false("itc" %in% names(after))
})

test_that("continuous data can be baseline corrected", {
  r <- tfr(make_tfr_eeg(), freqs = c(7, 23))
  after <- bl(r, c(0.5, 1.5), "ratio")
  inside <- r$times >= 0.5 - 1e-9 & r$times <= 1.5 + 1e-9
  # inside its own baseline the ratio averages to 1
  expect_equal(unname(apply(after$power[, , inside], c(1, 2), mean)),
               matrix(1, 2, 2), tolerance = 1e-12)
  expect_identical(rownames(after$power), c("A", "B"))
})

# ============================================================================
# 30. Baseline: missing values, a baseline of zero, and what is printed
# ============================================================================

test_that("missing values inside the baseline are left out", {
  p <- make_power()
  p["A", 1, 2] <- NA
  for (m in c("percent", "zscore")) {
    expect_silent(got <- bl(make_result(p), c(-0.2, 0), m)$power)
    # the same as a baseline of the time points 1 and 3 only
    expect_equal(got["A", 1, c(1, 3, 4, 5)],
                 by_hand(make_power(), c(1, 3), m)["A", 1, c(1, 3, 4, 5)],
                 tolerance = 1e-12)
    expect_true(is.na(got["A", 1, 2]))
    expect_equal(got["B", , ], by_hand(make_power(), 1:3, m)["B", , ],
                 tolerance = 1e-12)
  }
})

test_that("with no value in the baseline the result is NA, with a warning", {
  p <- make_power()
  p["B", 1, 1:3] <- NA
  for (m in MODES) {
    expect_warning(got <- bl(make_result(p), c(-0.2, 0), m),
                   "NA at: 8 Hz")
    expect_true(all(is.na(got$power["B", 1, ])))
    expect_false(any(is.nan(got$power["B", 1, ])))
    expect_false(anyNA(got$power["A", , ]))
  }
})

test_that("the z modes need two values in the baseline", {
  p <- make_power()
  p["A", 2, 1:2] <- NA
  for (m in c("zscore", "zlogratio")) {
    expect_warning(got <- bl(make_result(p), c(-0.2, 0), m), "NA at: 12 Hz")
    expect_true(all(is.na(got$power["A", 2, ])))
  }
  expect_silent(bl(make_result(p), c(-0.2, 0), "ratio"))
})

test_that("a missing value in any condition is reported", {
  r <- make_result()
  p <- make_power()
  p["A", 1, 1:3] <- NA
  r$input_class <- "eeg_evoked"
  r$conditions <- c("1", "2")
  r$power <- list("1" = make_power(), "2" = p)
  expect_warning(bl(r, c(-0.2, 0)), "NA at: 8 Hz")
})

test_that("a channel that is NA everywhere stays NA without a warning", {
  p <- make_power()
  p["B", , ] <- NA
  for (m in MODES) {
    expect_silent(got <- bl(make_result(p), c(-0.2, 0), m))
    expect_true(all(is.na(got$power["B", , ])))
  }
})

test_that("a baseline of zero gives NaN with a warning, but not for 'mean'", {
  p <- make_power()
  p["B", , ] <- 0
  expect_silent(got <- bl(make_result(p), c(-0.2, 0), "mean"))
  expect_true(all(got$power["B", , ] == 0))
  for (m in setdiff(MODES, "mean")) {
    expect_warning(got <- bl(make_result(p), c(-0.2, 0), m),
                   "zero or does not change, .*: B\\.")
    expect_true(all(is.nan(got$power["B", , ])))
  }
})

test_that("a baseline that does not change gives a warning in the z modes", {
  p <- make_power()
  p["A", 1, 1:3] <- 5
  for (m in c("zscore", "zlogratio")) {
    expect_warning(bl(make_result(p), c(-0.2, 0), m), "does not change, .*: A")
  }
  expect_silent(bl(make_result(p), c(-0.2, 0), "percent"))
})

test_that("verbose prints a summary of the correction", {
  p <- make_power()
  p["A", 1, 2] <- NA
  out <- capture.output(r <- eeg_tfr_baseline(make_result(p), c(NA, 0),
                                              "percent"))
  expect_true(any(grepl("\\[percent\\]", out)))
  expect_true(any(grepl("Baseline: +-0.2 to 0 s \\( 3 time points", out)))
  expect_true(any(grepl("\\(power - baseline mean\\) / baseline mean", out)))
  expect_true(any(grepl("1 inside the baseline were left out", out)))
  expect_false(any(grepl("ITC", out)))
  expect_silent(bl(make_result(), c(-0.2, 0)))

  ep <- tfr(make_swelling(), freqs = 7, n_cycles = 3)
  out <- capture.output(r <- eeg_tfr_baseline(ep, c(-0.5, -0.1)))
  expect_true(any(grepl("ITC: +not changed", out)))
  expect_false(any(grepl("left out", out)))
})

test_that("printing a corrected result names the mode and the baseline", {
  r <- make_result()
  expect_false(any(grepl("Baseline", capture.output(print(r)))))
  out <- capture.output(print(bl(r, c(-0.2, 0), "logratio")))
  expect_true(any(grepl("Baseline: +logratio, -0.2 to 0 s", out)))
})

# ============================================================================
# 31. Baseline: reference numbers
# ============================================================================
# The average power over the three trials of type 1, baseline -0.5 to -0.1 s, at
# the first sample, sample 161, sample 301 and the last sample. Rows are 5, 7
# and 23 Hz.

test_that("reference: every mode on the power of one condition", {
  r  <- tfr(make_swelling(), freqs = c(5, 7, 23))
  at <- c(1, 161, 301, 600)
  reference <- list(
    mean = list(
      A = rbind(
        c(-18.641750172580288, -0.64497403291973909,
          90.772952786568084, 27.341802668761268),
        c(-208.75996411986719, -15.137181492333228,
          15.901790498120905, -135.48886088043051),
        c(-14.350740356240699, 3.1060517469782316,
          -6.5295846066214454, -13.835511655551993)),
      B = rbind(
        c(-705.25972130497553, -25.962638175943038,
          -37.157210004310528, -565.77212238522134),
        c(-38.217348526560862, -53.181512697212405,
          22.469419348861258, -29.088743761528544),
        c(-1.6764022878358367, -1.933012958495359,
          2.0028314479157214, -1.683137005650577))),
    ratio = list(
      A = rbind(
        c(0.56957068331123517, 0.98510785040559234,
          3.0959051419545967, 1.6313094709886351),
        c(0.15471220859142609, 0.93870819644106562,
          1.0643877739022818, 0.45139346781874951),
        c(0.27815623076641272, 1.156234733875477,
          0.67156119844900219, 0.30407228931740754)),
      B = rbind(
        c(0.17980853895758794, 0.96980639402085755,
          0.95678751325071576, 0.342027554306429),
        c(0.59627040661030906, 0.4381883797571135,
          1.2373678417568272, 0.69270535126483679),
        c(0.61103016331345594, 0.55148967510085967,
          1.4647100680184355, 0.60946752998401132))),
    logratio = list(
      A = rbind(
        c(-0.24445237260824798, -0.0065162199877188756,
          0.49078764550026038, 0.21253635760275508),
        c(-0.81047541406609425, -0.027469390024220781,
          0.027099877381353079, -0.34544472995209441),
        c(-0.55571120731343382, 0.063046011660681148,
          -0.17291440453264362, -0.51702315612976057)),
      B = rbind(
        c(-0.74518968783023543, -0.013314956868440961,
          -0.019184501166802963, -0.46593890505148505),
        c(-0.22455674451099744, -0.35833914360388136,
          0.092498824849457401, -0.15945145735260391),
        c(-0.21393735041660827, -0.25846261393765713,
          0.16575166679176395, -0.2150494269191052))),
    percent = list(
      A = rbind(
        c(-0.43042931668876488, -0.014892149594407647,
          2.0959051419545967, 0.6313094709886351),
        c(-0.84528779140857391, -0.061291803558934412,
          0.064387773902281786, -0.54860653218125055),
        c(-0.72184376923358728, 0.15623473387547712,
          -0.32843880155099781, -0.6959277106825924)),
      B = rbind(
        c(-0.82019146104241203, -0.030193605979142418,
          -0.043212486749284275, -0.65797244569357094),
        c(-0.40372959338969094, -0.56181162024288656,
          0.23736784175682718, -0.30729464873516327),
        c(-0.38896983668654406, -0.44851032489914028,
          0.46471006801843556, -0.39053247001598868))),
    zscore = list(
      A = rbind(
        c(-3.0219894120883692, -0.10455588560682887,
          14.715083062774305, 4.4323433909086312),
        c(-10.55797788611746, -0.76555879920747316,
          0.804228689809664, -6.8523119508176515),
        c(-3.0125954618591964, 0.65204143932387815,
          -1.3707304616642384, -2.9044354919215194)),
      B = rbind(
        c(-15.784876519321095, -0.58108669096367627,
          -0.83163968393835774, -12.662913845980242),
        c(-0.87719877472863961, -1.2206696585397145,
          0.51573821527641128, -0.6676708712085111),
        c(-0.81886015862963435, -0.944204925817694,
          0.97830866078446332, -0.82214981776343543))),
    zlogratio = list(
      A = rbind(
        c(-4.0343938285284286, -0.10754241173153424,
          8.0998626726253402, 3.5076582006614374),
        c(-22.68177723297558, -0.76875198734194716,
          0.75841089209731116, -9.6675362078779159),
        c(-4.8237123718462573, 0.54725516138756358,
          -1.5009403111499533, -4.4878904041024112)),
      B = rbind(
        c(-32.020865972147959, -0.57214485958695771,
          -0.8243596907431453, -20.02143544592623),
        c(-0.95840251866054371, -1.5293824218573084,
          0.39478265015780389, -0.68053479606507972),
        c(-0.95765544577635375, -1.1569654821142137,
          0.74196013945453476, -0.96263347376754937))))
  for (m in MODES) {
    got <- bl(r, c(-0.5, -0.1), m)$power[["1"]]
    for (ch in c("A", "B")) {
      expect_lt(max(abs(got[ch, , at] - reference[[m]][[ch]])), 1e-9)
    }
  }
})

# ============================================================================
# plot() of a result
# ============================================================================

# Draws on a device that makes no file, and gives back what plot() returned,
# R's record of every drawing step, and the ends of the axes.
record <- function(...) {
  old <- options(preferRaster = FALSE)
  on.exit(options(old))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  grDevices::dev.control("enable")
  out <- plot(...)
  steps <- lapply(grDevices::recordPlot()[[1L]], function(s) s[[2L]])
  list(out = out, steps = steps,
       names = vapply(steps, function(s) s[[1L]]$name, ""),
       usr = graphics::par("usr"), ylog = graphics::par("ylog"))
}

# The arguments of every drawing step of one kind.
steps_of <- function(rec, name) {
  lapply(rec$steps[rec$names == name], function(s) s[-1L])
}

# The colour of every cell of one panel, times x frequencies.
cell_colours <- function(rec, panel = 1L) {
  image_step <- steps_of(rec, "C_image")[[panel]]
  index <- image_step[[3L]]                       # counted from 0
  matrix(image_step[[4L]][index + 1L], nrow(index))
}

# The titles of the panels, and the texts beside the colour bar.
titles <- function(rec) vapply(steps_of(rec, "C_title"), function(s) s[[1L]], "")
texts  <- function(rec) {
  unlist(lapply(steps_of(rec, "C_text"), function(s) as.character(s[[2L]])))
}

WHITE_RED <- c("#FFF5F0", "#67000D")                       # lowest, highest
BLUE_WHITE_RED <- c("#053061", "#F7F7F7", "#67001F")       # and the middle

# A result made by hand: channels A, B and C, the frequencies 8, 12 and 10 Hz
# (out of order on purpose) and five time points. The value of channel number i
# at f Hz and time point j is 1000 i + 10 f + j.
make_picture <- function(frequencies = c(8, 12, 10), conditions = FALSE) {
  p <- array(0, c(3, length(frequencies), 5),
             dimnames = list(c("A", "B", "C"), NULL, NULL))
  for (i in 1:3) {
    for (k in seq_along(frequencies)) {
      p[i, k, ] <- 1000 * i + 10 * frequencies[k] + 1:5
    }
  }
  r <- structure(list(power = p, frequencies = frequencies, times = (-2:2) / 10,
                      channels = c("A", "B", "C"), sampling_rate = 10,
                      decim = 1, input_class = "eeg"),
                 class = "eeg_tfr")
  if (conditions) {
    r$power <- list(x = p, y = p * 2)
    r$itc <- list(x = p / 10000, y = p / 20000)
    r$input_class <- "eeg_epochs"
  }
  r
}

# ============================================================================
# 32. Plot: input checks
# ============================================================================

test_that("what is not in the result cannot be asked for", {
  expect_error(record(make_picture(), what = "itc"), "no inter-trial coherence")
  expect_error(record(make_picture(), condition = "x"), "has no conditions")
  r <- make_picture(conditions = TRUE)
  expect_error(record(r, condition = c("x", "z")),
               "No condition called: z\\. There are: x, y")
  expect_error(record(r, condition = character(0)), "No condition")
  expect_error(record(r, what = "phase"))
})

test_that("unknown channels are refused", {
  r <- make_picture()
  expect_error(record(r, channels = "Cz"),
               "No channel called: Cz\\. There are: A, B, C")
  for (bad in list(0, 4, 1.5, character(0), c("A", "z"), TRUE)) {
    expect_error(record(r, channels = bad), "No channel")
  }
})

test_that("a part that is not one number, or holds nothing, is refused", {
  r <- make_picture()
  for (bad in list("0", c(0, 1), NA_real_)) {
    expect_error(record(r, tmin = bad), "'tmin' and 'tmax' must each be one")
    expect_error(record(r, fmax = bad), "'fmin' and 'fmax' must each be one")
  }
  expect_error(record(r, tmin = 1), "Nothing lies between 'tmin' and 'tmax'")
  expect_error(record(r, tmin = 0.1, tmax = -0.1), "Nothing lies between")
  expect_error(record(r, fmin = 20), "Nothing lies between 'fmin' and 'fmax'")
})

test_that("bad colour limits, and nothing to draw, are refused", {
  r <- make_picture()
  for (bad in list(1, c(1, 1), c(2, 1), c(0, Inf), c(NA, 1), c("0", "1"))) {
    expect_error(record(r, zlim = bad), "'zlim'")
  }
  r$power[] <- NA
  expect_error(record(r), "nothing to draw")
})

# ============================================================================
# 33. Plot: the values that are drawn
# ============================================================================

test_that("one channel is drawn as it is, frequencies from low to high", {
  r <- make_picture()
  got <- record(r, channels = "B")$out
  expect_identical(got$frequencies, c(8, 10, 12))
  expect_identical(got$times, r$times)
  expect_identical(got$values, unname(r$power["B", c(1, 3, 2), ]))
  expect_identical(got$channels, "B")
  # the same channel by its number
  expect_identical(record(r, channels = 2)$out$values, got$values)
})

test_that("several channels are averaged, all of them by default", {
  r <- make_picture()
  got <- record(r)$out
  expect_equal(got$values, unname(r$power["B", c(1, 3, 2), ]))   # mean of A B C
  expect_identical(got$channels, c("A", "B", "C"))
  two <- record(r, channels = c("C", "A", "C"))$out
  expect_identical(two$channels, c("C", "A"))
  expect_equal(two$values, unname(r$power["B", c(1, 3, 2), ]))
  expect_equal(record(r, channels = c("A", "B"))$out$values,
               unname(r$power["A", c(1, 3, 2), ]) + 500)
})

test_that("a frequency that was asked for twice is drawn once", {
  got <- record(make_picture(c(10, 8, 10)))$out
  expect_identical(got$frequencies, c(8, 10))
  expect_identical(dim(got$values), c(2L, 5L))
})

test_that("'tmin', 'tmax', 'fmin' and 'fmax' include their ends", {
  r <- make_picture()
  got <- record(r, channels = "A", tmin = -0.1, tmax = 0.1, fmin = 10,
                fmax = 12)$out
  expect_equal(got$times, c(-0.1, 0, 0.1))
  expect_identical(got$frequencies, c(10, 12))
  expect_identical(got$values, unname(r$power["A", c(3, 2), 2:4]))
  # rounding in the stored times does not lose a time point
  r$times <- c(-0.2, -0.1 - 1e-12, 0, 0.1 + 1e-12, 0.2)
  expect_length(record(r, tmin = -0.1, tmax = 0.1)$out$times, 3)
  # a limit between two points takes only what lies inside
  expect_length(record(r, tmin = -0.15, tmax = 0.05)$out$times, 2)
})

test_that("every condition is drawn, or the chosen ones in the order given", {
  r <- make_picture(conditions = TRUE)
  all_of_them <- record(r, channels = "A")
  expect_identical(names(all_of_them$out$values), c("x", "y"))
  expect_identical(all_of_them$out$values$y, 2 * all_of_them$out$values$x)
  expect_length(steps_of(all_of_them, "C_image"), 2)
  turned <- record(r, channels = "A", condition = c("y", "x"))
  expect_identical(names(turned$out$values), c("y", "x"))
  one <- record(r, channels = "A", condition = "y")
  expect_identical(names(one$out$values), "y")
  expect_length(steps_of(one, "C_image"), 1)
})

test_that("the inter-trial coherence is drawn when asked for", {
  r <- make_picture(conditions = TRUE)
  got <- record(r, what = "itc", channels = "C", condition = "x")
  expect_identical(got$out$values$x, unname(r$itc$x["C", c(1, 3, 2), ]))
  expect_true("ITC" %in% texts(got))
})

test_that("a channel without values is left out of every panel", {
  r <- make_picture(conditions = TRUE)
  r$power$y["A", , ] <- NA
  expect_warning(got <- record(r), "no value: A\\.")
  expect_identical(got$out$channels, c("B", "C"))
  expect_equal(got$out$values$x,
               unname((r$power$x["B", c(1, 3, 2), ] +
                         r$power$x["C", c(1, 3, 2), ]) / 2))
  expect_identical(titles(got),
                   c("Mean of 2 channels, condition x",
                     "Mean of 2 channels, condition y"))
})

test_that("a few missing values stay missing in the mean", {
  r <- make_picture()
  r$power["A", 1, 2] <- NA                          # 8 Hz, second time point
  expect_silent(got <- record(r))
  expect_identical(which(is.na(got$out$values)), 4L)
})

test_that("with no channel that has values in every panel it stops", {
  r <- make_picture(conditions = TRUE)
  r$power$x[c("A", "B"), , ] <- NA
  r$power$y["C", , ] <- NA
  expect_error(record(r), "No channel has values in every condition")
  # one condition at a time works
  expect_warning(got <- record(r, condition = "x"), "no value: A, B\\.")
  expect_identical(got$out$channels, "C")
})

test_that("a panel with no value at all does not take channels away", {
  r <- make_picture(conditions = TRUE)
  r$power$y[] <- NA
  expect_silent(got <- record(r))
  expect_identical(got$out$channels, c("A", "B", "C"))
  expect_true(all(is.na(got$out$values$y)))
  expect_false(anyNA(got$out$values$x))
})

# ============================================================================
# 34. Plot: colours and their limits
# ============================================================================

test_that("power goes from white at 0 to red at the largest value", {
  r <- make_picture()
  r$power["A", 1, 1] <- 0
  got <- record(r, channels = "A")
  expect_identical(got$out$zlim, c(0, max(r$power["A", , ])))
  col <- steps_of(got, "C_image")[[1]][[4]]
  expect_identical(col[c(1, length(col))], WHITE_RED)
  colours <- cell_colours(got)                      # times x frequencies
  expect_identical(colours[1, 1], WHITE_RED[1])     # the value 0
  expect_identical(colours[5, 3], WHITE_RED[2])     # the largest value
  expect_true("Power" %in% texts(got))
})

test_that("corrected power has white at no change, equally far to both ends", {
  labels <- c(mean = "P - B", logratio = "log10(P/B)",
              percent = "(P - B)/B", zscore = "z-score",
              zlogratio = "z of log")
  for (m in names(labels)) {
    r <- make_picture()
    r$power[] <- 1                      # all above 0: white must stay at 0
    r$power["A", 1, 1] <- 0
    r$power["A", 2, 3] <- 4
    r$baseline_mode <- m
    got <- record(r, channels = "A")
    expect_identical(got$out$zlim, c(-4, 4))
    col <- steps_of(got, "C_image")[[1]][[4]]
    expect_identical(col[c(1, (length(col) + 1) / 2, length(col))],
                     BLUE_WHITE_RED)
    expect_identical(cell_colours(got)[1, 1], BLUE_WHITE_RED[2])
    expect_true(labels[[m]] %in% texts(got))
  }
})

test_that("a ratio has white at 1", {
  r <- make_picture()
  r$power[] <- 1
  r$power["A", 2, 3] <- 3.5
  r$power["A", 1, 1] <- 0.5
  r$baseline_mode <- "ratio"
  got <- record(r, channels = "A")
  expect_identical(got$out$zlim, c(-1.5, 3.5))
  expect_identical(cell_colours(got)[2, 2], BLUE_WHITE_RED[2])    # a value of 1
  expect_true("P / B" %in% texts(got))
})

test_that("values below 0 without a baseline are drawn around 0", {
  r <- make_picture()
  r$power <- 10 * log10(r$power / 2000)             # decibels made by hand
  got <- record(r, channels = "A")
  expect_equal(got$out$zlim, c(-1, 1) * max(abs(r$power["A", , ])))
})

test_that("the coherence starts at 0 even after a baseline correction", {
  r <- make_picture(conditions = TRUE)
  r$baseline_mode <- "logratio"
  got <- record(r, what = "itc", channels = "C")
  expect_identical(got$out$zlim, c(0, max(r$itc$x["C", , ])))
  expect_identical(steps_of(got, "C_image")[[1]][[4]][1], WHITE_RED[1])
})

test_that("all panels share the limits, which follow the part that is shown", {
  r <- make_picture(conditions = TRUE)
  got <- record(r, channels = "A")
  expect_identical(got$out$zlim, c(0, max(2 * r$power$x["A", , ])))
  part <- record(r, channels = "A", condition = "x", tmax = 0, fmax = 10)
  expect_identical(part$out$zlim, c(0, max(r$power$x["A", c(1, 3), 1:3])))
})

test_that("values that are all the same still get colour limits", {
  r <- make_picture()
  r$power[] <- 0
  expect_identical(record(r)$out$zlim, c(-0.5, 0.5))
  r$baseline_mode <- "mean"
  expect_identical(record(r)$out$zlim, c(-0.5, 0.5))
})

test_that("a value beyond 'zlim' gets the colour of that end", {
  r <- make_picture()
  got <- record(r, channels = "A", zlim = c(1100, 1110))
  expect_identical(got$out$zlim, c(1100, 1110))
  colours <- cell_colours(got)
  expect_false(anyNA(colours))
  expect_identical(colours[1, 1], WHITE_RED[1])     # 1081, below
  expect_identical(colours[1, 3], WHITE_RED[2])     # 1121, above
  # the returned values are not cut
  expect_identical(got$out$values, unname(r$power["A", c(1, 3, 2), ]))
})

test_that("own colours are used", {
  got <- record(make_picture(), col = c("white", "black"))
  expect_identical(steps_of(got, "C_image")[[1]][[4]], c("white", "black"))
})

# ============================================================================
# 35. Plot: axes, marks and the page
# ============================================================================

test_that("every value covers the space halfway to its neighbours", {
  got <- record(make_picture())
  step <- steps_of(got, "C_image")[[1]]
  expect_equal(step[[1]], c(-0.25, -0.15, -0.05, 0.05, 0.15, 0.25))
  expect_equal(step[[2]], c(7, 9, 11, 13))
  expect_equal(got$usr, c(-0.25, 0.25, 7, 13))
  expect_false(got$ylog)
})

test_that("the frequency axis is logarithmic for evenly multiplied steps", {
  got <- record(make_picture(c(4, 8, 16)))
  expect_true(got$ylog)
  expect_equal(steps_of(got, "C_image")[[1]][[2]],
               c(4, 4, 8, 16) * sqrt(2) / c(2, 1, 1, 1))
  expect_false(record(make_picture(c(4, 8, 12)))$ylog)
})

test_that("the frequency axis does not go below 0 Hz", {
  got <- record(make_picture(c(1, 10, 12)))
  expect_equal(steps_of(got, "C_image")[[1]][[2]], c(0, 5.5, 11, 13))
})

test_that("one time point or one frequency can be drawn", {
  r <- make_picture()
  expect_equal(record(r, tmin = 0, tmax = 0)$usr[1:2], c(-0.05, 0.05))
  expect_equal(record(r, fmin = 10, fmax = 10)$usr[3:4], c(9.5, 10.5))
  # the width of one time point is that of 'decim' samples
  r$sampling_rate <- 100
  r$decim <- 20
  expect_equal(record(r, tmin = 0, tmax = 0)$usr[1:2], c(-0.1, 0.1))
})

test_that("grey lies underneath, so that missing values are seen", {
  r <- make_picture()
  r$power[, 1, 2] <- NA
  got <- record(r)
  grey <- which(got$names == "C_rect")[1]
  expect_identical(steps_of(got, "C_rect")[[1]]$col, "grey75")
  expect_lt(grey, which(got$names == "C_image"))
  expect_identical(which(is.na(cell_colours(got))), 2L)    # time 2, 8 Hz
})

test_that("a dashed line marks the event, but not in continuous data", {
  expect_length(steps_of(record(make_picture()), "C_abline"), 0)
  got <- record(make_picture(conditions = TRUE))
  lines <- steps_of(got, "C_abline")
  expect_length(lines, 2)
  expect_identical(lines[[1]][[4]], 0)              # a line at time 0
})

test_that("the titles name the channels and the condition", {
  r <- make_picture()
  expect_identical(titles(record(r, channels = "C")), "C")
  expect_identical(titles(record(r)), "Mean of 3 channels")
  expect_identical(titles(record(r, main = "mine")), "mine")
  r <- make_picture(conditions = TRUE)
  expect_identical(titles(record(r, channels = "A")),
                   c("A, condition x", "A, condition y"))
})

test_that("further arguments reach the axes", {
  got <- record(make_picture(), xlab = "seconds")
  expect_identical(steps_of(got, "C_title")[[1]][[3]], "seconds")
  expect_identical(steps_of(got, "C_title")[[1]][[4]], "Frequency (Hz)")
})

test_that("the page settings are put back, and a layout of one's own is kept", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  before <- graphics::par("mar", "mfrow")
  plot(make_picture(conditions = TRUE))
  expect_identical(graphics::par("mar", "mfrow"), before)
  # inside a page of two panels, a plot of one condition takes one of them
  graphics::par(mfrow = c(1, 2))
  plot(make_picture())
  expect_identical(graphics::par("mfg")[1:2], c(1L, 1L))
  plot(make_picture())
  expect_identical(graphics::par("mfg")[1:2], c(1L, 2L))
  expect_identical(graphics::par("mfrow"), c(1L, 2L))
})

test_that("plot() gives back what it drew without printing it", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_invisible(plot(make_picture()))
  out <- plot(make_picture())
  expect_identical(names(out),
                   c("times", "frequencies", "values", "zlim", "channels"))
})

# ============================================================================
# 36. Plot: reference numbers
# ============================================================================
# The mean of the channels A and B over the three trials of type 1, corrected
# with "logratio" from -0.5 to -0.1 s, shown from -0.5 to 1.5 s and from 6 to
# 25 Hz: the 7 and 23 Hz rows at the first, 101st, 251st and last time point,
# the limits of the colours and the ends of the axes.

test_that("reference: what is drawn for the mean of two channels", {
  r <- eeg_tfr_baseline(tfr(make_swelling(), freqs = c(5, 7, 23)),
                        c(-0.5, -0.1), "logratio", verbose = FALSE)
  got <- record(r, condition = "1", tmin = -0.5, tmax = 1.5, fmin = 6,
                fmax = 25)
  values <- got$out$values[["1"]]
  expect_identical(dim(values), c(2L, 401L))
  reference <- rbind(
    c(0.03041559966035973, -0.06002183737262385,
      -0.10750421015640249, -0.070762972606186317),
    c(-0.003395844190824171, 0.016657237388284687,
      0.12757098708994052, -0.22108920290964007))
  expect_lt(max(abs(values[, c(1, 101, 251, 401)] - reference)), 1e-9)
  expect_lt(max(abs(got$out$zlim - c(-1, 1) * 0.34568058937486834)), 1e-9)
  expect_true(got$ylog)
  expect_equal(got$usr[1:2], c(-0.5025, 1.5025))
  expect_equal(10^got$usr[3:4], c(3.8617409905715934, 41.69104049004842))
})

# ============================================================================
# 37. .multitaper_wavelets(): input checks
# ============================================================================

# The internal helper, reached through the package namespace.
multitaper <- eeganalysis:::.multitaper_wavelets

# The window under a wavelet that was made without the shift: the wave is taken
# out again, which must leave real numbers.
window_of <- function(w, sfreq, f, n_cycles) {
  t <- (seq_along(w) - 1) / sfreq
  w * exp(-2i * pi * f * (t - n_cycles / f / 2))
}

# How often a series of numbers changes its sign (values that are practically 0
# are passed over).
sign_changes <- function(x) {
  s <- sign(x[abs(x) > 1e-8 * max(abs(x))])
  sum(diff(s) != 0)
}

test_that("a time_bandwidth that is not one number of 1.5 or more is refused", {
  for (bad in list(1.4, 1, 0, -2, c(2, 3), NA_real_, Inf, "2", NULL)) {
    expect_error(multitaper(256, 10, time_bandwidth = bad), "'time_bandwidth'")
  }
  expect_length(multitaper(256, 10, time_bandwidth = 1.5)$wavelets, 2)
})

test_that("the settings shared with the Morlet wavelets are checked", {
  expect_error(multitaper(0, 10), "'sfreq'")
  expect_error(multitaper(256, c(10, -1)), "'freqs'")
  expect_error(multitaper(256, 10, n_cycles = 0), "'n_cycles'")
  expect_error(multitaper(256, c(8, 10, 12), n_cycles = c(3, 5)),
               "one number for each")
  expect_error(multitaper(256, 10, zero_mean = NA), "'zero_mean'")
})

test_that("a window of 2 * time_bandwidth samples or fewer is refused", {
  # 1 cycle at 128 Hz: 32 Hz is a window of 4 samples, 28 Hz one of 5
  expect_error(multitaper(128, 32, n_cycles = 1), "too short at 32 Hz")
  expect_length(multitaper(128, 28, n_cycles = 1)$wavelets[[1]][[1]], 5)
  # every frequency whose window is too short is named, the others are not
  expect_error(multitaper(128, c(10, 40, 50), n_cycles = 1),
               "too short at 40, 50 Hz")
})

# ============================================================================
# 38. .multitaper_wavelets(): the result that comes back
# ============================================================================

test_that("there are 2 * time_bandwidth - 1 tapers, rounded down", {
  count <- function(nw) length(multitaper(256, 10, time_bandwidth = nw)$wavelets)
  expect_identical(vapply(c(1.5, 2, 2.4, 2.5, 4), count, integer(1)),
                   c(2L, 3L, 3L, 4L, 7L))
  expect_length(multitaper(256, 10)$wavelets, 3)      # the default is 2
})

test_that("each taper holds one wavelet per frequency, in the order given", {
  mt <- multitaper(256, c(30, 4, 10))
  expect_named(mt, c("wavelets", "ratios"))
  for (m in 1:3) {
    expect_identical(lengths(mt$wavelets[[m]]), c(60L, 448L, 180L))
    expect_true(is.complex(mt$wavelets[[m]][[1]]))
    expect_identical(mt$wavelets[[m]][[2]],
                     multitaper(256, 4)$wavelets[[m]][[1]])
  }
  expect_identical(mt$ratios[, 3], multitaper(256, 10)$ratios[, 1])
})

test_that("the ratios are one number for each taper and frequency", {
  expect_identical(dim(multitaper(256, 10)$ratios), c(3L, 1L))
  ratios <- multitaper(256, c(4, 10, 30), time_bandwidth = 4)$ratios
  expect_identical(dim(ratios), c(7L, 3L))
  expect_true(all(ratios > 0.9 & ratios <= 1))
  expect_true(all(diff(ratios) < 0))     # each taper keeps to its band less well
})

test_that("the window is n_cycles / frequency seconds long, rounded up", {
  len <- function(...) lengths(multitaper(...)$wavelets[[1]])
  expect_identical(len(256, c(4, 10, 30)), c(448L, 180L, 60L))
  expect_identical(len(250, 8), 219L)                  # 218.75: an odd number
  expect_identical(len(1000, 4, n_cycles = 3), 750L)   # exactly 0.75 s
  expect_identical(len(512, 30, n_cycles = 3), 52L)    # 51.2
})

test_that("the wavelets of one taper can be given to .convolve_wavelets()", {
  mt  <- multitaper(256, c(4, 10))
  x   <- matrix(sin(2 * pi * 10 * (0:1023) / 256), 1)
  out <- eeganalysis:::.convolve_wavelets(x, mt$wavelets[[1]])
  expect_identical(dim(out), c(1L, 2L, 1024L))
  # a 10 Hz wave answers far more to the 10 Hz wavelet than to the 4 Hz one
  expect_gt(Mod(out[1, 2, 512]), 20 * Mod(out[1, 1, 512]))
})

# ============================================================================
# 39. .multitaper_wavelets(): known answers
# ============================================================================

test_that("the squared sizes of every multitaper wavelet add up to 2", {
  sets <- list(multitaper(256, c(4, 10, 30)),
               multitaper(250, 8, n_cycles = 2, time_bandwidth = 1.5),
               multitaper(512, 30, time_bandwidth = 4, zero_mean = FALSE))
  for (mt in sets) {
    for (taper in mt$wavelets) {
      for (w in taper) expect_equal(sum(Mod(w)^2), 2, tolerance = 1e-12)
    }
  }
})

test_that("each wavelet is a wave of its frequency under a real window", {
  mt <- multitaper(1000, 10, time_bandwidth = 4, zero_mean = FALSE)
  for (taper in mt$wavelets) {
    expect_lt(max(abs(Im(window_of(taper[[1]], 1000, 10, 7)))), 1e-12)
  }
  # the first window is positive everywhere
  expect_true(all(Re(window_of(mt$wavelets[[1]][[1]], 1000, 10, 7)) > 0))
})

test_that("the wave is at the start of its cycle in the middle of the window", {
  # 10 Hz, 7 cycles, 1000 Hz sampling: half a window is 350 samples
  w <- multitaper(1000, 10, zero_mean = FALSE)$wavelets[[1]][[1]]
  expect_lt(abs(Arg(w[351])), 1e-10)
  expect_equal(Arg(w[351 + 25]), pi / 2, tolerance = 1e-10)   # a quarter turn on
})

test_that("window number m changes its sign m - 1 times", {
  mt <- multitaper(512, 8, time_bandwidth = 4, zero_mean = FALSE)
  changes <- vapply(mt$wavelets, function(taper) {
    sign_changes(Re(window_of(taper[[1]], 512, 8, 7)))
  }, numeric(1))
  expect_equal(changes, 0:6)
})

test_that("a window is a symmetric one of n + 1 points without the last", {
  for (setting in list(c(256, 10), c(250, 8))) {       # 180 and 219 samples
    for (taper in multitaper(setting[1], setting[2], zero_mean = FALSE)$wavelets) {
      size <- Mod(taper[[1]])
      expect_equal(size[-1], rev(size[-1]), tolerance = 1e-10)
    }
  }
})

test_that("the windows are very nearly at right angles to each other", {
  mt <- multitaper(512, 8, time_bandwidth = 4, zero_mean = FALSE)
  w  <- sapply(mt$wavelets, function(taper) taper[[1]])   # samples x tapers
  overlap <- Mod(crossprod(Conj(w), w)) / 2
  expect_lt(max(overlap[upper.tri(overlap)]), 0.01)
})

# ============================================================================
# 40. .multitaper_wavelets(): zero_mean
# ============================================================================

test_that("with zero_mean the samples of every taper add up to nearly nothing", {
  shifted <- multitaper(256, 10, n_cycles = 2)$wavelets
  plain   <- multitaper(256, 10, n_cycles = 2, zero_mean = FALSE)$wavelets
  for (m in 1:3) expect_lt(Mod(sum(shifted[[m]][[1]])), 1e-12)
  # without it the first taper's samples add up to about 0.06
  expect_gt(Mod(sum(plain[[1]][[1]])), 0.01)
})

test_that("multitaper wavelets have zero_mean unless it is switched off", {
  expect_identical(multitaper(256, 10), multitaper(256, 10, zero_mean = TRUE))
  expect_false(identical(multitaper(256, 10),
                         multitaper(256, 10, zero_mean = FALSE)))
})

test_that("the mean is taken off the finished wavelet, which is scaled again", {
  shifted <- multitaper(256, 10, n_cycles = 2)$wavelets
  plain   <- multitaper(256, 10, n_cycles = 2, zero_mean = FALSE)$wavelets
  for (m in 1:3) {
    by_hand <- plain[[m]][[1]] - mean(plain[[m]][[1]])
    by_hand <- by_hand / sqrt(sum(Mod(by_hand)^2) / 2)
    expect_lt(gap(shifted[[m]][[1]], by_hand), 1e-12)
  }
})

# ============================================================================
# 41. .multitaper_wavelets(): the number of cycles
# ============================================================================

test_that("each frequency can have its own number of cycles for its window", {
  mt <- multitaper(250, c(8, 13), n_cycles = c(3, 5))
  expect_identical(lengths(mt$wavelets[[1]]), c(94L, 97L))
  expect_identical(mt$wavelets[[2]][[2]],
                   multitaper(250, 13, n_cycles = 5)$wavelets[[2]][[1]])
})

test_that("one number of cycles gives every window that many", {
  expect_identical(multitaper(256, c(8, 12), n_cycles = 3),
                   multitaper(256, c(8, 12), n_cycles = c(3, 3)))
})

# ============================================================================
# 42. .multitaper_wavelets(): reference numbers
# ============================================================================
# For each setting: the ratios of the tapers, the length, and the samples at the
# first position, the tenth, the middle, 7 after it and the last. Disturbing the
# arithmetic inside the taper function by relative amounts of 1e-16 to 1e-14
# moved these samples by at most 2.3e-12, so a tolerance of 1e-10 leaves room
# for rounding on another computer.

# Chosen samples of one wavelet against the reference numbers.
expect_taper <- function(w, n, at, re, im) {
  expect_length(w, n)
  expect_lt(max(abs(Re(w[at]) - re)), 1e-10)
  expect_lt(max(abs(Im(w[at]) - im)), 1e-10)
}

test_that("reference: 256 Hz, 10 Hz, 7 cycles, 3 tapers", {
  mt <- multitaper(256, 10)
  expect_lt(max(abs(mt$ratios[, 1] -
    c(0.9999428717590041, 0.9975647091472079, 0.9594132712412556))), 1e-10)
  at <- c(1, 10, 90, 97, 180)
  expect_taper(mt$wavelets[[1]][[1]], 180, at,
    c(-0.003103063522591107, 0.00581934823684411, 0.1716264634601769,
      -8.36559951218328e-05, -0.0036612835806371226),
    c(-9.891539051520332e-06, -0.007969171366508819, -0.025480681678780585,
      0.17155141367598087, 0.0001658660338732006))
  expect_taper(mt$wavelets[[2]][[1]], 180, at,
    c(-0.018061678299275633, 0.02479648636626442, 0.006236696786012987,
      2.411460115865227e-05, 0.020312394936707556),
    c(0.0007753166617908521, -0.03262636003031968, -0.00014623285176264253,
      -0.03651074634770877, -0.00022138263833446038))
  expect_taper(mt$wavelets[[3]][[1]], 180, at,
    c(-0.06695578727094163, 0.0626059068791178, -0.10959337201596667,
      -0.0005714118988291842, -0.07137075658825522),
    c(-9.260299476284673e-05, -0.08527735623941768, 0.01607927712257895,
      -0.10403465015823977, 0.0033855457755712875))
})

test_that("reference: 250 Hz, 8 Hz, 7 cycles, a window of odd length", {
  mt <- multitaper(250, 8)
  expect_lt(max(abs(mt$ratios[, 1] -
    c(0.9999428335188109, 0.9975637396642568, 0.959405863158154))), 1e-10)
  at <- c(1, 10, 109, 116, 219)
  expect_taper(mt$wavelets[[1]][[1]], 219, at,
    c(-0.0027777609994668337, 0.001694485469757168, 0.15136530374572435,
      0.06652069906743262, -0.0031560994113188326),
    c(-2.401840723603252e-06, -0.007306013185134405, -0.04297224045116485,
      0.14153817841997945, 0.00046451865527719007))
  expect_taper(mt$wavelets[[3]][[1]], 219, at,
    c(-0.06056844544192163, 0.02049361893478714, -0.09679934161738246,
      -0.04193155331285941, -0.06320716140347314),
    c(-2.5175904872762632e-05, -0.08721309139810861, 0.02723265403980834,
      -0.08758662349519726, 0.009468489857861249))
})

test_that("reference: 512 Hz, 30 Hz, 3 cycles, 2 tapers, without the shift", {
  mt <- multitaper(512, 30, n_cycles = 3, time_bandwidth = 1.5,
                   zero_mean = FALSE)
  expect_length(mt$wavelets, 2)
  expect_lt(max(abs(mt$ratios[, 1] -
    c(0.9989027851127871, 0.96872718010228))), 1e-10)
  at <- c(1, 10, 26, 33, 52)
  expect_taper(mt$wavelets[[1]][[1]], 52, at,
    c(-0.022645054609987218, 0.12055916343931884, 0.28814337647861077,
      -0.18928154765258112, -0.030151748304481335),
    c(-8.319658093391359e-18, 0.020918999277171873, -0.06470475894826488,
      0.18928154765258148, 0.002224126573088071))
  expect_taper(mt$wavelets[[2]][[1]], 52, at,
    c(-0.1030196419962949, 0.24243360640614156, 0.02963280244703244,
      0.11847595163179998, 0.12117078724799082),
    c(-3.784880244602064e-17, 0.04206622120204802, -0.0066542683115921545,
      -0.11847595163180022, -0.008938094238475814))
})

test_that("reference: 1000 Hz, 4 Hz, 3 cycles, 7 tapers", {
  mt <- multitaper(1000, 4, n_cycles = 3, time_bandwidth = 4)
  expect_lt(max(abs(mt$ratios[, 1] -
    c(0.9999999997057045, 0.9999999723395143, 0.9999987906256845,
      0.9999675698254714, 0.9994102703058826, 0.99250599734312,
      0.9366581364238499))), 1e-10)
  at <- c(1, 10, 375, 382, 750)
  expect_taper(mt$wavelets[[1]][[1]], 750, at,
    c(-0.0006957896698454538, -0.000707505785084188, 0.10166290795541276,
      0.10038519964234853, -0.000696727812918071),
    c(-1.6640300280315084e-15, -3.8099286624520896e-06, -0.0025729748037105174,
      0.015358516559869528, 1.452315753986226e-07))
  expect_taper(mt$wavelets[[4]][[1]], 750, at,
    c(-0.001515351776918705, -0.0031095413227647598, -0.001615329134137021,
      0.009567898961786366, 0.0016745852225152928),
    c(-0.01947021820584108, -0.020186291774726382, -0.019429561148223775,
      -0.01801668379957738, -0.019512263128178414))
  expect_taper(mt$wavelets[[7]][[1]], 750, at,
    c(-0.036380894308098155, -0.04837020886628004, -0.03152221268165711,
      -0.030122878269841193, -0.037931871022977987),
    c(-1.7753211537506629e-15, -0.015495997299971953, 0.0012691433725986446,
      -0.007458865209641518, 0.0014302695838595116))
})

test_that("reference: 256 Hz, 10 Hz, 2 cycles, where the shift is large", {
  mt <- multitaper(256, 10, n_cycles = 2)
  expect_lt(max(abs(mt$ratios[, 1] -
    c(0.9999441236472008, 0.9975966013193882, 0.959657898897682))), 1e-10)
  at <- c(1, 10, 26, 33, 52)
  expect_taper(mt$wavelets[[1]][[1]], 52, at,
    c(0.005822708741651436, -0.05557515135618461, 0.3150071982079479,
      -0.0010959419403065531, 0.010113196182313443),
    c(-9.48364824871909e-05, 0.07336187394498025, -0.04698430794035129,
      0.278177354965191, -0.0006455061270823712))
  expect_taper(mt$wavelets[[3]][[1]], 52, at,
    c(0.1876744909975503, -0.12147821555503711, -0.15504255061268604,
      0.050137265584100595, 0.21682308425641603),
    c(0.005198594154500183, 0.2365952836085517, 0.0356341448129872,
      -0.0750264283086804, -0.002990155018115511))
})

test_that("reference: two frequencies with their own numbers of cycles", {
  mt <- multitaper(250, c(8, 13), n_cycles = c(3, 5), time_bandwidth = 2.5)
  expect_lt(max(abs(mt$ratios - cbind(
    c(0.9999972266646114, 0.9998446164969529, 0.996238792450344,
      0.9522613299753684),
    c(0.9999972241020119, 0.9998445192985547, 0.9962373841859259,
      0.9522530874919516)))), 1e-10)
  expect_taper(mt$wavelets[[4]][[1]], 94, c(1, 10, 47, 54, 94),
    c(-0.11235359230248258, 0.05388650211319059, -0.01985202358934554,
      0.03842714409184644, 0.12925476774970637),
    c(0.010074152046095209, -0.20740123182756875, 0.013772445262179665,
      0.11625354812544827, -0.009421427248814323))
  expect_taper(mt$wavelets[[4]][[2]], 97, c(1, 10, 48, 55, 97),
    c(-0.1110671090502325, 0.21445417720207652, -0.028149904667490237,
      -0.03589021102069504, 0.12683568223652844),
    c(0.007447009887486704, -0.036239698130370285, 0.017822291056530545,
      0.10182147069313319, 0.0010717196365784434))
})

# ============================================================================
# 43. Multitaper on continuous data: input checks
# ============================================================================

# eeg_tfr() with the multitaper method, without its printout.
mtfr <- function(...) eeg_tfr(..., method = "multitaper", verbose = FALSE)

test_that("only 'morlet' and 'multitaper' are methods", {
  expect_error(tfr(make_tfr_eeg(), freqs = 10, method = "welch"),
               "should be one of")
})

test_that("time_bandwidth is refused with the Morlet method", {
  expect_error(tfr(make_tfr_eeg(), freqs = 10, time_bandwidth = 2),
               "only used with method")
})

test_that("settings that multitaper cannot use are refused", {
  eeg <- make_tfr_eeg()
  expect_error(mtfr(eeg, freqs = 10, time_bandwidth = 1), "'time_bandwidth'")
  expect_error(mtfr(eeg, freqs = 90, n_cycles = 1), "too short at 90 Hz")
  expect_error(mtfr(eeg, freqs = c(10, 101)), "half the sampling rate")
  # 7 cycles of 1 Hz are 7 s, the recording is 3 s
  expect_error(mtfr(eeg, freqs = 1), "longer than the signal")
})

# ============================================================================
# 44. Multitaper on continuous data: the result
# ============================================================================

test_that("a multitaper result says how it was made", {
  r <- mtfr(make_tfr_eeg(), freqs = c(23, 5, 7))
  expect_s3_class(r, "eeg_tfr")
  expect_identical(dim(r$power), c(2L, 3L, 600L))
  expect_identical(rownames(r$power), c("A", "B"))
  expect_identical(r$frequencies, c(23, 5, 7))
  expect_identical(r$times, t600)
  expect_identical(r$method, "multitaper")
  expect_identical(r$time_bandwidth, 2)                     # the default
  expect_identical(r$n_tapers, 3L)
  expect_identical(r$power, mtfr(make_tfr_eeg(), freqs = c(23, 5, 7),
                                 time_bandwidth = 2)$power)
  morlet_result <- tfr(make_tfr_eeg(), freqs = 10)
  expect_null(morlet_result$time_bandwidth)
  expect_null(morlet_result$n_tapers)
})

test_that("the multitaper power adds up the tapers, each by its ratio", {
  freqs <- c(5, 7, 23)
  made  <- multitaper(200, freqs, n_cycles = 5, time_bandwidth = 3)
  want  <- 0
  for (m in 1:5) {
    one  <- Mod(convolve(sig2, made$wavelets[[m]]))^2
    want <- want + sweep(one, 2, made$ratios[m, ], "*")
  }
  want <- 2 * sweep(want, 2, colSums(made$ratios), "/")
  r <- mtfr(make_tfr_eeg(), freqs = freqs, n_cycles = 5, time_bandwidth = 3)
  expect_lt(max(abs(unname(r$power) - unname(want))), 1e-9)
})

test_that("on noise, multitaper power is about twice the Morlet power", {
  set.seed(1)
  noise <- new_eeg(matrix(rnorm(20000), 1), "Cz", 200)
  morlet_mean <- mean(tfr(noise, freqs = 20)$power)
  for (nw in c(1.5, 2, 4)) {
    times_more <- mean(mtfr(noise, freqs = 20, time_bandwidth = nw)$power) /
      morlet_mean
    expect_gt(times_more, 1.8)
    expect_lt(times_more, 2.2)
  }
})

test_that("the multitaper power says WHEN: 10 Hz first, then 20 Hz", {
  t2  <- (0:511) / 256
  eeg <- new_eeg(matrix(c(sin(2 * pi * 10 * t2), sin(2 * pi * 20 * t2)), 1),
                 "Cz", 256)
  r <- mtfr(eeg, freqs = c(10, 20))
  expect_gt(r$power["Cz", 1, 257], 100 * r$power["Cz", 2, 257])    # at 1 s
  expect_gt(r$power["Cz", 2, 769], 100 * r$power["Cz", 1, 769])    # at 3 s
})

test_that("multitaper works with decim, any channels and cycles per frequency", {
  eeg  <- make_tfr_eeg()
  full <- mtfr(eeg, freqs = c(5, 23))
  r    <- mtfr(eeg, freqs = c(5, 23), decim = 7)
  kept <- seq(1, 600, by = 7)
  expect_identical(r$times, t600[kept])
  expect_identical(r$power, full$power[, , kept])
  expect_identical(mtfr(eeg, freqs = 10, channels = "all")$channels,
                   c("A", "B", "EOG1"))
  both <- mtfr(eeg, freqs = c(10, 20), n_cycles = c(3, 9))
  a <- mtfr(eeg, freqs = 10, n_cycles = 3)
  b <- mtfr(eeg, freqs = 20, n_cycles = 9)
  expect_lt(max(abs(both$power[, 1, ] - a$power[, 1, ])), 1e-9)
  expect_lt(max(abs(both$power[, 2, ] - b$power[, 1, ])), 1e-9)
})

test_that("a multitaper result can be baseline corrected and drawn", {
  r <- mtfr(make_tfr_eeg(), freqs = c(5, 7, 23))
  b <- eeg_tfr_baseline(r, c(0.5, 1), "ratio", verbose = FALSE)
  inside <- r$times >= 0.5 - 1e-8 & r$times <= 1 + 1e-8
  expect_equal(unname(rowMeans(b$power["A", , inside])), c(1, 1, 1),
               tolerance = 1e-12)
  pdf(NULL)
  on.exit(dev.off())
  drawn <- plot(b, channels = "A")
  expect_identical(dim(drawn$values), c(3L, 600L))
})

# ============================================================================
# 45. Multitaper on continuous data: bad stretches and missing values
# ============================================================================

# Which time points use one of the samples first..last: found by sliding a window
# of ones, as long as the wavelet, along a signal that is 1 at those samples.
uses_bad <- function(freq, first, last, decim = 1) {
  size <- length(multitaper(200, freq)$wavelets[[1]][[1]])
  bad  <- as.numeric(seq_len(600) %in% first:last)
  Mod(convolve(bad, list(rep(1, size)), decim)[1, 1, ]) > 0.5
}

test_that("a multitaper value is missing exactly when its window is touched", {
  eeg   <- make_tfr_eeg()
  clean <- mtfr(eeg, freqs = c(5, 23))
  r     <- mtfr(mark(eeg, 301, 320), freqs = c(5, 23))
  # one window of even and one of odd length
  expect_identical(lengths(multitaper(200, c(5, 23))$wavelets[[1]]),
                   c(280L, 61L))
  for (k in 1:2) {
    miss <- uses_bad(c(5, 23)[k], 301, 320)
    for (ch in c("A", "B")) {
      expect_identical(is.na(r$power[ch, k, ]), miss)
      # every other value is what it was without the stretch
      expect_lt(max(abs(r$power[ch, k, !miss] - clean$power[ch, k, !miss])),
                1e-9)
    }
  }
})

test_that("an even window reaches one sample further back than ahead", {
  r <- mtfr(mark(make_tfr_eeg(), 301, 301), freqs = 5)
  # a window of 280 samples uses 140 samples before a time point and 139 after
  expect_identical(range(which(is.na(r$power["A", 1, ]))), c(162L, 441L))
})

test_that("multitaper bad stretches at the ends and with decim", {
  eeg <- make_tfr_eeg()
  for (stretch in list(c(1, 5), c(596, 600))) {
    r <- mtfr(mark(eeg, stretch[1], stretch[2]), freqs = c(5, 23))
    expect_identical(is.na(r$power["A", 1, ]),
                     uses_bad(5, stretch[1], stretch[2]))
    expect_identical(is.na(r$power["A", 2, ]),
                     uses_bad(23, stretch[1], stretch[2]))
  }
  r <- mtfr(mark(eeg, 301, 320), freqs = c(5, 23), decim = 7)
  expect_identical(is.na(r$power["B", 1, ]), uses_bad(5, 301, 320, decim = 7))
  expect_identical(is.na(r$power["B", 2, ]), uses_bad(23, 301, 320, decim = 7))
})

test_that("what is inside a bad stretch reaches no multitaper value", {
  eeg <- make_tfr_eeg()
  eeg$data[1:2, 301:320] <- 500                          # something large
  unmarked <- mtfr(eeg, freqs = c(5, 23))
  r    <- mtfr(mark(eeg, 301, 320), freqs = c(5, 23))
  kept <- !is.na(r$power)
  expect_lt(max(abs(r$power[kept] - unmarked$power[kept]) /
                  unmarked$power[kept]), 1e-8)
  for (junk in list(NA_real_, Inf)) {
    x <- mark(eeg, 301, 320)
    x$data[1:2, 301:320] <- junk
    got <- expect_silent(mtfr(x, freqs = c(5, 23)))
    expect_identical(is.na(got$power), is.na(r$power))
  }
})

test_that("multitaper warns about channels and frequencies with nothing left", {
  eeg <- make_tfr_eeg()
  eeg$data["B", 100] <- NA
  expect_warning(r <- mtfr(eeg, freqs = 23), "NaN/Inf.*B")
  expect_true(all(is.na(r$power["B", , ])))
  expect_false(anyNA(r$power["A", , ]))
  expect_warning(r <- mtfr(mark(make_tfr_eeg(), 100, 500), freqs = c(5, 23)),
                 "No value is left for 5 Hz")
  expect_true(all(is.na(r$power[, 1, ])))
})

# ============================================================================
# 46. Multitaper: what is printed
# ============================================================================

test_that("the summary and print() name the method and the tapers", {
  eeg <- make_tfr_eeg()
  # kept in r, so that only the summary is printed and not the result as well
  out <- capture.output(r <- eeg_tfr(eeg, freqs = c(5, 23), channels = "all",
                                     method = "multitaper"))
  expect_true(any(grepl("Time-frequency, multitaper", out)))
  expect_true(any(grepl("Longest wavelet: +280 samples", out)))
  expect_true(any(grepl("Tapers: +3 \\(time_bandwidth 2\\)", out)))
  shown <- capture.output(print(r))
  expect_true(any(grepl("Method: +MULTITAPER", shown)))
  expect_true(any(grepl("Tapers: +3 \\(time_bandwidth 2\\)", shown)))
  # nothing about tapers for the Morlet method
  out <- capture.output(r <- eeg_tfr(eeg, freqs = 10, channels = "all"))
  expect_false(any(grepl("Tapers", out)))
  expect_false(any(grepl("Tapers", capture.output(print(r)))))
})

# ============================================================================
# 47. Multitaper: reference numbers
# ============================================================================
# The recording "sig2" again. Disturbing the arithmetic inside the taper
# function by relative amounts of 1e-16 to 1e-14 moved these powers by at most
# 5e-9 (the largest are above 2000), so the tolerance is 1e-7.

test_that("reference: multitaper power with the default settings", {
  r  <- mtfr(make_tfr_eeg(), freqs = c(5, 7, 23))
  at <- c(1, 40, 301, 600)
  want <- list(
    A = rbind(
      c(20.384642455175243, 14.083958257823657, 6.142105801199665,
        19.114714020988263),
      c(266.9291563189956, 358.7482529555489, 572.0588776731367,
        270.25700580209127),
      c(8.478875118740367, 17.294815851136537, 17.546825432431124,
        10.093946588463732)),
    B = rbind(
      c(1035.4168616845245, 1289.1554335836277, 2209.7414181056206,
        1042.0245373780224),
      c(238.96546827981672, 268.7886240119532, 151.7570188062268,
        358.09895552130774),
      c(4.684130581907224, 0.11641486463038273, 0.10229076713428982,
        18.71147467877164)))
  for (ch in c("A", "B")) {
    expect_lt(max(abs(r$power[ch, , at] - want[[ch]])), 1e-7)
  }
})

test_that("reference: multitaper with its own cycles, 5 tapers and decim", {
  r <- mtfr(make_tfr_eeg(), freqs = c(23, 5), n_cycles = c(9, 3),
            time_bandwidth = 3, decim = 7)
  expect_identical(dim(r$power), c(2L, 2L, 86L))
  expect_identical(r$n_tapers, 5L)
  at <- c(1, 10, 86)
  want <- list(
    A = rbind(
      c(6.790211630298781, 14.927554525976015, 9.16667740145335),
      c(101.61720802985926, 215.97883851478915, 110.83857706203224)),
    B = rbind(
      c(5.0445016617795115, 0.25739967275195996, 14.74953300272144),
      c(268.28817996539675, 594.4833380842449, 607.4806980702768)))
  for (ch in c("A", "B")) {
    expect_lt(max(abs(r$power[ch, , at] - want[[ch]])), 1e-7)
  }
})

# ============================================================================
# 48. Multitaper on epochs and averaged data: the result
# ============================================================================

test_that("multitaper epochs give power and ITC for each condition", {
  r <- mtfr(make_tfr_epochs(), freqs = c(23, 5, 7))
  expect_s3_class(r, "eeg_tfr")
  expect_identical(names(r$power), c("2", "1"))
  expect_identical(names(r$itc), c("2", "1"))
  expect_identical(dim(r$power[["2"]]), c(2L, 3L, 600L))
  expect_identical(dim(r$itc[["1"]]), c(2L, 3L, 600L))
  expect_identical(rownames(r$itc[["1"]]), c("A", "B"))
  expect_identical(r$frequencies, c(23, 5, 7))
  expect_identical(r$conditions, c("2", "1"))
  expect_identical(r$n_trials, c(3L, 2L))
  expect_identical(r$input_class, "eeg_epochs")
  expect_identical(r$method, "multitaper")
  expect_identical(r$time_bandwidth, 2)                     # the default
  expect_identical(r$n_tapers, 3L)
  expect_true(all(r$itc[["2"]] >= 0 & r$itc[["2"]] <= 1 + 1e-12))
  morlet_result <- tfr(make_tfr_epochs(), freqs = 10)
  expect_identical(morlet_result$method, "morlet")
  expect_null(morlet_result$time_bandwidth)
  expect_null(morlet_result$n_tapers)
})

test_that("multitaper averages give power for each condition and no ITC", {
  evoked <- make_tfr_evoked()
  r <- mtfr(evoked, freqs = c(5, 23))
  expect_identical(names(r$power), c("2", "1"))
  expect_null(r$itc)
  expect_identical(dim(r$power[["1"]]), c(2L, 2L, 600L))
  expect_equal(unname(r$n_trials), c(3, 2))
  expect_identical(r$input_class, "eeg_evoked")
  expect_identical(r$method, "multitaper")
  expect_identical(r$time_bandwidth, 2)
  expect_identical(r$n_tapers, 3L)
  morlet_result <- tfr(evoked, freqs = 10)
  expect_identical(morlet_result$method, "morlet")
  expect_null(morlet_result$n_tapers)
})

# ============================================================================
# 49. Multitaper on epochs: power and inter-trial coherence
# ============================================================================
# What epochs must give is worked out here another way: each trial is analysed
# on its own, as if it were a continuous recording.

test_that("the multitaper power of epochs is the mean over the single trials", {
  data  <- make_trials()
  freqs <- c(5, 7, 23)
  r     <- mtfr(as_epochs(data), freqs = freqs)
  alone <- lapply(1:5, function(k) {
    mtfr(new_eeg(data[1:2, , k], c("A", "B"), 200), freqs = freqs)$power
  })
  # the trials 1, 3 and 5 are of the type 2, the trials 2 and 4 of the type 1
  expect_lt(max(abs(r$power[["2"]] - Reduce(`+`, alone[c(1, 3, 5)]) / 3)),
            1e-9)
  expect_lt(max(abs(r$power[["1"]] - Reduce(`+`, alone[c(2, 4)]) / 2)), 1e-9)
})

test_that("the multitaper ITC is worked out for each taper, then averaged", {
  data  <- make_trials()
  freqs <- c(5, 7, 23)
  r     <- mtfr(as_epochs(data), freqs = freqs)
  made  <- multitaper(200, freqs)
  for (ch in 1:2) {
    by_taper <- lapply(1:3, function(m) {
      phases <- 0
      for (k in c(1, 3, 5)) {                     # the trials of the type 2
        coefs  <- convolve(data[ch, , k], made$wavelets[[m]])[1, , ]
        phases <- phases + coefs / Mod(coefs)
      }
      Mod(phases) / 3
    })
    want <- Reduce(`+`, by_taper) / 3
    expect_lt(max(abs(r$itc[["2"]][ch, , ] - want)), 1e-9)
  }
})

test_that("equal trials give their own multitaper power and an ITC of 1", {
  one  <- make_trials(1)
  same <- as_epochs(array(rep(one, 4), c(3, 600, 4)), types = rep(1L, 4))
  r    <- mtfr(same, freqs = c(5, 23))
  alone <- mtfr(new_eeg(one[1:2, , 1], c("A", "B"), 200), freqs = c(5, 23))
  expect_lt(max(abs(r$power[["1"]] - alone$power)), 1e-9)
  expect_lt(max(abs(r$itc[["1"]] - 1)), 1e-9)
})

test_that("by = \"all\" puts all trials together with multitaper", {
  ep <- make_tfr_epochs()
  r  <- mtfr(ep, freqs = c(5, 23))
  a  <- mtfr(ep, freqs = c(5, 23), by = "all")
  expect_identical(a$conditions, "all")
  expect_identical(a$n_trials, 5L)
  expect_lt(max(abs(a$power[["all"]] -
                      (3 * r$power[["2"]] + 2 * r$power[["1"]]) / 5)), 1e-9)
})

test_that("more than 50 trials are all counted, with every taper", {
  data <- make_trials(120)
  r    <- mtfr(as_epochs(data, types = rep(1L, 120)), freqs = c(7, 23),
               channels = "A")
  # the 120 trials of channel A as 120 channels of one recording
  trials <- t(data[1, , ])
  alone  <- mtfr(new_eeg(trials, paste0("T", 1:120), 200), freqs = c(7, 23))
  expect_lt(max(abs(r$power[["1"]]["A", , ] - colMeans(alone$power))), 1e-9)
  made <- multitaper(200, c(7, 23))
  itc  <- 0
  for (m in 1:3) {
    coefs <- convolve(trials, made$wavelets[[m]])
    itc   <- itc + Mod(colSums(coefs / Mod(coefs))) / 120
  }
  expect_lt(max(abs(r$itc[["1"]]["A", , ] - itc / 3)), 1e-9)
})

test_that("the multitaper settings reach epochs and averages", {
  data <- make_trials()
  all3 <- c("A", "B", "EOG1")
  run  <- function(obj) {
    mtfr(obj, freqs = c(23, 5), n_cycles = c(9, 3), time_bandwidth = 3,
         decim = 7, channels = "all")
  }
  r <- run(as_epochs(data))
  expect_identical(r$channels, all3)
  expect_identical(r$time_bandwidth, 3)
  expect_identical(r$n_tapers, 5L)
  expect_identical(r$times, (t600 - 1)[seq(1, 600, by = 7)])
  alone <- lapply(c(2, 4), function(k) {
    run(new_eeg(data[, , k], all3, 200))$power
  })
  expect_lt(max(abs(r$power[["1"]] - (alone[[1]] + alone[[2]]) / 2)), 1e-9)
  evoked <- make_tfr_evoked()
  r <- run(evoked)
  expect_identical(r$n_tapers, 5L)
  expect_lt(max(abs(r$power[["1"]] -
                      run(new_eeg(evoked$evoked[["1"]], all3, 200))$power)),
            1e-9)
})

# ============================================================================
# 50. Multitaper on averaged data
# ============================================================================

test_that("the power of an average is the multitaper power of that signal", {
  evoked <- make_tfr_evoked()
  r <- mtfr(evoked, freqs = c(5, 7, 23))
  for (cond in c("2", "1")) {
    alone <- mtfr(new_eeg(evoked$evoked[[cond]][1:2, ], c("A", "B"), 200),
                  freqs = c(5, 7, 23))
    expect_lt(max(abs(r$power[[cond]] - alone$power)), 1e-9)
  }
})

# ============================================================================
# 51. Multitaper on epochs and averages: missing values, printing and the rest
# ============================================================================

test_that("a missing value empties its channel in its multitaper condition", {
  data <- make_trials()
  data[2, 100, 3] <- NA                     # channel B, a trial of the type 2
  expect_warning(r <- mtfr(as_epochs(data), freqs = c(5, 23)),
                 "B in condition 2")
  expect_true(all(is.na(r$power[["2"]]["B", , ])))
  expect_true(all(is.na(r$itc[["2"]]["B", , ])))
  expect_false(anyNA(r$power[["2"]]["A", , ]))
  expect_false(anyNA(r$power[["1"]]))
  expect_false(anyNA(r$itc[["1"]]))
  evoked <- make_tfr_evoked()
  evoked$evoked[["1"]][1, 50] <- Inf
  expect_warning(r <- mtfr(evoked, freqs = 10), "A in condition 1")
  expect_true(all(is.na(r$power[["1"]]["A", , ])))
  expect_false(anyNA(r$power[["2"]]))
})

test_that("it is the multitaper window that must fit into an epoch", {
  ep <- make_tfr_epochs()
  # 7 cycles of 2 Hz are 3.5 s, an epoch is 3 s
  expect_error(mtfr(ep, freqs = 2), "longer than an epoch")
  expect_error(mtfr(make_tfr_evoked(), freqs = 2), "longer than the averaged")
  # at 2.5 Hz the window (2.8 s) fits, the Morlet wavelet (4.5 s) does not
  expect_error(tfr(ep, freqs = 2.5), "longer than an epoch")
  expect_identical(dim(mtfr(ep, freqs = 2.5)$power[["1"]]), c(2L, 1L, 600L))
})

test_that("multitaper epochs can be baseline corrected and drawn", {
  r <- mtfr(make_tfr_epochs(), freqs = c(5, 7, 23))
  b <- eeg_tfr_baseline(r, c(-0.5, -0.1), "ratio", verbose = FALSE)
  inside <- r$times >= -0.5 - 1e-8 & r$times <= -0.1 + 1e-8
  for (cond in c("2", "1")) {
    expect_equal(unname(rowMeans(b$power[[cond]]["A", , inside])), c(1, 1, 1),
                 tolerance = 1e-12)
  }
  expect_identical(b$itc, r$itc)
  pdf(NULL)
  on.exit(dev.off())
  expect_identical(names(plot(b, channels = "A")$values), c("2", "1"))
  drawn <- plot(r, what = "itc", channels = "A")
  expect_equal(drawn$values[["2"]], unname(r$itc[["2"]]["A", , ]),
               tolerance = 1e-12)
})

test_that("the summaries of multitaper epochs and averages name the tapers", {
  ep <- make_tfr_epochs()
  out <- capture.output(r <- eeg_tfr(ep, freqs = c(5, 23), channels = "all",
                                     method = "multitaper"))
  expect_true(any(grepl("Time-frequency, multitaper  \\[eeg_epochs\\]", out)))
  expect_true(any(grepl("Longest wavelet: +280 samples", out)))
  expect_true(any(grepl("Tapers: +3 \\(time_bandwidth 2\\)", out)))
  shown <- capture.output(print(r))
  expect_true(any(grepl("Method: +MULTITAPER", shown)))
  expect_true(any(grepl("Tapers: +3 \\(time_bandwidth 2\\)", shown)))
  out <- capture.output(r <- eeg_tfr(make_tfr_evoked(), freqs = 10,
                                     channels = "all", method = "multitaper",
                                     time_bandwidth = 3))
  expect_true(any(grepl("Time-frequency, multitaper  \\[eeg_evoked\\]", out)))
  expect_true(any(grepl("Tapers: +5 \\(time_bandwidth 3\\)", out)))
  # the Morlet method is named as before, without tapers
  out <- capture.output(r <- eeg_tfr(ep, freqs = 10, channels = "all"))
  expect_true(any(grepl("Morlet wavelets  \\[eeg_epochs\\]", out)))
  expect_false(any(grepl("Tapers", out)))
})

test_that("'Less reliable' counts the longer half of an even window", {
  set.seed(2)
  ep <- as_epochs(array(rnorm(2 * 128 * 3), c(2, 128, 3)))
  ep$sampling_rate <- 64
  ep$times         <- (0:127) / 64 - 1
  # 7 cycles of 8 Hz are 56 samples: 28 are used before a time point, 27 after
  out <- capture.output(r <- eeg_tfr(ep, freqs = 8, method = "multitaper"))
  expect_true(any(grepl("Longest wavelet: +56 samples", out)))
  expect_true(any(grepl("Less reliable: +up to 0.44 s", out)))
})

# ============================================================================
# 52. Multitaper on epochs and averaged data: reference numbers
# ============================================================================
# The five trials again, and their two averages. Disturbing the arithmetic
# inside the taper function by relative amounts of 1e-16 to 1e-14, and the data
# by as much, moved the powers by at most 5e-9 (the largest are above 2000) and
# the inter-trial coherence by 5e-11, so the tolerance is 1e-7.

test_that("reference: multitaper, epochs and averages, default settings", {
  r  <- mtfr(make_tfr_epochs(), freqs = c(5, 7, 23))
  a  <- mtfr(make_tfr_evoked(), freqs = c(5, 7, 23))
  at <- c(1, 40, 301, 600)
  power <- list(
    "2" = list(
      A = rbind(
        c(17.706876886859913, 11.647306645504985, 7.486984481342578,
          17.107343616811235),
        c(266.0086108668501, 357.7750565624801, 570.4165436293799,
          270.5740169495032),
        c(8.376077902019246, 18.381472934203593, 19.445693050781358,
          12.357759009352039)),
      B = rbind(
        c(1024.5204015758304, 1279.034547845839, 2243.8872207315353,
          1154.6742327822774),
        c(202.03190860695045, 239.86679122845246, 142.46790773591346,
          308.5938304622031),
        c(2.3142621656821905, 1.170275065022808, 1.0353902570356655,
          14.247368977371055))),
    "1" = list(
      A = rbind(
        c(16.283909490806238, 10.541717604151536, 7.818904803646726,
          16.245040298875843),
        c(266.7008211777602, 359.10397588871183, 570.1746875516872,
          269.5011656100189),
        c(10.690349500829653, 19.07362042211014, 18.987988080875088,
          10.148888894163587)),
      B = rbind(
        c(1021.6450559946171, 1275.8682288199745, 2245.874859997511,
          1163.4752271055168),
        c(198.3768382404445, 237.08315633077265, 141.94360885103387,
          316.887213009335),
        c(2.127310314723462, 1.143612612291465, 1.062817388396131,
          14.885436456679821))))
  itc <- list(
    "2" = list(
      A = rbind(
        c(0.0403901016200483, 0.05427877330444017, 0.14811459359828336,
          0.05829240943520169),
        c(0.060124931474175726, 0.05696948460538056, 0.08887913524421909,
          0.06675381863682141),
        c(0.4510537387814065, 0.42543301490270125, 0.4016675662905895,
          0.41270860437655954)),
      B = rbind(
        c(0.885437240084638, 0.8893909862479642, 0.8826205225919285,
          0.8736279753925983),
        c(0.8740688813191753, 0.8842326611046979, 0.8831466338658996,
          0.9240150605354452),
        c(0.8056575570183995, 0.8986865537275156, 0.9062757102715547,
          0.9873683702715246))),
    "1" = list(
      A = rbind(
        c(0.5937179806960697, 0.6620593799467196, 0.4060422938238153,
          0.5562290219275107),
        c(0.5471687174358332, 0.5488100287679488, 0.5585441534795684,
          0.530324829341552),
        c(0.9004091426631384, 0.9460966921350381, 0.689745600204124,
          0.925538919528505)),
      B = rbind(
        c(0.9560729823660618, 0.9581131962804493, 0.9572842181182931,
          0.9495732503400278),
        c(0.9514968302161128, 0.956037863886258, 0.9553487120372514,
          0.9720773130866828),
        c(0.8859192318844463, 0.9726059621629505, 0.9709463007012618,
          0.9953902769791033))))
  evoked <- list(
    "2" = list(
      A = rbind(
        c(0.0878851672190518, 0.0720747299810112, 0.016781697269470767,
          0.09451325844869655),
        c(0.8400039984443871, 1.1340301690735004, 1.7809682260463486,
          0.8578415480475422),
        c(1.667599420907416, 3.5900716535492743, 3.5943936656875106,
          1.7172702196798688)),
      B = rbind(
        c(795.3429507649073, 993.9655572477018, 1757.4025762108238,
          927.1016131181303),
        c(152.66251121526122, 183.4766234784962, 109.73079457663363,
          262.8897939087563),
        c(1.5576841191819502, 0.8963379793870965, 0.8271527632735649,
          13.741225630302509))),
    "1" = list(
      A = rbind(
        c(6.065742547001568, 4.074433216336192, 1.8763378098126557,
          5.454849898626198),
        c(77.67654403164856, 104.124145397685, 166.9533800227139,
          79.10271545294356),
        c(8.114381988183386, 16.887016185204352, 17.160288533706282,
          9.238180513054264)),
      B = rbind(
        c(930.3394787389706, 1162.2967517605973, 2052.1625252170707,
          1072.9091769495449),
        c(178.64356357652085, 214.57136142348594, 128.91019861002528,
          298.7512167112624),
        c(1.8220494137634802, 1.0337037342368292, 0.9807927835875809,
          14.687007560852567))))
  for (cond in c("2", "1")) {
    for (ch in c("A", "B")) {
      expect_lt(max(abs(r$power[[cond]][ch, , at] - power[[cond]][[ch]])), 1e-7)
      expect_lt(max(abs(r$itc[[cond]][ch, , at] - itc[[cond]][[ch]])), 1e-7)
      expect_lt(max(abs(a$power[[cond]][ch, , at] - evoked[[cond]][[ch]])),
                1e-7)
    }
  }
})

test_that("reference: the same with its own cycles, 5 tapers and decim", {
  r  <- mtfr(make_tfr_epochs(), freqs = c(23, 5),
            n_cycles = c(9, 3), time_bandwidth = 3, decim = 7)
  a  <- mtfr(make_tfr_evoked(), freqs = c(23, 5),
            n_cycles = c(9, 3), time_bandwidth = 3, decim = 7)
  at <- c(1, 10, 86)
  power <- list(
    "2" = list(
      A = rbind(
        c(7.220281907723076, 14.875689457717009, 11.182720135179746),
        c(101.239715801043, 211.17405149357782, 110.77530448012048)),
      B = rbind(
        c(2.536795776919733, 0.08893598592163252, 10.605041184588048),
        c(269.0404301791739, 625.8137852424182, 727.011460522483))),
    "1" = list(
      A = rbind(
        c(8.154180855512893, 15.283296569763447, 9.357487107603815),
        c(101.56489393779795, 210.4492342293561, 108.18875691204661)),
      B = rbind(
        c(2.4808613284203966, 0.059414219311851986, 10.955597643064879),
        c(267.5563561424549, 630.373779138053, 735.4915968329876))))
  itc <- list(
    "2" = list(
      A = rbind(
        c(0.4248410124234828, 0.31357888230009534, 0.39078026567918256),
        c(0.07774001027591666, 0.09772365067219654, 0.06099506406075532)),
      B = rbind(
        c(0.8934776005898589, 0.6554376837653665, 0.9951744902197802),
        c(0.8877646409469705, 0.9354945652635912, 0.9174049207003863))),
    "1" = list(
      A = rbind(
        c(0.9035480018958925, 0.8771358927693861, 0.9004556920725395),
        c(0.5373266200388336, 0.48942990759450017, 0.5467535259684928)),
      B = rbind(
        c(0.9768055448706978, 0.7440270758737373, 0.998330746757382),
        c(0.9564685118778149, 0.9753134168017169, 0.960156483545551))))
  evoked <- list(
    "2" = list(
      A = rbind(
        c(1.2740766810305248, 2.8310412984294016, 1.508807491055732),
        c(0.3288395555269424, 0.6305057106354091, 0.39805996952822414)),
      B = rbind(
        c(1.91391265012061, 0.033319724886340656, 10.191604229021792),
        c(208.1661524849796, 498.20982115017404, 662.4391790005263))),
    "1" = list(
      A = rbind(
        c(6.360455909532901, 13.726534138745654, 8.191972063681124),
        c(29.678716707381195, 62.63603009560615, 32.98508735791491)),
      B = rbind(
        c(2.2315236643452288, 0.036623847758923966, 10.790662895851977),
        c(243.28858467469846, 579.621552344719, 709.8291672491542))))
  for (cond in c("2", "1")) {
    for (ch in c("A", "B")) {
      expect_lt(max(abs(r$power[[cond]][ch, , at] - power[[cond]][[ch]])), 1e-7)
      expect_lt(max(abs(r$itc[[cond]][ch, , at] - itc[[cond]][[ch]])), 1e-7)
      expect_lt(max(abs(a$power[[cond]][ch, , at] - evoked[[cond]][[ch]])),
                1e-7)
    }
  }
})

# ============================================================================
# The faster way of sliding the wavelets
# ============================================================================

# The convolution is done through the Fourier transform, with a transform that
# is as long as the signal plus half of the longest wavelet, and .tfr_group()
# adds up the trials without keeping the values of each. These suites compare
# all of it with the convolution worked out the slow, plain way, which shares no
# code with the transform.

size_of <- eeganalysis:::.conv_size
group   <- eeganalysis:::.tfr_group

# The convolution done by plain sums: every sample of the signal adds a copy of
# the wavelet, and the part that lines up with the signal is kept (the same part
# that .convolve_wavelets() keeps).
plain_convolve <- function(x, w, decim = 1) {
  full <- complex(length(x) + length(w) - 1L)
  for (j in seq_along(x)) {
    at <- j + seq_along(w) - 1L
    full[at] <- full[at] + x[j] * w
  }
  full[(length(w) - 1L) %/% 2L + seq(1L, length(x), by = decim)]
}

# What eeg_tfr() should give for the trials of one channel (time points x
# trials), worked out with plain_convolve(), taper by taper: the power and the
# ITC, frequencies x kept time points.
plain_tfr <- function(trials, made, decim = 1) {
  n_keep <- length(seq(1L, nrow(trials), by = decim))
  power  <- 0
  itc    <- 0
  for (m in seq_along(made$tapers)) {
    squared <- 0
    phases  <- 0
    for (k in seq_len(ncol(trials))) {
      coefs <- t(vapply(made$tapers[[m]],
                        function(w) plain_convolve(trials[, k], w, decim),
                        complex(n_keep)))
      squared <- squared + Mod(coefs)^2
      phases  <- phases + coefs / Mod(coefs)
    }
    power <- power + made$weights[m, ] * squared / ncol(trials)
    itc   <- itc + Mod(phases) / ncol(trials)
  }
  list(power = power, itc = itc / length(made$tapers))
}

# ============================================================================
# 53. The Fourier transform and its length
# ============================================================================

test_that("the convolution equals the plain sum for every length of signal and wavelet", {
  set.seed(11)
  # signal length, wavelet length: down to one sample, up to a wavelet as long
  # as the signal, even and odd
  sizes <- list(c(1, 1), c(2, 1), c(2, 2), c(7, 7), c(7, 4), c(64, 3),
                c(64, 64), c(65, 64), c(65, 65), c(200, 11), c(301, 100),
                c(301, 301))
  for (s in sizes) {
    x         <- rnorm(s[1])
    complex_w <- complex(real = rnorm(s[2]), imaginary = rnorm(s[2]))
    real_w    <- rnorm(s[2])
    for (decim in c(1, 4)) {
      got <- convolve(x, list(complex_w, real_w), decim)
      expect_lt(gap(got[1, 1, ], plain_convolve(x, complex_w, decim)), 1e-10)
      expect_lt(gap(got[1, 2, ], plain_convolve(x, real_w, decim)), 1e-10)
    }
  }
})

test_that("half a wavelet of padding is enough, and one sample less is not", {
  set.seed(12)
  # the part that lines up with the signal, from a transform of n points
  kept_with <- function(x, w, n) {
    X <- stats::fft(c(x, numeric(n - length(x))))
    W <- stats::fft(c(w, numeric(n - length(w))))
    full <- stats::fft(X * W, inverse = TRUE) / n
    full[(length(w) - 1L) %/% 2L + seq_along(x)]
  }
  # signal length, wavelet length: even and odd wavelets, and as long as the
  # signal
  for (s in list(c(10, 2), c(10, 3), c(10, 9), c(10, 10), c(65, 64),
                 c(65, 65), c(200, 51))) {
    x    <- rnorm(s[1])
    w    <- complex(real = rnorm(s[2]), imaginary = rnorm(s[2]))
    want <- plain_convolve(x, w)
    enough <- s[1] + s[2] %/% 2
    expect_lt(gap(kept_with(x, w, enough), want), 1e-10)
    # one sample less: the end wraps onto the first kept value (or, with an odd
    # wavelet, a kept value does not even fit into the transform)
    expect_false(isTRUE(all.equal(kept_with(x, w, enough - 1), want,
                                  tolerance = 1e-8)))
  }
})

test_that("the transform is a fast length that holds the signal and half a wavelet", {
  # reference: 1536 samples and a wavelet of 896 need 1536 + 448 = 1984, and the
  # next fast length (only the factors 2, 3 and 5) is 2000
  expect_identical(size_of(1536, 896), 2000L)
  for (n in c(1, 10, 600, 1536, 30720)) {
    for (len in c(1, 2, 3, 100, 897)) {
      got <- size_of(n, len)
      expect_gte(got, n + len %/% 2)
      expect_identical(got, stats::nextn(got))         # already a fast length
      expect_lt(got, 1.25 * (n + len %/% 2) + 5)       # and not far above
    }
  }
})

# ============================================================================
# 54. The sums of a group of trials
# ============================================================================

test_that(".tfr_group adds up what .convolve_wavelets() gives, for every taper", {
  signals <- make_trials(7)[1, , ]                     # time points x trials
  for (method in c("morlet", "multitaper")) {
    made <- eeganalysis:::.tfr_wavelets(
      200, c(5, 7, 23), 5, method, if (method == "multitaper") 2 else NULL)
    for (decim in c(1, 7)) {
      got <- group(signals, made, decim)
      expect_length(got, length(made$tapers))
      for (m in seq_along(made$tapers)) {
        coefs <- convolve(t(signals), made$tapers[[m]], decim)  # trials x f x time
        unit  <- coefs / Mod(coefs)
        expect_identical(names(got[[m]]), c("squared", "re", "im"))
        expect_identical(dim(got[[m]]$squared),
                         c(3L, length(seq(1L, 600L, by = decim))))
        expect_lt(max(abs(got[[m]]$squared - colSums(Mod(coefs)^2))), 1e-8)
        expect_lt(max(abs(got[[m]]$re - colSums(Re(unit)))), 1e-9)
        expect_lt(max(abs(got[[m]]$im - colSums(Im(unit)))), 1e-9)
      }
    }
  }
})

test_that(".tfr_group takes one trial, and gives no phase for a flat one", {
  made <- eeganalysis:::.tfr_wavelets(200, c(5, 23), 5, "morlet", NULL)
  x    <- matrix(make_trials(1)[1, , ], ncol = 1)
  got  <- group(x, made, 1)[[1]]
  coefs <- convolve(t(x), made$tapers[[1]])
  expect_lt(max(abs(got$squared - colSums(Mod(coefs)^2))), 1e-9)
  # one trial: the phase is its own angle, so its size is 1
  expect_lt(max(abs(sqrt(got$re^2 + got$im^2) - 1)), 1e-12)
  # a flat signal has power 0 and no angle
  flat <- group(matrix(0, 600, 3), made, 1)[[1]]
  expect_identical(max(flat$squared), 0)
  expect_true(all(is.nan(flat$re)) && all(is.nan(flat$im)))
})

# ============================================================================
# 55. Epochs against the plain sum
# ============================================================================

test_that("a single trial left over after a group of 50 is counted", {
  data <- make_trials(51)[1, , , drop = FALSE]
  r <- tfr(as_epochs(data, types = rep(1L, 51)), freqs = c(5, 7, 23),
           n_cycles = 5)
  coefs <- convolve(t(data[1, , ]), ws3)
  expect_lt(max(abs(r$power[["1"]][1, , ] - colMeans(Mod(coefs)^2))), 1e-9)
  expect_lt(max(abs(r$itc[["1"]][1, , ] -
                      Mod(colMeans(coefs / Mod(coefs))))), 1e-9)
})

test_that("a flat channel has no multitaper power and no ITC, as with Morlet", {
  ep <- make_tfr_epochs()
  ep$data["B", , ] <- 0
  r <- mtfr(ep, freqs = 10)
  expect_identical(max(r$power[["2"]]["B", , ]), 0)
  expect_true(all(is.na(r$itc[["2"]]["B", , ])))
  expect_false(anyNA(r$itc[["2"]]["A", , ]))
})

test_that("epochs barely longer than the longest wavelet agree with the plain sum", {
  set.seed(13)
  n_tp <- 64
  data <- array(rnorm(n_tp * 4), c(1, n_tp, 4), dimnames = list("A", NULL, NULL))
  ep <- structure(list(data = data, channels = "A",
                       times = (0:(n_tp - 1)) / 200 - 0.1,
                       events = data.frame(type = rep(1L, 4)),
                       sampling_rate = 200, channel_types = "eeg",
                       bads = character(0)),
                  class = "eeg_epochs")
  for (method in c("morlet", "multitaper")) {
    # the longest wavelet is 49 samples (Morlet) or about 60 (multitaper) of 64
    freqs <- if (method == "morlet") c(20, 30) else c(10, 30)
    tb    <- if (method == "multitaper") 2 else NULL
    made  <- eeganalysis:::.tfr_wavelets(200, freqs, 3, method, tb)
    expect_gt(max(lengths(made$tapers[[1]])), 45)
    for (decim in c(1, 3)) {
      r <- eeg_tfr(ep, freqs = freqs, n_cycles = 3, decim = decim,
                   method = method, time_bandwidth = tb, verbose = FALSE)
      want <- plain_tfr(data[1, , ], made, decim)
      expect_lt(max(abs(r$power[["1"]][1, , ] - want$power)), 1e-9)
      expect_lt(max(abs(r$itc[["1"]][1, , ] - want$itc)), 1e-9)
    }
  }
})
