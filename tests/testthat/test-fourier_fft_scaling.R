# ============================================================================
#        Test File for the amplitude and power scaling of eeg_fft()
# ============================================================================
#
# eeg_fft() reports the height (amplitude, uV) and the power (uV^2) of every
# frequency. Four details decide the numbers:
#
#   1. The spectrum is divided by the sum of the window over the real
#      samples, so a 5 uV sine reads 5 uV with every window (dividing by the
#      FFT length gave 2.50 uV with "hann", 2.70 with "hamming" and 2.10
#      with "blackman").
#   2. Zeros added for a longer n_fft come after the window and are not
#      counted (dividing by n_fft halved every amplitude with n_fft = 2n).
#   3. A shorter n_fft keeps the first n_fft samples and makes the window
#      for them (the old order windowed the whole signal and then cut it,
#      which left only the rising half of the window).
#   4. Power is the mean square of each wave: amplitude^2 / 2 for a sine
#      (amplitude^2 at 0 Hz and at the top bin of an even n_fft), the
#      "spectrum" scaling of SciPy's periodogram (it used to be
#      amplitude^2, twice as much).
#
# The reference numbers come from scipy.signal.periodogram (SciPy 1.17.1,
# scaling = "spectrum"), computed on a signal that is rebuilt here exactly
# (no random numbers).
#
# Test suites:
#   1. A 5 uV sine reads 5 uV with every window, and has power 12.5 uV^2
#   2. The power against SciPy's periodogram (windows, longer and shorter
#      n_fft, with and without removing the mean)
#   3. Longer and shorter n_fft: added zeros change nothing, a shorter n_fft
#      is the same as cutting the signal first
#   4. Power and amplitude: power = amplitude^2 / 2, and with no window the
#      power adds up to the mean square of the signal
#   5. All kinds of input give the same spectrum
#   6. The phase is unchanged
#
# Author: Christos Dalamarinis
# Date: Nov 2026
# ============================================================================

library(testthat)
library(eeganalysis)

SR_F <- 200   # sampling rate (Hz); 400 samples = 2 s, frequency steps 0.5 Hz

# A fixed test signal: a 7 uV offset, a 5 uV sine at 10 Hz (on a frequency
# point), a 3 uV wave at 23.3 Hz (between frequency points) and 90 small
# sines from 1 to 90 Hz, so that every frequency has some power.
fft_signal <- function(n) {
  t <- (seq_len(n) - 1) / SR_F
  x <- 7 + 5 * sin(2 * pi * 10 * t) + 3 * cos(2 * pi * 23.3 * t + 0.4)
  for (f in 1:90) x <- x + (0.2 + (f %% 5) / 10) * sin(2 * pi * f * t + 0.3 * f)
  x
}

# One-channel objects of each kind, all holding the same samples
fft_eeg <- function(x) {
  structure(list(data = matrix(x, nrow = 1L), channels = "Cz",
                 sampling_rate = SR_F), class = "eeg")
}
fft_epochs <- function(x) {
  structure(list(data = array(x, dim = c(1L, length(x), 1L)),
                 channels = "Cz", sampling_rate = SR_F), class = "eeg_epochs")
}
fft_evoked <- function(x) {
  structure(list(evoked = list(cond1 = matrix(x, nrow = 1L)),
                 conditions = "cond1", channels = "Cz",
                 sampling_rate = SR_F), class = "eeg_evoked")
}

# 5 uV sine at 10 Hz (on a frequency point for 400 samples)
sine_5uv <- function(n, f = 10) 5 * sin(2 * pi * f * (seq_len(n) - 1) / SR_F)

# Value of a spectrum at one frequency
at_freq <- function(spec, field, f) {
  unname(spec[[field]][1L, which.min(abs(spec$frequencies - f))])
}


# ============================================================================
# TEST SUITE 1: A 5 uV sine reads 5 uV with every window
# ============================================================================

test_that("eeg_fft(): a 5 uV sine reads 5 uV and 12.5 uV^2 with every window", {
  for (w in c("hann", "hamming", "blackman", "none")) {
    spec <- eeg_fft(fft_eeg(sine_5uv(400L)), window = w, verbose = FALSE)
    expect_equal(at_freq(spec, "amplitude", 10), 5, tolerance = 1e-12,
                 info = w)
    expect_equal(at_freq(spec, "power", 10), 12.5, tolerance = 1e-12,
                 info = w)
  }
})

# Halfway between two frequency points the Hann window reads less: the
# reference number is SciPy's for the same signal.
test_that("eeg_fft(): a sine halfway between two frequency points reads 4.244 uV with hann", {
  spec <- eeg_fft(fft_eeg(sine_5uv(400L, f = 10.25)), verbose = FALSE)
  expect_equal(max(spec$amplitude[1L, ]), 4.244154079314505,
               tolerance = 1e-9)
})


# ============================================================================
# TEST SUITE 2: The power against SciPy's periodogram
# ============================================================================

# Each case: window, n_fft, remove_dc, the bins checked (0-based) and SciPy's
# power there. remove_dc = TRUE is SciPy's detrend = "constant".
test_that("eeg_fft(): the power equals SciPy's periodogram (scaling = 'spectrum')", {
  cases <- list(
    list("hann", NULL, TRUE, c(3, 20, 47, 100),
         c(0.05990738086684658, 11.530172676645009, 2.334045743003462,
           0.020000223422370157)),
    list("hamming", NULL, TRUE, c(3, 20, 47, 100),
         c(0.0438234588746993, 11.518637321029454, 2.371905244095518,
           0.020049774033512574)),
    list("blackman", NULL, TRUE, c(3, 20, 47, 100),
         c(0.08490521635141397, 11.150467483781732, 2.250803885344746,
           0.0397656134821537)),
    list("none", NULL, TRUE, c(3, 20, 47, 100, 200),
         c(9.590926091068771e-05, 11.452579743427915, 2.5961309863884994,
           0.020580875169017934, 5.156009312150596e-05)),
    # n_fft longer than the signal: zeros added after the window
    list("hann", 1000L, TRUE, c(3, 20, 47, 100),
         c(0.017964262103295943, 0.18000950395637913, 0.9266506826036085,
           0.020355800466041938)),
    list("none", 1000L, TRUE, c(3, 20, 47, 100, 500),
         c(0.025096842755352837, 0.17089655572259715, 0.4141139027282397,
           0.014424649097381604, 5.1560093121505455e-05)),
    # n_fft shorter than the signal: the first n_fft samples, odd and even
    list("hann", 301L, TRUE, c(3, 20, 47, 100),
         c(0.09739192445510983, 0.16937255177554714, 0.06366267326510312,
           0.07268024940780504)),
    list("blackman", 256L, TRUE, c(3, 20, 47, 100),
         c(0.04526057544092385, 0.012296141474060975, 0.033754541543652136,
           0.06524036373961185)),
    # mean kept: the 0 Hz bin holds the 7 uV offset (not doubled)
    list("hann", NULL, FALSE, c(0, 3, 20, 47, 100),
         c(49.000082230982, 0.059907380866846556, 11.530172676645005,
           2.334045743003462, 0.02000022342237015)),
    list("none", 256L, FALSE, c(0, 3, 20, 47, 100, 128),
         c(50.54597292212683, 0.01745778244924195, 0.05303379028329486,
           0.07143223656559704, 0.08204172348279654, 4.967823407571973e-06))
  )
  for (cs in cases) {
    spec <- eeg_fft(fft_eeg(fft_signal(400L)), window = cs[[1]],
                    n_fft = cs[[2]], remove_dc = cs[[3]], verbose = FALSE)
    label <- paste(cs[[1]], if (is.null(cs[[2]])) "n_fft NULL" else cs[[2]],
                   "remove_dc", cs[[3]])
    expect_equal(unname(spec$power[1L, cs[[4]] + 1]), cs[[5]],
                 tolerance = 1e-9, info = label)
  }
})


# ============================================================================
# TEST SUITE 3: Longer and shorter n_fft
# ============================================================================

# Zeros added after the window are not counted: the 5 uV sine still reads 5.
test_that("eeg_fft(): adding zeros (n_fft = 2n) does not change the height of a wave", {
  for (w in c("none", "hann")) {
    spec <- eeg_fft(fft_eeg(sine_5uv(400L)), window = w, n_fft = 800L,
                    verbose = FALSE)
    expect_equal(at_freq(spec, "amplitude", 10), 5, tolerance = 1e-12,
                 info = w)
  }
})

# A shorter n_fft must give exactly what the first n_fft samples give on
# their own, with the window made for those samples.
test_that("eeg_fft(): a shorter n_fft is the same as cutting the signal first", {
  x <- fft_signal(400L)
  for (m in c(256L, 301L)) {
    cut  <- eeg_fft(fft_eeg(x), n_fft = m, verbose = FALSE)
    part <- eeg_fft(fft_eeg(x[seq_len(m)]), verbose = FALSE)
    expect_equal(cut$power, part$power, tolerance = 1e-12, info = m)
    expect_equal(cut$amplitude, part$amplitude, tolerance = 1e-12, info = m)
  }
})


# ============================================================================
# TEST SUITE 4: Power and amplitude
# ============================================================================

# power = amplitude^2 / 2 on every bin with a mirror twin; amplitude^2 at
# 0 Hz and at the top bin of an even n_fft (no twin).
test_that("eeg_fft(): power is amplitude^2 / 2, and amplitude^2 at 0 Hz and the even top bin", {
  for (n in c(400L, 401L)) {
    spec <- eeg_fft(fft_eeg(fft_signal(n)), remove_dc = FALSE,
                    verbose = FALSE)
    p <- spec$power[1L, ]
    a <- spec$amplitude[1L, ]
    k <- length(p)
    twin <- if (n %% 2 == 0) 2:(k - 1) else 2:k
    expect_equal(p[twin], a[twin]^2 / 2, tolerance = 1e-12, info = n)
    expect_equal(p[1], a[1]^2, tolerance = 1e-12, info = n)
    if (n %% 2 == 0) expect_equal(p[k], a[k]^2, tolerance = 1e-12)
  }
})

# With no window and no zeros added, the power adds up to mean(x^2) exactly
# (it used to add up to twice that).
test_that("eeg_fft(): with no window the power adds up to the mean square of the signal", {
  for (n in c(400L, 401L)) {
    x    <- fft_signal(n)
    spec <- eeg_fft(fft_eeg(x), window = "none", remove_dc = FALSE,
                    verbose = FALSE)
    expect_equal(sum(spec$power[1L, ]), mean(x^2), tolerance = 1e-12,
                 info = n)
  }
})


# ============================================================================
# TEST SUITE 5: All kinds of input give the same spectrum
# ============================================================================

# 'eeg', 'eeg_epochs' (one epoch, per_epoch FALSE and TRUE) and 'eeg_evoked'
# go through four separate calls inside eeg_fft(); all must pass the window
# and the mean removal on, also with a shorter n_fft.
test_that("eeg_fft(): eeg, eeg_epochs and eeg_evoked give the same spectrum", {
  x <- fft_signal(400L)
  for (m in list(NULL, 301L)) {
    ref <- eeg_fft(fft_eeg(x), n_fft = m, verbose = FALSE)$power
    ep0 <- eeg_fft(fft_epochs(x), n_fft = m, verbose = FALSE)$power
    ep1 <- eeg_fft(fft_epochs(x), n_fft = m, per_epoch = TRUE,
                   verbose = FALSE)$power
    evk <- eeg_fft(fft_evoked(x), n_fft = m, verbose = FALSE)$power$cond1
    expect_equal(unname(ep0), unname(ref), tolerance = 1e-12)
    expect_equal(unname(ep1), unname(ref), tolerance = 1e-12)
    expect_equal(unname(evk), unname(ref), tolerance = 1e-12)
  }
})


# ============================================================================
# TEST SUITE 6: The phase
# ============================================================================

test_that("eeg_fft(): the phase of cos(2 pi 10 t + 0.7) is 0.7 rad", {
  x <- cos(2 * pi * 10 * (seq_len(400L) - 1) / SR_F + 0.7)
  for (w in c("none", "hann")) {
    spec <- eeg_fft(fft_eeg(x), window = w, verbose = FALSE)
    expect_equal(at_freq(spec, "phase", 10), 0.7, tolerance = 1e-9,
                 info = w)
  }
})
