# ============================================================================
#        Test File for eeg_band_power(method = "fft")
# ============================================================================
#
# eeg_fft() gives, at each frequency point, the power of the wave there
# (uV^2): a 20 uV sine reads 200 uV^2 at its frequency, however long the
# recording is. That is not power per Hz, so it cannot be added up over a
# band as it is (multiplied by the Hz each point stands for, the sine would
# give 75, 30 and 7.5 uV^2 for 4, 10 and 40 s instead of 200 uV^2).
#
# eeg_band_power(method = "fft") therefore turns the values into power per
# Hz first, from the same single FFT of the whole recording: the "density"
# scaling of SciPy's periodogram. A spectrum already made with eeg_fft() is
# not accepted.
#
# The reference numbers below come from scipy.signal.periodogram (SciPy
# 1.17.1, scaling = "density", detrend = "constant") added up over each band
# with scipy.integrate.trapezoid, on a signal rebuilt here exactly (no
# random numbers). Every band edge sits on a frequency point, so the
# trapezoids and eeg_band_power()'s stretches give the same total.
#
# Test suites:
#   1. Same totals as SciPy's periodogram (4 windows, with and without
#      zeros added, and with the signal cut)
#   2. A 20 uV sine gives 200 uV^2 at every recording length and window
#   3. Zeros added or signal cut with n_fft
#   4. Epochs and evoked input
#   5. The average per Hz (measure = "average")
#   6. A spectrum made with eeg_fft() stops with a clear message
#
# Author: Christos Dalamarinis
# Date: Dec 2026
# ============================================================================

library(testthat)
library(eeganalysis)

BF_BANDS <- c("delta", "theta", "alpha", "beta", "gamma")

# A fixed 6-channel signal: 20 s at 256 Hz (frequency points 0.05 Hz apart),
# an offset of 4 uV, a 10 Hz sine that grows with the channel number, waves
# at 6.3 and 21.7 Hz and 60 small sines, so that every band has power.
BF_SR <- 256
band_fft_eeg <- function() {
  n  <- 20 * BF_SR
  tt <- (0:(n - 1)) / BF_SR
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
  structure(list(data = x, channels = ch, sampling_rate = BF_SR, times = tt,
                 events = data.frame()), class = "eeg")
}

# A 20 uV sine at 10 Hz (power 20^2 / 2 = 200 uV^2), 512 Hz, given seconds
band_fft_sine <- function(secs, amp = 20) {
  sr <- 512
  tt <- (0:(secs * sr - 1)) / sr
  structure(list(data = matrix(amp * sin(2 * pi * 10 * tt), 1L,
                               dimnames = list("Cz", NULL)),
                 channels = "Cz", sampling_rate = sr, times = tt,
                 events = data.frame()), class = "eeg")
}


# ============================================================================
# TEST SUITE 1: Same totals as SciPy's periodogram
# ============================================================================

# hann / none: n_fft = signal length; hamming_pad: n_fft = 8192 (zeros added
# after the window); blackman_cut: n_fft = 2560 (only the first 10 s used)
BF_REF <- list(
  hann = list(
    delta = c(0.4049940879224446, 0.3699867051597964, 0.32497638056060923,
              0.2699631047194754, 0.42994687167923906, 0.4049940879224455),
    theta = c(4.930013769093044, 4.905010207999139, 4.870017842877796,
              4.825025312480162, 4.770035480605262, 4.929986202985462),
    alpha = c(4.949998898431481, 8.449996216009977, 12.949992775654819,
              18.44999712616297, 24.949994695879866, 32.449991938590834),
    beta  = c(2.5413848143714186, 2.6021619339640614, 2.6831329375851953,
              2.780337508328283, 2.6757676396388534, 2.5413715232199743),
    gamma = c(2.6986046824626104, 2.6978199180015165, 2.6968606809349995,
              2.6996512103195234, 2.69921521328546, 2.6986046824626087)
  ),
  none = list(
    delta = c(0.40006853434769424, 0.36449564872142964, 0.31821160482920435,
              0.2619269414850087, 0.41775358317246825, 0.40006853434769807),
    theta = c(4.931365333559867, 4.886312947978276, 4.834637382342625,
              4.7794324122771785, 4.710324101476845, 4.875525615378195),
    alpha = c(4.962992132839449, 8.457124325425108, 12.929484415941143,
              18.46360149224224, 24.94237886150328, 32.36176892357711),
    beta  = c(2.5193161781131135, 2.5650876904261164, 2.658205442246998,
              2.7512430904906404, 2.6482357416175892, 2.5137062582864163),
    gamma = c(2.6490502493999406, 2.647031720615923, 2.6441434092965377,
              2.6538894916178313, 2.651778321204609, 2.649050249399931)
  ),
  hamming_pad = list(
    delta = c(0.40518111196964385, 0.3701936536301835, 0.32502928626436167,
              0.2699393407209773, 0.42981417857524085, 0.40498284057237155),
    theta = c(4.9298819954509385, 4.90448446712584, 4.869291417874655,
              4.824016964796091, 4.769018749426559, 4.92918389164026),
    alpha = c(4.949966454844105, 8.449738842629282, 12.949193155625816,
              18.449647635671496, 24.94903803447093, 32.44765412704191),
    beta  = c(2.5401482258265085, 2.600343147767868, 2.6809842154653944,
              2.7801773898350133, 2.675484679837577, 2.5406660385694098),
    gamma = c(2.6987889248001338, 2.69858222682771, 2.6983050230826398,
              2.6994019050070515, 2.6992285544904306, 2.699007259286564)
  ),
  blackman_cut = list(
    delta = c(0.40370088332388, 0.3670772317621432, 0.3198043859615548,
              0.26188190527856586, 0.4183053086475033, 0.4037008833238981),
    theta = c(4.931307103361884, 4.907816802639423, 4.874998040321983,
              4.832975679327247, 4.78149241101607, 4.931093267828071),
    alpha = c(5.003456880220187, 8.527472965489237, 13.032874482326003,
              18.50371360434024, 24.94350598604005, 32.39290365502771),
    beta  = c(2.5683423073946647, 2.6395492944737633, 2.720545231521308,
              2.7908912985678063, 2.692732296788464, 2.566233587440319),
    gamma = c(2.6841009740867365, 2.6751609223263526, 2.664230530214642,
              2.6960211883291745, 2.6910544131436263, 2.68410097408673)
  )
)

test_that("eeg_band_power(method = 'fft') gives the same totals as SciPy's periodogram", {
  e <- band_fft_eeg()
  cases <- list(hann         = list(window = "hann"),
                none         = list(window = "none"),
                hamming_pad  = list(window = "hamming", n_fft = 8192L),
                blackman_cut = list(window = "blackman", n_fft = 2560L))
  for (cs in names(cases)) {
    bp <- do.call(eeg_band_power,
                  c(list(e, method = "fft", verbose = FALSE), cases[[cs]]))
    for (b in BF_BANDS) {
      expect_equal(bp[[b]], BF_REF[[cs]][[b]], tolerance = 1e-12,
                   info = paste(cs, b))
    }
  }
})


# ============================================================================
# TEST SUITE 2: A 20 uV sine at every recording length and window
# ============================================================================

test_that("eeg_band_power(method = 'fft'): a 20 uV sine gives 200 uV^2 at every recording length", {
  for (secs in c(4, 10, 40)) {
    bp <- eeg_band_power(band_fft_sine(secs), bands = list(alpha = c(8, 13)),
                         method = "fft", verbose = FALSE)
    expect_equal(bp$alpha, 200, tolerance = 1e-9, info = paste(secs, "s"))
  }
})

test_that("eeg_band_power(method = 'fft'): a 20 uV sine gives 200 uV^2 with every window", {
  e <- band_fft_sine(4)
  for (win in c("hann", "hamming", "blackman", "none")) {
    bp <- eeg_band_power(e, bands = list(alpha = c(8, 13)), method = "fft",
                         window = win, verbose = FALSE)
    expect_equal(bp$alpha, 200, tolerance = 1e-9, info = win)
  }
})


# ============================================================================
# TEST SUITE 3: Zeros added or signal cut with n_fft
# ============================================================================

test_that("eeg_band_power(method = 'fft'): zeros added or the signal cut with n_fft keep 200 uV^2", {
  e <- band_fft_sine(10)   # 5120 samples
  pad <- eeg_band_power(e, bands = list(alpha = c(8, 13)), method = "fft",
                        n_fft = 20480L, verbose = FALSE)
  cut <- eeg_band_power(e, bands = list(alpha = c(8, 13)), method = "fft",
                        n_fft = 2560L, verbose = FALSE)
  expect_equal(pad$alpha, 200, tolerance = 1e-7)
  expect_equal(cut$alpha, 200, tolerance = 1e-9)
})


# ============================================================================
# TEST SUITE 4: Epochs and evoked input
# ============================================================================

test_that("eeg_band_power(method = 'fft') gives 200 uV^2 for epochs and evoked input", {
  e  <- band_fft_sine(2)
  ep <- structure(list(data = array(rep(e$data, 3L), c(1L, ncol(e$data), 3L),
                                    dimnames = list("Cz", NULL, NULL)),
                       channels = "Cz", sampling_rate = e$sampling_rate,
                       times = e$times), class = "eeg_epochs")
  for (pe in c(FALSE, TRUE)) {
    bp <- eeg_band_power(ep, bands = list(alpha = c(8, 13)), method = "fft",
                         per_epoch = pe, verbose = FALSE)
    expect_equal(bp$alpha, 200, tolerance = 1e-9, info = paste("per_epoch", pe))
  }

  # two conditions: a 20 uV sine (200 uV^2) and a 10 uV sine (50 uV^2)
  ev <- structure(list(evoked = list(a = e$data, b = band_fft_sine(2, 10)$data),
                       conditions = c("a", "b"), channels = "Cz",
                       sampling_rate = e$sampling_rate, times = e$times),
                  class = "eeg_evoked")
  bp <- eeg_band_power(ev, bands = list(alpha = c(8, 13)), method = "fft",
                       verbose = FALSE)
  expect_equal(bp$a$alpha, 200, tolerance = 1e-9)
  expect_equal(bp$b$alpha, 50, tolerance = 1e-9)
})


# ============================================================================
# TEST SUITE 5: The average per Hz
# ============================================================================

# 4 s: points 0.25 Hz apart, 19 points strictly inside 8-13 Hz. With the
# "hann" window the sine's 200 uV^2 lands on the points at 9.75, 10 and
# 10.25 Hz, so the average per Hz is 200 / (19 x 0.25) = 800 / 19, the same
# as with Welch at 4 s pieces.
test_that("eeg_band_power(method = 'fft', measure = 'average') gives power per Hz", {
  bp <- eeg_band_power(band_fft_sine(4), bands = list(alpha = c(8, 13)),
                       method = "fft", measure = "average", verbose = FALSE)
  expect_equal(bp$alpha, 800 / 19, tolerance = 1e-9)
})


# ============================================================================
# TEST SUITE 6: A spectrum made with eeg_fft()
# ============================================================================

test_that("eeg_band_power() stops for a spectrum made with eeg_fft()", {
  spec <- eeg_fft(band_fft_sine(4), verbose = FALSE)
  expect_error(eeg_band_power(spec, verbose = FALSE),
               "This spectrum was made with eeg_fft()", fixed = TRUE)
  # a Welch spectrum is still accepted
  psd <- eeg_psd_welch(band_fft_sine(4), verbose = FALSE)
  expect_equal(eeg_band_power(psd, bands = list(alpha = c(8, 13)),
                              verbose = FALSE)$alpha, 200, tolerance = 1e-9)
})
