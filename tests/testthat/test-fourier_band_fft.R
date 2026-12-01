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
# random numbers). The bands are the default bands of eeg_band_power() (0-4,
# 4-8, 8-12, 12-30 and 30-45 Hz). Every band edge sits on a frequency point,
# so the trapezoids and eeg_band_power()'s stretches give the same total.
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
    delta = c(0.4050249429363588, 0.37001890709394, 0.32503004789867346,
              0.2699697646042839, 0.42996153225285116, 0.4050249429363596),
    theta = c(4.930013769093044, 4.905010207999139, 4.870017842877796,
              4.825025312480162, 4.770035480605262, 4.929986202985462),
    alpha = c(4.7699989014095046, 8.429996174417482, 12.904992776113613,
              18.369997124476143, 24.824994691978723, 32.26999194156887),
    beta  = c(2.721384811393395, 2.6221619755565584, 2.7281329371264023,
              2.8603375100151163, 2.8007676435399995, 2.721371520241952),
    gamma = c(1.4286046518748843, 1.4728198620361406, 1.5268605948518776,
              1.3696512054303542, 1.3942151971287096, 1.4286046518748834)
  ),
  none = list(
    delta = c(0.40115936258770907, 0.3656832300263312, 0.3201490867151508,
              0.2621685741770162, 0.41828448075373137, 0.4011593625877129),
    theta = c(4.931365333559867, 4.886312947978276, 4.834637382342625,
              4.7794324122771785, 4.710324101476845, 4.875525615378195),
    alpha = c(4.787290539561786, 8.437847695515522, 12.88539846024281,
              18.38521476470892, 24.82009070188818, 32.186067330299444),
    beta  = c(2.6950177713907753, 2.584364320335702, 2.7022913979453334,
              2.8296298180239523, 2.770523901232686, 2.689407851564079),
    gamma = c(1.4000444779551513, 1.4416116800698915, 1.4917593746916649,
              1.3451850740444025, 1.368129795978224, 1.4000444779551489)
  ),
  hamming_pad = list(
    delta = c(0.405258782145168, 0.37027160626810035, 0.32511943323921105,
              0.2699510631965978, 0.42983721485648707, 0.40503807311158807),
    theta = c(4.9298819954509385, 4.90448446712584, 4.869291417874655,
              4.824016964796091, 4.769018749426559, 4.92918389164026),
    alpha = c(4.770028380025552, 8.429681919923338, 12.904090560292573,
              18.369474933867405, 24.823851405744083, 32.267414129814135),
    beta  = c(2.7200863006450615, 2.620400070473812, 2.7260868107986354,
              2.860350091639103, 2.800671308564424, 2.7209060357971824),
    gamma = c(1.4291118430778522, 1.4738716003503218, 1.5285443869711748,
              1.3696292993006516, 1.3944600407262637, 1.4292148913083753)
  ),
  blackman_cut = list(
    delta = c(0.4038025296893779, 0.3672254878683492, 0.31988848320302193,
              0.26190187783322694, 0.41834802851409947, 0.40380252968939606),
    theta = c(4.931307103361884, 4.907816802639423, 4.874998040321983,
              4.832975679327247, 4.78149241101607, 4.931093267828071),
    alpha = c(4.823457278090385, 8.507472932597718, 12.987874645211576,
              18.423713894534263, 24.81850642930889, 32.21290405289791),
    beta  = c(2.7483419095244663, 2.659549327365281, 2.7655450686357357,
              2.870891008373782, 2.817731853519626, 2.746233189570124),
    gamma = c(1.4141036012468349, 1.4501633892704282, 1.4942329182881093,
              1.3660239067607525, 1.3860571647582223, 1.4141036012468267)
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
