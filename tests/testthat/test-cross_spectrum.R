# ============================================================================
#                    Test File for cross_spectrum.R
# ============================================================================
#
# cross_spectrum.R says, for every PAIR of channels and every frequency, how
# much the two channels share that rhythm and which of them is ahead. The user
# calls eeg_cross_spectrum() on epochs. The result is one complex number for
# each pair and frequency: its size is the shared power, its angle is the lead.
# The diagonal (a channel with itself) is the ordinary power spectrum. It is one
# answer for the whole time stretch, averaged over all trials.
#
# This file tests the Fourier method. The helpers .xspec_stretch(),
# .xspec_frequencies(), .xspec_warn_unfiltered() and .xspec_fourier() do the
# work and are tested through eeg_cross_spectrum(), except .xspec_fourier(),
# whose block size is also tested directly.
#
# Functions tested:
#   1. eeg_cross_spectrum()
#   2. print.eeg_cross_spectrum()
#
# Test suites:
#   1. Reference numbers
#   2. Known answers
#   3. The same answer in another way
#   4. Frequencies
#   5. Time stretch
#   6. Input checks
#   7. Which channels
#   8. Missing values
#   9. Slow drifts
#  10. The result and what is printed
#  11. Epochs from epoch_eeg()
# ============================================================================

# ----------------------------------------------------------------------------
# Test data: 3 channels, 16 samples at 16 Hz, 5 trials. They are made with sin()
# and cos() only, so the same numbers can be made in any language. The
# reference numbers below come from the same trials.
# ----------------------------------------------------------------------------

ref_data <- function(n_ep = 5L) {
  sr <- 16
  t  <- 0:15
  x  <- array(0, dim = c(3L, 16L, n_ep))
  for (e in seq_len(n_ep)) {
    base <- 0.9 * e
    x[1, , e] <- 2.0 * sin(2 * pi * 3 * t / sr + base) +
      0.5 * cos(0.37 * t * e + 0.2)
    x[2, , e] <- 1.5 * sin(2 * pi * 3 * t / sr + base - 0.8) +
      0.7 * sin(0.51 * t + e) + 0.3
    x[3, , e] <- sin(2 * pi * 5 * t / sr + 2 * base) +
      0.6 * cos(0.23 * t * e + 3) + 0.1 * t
  }
  x
}

# Epochs around the data. The baseline is set, so there is no warning about
# slow drifts unless a test asks for one.
cs_epochs <- function(data = ref_data(), sr = 16,
                      times = (seq_len(dim(data)[2L]) - 1L) / sr,
                      channels = c("A", "B", "C", "D")[seq_len(dim(data)[1L])],
                      types = rep("eeg", dim(data)[1L])) {
  dimnames(data) <- list(channels, NULL, NULL)
  structure(list(data = data, channels = channels, times = times,
                 events = data.frame(type = rep(1L, dim(data)[3L])),
                 sampling_rate = sr, channel_types = types,
                 bads = character(0), baseline = c(0, 0.1),
                 baseline_method = "mean"),
            class = "eeg_epochs")
}

cs <- function(ep = cs_epochs(), ...) eeg_cross_spectrum(ep, verbose = FALSE, ...)

# The biggest difference, relative to the biggest value
rel_diff <- function(a, b) max(Mod(a - b)) / max(Mod(b))

# The same numbers in plain R, trial by trial and pair by pair: remove the
# mean, multiply by the Hann window (first and last value 0), pad with zeros,
# Fourier transform, keep the frequencies above 0, cross-multiply, scale.
plain_cs <- function(data, sr, n_fft = dim(data)[2L]) {
  n_ch <- dim(data)[1L]; n_t <- dim(data)[2L]; n_ep <- dim(data)[3L]
  w    <- 0.5 - 0.5 * cos(2 * pi * (0:(n_t - 1)) / (n_t - 1))
  k    <- 1:(n_fft %/% 2)
  out  <- array(0 + 0i, dim = c(n_ch, n_ch, length(k)))
  for (e in seq_len(n_ep)) {
    X <- matrix(0 + 0i, n_ch, length(k))
    for (ch in seq_len(n_ch)) {
      v <- data[ch, , e]
      v <- c((v - mean(v)) * w, numeric(n_fft - n_t))
      X[ch, ] <- fft(v)[k + 1]
      # half the sampling rate has no mirror image
      if (n_fft %% 2 == 0) X[ch, length(k)] <- X[ch, length(k)] / sqrt(2)
    }
    for (i in seq_len(n_ch)) for (j in seq_len(n_ch)) {
      out[i, j, ] <- out[i, j, ] + X[i, ] * Conj(X[j, ])
    }
  }
  out * 2 * (8 / 3) / n_t / sr / n_ep
}

# ----------------------------------------------------------------------------
# Reference numbers: what the reference implementation gives for the trials
# above (its voltages in uV, its answers in uV^2/Hz). They are in the file as
# numbers, so the test needs nothing but R. ref_default holds every pair of
# channels; the others hold channel A with itself (S11) and with B (S12).
# ----------------------------------------------------------------------------

ref_default <- list(
  frequencies = c(1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0),
  n_fft = 16L, tmin = 0.0, tmax = 0.9375,
  S11 = complex(real = c(0.020303346141906327, 0.3392109662223977, 1.2248491424294965, 0.40254921302221724, 0.01542941987599768, 0.002158505873606118, 4.171561153058862e-05, 9.181635935481589e-06),
          imaginary = c(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)),
  S12 = complex(real = c(0.021051736906375587, 0.17313862455851245, 0.6328471539502499, 0.1811975293118501, -0.0003825944128111073, 0.0001820964749218391, 2.0190149912106852e-05, 5.552558985330679e-06),
          imaginary = c(-0.0009172401726214795, 0.020431923040292926, 0.5732319737191423, 0.20996614724033522, 0.0008182895278500885, 2.734417916409447e-05, 8.689981984722721e-06, 0.0)),
  S13 = complex(real = c(0.007975817694303153, 0.02965433254583477, 0.09145034887366564, -0.04681115394896992, -0.02033575725303692, -0.00040297876457101497, -1.0789382833583007e-05, -1.4456200899987026e-06),
          imaginary = c(-0.024122676678625773, 0.06216767728462664, 0.09815731462247088, -0.04803813956731635, -0.03548395469906648, -0.0046376974864705735, -6.74116899230861e-06, 0.0)),
  S22 = complex(real = c(0.15391287909365714, 0.09903743812323473, 0.6075683168868491, 0.2027131636688142, 0.0003608016860030346, 4.407827535099057e-05, 1.3214215050768635e-05, 4.1757448776317525e-06),
          imaginary = c(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)),
  S23 = complex(real = c(-0.023728109345006444, 0.0018014254977956514, 0.08622845088917265, -0.03285904886706137, -0.0035263808589150875, 0.0006380251526651302, -1.4008942846367974e-05, -2.080413161992793e-06),
          imaginary = c(-0.030638900134728947, 0.03228337928028376, 0.0013811120527717571, -0.010682495584109239, -0.0006246178418869905, 0.00013505581748633449, -2.7339461552029157e-06, 0.0)),
  S33 = complex(real = c(0.08911181784472869, 0.06364073026945997, 0.03408076012928883, 0.08253600513494938, 0.29340815953765387, 0.08765456070439803, 0.00020022465260057654, 2.3667688245321376e-05),
          imaginary = c(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0))
)

ref_nfft32 <- list(
  frequencies = c(0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 7.5, 8.0),
  n_fft = 32L, tmin = 0.0, tmax = 0.9375,
  S11 = complex(real = c(0.018453259501759533, 0.020303346141906334, 0.06699587782691746, 0.3392109662223978, 0.8795331896213942, 1.2248491424294965, 0.9575584927253491, 0.40254921302221724, 0.08093346930269706, 0.015429419875997684, 0.009276758371904701, 0.0021585058736061182, 0.00012201924488053604, 4.1715611530588446e-05, 1.1723710367837364e-05, 9.181635935481589e-06),
          imaginary = c(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)),
  S12 = complex(real = c(0.024791042748252168, 0.02105173690637559, 0.03346222003057642, 0.17313862455851245, 0.46077085270526585, 0.6328471539502499, 0.4749434267980343, 0.1811975293118501, 0.0241480489653595, -0.00038259441281110517, 0.0012523568880642231, 0.0001820964749218393, 6.889349203700401e-06, 2.0190149912106984e-05, 3.794160057688196e-06, 5.552558985330679e-06),
          imaginary = c(0.012014305297204663, -0.0009172401726214764, -0.04709813470427905, 0.020431923040292926, 0.3150132221752982, 0.5732319737191423, 0.48873368202622974, 0.20996614724033522, 0.0374405918055103, 0.0008182895278500854, 0.0003064765279455547, 2.734417916409426e-05, 3.171314857529924e-05, 8.689981984722728e-06, 3.7589727436016067e-06, 0.0))
)

ref_nfft21 <- list(
  frequencies = c(0.7619047619047619, 1.5238095238095237, 2.2857142857142856, 3.0476190476190474, 3.8095238095238093, 4.571428571428571, 5.333333333333333, 6.095238095238095, 6.857142857142857, 7.619047619047619),
  n_fft = 21L, tmin = 0.0, tmax = 0.9375,
  S11 = complex(real = c(0.01925181520044851, 0.07309047861087255, 0.6343298320550839, 1.2265915209891585, 0.6065992123436227, 0.060890834748429004, 0.011382716121853716, 0.0013714319627322032, 5.641066682111798e-05, 1.373508446208312e-05),
          imaginary = c(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)),
  S12 = complex(real = c(0.02417220160483812, 0.03618917882108402, 0.33087128211191036, 0.632062418834194, 0.28675762701075513, 0.015401624555108425, 0.0010600590091625482, 6.339249239940106e-05, 3.1824197856351785e-05, 6.503249691973206e-06),
          imaginary = c(0.0111192360282383, -0.04822317433541785, 0.16905613010294063, 0.5814114042207884, 0.31579628714193386, 0.026313512321057348, 0.00013598815945689707, -2.615888184560143e-06, 2.3663918053521154e-05, 6.89999441634936e-06))
)

ref_stretch <- list(
  frequencies = c(1.4545454545454546, 2.909090909090909, 4.363636363636363, 5.818181818181818, 7.272727272727273),
  n_fft = 11L, tmin = 0.125, tmax = 0.75,
  S11 = complex(real = c(0.19390525077721563, 0.7809683593492528, 0.3230935679427451, 0.008629987263540553, 0.0005571154283492982),
          imaginary = c(0.0, 0.0, 0.0, 0.0, 0.0)),
  S12 = complex(real = c(0.058926348369801165, 0.35233956157024376, 0.14488991629848263, 0.0005034767985573375, 0.0002178544626181298),
          imaginary = c(-0.011478239314136827, 0.2841196831067576, 0.16207061470728462, 0.0024521403552108818, 8.184063647993644e-05))
)


# ============================================================================
# 1. Reference numbers
# ============================================================================

test_that("every pair of channels at every frequency agrees with the reference", {
  r <- cs()
  expect_identical(r$frequencies, ref_default$frequencies)
  expect_identical(r$n_fft, ref_default$n_fft)
  expect_identical(r$tmin, ref_default$tmin)
  expect_identical(r$tmax, ref_default$tmax)
  pairs <- list(S11 = c(1, 1), S12 = c(1, 2), S13 = c(1, 3),
                S22 = c(2, 2), S23 = c(2, 3), S33 = c(3, 3))
  for (nm in names(pairs)) {
    p <- pairs[[nm]]
    expect_lt(rel_diff(r$csd[p[1L], p[2L], ], ref_default[[nm]]), 1e-10)
  }
})

test_that("a longer Fourier transform agrees with the reference", {
  r <- cs(n_fft = 32)
  expect_equal(r$frequencies, ref_nfft32$frequencies, tolerance = 1e-12)
  expect_identical(r$n_fft, 32L)
  expect_lt(rel_diff(r$csd[1, 1, ], ref_nfft32$S11), 1e-10)
  expect_lt(rel_diff(r$csd[1, 2, ], ref_nfft32$S12), 1e-10)
})

test_that("a Fourier transform of odd length (no bin at half the sampling rate) agrees", {
  r <- cs(n_fft = 21)
  expect_equal(r$frequencies, ref_nfft21$frequencies, tolerance = 1e-12)
  expect_equal(r$frequencies, (1:10) * 16 / 21, tolerance = 1e-12)
  expect_lt(rel_diff(r$csd[1, 1, ], ref_nfft21$S11), 1e-10)
  expect_lt(rel_diff(r$csd[1, 2, ], ref_nfft21$S12), 1e-10)
})

test_that("a shorter time stretch agrees with the reference", {
  r <- cs(tmin = 0.125, tmax = 0.75)
  expect_identical(r$n_times, 11L)
  expect_equal(r$frequencies, ref_stretch$frequencies, tolerance = 1e-12)
  expect_identical(r$n_fft, 11L)
  expect_equal(c(r$tmin, r$tmax), c(ref_stretch$tmin, ref_stretch$tmax))
  expect_lt(rel_diff(r$csd[1, 1, ], ref_stretch$S11), 1e-10)
  expect_lt(rel_diff(r$csd[1, 2, ], ref_stretch$S12), 1e-10)
})

test_that("fmin and fmax keep the same numbers and the frequencies in between", {
  all   <- cs()
  inner <- cs(fmin = 2, fmax = 5)
  expect_identical(inner$frequencies, c(2, 3, 4, 5))
  expect_identical(inner$csd, all$csd[, , 2:5, drop = FALSE])
  fine  <- cs(fmin = 2.5, fmax = 5.5, n_fft = 32)
  expect_equal(fine$frequencies, c(2.5, 3, 3.5, 4, 4.5, 5, 5.5))
  expect_lt(rel_diff(fine$csd[1, 2, ], cs(n_fft = 32)$csd[1, 2, 5:11]), 1e-12)
})

# ============================================================================
# 2. Known answers
# ============================================================================

# Three channels with a 10 Hz wave (sampling rate 64 Hz, 1 s: 10 Hz is on the
# grid). B is the wave of A delayed by 45 degrees. C is the wave of A with a
# phase that is spread evenly around the circle from trial to trial, so A and
# C do not work together.
lead_data <- function(n_ep = 12L) {
  t <- 0:63
  x <- array(0, dim = c(3L, 64L, n_ep))
  for (e in seq_len(n_ep)) {
    phi <- 0.7 * e
    x[1, , e] <- sin(2 * pi * 10 * t / 64 + phi)
    x[2, , e] <- sin(2 * pi * 10 * t / 64 + phi - pi / 4)
    x[3, , e] <- sin(2 * pi * 10 * t / 64 + phi + 2 * pi * e / n_ep)
  }
  x
}

test_that("a channel that is ahead has a positive angle, one that is behind a negative one", {
  r <- cs(cs_epochs(lead_data(), sr = 64))
  k <- which(r$frequencies == 10)
  # not exact: the window of a 1 s stretch lets a little of the wave at minus
  # 10 Hz leak into the bin of plus 10 Hz
  expect_equal(Arg(r$csd[1, 2, k]),  pi / 4, tolerance = 1e-3)
  expect_equal(Arg(r$csd[2, 1, k]), -pi / 4, tolerance = 1e-3)
})

test_that("channels that keep their phase together have coherence 1, others 0", {
  r <- cs(cs_epochs(lead_data(), sr = 64))
  k <- which(r$frequencies == 10)
  coherence <- function(i, j) Mod(r$csd[i, j, k]) /
    sqrt(Re(r$csd[i, i, k]) * Re(r$csd[j, j, k]))
  expect_equal(coherence(1, 2), 1, tolerance = 1e-3)
  expect_lt(coherence(1, 3), 1e-3)
})

test_that("the value of (j, i) is the conjugate of the value of (i, j)", {
  r <- cs()
  for (i in 1:3) for (j in 1:3) {
    expect_equal(r$csd[j, i, ], Conj(r$csd[i, j, ]), tolerance = 1e-12)
  }
})

test_that("a channel with itself is real and never negative", {
  r <- cs()
  for (i in 1:3) {
    d <- r$csd[i, i, ]
    expect_lt(max(abs(Im(d))), 1e-12 * max(Re(d)))
    expect_true(all(Re(d) >= 0))
  }
})

test_that("the power adds up to the variance: the unit is power per Hz", {
  # white noise with a standard deviation of 5: variance 25. The power of every
  # frequency times the step between frequencies adds up to the variance.
  set.seed(1)
  n_ep <- 300L
  x    <- array(rnorm(1 * 128 * n_ep, sd = 5), dim = c(1L, 128L, n_ep))
  r    <- cs(cs_epochs(x, sr = 128))
  step  <- r$frequencies[2L] - r$frequencies[1L]
  total <- sum(Re(r$csd[1, 1, ])) * step
  expect_equal(total, 25, tolerance = 0.05)
  expect_identical(r$units, "uV^2/Hz")
})

test_that("a constant added to a channel changes nothing", {
  x  <- ref_data()
  y  <- x
  y[2, , ] <- y[2, , ] + 100
  expect_lt(rel_diff(cs(cs_epochs(y))$csd, cs(cs_epochs(x))$csd), 1e-9)
})

test_that("the order of the trials does not matter", {
  x <- ref_data()
  expect_lt(rel_diff(cs(cs_epochs(x[, , c(3, 5, 1, 4, 2)]))$csd,
                     cs(cs_epochs(x))$csd), 1e-12)
})

test_that("the same trial repeated gives the answer of that trial", {
  x <- ref_data()
  one   <- cs(cs_epochs(x[, , 2, drop = FALSE]))
  three <- cs(cs_epochs(x[, , c(2, 2, 2)]))
  expect_identical(one$n_epochs, 1L)
  expect_identical(three$n_epochs, 3L)
  expect_lt(rel_diff(three$csd, one$csd), 1e-12)
})

test_that("with one channel the result is its power spectrum", {
  r <- cs(cs_epochs(ref_data()[1, , , drop = FALSE]))
  expect_identical(dim(r$csd), c(1L, 1L, 8L))
  expect_lt(rel_diff(r$csd[1, 1, ], ref_default$S11), 1e-10)
})

# ============================================================================
# 3. The same answer in another way
# ============================================================================

test_that("it agrees with the same sums written out in plain R", {
  set.seed(2)
  x <- array(rnorm(4 * 24 * 7), dim = c(4L, 24L, 7L))
  x[2, , ] <- x[2, , ] + 0.5 * x[1, , ]            # two channels that belong together
  r <- cs(cs_epochs(x, sr = 100))
  expect_lt(rel_diff(r$csd, plain_cs(x, 100)), 1e-10)
})

test_that("it agrees with plain R for a padded transform, even and odd", {
  set.seed(3)
  x <- array(rnorm(3 * 20 * 4), dim = c(3L, 20L, 4L))
  for (n in c(20L, 32L, 33L)) {
    r <- cs(cs_epochs(x, sr = 80), n_fft = n)
    expect_lt(rel_diff(r$csd, plain_cs(x, 80, n_fft = n)), 1e-10)
  }
})

test_that("the size of the blocks of trials does not change the answer", {
  set.seed(4)
  x    <- array(rnorm(3 * 30 * 9), dim = c(3L, 30L, 9L))
  bins <- 1:15
  one  <- .xspec_fourier(x, 60, 30L, bins, max_values = 1)        # 1 trial a block
  many <- .xspec_fourier(x, 60, 30L, bins, max_values = 30 * 3 * 4)  # 4 trials
  all  <- .xspec_fourier(x, 60, 30L, bins)                         # all at once
  expect_lt(rel_diff(one, all), 1e-12)
  expect_lt(rel_diff(many, all), 1e-12)
})

# ============================================================================
# 4. Frequencies
# ============================================================================

test_that("the step is the sampling rate divided by n_fft, from the first step up", {
  expect_identical(cs()$frequencies, as.numeric(1:8))
  expect_equal(cs(n_fft = 32)$frequencies, (1:16) / 2)
  expect_equal(cs(n_fft = 16)$frequencies, as.numeric(1:8))
})

test_that("the zero frequency is never part of the result", {
  expect_gt(min(cs(fmin = 0)$frequencies), 0)
  expect_identical(cs(fmin = 1)$frequencies, as.numeric(1:8))   # 1 is included
})

test_that("a frequency on fmin or on fmax is included", {
  expect_identical(cs(fmin = 3, fmax = 3.5)$frequencies, 3)
  expect_identical(cs(fmin = 7.5, fmax = 8)$frequencies, 8)
})

test_that("half the sampling rate is the last frequency when n_fft is even only", {
  expect_identical(max(cs()$frequencies), 8)
  expect_lt(max(cs(n_fft = 17)$frequencies), 8)
})

test_that("an fmax above half the sampling rate just ends at half the sampling rate", {
  expect_silent(r <- cs(fmax = 1000))
  expect_identical(max(r$frequencies), 8)
  expect_identical(max(cs(fmax = Inf)$frequencies), 8)
})

test_that("a range without a frequency gives an error that says how far apart they are", {
  expect_error(cs(fmin = 2.2, fmax = 2.8), "No Fourier frequency")
  expect_error(cs(fmin = 2.2, fmax = 2.8), "1 Hz apart")
})

# ============================================================================
# 5. Time stretch
# ============================================================================

test_that("a time point exactly at tmin and at tmax is part of the stretch", {
  r <- cs(tmin = 0.25, tmax = 0.5)
  expect_identical(r$n_times, 5L)
  expect_equal(c(r$tmin, r$tmax), c(0.25, 0.5))
})

test_that("a rounding error in tmin or tmax does not drop a time point", {
  expect_identical(cs(tmin = 0.25 + 1e-12, tmax = 0.5 - 1e-12)$n_times, 5L)
  expect_identical(cs(tmin = 0.25 + 1e-9, tmax = 0.5 - 1e-9)$n_times, 3L)
})

test_that("tmin alone and tmax alone each cut one end", {
  expect_identical(cs(tmin = 0.5)$n_times, 8L)
  expect_identical(cs(tmax = 0.5)$n_times, 9L)
})

test_that("epochs that start before 0 are cut on their own time axis", {
  x    <- ref_data()
  ep   <- cs_epochs(x, times = (-8:7) / 16)
  r    <- cs(ep, tmin = 0, tmax = 0.25)
  cut  <- cs(cs_epochs(x[, 9:13, , drop = FALSE]))
  expect_identical(r$n_times, 5L)
  expect_identical(r$csd, cut$csd)
  expect_equal(c(r$tmin, r$tmax), c(0, 0.25))
})

test_that("tmin and tmax outside the epoch (by more than one step) are refused", {
  expect_error(cs(tmin = -0.5), "before the start")
  expect_error(cs(tmax = 2), "after the end")
  # just past the limit, which is one time step (1/16 s) beyond the epoch
  expect_error(cs(tmin = -0.07), "before the start")
  expect_error(cs(tmax = 1.01), "after the end")
  expect_silent(cs(tmin = -1 / 16 + 1e-9))
  expect_silent(cs(tmax = 15 / 16 + 1 / 16 - 1e-9))
})

test_that("tmax must be larger than tmin", {
  expect_error(cs(tmin = 0.5, tmax = 0.5), "larger than tmin")
  expect_error(cs(tmin = 0.6, tmax = 0.5), "larger than tmin")
})

test_that("a stretch of fewer than 2 time points is refused", {
  expect_error(cs(tmin = 0.5, tmax = 0.52), "At least 2")
})

# ============================================================================
# 6. Input checks
# ============================================================================

test_that("continuous data are refused and the message says what to do", {
  eeg <- new_eeg(matrix(rnorm(400), 2), c("A", "B"), 100)
  expect_error(eeg_cross_spectrum(eeg), "epoch_eeg")
  expect_error(eeg_cross_spectrum(eeg), "not continuous data")
})

test_that("averaged data are refused", {
  ev <- structure(list(evoked = list(a = matrix(0, 2, 10)), channels = c("A", "B"),
                       sampling_rate = 100), class = "eeg_evoked")
  expect_error(eeg_cross_spectrum(ev), "single trials")
})

test_that("any other kind of object is refused", {
  expect_error(eeg_cross_spectrum(matrix(0, 2, 10)), "Got: 'matrix'")
  expect_error(eeg_cross_spectrum(list(data = 1)), "Got: 'list'")
})

test_that("epochs without their data are refused", {
  ep <- cs_epochs()
  ep$data <- NULL
  expect_error(eeg_cross_spectrum(ep), "preload")
})

test_that("fmin and fmax are checked", {
  expect_error(cs(fmin = -1), "fmin")
  expect_error(cs(fmin = "a"), "fmin")
  expect_error(cs(fmin = c(1, 2)), "fmin")
  expect_error(cs(fmin = NA_real_), "fmin")
  expect_error(cs(fmax = "a"), "fmax")
  expect_error(cs(fmin = 5, fmax = 5), "larger than fmin")
  expect_error(cs(fmin = 5, fmax = 4), "larger than fmin")
  expect_error(cs(fmax = NA_real_), "fmax")
})

test_that("tmin and tmax must be single numbers", {
  expect_error(cs(tmin = "a"), "single number")
  expect_error(cs(tmax = c(0.1, 0.2)), "single number")
  expect_error(cs(tmin = NA_real_), "single number")
  expect_error(cs(tmax = Inf), "single number")
})

test_that("n_fft must be a whole number, not shorter than the stretch", {
  expect_error(cs(n_fft = 16.5), "whole number")
  expect_error(cs(n_fft = "a"), "whole number")
  expect_error(cs(n_fft = NA_real_), "whole number")
  expect_error(cs(n_fft = c(16, 32)), "whole number")
  expect_error(cs(n_fft = 8), "smaller than the number of time points")
  expect_error(cs(n_fft = 15), "n_fft = 16 or more")
  expect_error(cs(tmax = 0.5, n_fft = 8), "n_fft = 9 or more")
})

test_that("verbose must be TRUE or FALSE", {
  expect_error(eeg_cross_spectrum(cs_epochs(), verbose = NA), "verbose")
  expect_error(eeg_cross_spectrum(cs_epochs(), verbose = "yes"), "verbose")
})

test_that("a method that does not exist is refused", {
  expect_error(cs(method = "morlet"), "should be")
  expect_identical(cs(method = "fourier")$method, "fourier")
})

test_that("the times of the epochs must fit their data", {
  ep <- cs_epochs()
  ep$times <- ep$times[-1L]
  expect_error(eeg_cross_spectrum(ep), "time points in \\$times")
})

test_that("epochs without $times get a time axis from the sampling rate", {
  ep <- cs_epochs()
  ep$times <- NULL
  r <- cs(ep)
  expect_equal(c(r$tmin, r$tmax), c(0, 15 / 16))
})

# ============================================================================
# 7. Which channels
# ============================================================================

make_mixed <- function() {
  x <- ref_data()
  cs_epochs(x, channels = c("A", "B", "EOG1"), types = c("eeg", "eeg", "eog"))
}

test_that("brain channels are the default, and the message says which were left out", {
  expect_message(r <- eeg_cross_spectrum(make_mixed()),
                 "2 of 3 channels used. Left out: EOG1")
  expect_identical(r$channels, c("A", "B"))
  expect_identical(dimnames(r$csd)[[1L]], c("A", "B"))
  expect_identical(dimnames(r$csd)[[2L]], c("A", "B"))
  expect_identical(r$channel_types, c("eeg", "eeg"))
})

test_that("verbose = FALSE keeps it quiet", {
  expect_silent(eeg_cross_spectrum(make_mixed(), verbose = FALSE))
})

test_that("channels = \"all\" takes every row, and a channel keeps its numbers", {
  all <- cs(make_mixed(), channels = "all")
  two <- cs(make_mixed())
  expect_identical(dim(all$csd), c(3L, 3L, 8L))
  expect_identical(all$csd[c("A", "B"), c("A", "B"), ], two$csd)
})

test_that("channels in the order asked for, and exclude = \"bads\"", {
  r <- cs(make_mixed(), channels = c("B", "A"))
  expect_identical(r$channels, c("B", "A"))
  all <- cs(make_mixed(), channels = "all")
  expect_lt(rel_diff(r$csd, all$csd[c("B", "A"), c("B", "A"), ]), 1e-14)
  ep <- make_mixed()
  ep$bads <- "A"
  expect_identical(cs(ep, exclude = "bads")$channels, "B")
})

test_that("a channel that does not exist is refused", {
  expect_error(cs(make_mixed(), channels = "Zz"))
  expect_error(cs(make_mixed(), exclude = "Zz"), "not found")
})

# ============================================================================
# 8. Missing values
# ============================================================================

test_that("a trial with a missing value is left out of the average, with a warning", {
  x <- ref_data()
  x[2, 5, 3] <- NA
  expect_warning(r <- cs(cs_epochs(x)), "1 of 5 trials")
  expect_identical(r$n_epochs, 4L)
  expect_lt(rel_diff(r$csd, cs(cs_epochs(ref_data()[, , -3]))$csd), 1e-12)
})

test_that("the trial is left out for every channel", {
  x <- ref_data()
  x[3, 1, 2] <- NaN
  suppressWarnings(r <- cs(cs_epochs(x)))
  expect_false(anyNA(r$csd))
  expect_identical(r$n_epochs, 4L)
})

test_that("a missing value outside the time stretch that is used does no harm", {
  x <- ref_data()
  x[1, 2, 4] <- NA                       # the time point at 1/16 s
  expect_silent(r <- cs(cs_epochs(x), tmin = 0.5))
  expect_identical(r$n_epochs, 5L)
})

test_that("with no trial left the function stops", {
  x <- ref_data()
  x[1, 1, ] <- NA
  expect_error(cs(cs_epochs(x)), "Every trial holds a missing value")
})

test_that("a missing value in a channel that is not used does no harm", {
  x  <- ref_data()
  ep <- cs_epochs(x, channels = c("A", "B", "EOG1"),
                  types = c("eeg", "eeg", "eog"))
  ep$data[3, 4, 1] <- NA
  expect_silent(r <- cs(ep))
  expect_identical(r$n_epochs, 5L)
})

# ============================================================================
# 9. Slow drifts
# ============================================================================

test_that("epochs without baseline correction and without a high-pass give a warning", {
  ep <- cs_epochs()
  ep$baseline <- NULL
  expect_warning(eeg_cross_spectrum(ep, verbose = FALSE), "not baseline corrected")
  ep$baseline        <- c(0, 0.1)
  ep$baseline_method <- "none"
  expect_warning(eeg_cross_spectrum(ep, verbose = FALSE), "not baseline corrected")
})

test_that("an epochs object that stores baseline = NULL gives the warning too", {
  # epoch_eeg() keeps the element with the value NULL; it does not drop it
  ep <- cs_epochs()
  ep["baseline"] <- list(NULL)
  ep["baseline_method"] <- list("none")
  expect_warning(eeg_cross_spectrum(ep, verbose = FALSE), "not baseline corrected")
})

test_that("a baseline correction is enough: no warning", {
  expect_silent(eeg_cross_spectrum(cs_epochs(), verbose = FALSE))
})

test_that("a high-pass of 0.1 Hz or more in the history is enough: no warning", {
  ep <- cs_epochs()
  ep$baseline <- NULL
  ep$preprocessing_history <- list("FIR bandpass: Bandpass (1 - 40 Hz) | window: hamming",
                                   "FIR notch: 50 Hz")
  expect_silent(eeg_cross_spectrum(ep, verbose = FALSE))
  ep$preprocessing_history <- list("IIR bandpass: Highpass (0.1 Hz) | Butterworth order: 4")
  expect_silent(eeg_cross_spectrum(ep, verbose = FALSE))
})

test_that("a high-pass that is too low, or only a low-pass, still gives the warning", {
  ep <- cs_epochs()
  ep$baseline <- NULL
  ep$preprocessing_history <- list("FIR bandpass: Bandpass (0.01 - 40 Hz) | window: hamming")
  expect_warning(eeg_cross_spectrum(ep, verbose = FALSE), "high-pass")
  ep$preprocessing_history <- list("FIR bandpass: Lowpass (40 Hz) | window: hamming")
  expect_warning(eeg_cross_spectrum(ep, verbose = FALSE), "high-pass")
  ep$preprocessing_history <- list("FIR notch: 50 Hz (+-1 Hz)")
  expect_warning(eeg_cross_spectrum(ep, verbose = FALSE), "high-pass")
})

test_that("the warning does not change the numbers", {
  ep <- cs_epochs()
  ep$baseline <- NULL
  suppressWarnings(r <- eeg_cross_spectrum(ep, verbose = FALSE))
  expect_identical(r$csd, cs()$csd)
})

# ============================================================================
# 10. The result and what is printed
# ============================================================================

test_that("the result is a list of class eeg_cross_spectrum with the numbers", {
  r <- cs()
  expect_s3_class(r, "eeg_cross_spectrum")
  expect_identical(names(r), c("csd", "frequencies", "channels", "channel_types",
                               "method", "n_fft", "tmin", "tmax", "n_times",
                               "n_epochs", "sampling_rate", "units"))
  expect_true(is.complex(r$csd))
  expect_identical(dim(r$csd), c(3L, 3L, 8L))
  expect_identical(dimnames(r$csd), list(c("A", "B", "C"), c("A", "B", "C"), NULL))
  expect_identical(r$method, "fourier")
  expect_identical(r$n_times, 16L)
  expect_identical(r$n_epochs, 5L)
  expect_identical(r$sampling_rate, 16)
  expect_identical(r$units, "uV^2/Hz")
})

test_that("integer data give the same answer as the same numbers as doubles", {
  x <- ref_data()
  y <- round(x * 10)
  storage.mode(y) <- "integer"
  expect_identical(cs(cs_epochs(y))$csd, cs(cs_epochs(y + 0))$csd)
})

test_that("print shows a summary, not the numbers, and gives back the object", {
  r <- cs()
  out <- capture.output(res <- print(r))
  text <- paste(out, collapse = "\n")
  expect_match(text, "EEG Cross-Spectral Density Object")
  expect_match(text, "FOURIER")
  expect_match(text, "Channels: +3")
  expect_match(text, "Frequencies: +8 \\(1 to 8 Hz, every 1 Hz\\)")
  expect_match(text, "Time stretch: +16 time points \\(0 to 0.938 s\\)")
  expect_match(text, "Fourier length: +16")
  expect_match(text, "Trials: +5")
  expect_match(text, "Sampling rate: +16 Hz")
  expect_match(text, "Unit: +uV\\^2/Hz")
  expect_match(text, "3 x 3 x 8 \\(channels x channels x frequencies\\)")
  expect_identical(res, r)
  invisible(capture.output(expect_invisible(print(r))))
})

test_that("print of a single frequency does not need a step", {
  r <- cs(fmin = 3, fmax = 3.5)
  text <- paste(capture.output(print(r)), collapse = "\n")
  expect_match(text, "Frequencies: +1 \\(3 Hz\\)")
})

# ============================================================================
# 11. Epochs from epoch_eeg()
# ============================================================================

test_that("it works on what epoch_eeg() gives", {
  tt  <- 0:3999
  eeg <- new_eeg(rbind(sin(2 * pi * 10 * tt / 200),
                       sin(2 * pi * 10 * tt / 200 - pi / 4) + 0.1 * cos(tt)),
                 c("Cz", "Pz"), 200)
  eeg$events <- data.frame(onset = c(500, 1200, 2000, 2800),
                           onset_time = c(500, 1200, 2000, 2800) / 200,
                           type = c(7, 3, 7, 7), description = "")
  invisible(capture.output(
    ep <- epoch_eeg(eeg, tmin = -0.5, tmax = 1, baseline = c(-0.2, 0),
                    verbose = FALSE)))
  expect_silent(r <- eeg_cross_spectrum(ep, verbose = FALSE))
  expect_identical(r$n_epochs, 4L)
  expect_identical(r$n_times, 301L)
  expect_identical(r$channels, c("Cz", "Pz"))
  expect_equal(c(r$tmin, r$tmax), c(-0.5, 1))
  expect_equal(r$frequencies[1:2], c(200 / 301, 400 / 301))
  # the 10 Hz wave: Cz is ahead of Pz
  k <- which.min(abs(r$frequencies - 10))
  expect_gt(Arg(r$csd["Cz", "Pz", k]), 0.5)
})
