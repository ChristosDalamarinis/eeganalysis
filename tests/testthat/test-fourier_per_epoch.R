# ============================================================================
#        Test File for per_epoch with 'eeg_epochs' input
# ============================================================================
#
# For epochs, the spectral functions can answer two different questions
# (argument per_epoch):
#
#   per_epoch = TRUE   the spectrum of every epoch on its own, then the
#                      average of these spectra: the total power in the
#                      epochs. This is the default of eeg_psd_welch(),
#                      eeg_multitaper() and eeg_band_power(), and what the
#                      reference implementation does for epochs by default.
#   per_epoch = FALSE  the epochs are averaged into one wave first, then the
#                      spectrum of that wave: only what is locked in time to
#                      the epoch is left. Waves that start at a different
#                      moment in each epoch cancel out.
#
# eeg_fft() keeps per_epoch = FALSE as its default, because the averaged wave
# has a phase (with TRUE there is none).
#
# The reference numbers below come from the reference implementation
# (version 1.12.1): the spectrum of each epoch, then the average of these
# spectra, for "per epoch" (Welch with the Hann window and no overlap;
# multitaper normalised to power per Hz), and the spectrum of the average of
# the epochs for "averaged wave". They are band averages (uV^2/Hz, the PSD
# points strictly inside the band) for 8-12 Hz and 30-100 Hz, on data that is
# rebuilt here exactly (no random numbers).
#
# Test suites:
#   1. The defaults of the four functions
#   2. Welch and multitaper on epochs equal the reference numbers, both ways
#   3. What is stored: the mean of the epoch spectra, the 3-D array
#   4. Waves that start at different moments cancel with FALSE, not with TRUE
#   5. eeg_fft() keeps FALSE and its phase
#   6. eeg_band_power() on epochs follows the per-epoch default
#
# Author: Christos Dalamarinis
# Date: Dec 2026
# ============================================================================

library(testthat)
library(eeganalysis)

# 24 epochs of 2 s at 256 Hz (512 samples), 3 channels. Every epoch holds a 10 Hz
# wave and 30 more waves (6.1 to 125 Hz, in steps of 4.1 Hz). The
# 10 Hz wave starts at a different moment in each epoch (phases spread by the
# golden ratio, no random numbers), or at the same moment when same_phase =
# TRUE. The other 30 waves change phase from epoch to epoch.
PE_SR <- 256
PE_N_EP <- 24
pe_epochs <- function(same_phase = FALSE) {
  tt  <- (0:511) / PE_SR
  ch  <- c("Cz", "Pz", "Oz")
  arr <- array(0, c(3L, 512L, PE_N_EP), dimnames = list(ch, NULL, NULL))
  for (e in seq_len(PE_N_EP)) {
    ph <- if (same_phase) 0.7 else 2 * pi * ((e * 0.6180339887498949) %% 1)
    for (c in 1:3) {
      s <- (4 + 2 * c) * sin(2 * pi * 10 * tt + ph)
      for (k in 1:30) {
        s <- s + (0.5 + (k %% 4) / 4) *
          sin(2 * pi * (2 + 4.1 * k) * tt + 0.37 * k * e + 0.91 * c + 0.13 * k^2)
      }
      arr[c, , e] <- s
    }
  }
  structure(list(data = arr, channels = ch, sampling_rate = PE_SR, times = tt),
            class = "eeg_epochs")
}

PE_REF <- list(
  random = list(
    welch_per_epoch = list(
      alpha = c(5.286306876323606, 9.284967635397406, 14.426428202772753),
      hf    = c(0.10797995934679516, 0.10797995926071857, 0.10797995935951842)
    ),
    welch_averaged_wave = list(
      alpha = c(0.00407895757647263, 0.0038938964717399765,
                0.004189186788034405),
      hf    = c(0.004655320757893652, 0.004655320762233932,
                0.004655320762923585)
    ),
    multitaper_per_epoch = list(
      alpha = c(5.076872054560917, 8.917948387732197, 13.85642110055056),
      hf    = c(0.1045547528809828, 0.10453698240543886, 0.10454220260313042)
    ),
    multitaper_averaged_wave = list(
      alpha = c(0.003722222603767215, 0.003809415790939969,
                0.004451396356388001),
      hf    = c(0.004645379139366867, 0.004643964408749774,
                0.004642856816616147)
    )
  ),
  same = list(
    welch_per_epoch = list(
      alpha = c(5.30864665177351, 9.40269440075964, 14.569830998294933),
      hf    = c(0.10797995934679515, 0.10797995926071857, 0.10797995935951837)
    ),
    welch_averaged_wave = list(
      alpha = c(5.166307678407479, 9.26035542793242, 14.427492026144753),
      hf    = c(0.004655320757893646, 0.004655320762233931,
                0.004655320762923592)
    ),
    multitaper_per_epoch = list(
      alpha = c(5.09777092370968, 9.02125554685018, 13.9812209920378),
      hf    = c(0.1045478232719422, 0.10453897039238569, 0.10454481061836579)
    ),
    multitaper_averaged_wave = list(
      alpha = c(4.967416352079412, 8.890774320674362, 13.850778390569648),
      hf    = c(0.004660332045798035, 0.004667709587191275,
                0.0046728069889728245)
    )
  )
)

PE_BANDS <- list(alpha = c(8, 12), hf = c(30, 100))

# Band averages (uV^2/Hz) of a spectrum: a list of alpha and hf, 3 channels each
pe_avg <- function(sp) {
  b <- eeg_band_power(sp, bands = PE_BANDS, measure = "average", verbose = FALSE)
  list(alpha = b$alpha, hf = b$hf)
}


# ============================================================================
# TEST SUITE 1: The defaults
# ============================================================================

test_that("per_epoch is TRUE by default in eeg_psd_welch() and eeg_multitaper(), FALSE in eeg_fft()", {
  expect_true(formals(eeg_psd_welch)$per_epoch)
  expect_true(formals(eeg_multitaper)$per_epoch)
  expect_false(formals(eeg_fft)$per_epoch)
})

test_that("the default call is the same as giving per_epoch = TRUE", {
  ep <- pe_epochs()
  expect_identical(eeg_psd_welch(ep, verbose = FALSE),
                   eeg_psd_welch(ep, per_epoch = TRUE, verbose = FALSE))
  expect_identical(eeg_multitaper(ep, verbose = FALSE),
                   eeg_multitaper(ep, per_epoch = TRUE, verbose = FALSE))
})


# ============================================================================
# TEST SUITE 2: The reference numbers
# ============================================================================


test_that("eeg_psd_welch() on epochs equals the reference numbers, per epoch and averaged wave", {
  for (case in c("random", "same")) {
    ep <- pe_epochs(case == "same")
    for (b in c("alpha", "hf")) {
      expect_equal(pe_avg(eeg_psd_welch(ep, verbose = FALSE))[[b]],
                   PE_REF[[case]]$welch_per_epoch[[b]], tolerance = 1e-10,
                   info = paste(case, b, "per epoch"))
      expect_equal(pe_avg(eeg_psd_welch(ep, per_epoch = FALSE, verbose = FALSE))[[b]],
                   PE_REF[[case]]$welch_averaged_wave[[b]], tolerance = 1e-10,
                   info = paste(case, b, "averaged wave"))
    }
  }
})

test_that("eeg_multitaper() on epochs equals the reference numbers, per epoch and averaged wave", {
  for (case in c("random", "same")) {
    ep <- pe_epochs(case == "same")
    for (b in c("alpha", "hf")) {
      expect_equal(pe_avg(eeg_multitaper(ep, verbose = FALSE))[[b]],
                   PE_REF[[case]]$multitaper_per_epoch[[b]], tolerance = 1e-8,
                   info = paste(case, b, "per epoch"))
      expect_equal(pe_avg(eeg_multitaper(ep, per_epoch = FALSE, verbose = FALSE))[[b]],
                   PE_REF[[case]]$multitaper_averaged_wave[[b]], tolerance = 1e-8,
                   info = paste(case, b, "averaged wave"))
    }
  }
})


# ============================================================================
# TEST SUITE 3: What is stored
# ============================================================================

test_that("with per_epoch = TRUE $power is the mean of the epoch spectra, kept in $epoch_power", {
  ep <- pe_epochs()
  for (sp in list(eeg_psd_welch(ep, verbose = FALSE),
                  eeg_multitaper(ep, verbose = FALSE))) {
    expect_true(sp$per_epoch)
    expect_equal(dim(sp$epoch_power), c(3L, length(sp$frequencies), PE_N_EP))
    expect_equal(sp$power, apply(sp$epoch_power, c(1L, 2L), mean),
                 tolerance = 1e-12, ignore_attr = TRUE)
  }
})

test_that("with per_epoch = FALSE there is no $epoch_power, and one epoch gives the same either way", {
  ep <- pe_epochs()
  for (sp in list(eeg_psd_welch(ep, per_epoch = FALSE, verbose = FALSE),
                  eeg_multitaper(ep, per_epoch = FALSE, verbose = FALSE))) {
    expect_false(sp$per_epoch)
    expect_null(sp$epoch_power)
  }
  # the average of one epoch is that epoch
  one <- ep
  one$data <- ep$data[, , 1L, drop = FALSE]
  expect_equal(eeg_psd_welch(one, verbose = FALSE)$power,
               eeg_psd_welch(one, per_epoch = FALSE, verbose = FALSE)$power,
               tolerance = 1e-12)
  expect_equal(eeg_multitaper(one, verbose = FALSE)$power,
               eeg_multitaper(one, per_epoch = FALSE, verbose = FALSE)$power,
               tolerance = 1e-12)
})


# ============================================================================
# TEST SUITE 4: Waves that start at different moments
# ============================================================================

# 24 epochs: the averaged wave keeps about 1 / 24 of the power that is not
# locked in time (0.043 for the 30-100 Hz waves, whose phase changes from
# epoch to epoch). The 10 Hz wave starts at a different moment in each epoch
# in "random" (it cancels almost completely) and at the same moment in
# "same" (it stays: 0.97 to 0.99).
test_that("the 10 Hz wave cancels with per_epoch = FALSE when it starts at different moments, not when it starts together", {
  for (f in list(eeg_psd_welch, eeg_multitaper)) {
    ratio <- function(same) {
      ep <- pe_epochs(same)
      pe_avg(f(ep, per_epoch = FALSE, verbose = FALSE))$alpha /
        pe_avg(f(ep, verbose = FALSE))$alpha
    }
    expect_true(all(ratio(FALSE) < 0.01))
    expect_true(all(ratio(TRUE) > 0.95))
  }
})

test_that("noise that changes from epoch to epoch keeps about 1 / 24 with per_epoch = FALSE", {
  ep <- pe_epochs()
  hf <- pe_avg(eeg_psd_welch(ep, per_epoch = FALSE, verbose = FALSE))$hf /
    pe_avg(eeg_psd_welch(ep, verbose = FALSE))$hf
  expect_equal(hf, rep(1 / PE_N_EP, 3L), tolerance = 0.1)
})


# ============================================================================
# TEST SUITE 5: eeg_fft() keeps FALSE and its phase
# ============================================================================

test_that("eeg_fft() on epochs still averages first by default and keeps the phase", {
  ep <- pe_epochs()
  sp <- eeg_fft(ep, verbose = FALSE)
  expect_false(sp$per_epoch)
  expect_false(is.null(sp$phase))
  expect_identical(sp, eeg_fft(ep, per_epoch = FALSE, verbose = FALSE))
  # per_epoch = TRUE: total power, no phase
  sp1 <- eeg_fft(ep, per_epoch = TRUE, verbose = FALSE)
  expect_true(sp1$per_epoch)
  expect_null(sp1$phase)
})


# ============================================================================
# TEST SUITE 6: eeg_band_power() on epochs
# ============================================================================

test_that("eeg_band_power() on epochs uses the spectrum of each epoch by default, with every method", {
  ep <- pe_epochs()
  al <- list(alpha = c(8, 12))
  for (m in c("welch", "multitaper", "fft")) {
    dflt  <- eeg_band_power(ep, bands = al, method = m, verbose = FALSE)
    per   <- eeg_band_power(ep, bands = al, method = m, per_epoch = TRUE,
                            verbose = FALSE)
    avg_f <- eeg_band_power(ep, bands = al, method = m, per_epoch = FALSE,
                            verbose = FALSE)
    expect_identical(dflt, per)
    # the 10 Hz wave starts at a different moment in each epoch: it cancels
    expect_true(all(avg_f$alpha < 0.01 * dflt$alpha), info = m)
  }
})

test_that("band power on epochs where the 10 Hz wave starts together is about the same either way", {
  ep <- pe_epochs(same_phase = TRUE)
  al <- list(alpha = c(8, 12))
  for (m in c("welch", "multitaper", "fft")) {
    per   <- eeg_band_power(ep, bands = al, method = m, verbose = FALSE)
    avg_f <- eeg_band_power(ep, bands = al, method = m, per_epoch = FALSE,
                            verbose = FALSE)
    expect_true(all(avg_f$alpha / per$alpha > 0.95), info = m)
  }
})

test_that("eeg_band_power() from a spectrum keeps the choice made when the spectrum was computed", {
  ep <- pe_epochs()
  al <- list(alpha = c(8, 12))
  expect_identical(
    eeg_band_power(eeg_psd_welch(ep, per_epoch = FALSE, verbose = FALSE),
                   bands = al, verbose = FALSE),
    eeg_band_power(ep, bands = al, per_epoch = FALSE, verbose = FALSE))
  expect_identical(
    eeg_band_power(eeg_psd_welch(ep, verbose = FALSE), bands = al,
                   verbose = FALSE),
    eeg_band_power(ep, bands = al, verbose = FALSE))
})
