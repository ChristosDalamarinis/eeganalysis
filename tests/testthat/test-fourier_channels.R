# ============================================================================
#      Test File for fourier.R: which channels get a spectrum
# ============================================================================
#
# A recording often holds channels that are not brain signals: eye (EOG),
# heart (ECG), misc and the trigger row ("Status"). eeg_fft(), eeg_psd_welch(),
# eeg_multitaper() and eeg_band_power() used to give a spectrum to every row,
# so those rows mixed into every table or average made from the result (in the
# test data below the delta total of the trigger row, 15440 uV^2, is about
# 1900 times that of the strongest brain channel, 8 uV^2). Now:
#
#   channels  which rows get a spectrum. Default "eeg": the rows of type "eeg"
#             (eeg$channel_types). "all" = every row. Also channel names,
#             other types ("eog") and row numbers, with the same rules as the
#             'channels' of eeg_bandpass().
#   exclude   channels left out although 'channels' picked them: names, and
#             "bads" for eeg$bads. Default: nothing (a bad channel keeps its
#             spectrum, as in the reference implementation).
#
# average_epochs() now copies channel_types and bads into the evoked object,
# otherwise an evoked object made by the package could not tell which row is
# the eye channel.
#
# Rows that the reference implementation returns for the same 7 channels (C3,
# Cz, C4 with C4 bad, VEOG, ECG, MISC1, Status), for continuous, epoched and
# evoked data, Welch and multitaper alike:
#   default                          C3 Cz C4   (brain types only, bad kept)
#   leave out the bad channels       C3 Cz
#   every channel                    all 7
#   every channel, bads left out     6 (all but C4)
# These are the expected row sets below.
#
# Test suites:
#   1. The default: brain channels only (4 functions x 3 input types)
#   2. The numbers of the brain channels do not change
#   3. channels = "all" gives every row
#   4. exclude: "bads" and names
#   5. channels: names, types, row numbers, and the order of the rows
#   6. Wrong input
#   7. An object without stored channel types
#   8. Missing values (NaN) in a channel that is left out or used
#   9. The message that names the channels left out
#  10. eeg_band_power() with a spectrum as input
#  11. average_epochs() carries channel_types and bads
#  12. The settings of the four functions
#
# Author: Christos Dalamarinis
# Date: Dec 2026
# ============================================================================

library(testthat)
library(eeganalysis)

SR_CH <- 128                                   # sampling rate (Hz)
N_CH  <- 1024                                  # 8 s
NAMES_CH <- c("C3", "Cz", "C4", "VEOG", "ECG", "MISC1", "Status")

# 7 rows, no random numbers: a few waves per row, so every row has a spectrum
# of its own. The trigger row is 0 for 1 s and 255 for 1 s, again and again.
ch_signal <- function() {
  tt <- (seq_len(N_CH) - 1) / SR_CH
  m <- rbind(
    C3     = 10 * sin(2 * pi * 10 * tt) + 3 * sin(2 * pi * 3 * tt + 1) +
             2 * cos(2 * pi * 21 * tt),
    Cz     = 12 * sin(2 * pi * 10 * tt + 1) + 2 * sin(2 * pi * 5 * tt) +
             1.5 * cos(2 * pi * 25 * tt),
    C4     = 9 * sin(2 * pi * 10 * tt + 2) + 4 * sin(2 * pi * 2 * tt + 2) +
             1 * cos(2 * pi * 18 * tt),
    VEOG   = 80 * sin(2 * pi * 1 * tt) + 20 * sin(2 * pi * 3 * tt),
    ECG    = 300 * sin(2 * pi * 1.2 * tt) + 150 * sin(2 * pi * 2.4 * tt) +
             75 * sin(2 * pi * 3.6 * tt),
    MISC1  = 20 * sin(2 * pi * 7 * tt) + 15 * cos(2 * pi * 33 * tt),
    Status = ifelse(((seq_len(N_CH) - 1) %/% SR_CH) %% 2 == 1, 255, 0)
  )
  m
}

# eeg object: types set, C4 marked bad
ch_eeg <- function(nan_in = NULL) {
  m <- ch_signal()
  if (!is.null(nan_in)) m[nan_in, 100] <- NaN
  x <- new_eeg(data = m, channels = NAMES_CH, sampling_rate = SR_CH)
  x <- set_channel_types(x, c(VEOG = "eog", ECG = "ecg", MISC1 = "misc"))
  x$bads <- "C4"
  x
}

# eeg_epochs object: 4 epochs of 2 s (256 samples), 2 of event "A", 2 of "B"
ch_epochs <- function(types = TRUE) {
  m   <- ch_signal()
  arr <- array(0, dim = c(7L, 256L, 4L), dimnames = list(NAMES_CH, NULL, NULL))
  for (e in 1:4) arr[, , e] <- m[, ((e - 1) * 256 + 1):(e * 256)]
  x <- ch_eeg()
  structure(list(
    data = arr, channels = NAMES_CH,
    channel_types = if (types) x$channel_types else NULL,
    bads = if (types) "C4" else NULL,
    sampling_rate = SR_CH, times = (0:255) / SR_CH, tmin = 0, tmax = 255 / SR_CH,
    n_epochs = 4L, events = data.frame(type = c("A", "A", "B", "B")),
    baseline = NULL
  ), class = "eeg_epochs")
}

# eeg_evoked object made by the package itself (two conditions)
ch_evoked <- function(types = TRUE) {
  average_epochs(ch_epochs(types), by = "event_type", return_se = FALSE,
                 verbose = FALSE)
}

# The row names of a result, whatever the function and the input: a character
# vector, or for evoked input a list with one character vector per condition
rows_of <- function(res) {
  if (is.data.frame(res)) return(res$channel)
  if (is.list(res) && !inherits(res, "eeg_spectrum")) {
    return(lapply(res, function(d) d$channel))
  }
  p <- res$power
  if (is.list(p)) lapply(p, rownames) else rownames(p)
}

expect_rows <- function(res, rows) {
  got <- rows_of(res)
  if (is.list(got)) {
    for (g in got) expect_identical(g, rows)
  } else {
    expect_identical(got, rows)
  }
}

# The four functions, each as function(input, ...) with verbose off
FUN_CH <- list(
  eeg_fft        = function(x, ...) eeg_fft(x, verbose = FALSE, ...),
  eeg_psd_welch  = function(x, ...) eeg_psd_welch(x, verbose = FALSE, ...),
  eeg_multitaper = function(x, ...) eeg_multitaper(x, verbose = FALSE, ...),
  eeg_band_power = function(x, ...) eeg_band_power(x, verbose = FALSE, ...)
)

# The three inputs, each built fresh
INPUT_CH <- list(eeg = ch_eeg, eeg_epochs = ch_epochs, eeg_evoked = ch_evoked)


# ============================================================================
# TEST SUITE 1: The default: brain channels only
# ============================================================================

test_that("default: C3, Cz, C4 only, for the 4 functions and the 3 inputs", {
  for (fn in names(FUN_CH)) for (inp in names(INPUT_CH)) {
    res <- FUN_CH[[fn]](INPUT_CH[[inp]]())
    expect_rows(res, c("C3", "Cz", "C4"))     # the bad channel C4 stays in
  }
})

test_that("default: the other fields of the spectrum follow the rows", {
  w <- eeg_psd_welch(ch_epochs(), verbose = FALSE)        # per_epoch = TRUE
  expect_identical(w$channels, c("C3", "Cz", "C4"))
  expect_identical(dim(w$power)[1L], 3L)
  expect_identical(dimnames(w$epoch_power)[[1L]], c("C3", "Cz", "C4"))
  expect_identical(dim(w$epoch_power)[1L], 3L)

  f <- eeg_fft(ch_evoked(), verbose = FALSE)
  expect_identical(f$channels, c("C3", "Cz", "C4"))
  expect_identical(names(f$power), c("A", "B"))
  expect_identical(nrow(f$phase$A), 3L)
  expect_identical(nrow(f$amplitude$B), 3L)
})


# ============================================================================
# TEST SUITE 2: The numbers of the brain channels do not change
# ============================================================================
# The rows left out must not change the rows that stay: each channel is worked
# out on its own, so the default result is exactly the same rows of the
# 'all' result.

test_that("the brain rows are the same numbers as in the all-channel result", {
  for (fn in c("eeg_fft", "eeg_psd_welch", "eeg_multitaper")) {
    for (inp in c("eeg", "eeg_epochs")) {
      x   <- INPUT_CH[[inp]]()
      a   <- FUN_CH[[fn]](x, channels = "all")
      d   <- FUN_CH[[fn]](x)
      expect_equal(d$power, a$power[1:3, , drop = FALSE], tolerance = 1e-14)
      expect_equal(d$amplitude, a$amplitude[1:3, , drop = FALSE],
                   tolerance = 1e-14)
      expect_equal(d$frequencies, a$frequencies)
    }
    # evoked: one matrix per condition
    x <- ch_evoked()
    a <- FUN_CH[[fn]](x, channels = "all")
    d <- FUN_CH[[fn]](x)
    for (cond in c("A", "B")) {
      expect_equal(d$power[[cond]], a$power[[cond]][1:3, , drop = FALSE],
                   tolerance = 1e-14)
    }
  }
  # band power: the rows of the table
  for (inp in names(INPUT_CH)) {
    x <- INPUT_CH[[inp]]()
    a <- eeg_band_power(x, channels = "all", verbose = FALSE)
    d <- eeg_band_power(x, verbose = FALSE)
    if (inp == "eeg_evoked") {
      for (cond in c("A", "B")) {
        expect_equal(d[[cond]], a[[cond]][1:3, ], tolerance = 1e-14,
                     ignore_attr = TRUE)
      }
    } else {
      expect_equal(d, a[1:3, ], tolerance = 1e-14, ignore_attr = TRUE)
    }
  }
})

test_that("a known number: the delta total of C3 is the same with and without the extra rows", {
  # the number is worked out on C3 alone, so it cannot depend on what else
  # is in the object
  only_c3 <- pick_channels(ch_eeg(), "C3")
  one  <- eeg_band_power(only_c3, verbose = FALSE)
  many <- eeg_band_power(ch_eeg(), channels = "all", verbose = FALSE)
  expect_equal(one$delta, many$delta[many$channel == "C3"], tolerance = 1e-14)
})

test_that("the trigger row would have dominated a mean over the rows", {
  # the reason for the change: with every row, the delta total of the trigger
  # row is thousands of times that of a brain channel
  bp <- eeg_band_power(ch_eeg(), channels = "all", verbose = FALSE)
  status <- bp$delta[bp$channel == "Status"]
  brain  <- bp$delta[bp$channel %in% c("C3", "Cz", "C4")]
  expect_gt(status / max(brain), 1000)
})


# ============================================================================
# TEST SUITE 3: channels = "all" gives every row
# ============================================================================

test_that('channels = "all" gives all 7 rows, in the order of the data', {
  for (fn in names(FUN_CH)) for (inp in names(INPUT_CH)) {
    res <- FUN_CH[[fn]](INPUT_CH[[inp]](), channels = "all")
    expect_rows(res, NAMES_CH)
  }
})


# ============================================================================
# TEST SUITE 4: exclude
# ============================================================================

test_that('exclude = "bads" leaves out C4 (2 rows)', {
  for (fn in names(FUN_CH)) for (inp in names(INPUT_CH)) {
    res <- FUN_CH[[fn]](INPUT_CH[[inp]](), exclude = "bads")
    expect_rows(res, c("C3", "Cz"))
  }
})

test_that('channels = "all" with exclude = "bads" gives 6 rows (all but C4)', {
  for (fn in names(FUN_CH)) for (inp in names(INPUT_CH)) {
    res <- FUN_CH[[fn]](INPUT_CH[[inp]](), channels = "all", exclude = "bads")
    expect_rows(res, setdiff(NAMES_CH, "C4"))
  }
})

test_that("exclude takes channel names, alone or with \"bads\"", {
  x <- ch_eeg()
  expect_identical(rows_of(eeg_fft(x, exclude = "Cz", verbose = FALSE)),
                   c("C3", "C4"))
  expect_identical(rows_of(eeg_fft(x, exclude = c("bads", "Cz"), verbose = FALSE)),
                   "C3")
  # NULL and character(0) leave nothing out
  expect_identical(rows_of(eeg_fft(x, exclude = NULL, verbose = FALSE)),
                   c("C3", "Cz", "C4"))
  expect_identical(rows_of(eeg_fft(x, exclude = character(0), verbose = FALSE)),
                   c("C3", "Cz", "C4"))
})

test_that('exclude = "bads" with no bad channel leaves nothing out', {
  x <- ch_eeg(); x$bads <- character(0)
  expect_identical(rows_of(eeg_fft(x, exclude = "bads", verbose = FALSE)),
                   c("C3", "Cz", "C4"))
  x$bads <- NULL
  expect_identical(rows_of(eeg_fft(x, exclude = "bads", verbose = FALSE)),
                   c("C3", "Cz", "C4"))
})


# ============================================================================
# TEST SUITE 5: channels: names, types, row numbers
# ============================================================================

test_that("channels by type: \"eog\" gives the eye channel, c(\"eeg\", \"eog\") both", {
  x <- ch_eeg()
  expect_identical(rows_of(eeg_psd_welch(x, channels = "eog", verbose = FALSE)),
                   "VEOG")
  expect_identical(rows_of(eeg_psd_welch(x, channels = c("eeg", "eog"),
                                         verbose = FALSE)),
                   c("C3", "Cz", "C4", "VEOG"))
  expect_identical(rows_of(eeg_psd_welch(x, channels = "status", verbose = FALSE)),
                   "Status")
})

test_that("channels by name: rows come out in the order the names are written", {
  x <- ch_eeg()
  expect_identical(rows_of(eeg_multitaper(x, channels = c("Cz", "C3"),
                                          verbose = FALSE)),
                   c("Cz", "C3"))
  expect_identical(rows_of(eeg_multitaper(x, channels = c("C3", "Cz"),
                                          verbose = FALSE)),
                   c("C3", "Cz"))
  # a name picks a channel of any type, a bad one too
  expect_identical(rows_of(eeg_multitaper(x, channels = c("C4", "ECG"),
                                          verbose = FALSE)),
                   c("C4", "ECG"))
  expect_identical(rows_of(eeg_multitaper(x, channels = c("ECG", "C4"),
                                          verbose = FALSE)),
                   c("ECG", "C4"))
})

test_that("channels by row number: rows come out in the order the numbers are written", {
  x <- ch_eeg()
  expect_identical(rows_of(eeg_fft(x, channels = c(4, 1), verbose = FALSE)),
                   c("VEOG", "C3"))
  expect_identical(rows_of(eeg_fft(x, channels = c(1, 4), verbose = FALSE)),
                   c("C3", "VEOG"))
})

test_that("the order of the names holds for every function and every input", {
  for (fn in names(FUN_CH)) for (inp in names(INPUT_CH)) {
    expect_rows(FUN_CH[[fn]](INPUT_CH[[inp]](), channels = c("Cz", "C3")),
                c("Cz", "C3"))
    expect_rows(FUN_CH[[fn]](INPUT_CH[[inp]](), channels = c("ECG", "C3", "VEOG")),
                c("ECG", "C3", "VEOG"))
  }
})

test_that("rows written in another order than the data keep their own numbers", {
  # ECG, C3 and VEOG are rows 5, 1 and 4. If the names were put in one order and
  # the numbers in another, a name would carry the numbers of another row.
  ord <- c("ECG", "C3", "VEOG")
  for (fn in c("eeg_fft", "eeg_psd_welch", "eeg_multitaper")) {
    for (inp in c("eeg", "eeg_epochs")) {
      x <- INPUT_CH[[inp]]()
      a <- FUN_CH[[fn]](x, channels = "all")
      d <- FUN_CH[[fn]](x, channels = ord)
      expect_equal(d$power, a$power[ord, ], tolerance = 1e-14)
    }
    x <- ch_evoked()
    a <- FUN_CH[[fn]](x, channels = "all")
    d <- FUN_CH[[fn]](x, channels = ord)
    for (cond in c("A", "B")) {
      expect_equal(d$power[[cond]], a$power[[cond]][ord, ], tolerance = 1e-14)
    }
  }
  # band power: continuous and evoked
  b <- eeg_band_power(ch_eeg(), channels = "all", verbose = FALSE)
  e <- eeg_band_power(ch_eeg(), channels = ord, verbose = FALSE)
  expect_equal(e$delta, b$delta[match(ord, b$channel)], tolerance = 1e-14)
  x <- ch_evoked()
  a <- eeg_band_power(x, channels = "all", verbose = FALSE)
  d <- eeg_band_power(x, channels = ord, verbose = FALSE)
  expect_equal(d$B$delta, a$B$delta[match(ord, a$B$channel)], tolerance = 1e-14)
})

test_that("types and \"all\" stay in the order of the data, however they are written", {
  x <- ch_eeg()
  expect_identical(rows_of(eeg_psd_welch(x, channels = c("eog", "eeg"),
                                         verbose = FALSE)),
                   c("C3", "Cz", "C4", "VEOG"))
  expect_identical(rows_of(eeg_psd_welch(x, channels = c("ecg", "eog"),
                                         verbose = FALSE)),
                   c("VEOG", "ECG"))
  expect_identical(rows_of(eeg_psd_welch(x, channels = "all", verbose = FALSE)),
                   NAMES_CH)
})

test_that("a name or a row number written twice gives one row, at its first place", {
  x <- ch_eeg()
  expect_identical(rows_of(eeg_fft(x, channels = c("Cz", "C3", "Cz"),
                                   verbose = FALSE)),
                   c("Cz", "C3"))
  expect_identical(rows_of(eeg_fft(x, channels = c(2, 1, 2), verbose = FALSE)),
                   c("Cz", "C3"))
})

test_that("exclude leaves rows out and the others keep the order they are written in", {
  x <- ch_eeg()
  expect_identical(rows_of(eeg_fft(x, channels = c("C4", "Cz", "C3"),
                                   exclude = "bads", verbose = FALSE)),
                   c("Cz", "C3"))
  expect_identical(rows_of(eeg_fft(x, channels = c("C4", "Cz", "C3"),
                                   exclude = "Cz", verbose = FALSE)),
                   c("C4", "C3"))
})

test_that("the cut object keeps names, types and data together, in the order written", {
  cut <- eeganalysis:::.select_spectrum_channels(
    ch_eeg(), c("ECG", "C3", "VEOG"), character(0), "eeg_fft", FALSE)
  expect_identical(cut$channels, c("ECG", "C3", "VEOG"))
  expect_identical(unname(cut$channel_types), c("ecg", "eeg", "eog"))
  expect_identical(nrow(cut$data), 3L)
  expect_equal(unname(cut$data[1, ]), unname(ch_signal()["ECG", ]))
  expect_equal(unname(cut$data[2, ]), unname(ch_signal()["C3", ]))
})

# Every row named, in another order than the data: no row is left out, but the
# rows still have to be put in the order written. (A shortcut for "no row is
# left out" used to give the data back untouched in this case.)
test_that("every row named in another order comes out in that order", {
  backwards <- rev(NAMES_CH)
  one_swap  <- c(1, 2, 3, 4, 5, 7, 6)       # only the last two change places
  for (fn in names(FUN_CH)) for (inp in names(INPUT_CH)) {
    expect_rows(FUN_CH[[fn]](INPUT_CH[[inp]](), channels = backwards), backwards)
    expect_rows(FUN_CH[[fn]](INPUT_CH[[inp]](), channels = 7:1), backwards)
    expect_rows(FUN_CH[[fn]](INPUT_CH[[inp]](), channels = one_swap),
                NAMES_CH[one_swap])
  }
})

test_that("every row named in another order keeps its own numbers", {
  ord <- rev(NAMES_CH)
  for (fn in c("eeg_fft", "eeg_psd_welch", "eeg_multitaper")) {
    for (inp in c("eeg", "eeg_epochs")) {
      x <- INPUT_CH[[inp]]()
      a <- FUN_CH[[fn]](x, channels = "all")
      d <- FUN_CH[[fn]](x, channels = ord)
      expect_equal(d$power, a$power[ord, ], tolerance = 1e-14)
    }
    x <- ch_evoked()
    a <- FUN_CH[[fn]](x, channels = "all")
    d <- FUN_CH[[fn]](x, channels = ord)
    for (cond in c("A", "B")) {
      expect_equal(d$power[[cond]], a$power[[cond]][ord, ], tolerance = 1e-14)
    }
  }
  b <- eeg_band_power(ch_eeg(), channels = "all", verbose = FALSE)
  e <- eeg_band_power(ch_eeg(), channels = ord, verbose = FALSE)
  expect_identical(e$channel, ord)
  expect_equal(e$delta, b$delta[match(ord, b$channel)], tolerance = 1e-14)
})

test_that("a recording that holds only the channels asked for follows the order too", {
  x <- pick_channels(ch_eeg(), c("C3", "Cz", "C4"))          # 3 rows
  expect_identical(rows_of(eeg_fft(x, channels = c("C4", "Cz", "C3"),
                                   verbose = FALSE)),
                   c("C4", "Cz", "C3"))
  expect_identical(rows_of(eeg_fft(x, channels = c(3, 2, 1), verbose = FALSE)),
                   c("C4", "Cz", "C3"))
  expect_identical(rows_of(eeg_fft(x, channels = c("Cz", "C3", "C4"),
                                   verbose = FALSE)),
                   c("Cz", "C3", "C4"))
})

test_that("naming every row in another order moves data, names and types together", {
  x   <- ch_eeg()
  cut <- eeganalysis:::.select_spectrum_channels(
    x, rev(NAMES_CH), character(0), "eeg_fft", FALSE)
  expect_identical(cut$channels, rev(NAMES_CH))
  expect_identical(unname(cut$channel_types), rev(unname(x$channel_types)))
  expect_equal(unname(cut$data), unname(x$data[7:1, ]))
})

test_that("a type works on epochs and evoked input too", {
  expect_identical(rows_of(eeg_fft(ch_epochs(), channels = "eog", verbose = FALSE)),
                   "VEOG")
  ev <- rows_of(eeg_fft(ch_evoked(), channels = "ecg", verbose = FALSE))
  expect_identical(ev, list(A = "ECG", B = "ECG"))
})

test_that("the spectrum of an eye channel is the spectrum of that row", {
  x   <- ch_eeg()
  eog <- eeg_psd_welch(x, channels = "eog", verbose = FALSE)
  all <- eeg_psd_welch(x, channels = "all", verbose = FALSE)
  expect_equal(eog$power["VEOG", ], all$power["VEOG", ], tolerance = 1e-14)
})

test_that("rows that are not the first ones keep their own numbers, for every input", {
  # VEOG and ECG are rows 4 and 5: if the data were cut wrongly, the numbers
  # of the first rows (C3, Cz) would end up under these names
  for (fn in c("eeg_fft", "eeg_psd_welch", "eeg_multitaper")) {
    for (inp in c("eeg", "eeg_epochs")) {
      x <- INPUT_CH[[inp]]()
      a <- FUN_CH[[fn]](x, channels = "all")
      d <- FUN_CH[[fn]](x, channels = c("VEOG", "ECG"))
      expect_equal(d$power, a$power[c("VEOG", "ECG"), ], tolerance = 1e-14)
    }
    x <- ch_evoked()
    a <- FUN_CH[[fn]](x, channels = "all")
    d <- FUN_CH[[fn]](x, channels = c("VEOG", "ECG"))
    for (cond in c("A", "B")) {
      expect_equal(d$power[[cond]], a$power[[cond]][c("VEOG", "ECG"), ],
                   tolerance = 1e-14)
    }
  }
  # band power
  x <- ch_evoked()
  a <- eeg_band_power(x, channels = "all", verbose = FALSE)
  d <- eeg_band_power(x, channels = c("VEOG", "ECG"), verbose = FALSE)
  expect_equal(d$B$delta, a$B$delta[4:5], tolerance = 1e-14)
})


# ============================================================================
# TEST SUITE 6: Wrong input
# ============================================================================

test_that("channels that are not a channel name or a type give an error", {
  x <- ch_eeg()
  expect_error(eeg_fft(x, channels = "Fz", verbose = FALSE),
               "Channel\\(s\\) not found: Fz")
  expect_error(eeg_fft(x, channels = c("C3", "Fz"), verbose = FALSE),
               "Channel\\(s\\) not found: Fz")
})

test_that("a type that no channel has gives an error", {
  expect_error(eeg_fft(ch_eeg(), channels = "emg", verbose = FALSE),
               "No channel of type \"emg\"")
})

test_that("names and types in one call give an error", {
  expect_error(eeg_fft(ch_eeg(), channels = c("C3", "eog"), verbose = FALSE),
               "mixes channel names")
})

test_that("channels that is empty, NULL, NA or the wrong kind gives an error", {
  x <- ch_eeg()
  for (bad in list(NULL, character(0), NA_character_, TRUE, list("eeg"))) {
    expect_error(eeg_fft(x, channels = bad, verbose = FALSE),
                 "channels must be channel names")
  }
})

test_that("row numbers out of range give an error", {
  expect_error(eeg_fft(ch_eeg(), channels = 9, verbose = FALSE),
               "out of range")
})

test_that("exclude of the wrong kind, or with an unknown name, gives an error", {
  x <- ch_eeg()
  expect_error(eeg_fft(x, exclude = 3, verbose = FALSE),
               "exclude must be NULL")
  expect_error(eeg_fft(x, exclude = NA_character_, verbose = FALSE),
               "exclude must be NULL")
  expect_error(eeg_fft(x, exclude = "Fz", verbose = FALSE),
               "exclude: channel\\(s\\) not found: Fz")
})

test_that("no channel left gives an error that says what to do", {
  x <- ch_eeg()
  expect_error(eeg_psd_welch(x, channels = "eog", exclude = "VEOG",
                             verbose = FALSE),
               "No channel is left to analyse")
  # every brain channel marked bad
  x$bads <- c("C3", "Cz", "C4")
  expect_error(eeg_psd_welch(x, exclude = "bads", verbose = FALSE),
               "No channel is left to analyse")
  expect_error(eeg_band_power(x, exclude = "bads", verbose = FALSE),
               "No channel is left to analyse")
})

test_that("an input that is no eeg object still gives the old error", {
  for (fn in names(FUN_CH)) {
    expect_error(FUN_CH[[fn]](1:10), "Input must be")
  }
})


# ============================================================================
# TEST SUITE 7: An object without stored channel types
# ============================================================================
# A hand-built object has no channel_types. Every channel then counts as
# "eeg" except one named "Status", so nothing changes for objects built by
# hand, except that the trigger row is left out.

test_that("no channel_types: every channel but \"Status\" is used", {
  x <- structure(list(data = ch_signal(), channels = NAMES_CH,
                      sampling_rate = SR_CH), class = "eeg")
  expect_null(x$channel_types)
  expect_identical(rows_of(eeg_psd_welch(x, verbose = FALSE)),
                   setdiff(NAMES_CH, "Status"))
  expect_identical(rows_of(eeg_psd_welch(x, channels = "all", verbose = FALSE)),
                   NAMES_CH)
})

test_that("a hand-built object with names like Ch1, Ch2 keeps every row", {
  m <- ch_signal()[1:3, ]
  rownames(m) <- c("Ch1", "Ch2", "Ch3")
  x <- structure(list(data = m, channels = rownames(m), sampling_rate = SR_CH),
                 class = "eeg")
  expect_identical(rows_of(eeg_fft(x, verbose = FALSE)), c("Ch1", "Ch2", "Ch3"))
})

test_that("an object with no channel names is left as it is", {
  m <- ch_signal()[1:2, ]
  x <- structure(list(data = unname(m), sampling_rate = SR_CH), class = "eeg")
  expect_silent(res <- eeg_fft(x, verbose = FALSE))
  expect_identical(nrow(res$power), 2L)
})


# ============================================================================
# TEST SUITE 8: Missing values
# ============================================================================

test_that("a NaN in a channel that is left out gives no warning", {
  x <- ch_eeg(nan_in = "VEOG")
  expect_no_warning(res <- eeg_psd_welch(x, verbose = FALSE))
  expect_rows(res, c("C3", "Cz", "C4"))
  expect_false(anyNA(res$power))
})

test_that("a NaN in a channel that is used still gives a warning and a missing row", {
  x <- ch_eeg(nan_in = "C3")
  expect_warning(res <- eeg_psd_welch(x, verbose = FALSE), "NaN/Inf")
  expect_true(all(is.na(res$power["C3", ])))
  expect_false(anyNA(res$power["Cz", ]))
})

test_that("with every row, the NaN of the eye channel is warned about again", {
  x <- ch_eeg(nan_in = "VEOG")
  expect_warning(eeg_psd_welch(x, channels = "all", verbose = FALSE), "VEOG")
})


# ============================================================================
# TEST SUITE 9: The message that names the channels left out
# ============================================================================

test_that("verbose = TRUE names the channels that were left out", {
  for (fn in c("eeg_fft", "eeg_psd_welch", "eeg_multitaper")) {
    f <- get(fn)
    expect_message(capture.output(f(ch_eeg(), verbose = TRUE)),
                   "3 of 7 channels used. Left out: VEOG, ECG, MISC1, Status")
  }
})

test_that("the message points to channels = \"all\" only when the default was used", {
  expect_message(capture.output(eeg_fft(ch_eeg(), verbose = TRUE)),
                 "channels = \"all\" keeps every row", fixed = TRUE)
  expect_message(capture.output(eeg_fft(ch_eeg(), exclude = "bads", verbose = TRUE)),
                 "2 of 7 channels used. Left out: C4, VEOG, ECG, MISC1, Status")
  msg <- tryCatch(capture.output(eeg_fft(ch_eeg(), exclude = "bads", verbose = TRUE)),
                  message = function(m) conditionMessage(m))
  expect_false(grepl("keeps every row", msg, fixed = TRUE))
})

test_that("no message with verbose = FALSE, or when every row is used", {
  expect_no_message(eeg_fft(ch_eeg(), verbose = FALSE))
  expect_no_message(capture.output(eeg_fft(ch_eeg(), channels = "all",
                                           verbose = TRUE)))
})

test_that("no message about channels when every row is used in another order", {
  expect_no_message(eeganalysis:::.select_spectrum_channels(
    ch_eeg(), rev(NAMES_CH), character(0), "eeg_fft", TRUE))
  # through a function: whatever else it says, nothing about channels
  msgs <- character(0)
  withCallingHandlers(
    capture.output(eeg_fft(ch_eeg(), channels = rev(NAMES_CH), verbose = TRUE)),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
  expect_false(any(grepl("channels used", msgs, fixed = TRUE)))
})

test_that("eeg_band_power() gives the message once, from the function that makes the spectrum", {
  msgs <- character(0)
  withCallingHandlers(
    capture.output(eeg_band_power(ch_eeg(), verbose = TRUE)),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
  expect_identical(sum(grepl("3 of 7 channels used", msgs)), 1L)
})


# ============================================================================
# TEST SUITE 10: eeg_band_power() with a spectrum as input
# ============================================================================

test_that("eeg_band_power(): channels and exclude reach every method", {
  # the three methods are three different routes inside eeg_band_power(): the
  # Welch and multitaper routes pass the settings on directly, the fft route
  # through do.call
  for (m in c("welch", "fft", "multitaper")) for (inp in names(INPUT_CH)) {
    x <- INPUT_CH[[inp]]()
    bp <- function(...) eeg_band_power(x, method = m, verbose = FALSE, ...)
    expect_rows(bp(),                       c("C3", "Cz", "C4"))
    expect_rows(bp(exclude = "bads"),       c("C3", "Cz"))
    expect_rows(bp(channels = "all"),       NAMES_CH)
    expect_rows(bp(channels = "eog"),       "VEOG")
  }
  # and the numbers of a row that is not the first one are its own
  for (m in c("fft", "multitaper")) {
    x <- ch_eeg()
    a <- eeg_band_power(x, method = m, channels = "all", verbose = FALSE)
    d <- eeg_band_power(x, method = m, channels = c("ECG", "VEOG"), verbose = FALSE)
    expect_identical(d$channel, c("ECG", "VEOG"))
    expect_equal(d$delta, a$delta[match(c("ECG", "VEOG"), a$channel)],
                 tolerance = 1e-14)
  }
})

test_that("a spectrum made with the default has the brain rows, and band power keeps them", {
  psd <- eeg_psd_welch(ch_eeg(), verbose = FALSE)
  expect_identical(eeg_band_power(psd, verbose = FALSE)$channel,
                   c("C3", "Cz", "C4"))
})

test_that("channels or exclude with a spectrum as input is ignored, with a warning", {
  psd <- eeg_psd_welch(ch_eeg(), channels = "all", verbose = FALSE)
  expect_warning(bp <- eeg_band_power(psd, channels = "eeg", verbose = FALSE),
                 "already made")
  expect_identical(bp$channel, NAMES_CH)                   # nothing was cut
  expect_warning(eeg_band_power(psd, exclude = "bads", verbose = FALSE),
                 "already made")
  # no warning when neither was given
  expect_no_warning(eeg_band_power(psd, verbose = FALSE))
})

test_that("a spectrum made with channels = \"all\" and cut later keeps what it has", {
  psd <- eeg_psd_welch(ch_eeg(), channels = "all", exclude = "bads",
                       verbose = FALSE)
  expect_identical(eeg_band_power(psd, verbose = FALSE)$channel,
                   setdiff(NAMES_CH, "C4"))
})


# ============================================================================
# TEST SUITE 11: average_epochs() carries channel_types and bads
# ============================================================================

test_that("the evoked object has the channel types and the bad channels of the epochs", {
  epo <- ch_epochs()
  evk <- average_epochs(epo, by = "event_type", return_se = FALSE, verbose = FALSE)
  expect_identical(evk$channel_types, epo$channel_types)
  expect_identical(evk$bads, epo$bads)
  expect_identical(evk$channel_types[4:7], c("eog", "ecg", "misc", "status"))
  evk_all <- average_epochs(epo, by = "all", verbose = FALSE)
  expect_identical(evk_all$channel_types, epo$channel_types)
  expect_identical(evk_all$bads, "C4")
})

test_that("epochs without channel types give an evoked object without them", {
  epo <- ch_epochs(types = FALSE)
  evk <- average_epochs(epo, by = "all", verbose = FALSE)
  expect_null(evk$channel_types)
  expect_null(evk$bads)
  # the spectrum functions then work from the channel names (all but "Status")
  expect_identical(rows_of(eeg_fft(evk, verbose = FALSE))$all,
                   setdiff(NAMES_CH, "Status"))
})

test_that("the other fields of the evoked object are as before", {
  evk <- ch_evoked()
  expect_identical(evk$conditions, c("A", "B"))
  expect_identical(evk$channels, NAMES_CH)
  expect_identical(dim(evk$evoked$A), c(7L, 256L))
  expect_equal(unname(evk$n_trials), c(2, 2))
  expect_identical(evk$sampling_rate, SR_CH)
})

test_that("evoked made by the package: the spectrum keeps the brain channels only", {
  # the whole path: epochs -> average_epochs() -> spectrum
  evk <- ch_evoked()
  for (fn in names(FUN_CH)) expect_rows(FUN_CH[[fn]](evk), c("C3", "Cz", "C4"))
})


# ============================================================================
# TEST SUITE 12: The settings of the four functions
# ============================================================================

test_that("the four functions have channels = \"eeg\" and exclude = character(0)", {
  for (f in list(eeg_fft, eeg_psd_welch, eeg_multitaper, eeg_band_power)) {
    fm <- formals(f)
    expect_identical(eval(fm$channels), "eeg")
    expect_identical(eval(fm$exclude), character(0))
  }
})

test_that("channels and exclude are named: they do not move the old positional arguments", {
  # verbose stays the last named argument of the three spectrum functions
  for (f in list(eeg_fft, eeg_psd_welch, eeg_multitaper)) {
    nm <- names(formals(f))
    expect_identical(nm[length(nm)], "verbose")
    expect_true(all(c("channels", "exclude") %in% nm))
  }
})
