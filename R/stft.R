# ============================================================================
#                        Short-Time Fourier Transform
# ============================================================================
#
# The short-time Fourier transform (STFT) cuts every channel into short windows
# that overlap, fades each window in and out with a sine shape and takes its
# Fourier transform. The result is one complex number for every channel,
# frequency and time step.
#
# It is made so that nothing is lost: eeg_istft() works the signal out from
# these numbers again and puts it back into the recording. That is what it is
# for (change something at a certain time and frequency, then go back to the
# signal). It is not the tool for reading power over time: eeg_tfr() is.
#
# Both take a continuous recording, epochs or averaged data. Every epoch, and
# every condition of averaged data, is transformed on its own.
#
# The window, the rules for its length and step, the way the two ends of the
# recording are treated and the size of the numbers are those of the reference
# implementation, so that the two can be compared to rounding.
#
# Author: Christos Dalamarinis
# Date: Dec - 2026
# Status: Tested
# ============================================================================

#' Short-Time Fourier Transform
#'
#' Cuts every channel into short windows that overlap, fades each window with a
#' sine shape and takes its Fourier transform. The result is one complex number
#' for every channel, frequency and time step. Nothing is lost:
#' \code{\link{eeg_istft}} works the signal out from these numbers again.
#'
#' \strong{What the values are.} They are not in uV and they are not power.
#' With the default step a wave of amplitude A gives about
#' \code{A * sqrt(window_samples) / pi} at its frequency, so a wave of 20 uV
#' gives about 102 with a window of 256 samples and about 144 with 512 samples.
#' A shorter step makes the values smaller. The transform keeps the energy: the
#' sum of the squared sizes, with every frequency except the first and the last
#' counted twice, is the sum of the squared samples. To read power over time use
#' \code{\link{eeg_tfr}}.
#'
#' \strong{Window and step.} Both are given in seconds. In samples the window
#' must be a multiple of 4, and the step must be even, fit a whole number of
#' times into the window and be at most half of it. Otherwise the function
#' stops and says which lengths would fit. At 256, 512, 1024 and 2048 Hz,
#' windows of 0.25, 0.5, 1 and 2 s all fit.
#'
#' \strong{Time steps.} There are \code{ceiling(samples / step)} of them. The
#' time given for a step is the middle of its window. At both ends a window
#' reaches past the recording, where it sees zeros, so the first and the last
#' steps are made from less data. The time of the last step can lie after the
#' end of the recording.
#'
#' \strong{Epochs and averaged data.} Every epoch, and every condition of
#' averaged data, is transformed on its own, with zeros at its own two ends, so
#' no window reaches into the next one. The values then have a fourth
#' dimension: the epochs, or the conditions under their names. The times are
#' those of the epochs, so 0 is the event. A window that is long next to an
#' epoch leaves only a few time steps, most of them near an end.
#'
#' \strong{Bad stretches and missing values.} All samples are used, also those
#' inside stretches marked as bad, because the signal could not be worked out
#' again without them. A channel with missing or infinite values gives a
#' warning, and the steps whose window holds such a value have no usable
#' numbers for that channel.
#'
#' \strong{Size.} The result holds channels x frequencies x time steps (x epochs
#' or conditions) complex numbers of 16 bytes each. With the default step that
#' is about twice the size of the data: 64 channels and 10 minutes at 512 Hz are
#' about 316 MB. The result also holds the data it was made from, which
#' \code{\link{eeg_istft}} needs. In an R session that takes no extra memory,
#' but a result saved to a file takes that data with it.
#'
#' @param input_obj A continuous recording (class \code{'eeg'}), epochs
#'   (\code{'eeg_epochs'}) or averaged data (\code{'eeg_evoked'}).
#' @param window_length Numeric. The length of one window in seconds.
#' @param step Numeric or \code{NULL}. The time from the start of one window to
#'   the start of the next, in seconds. \code{NULL} (the default) is half of
#'   \code{window_length}.
#' @param channels Which channels to use: channel names, channel types
#'   (\code{"eeg"}, \code{"eog"}, ..., or \code{"all"}) or row numbers. The
#'   default is \code{"eeg"}.
#' @param exclude \code{"bads"} or channel names to leave out of the channels
#'   chosen. Default: none.
#' @param verbose Logical. If \code{TRUE} (the default), says which channels
#'   were left out.
#'
#' @return An object of class \code{'eeg_stft'}, a list with:
#' \describe{
#'   \item{values}{Complex array, channels x frequencies x time steps, with the
#'     channel names as the first dimnames. For epochs a fourth dimension holds
#'     the epochs, for averaged data the conditions, under their names.}
#'   \item{frequencies}{The frequencies of the second dimension in Hz, from 0
#'     to half the sampling rate.}
#'   \item{times}{The time of each step in seconds: the middle of its window.}
#'   \item{channels}{Channel names.}
#'   \item{channel_types}{Channel types of those channels.}
#'   \item{window_length, step}{The window and the step in seconds.}
#'   \item{window_samples, step_samples}{The same in samples.}
#'   \item{n_times}{The number of samples of the recording, or of one epoch or
#'     average.}
#'   \item{sampling_rate}{Sampling rate in Hz.}
#'   \item{original}{The object the values were made from, all its channels,
#'     unchanged.}
#' }
#'
#' @examples
#' \dontrun{
#'   st <- eeg_stft(eeg, window_length = 1)
#'   dim(st$values)                      # channels x frequencies x time steps
#'
#'   # The size of the first channel at 10 Hz over time
#'   k <- which.min(abs(st$frequencies - 10))
#'   plot(st$times, Mod(st$values[1, k, ]), type = "l")
#'
#'   # A step of a quarter of the window, for all channels
#'   st <- eeg_stft(eeg, window_length = 1, step = 0.25, channels = "all")
#'
#'   # Epochs (the recording needs events): a fourth dimension, one for each
#'   ep <- epoch_eeg(eeg, tmin = -0.5, tmax = 1.5)
#'   st <- eeg_stft(ep, window_length = 0.5)
#'   dim(st$values)
#'
#'   # Averaged data: the fourth dimension holds the conditions
#'   st <- eeg_stft(average_epochs(ep), window_length = 0.5)
#'   dimnames(st$values)[[4]]
#' }
#'
#' @seealso \code{\link{eeg_istft}}, \code{\link{eeg_tfr}},
#'   \code{\link{eeg_fft}}, \code{\link{eeg_psd_welch}}
#' @export
eeg_stft <- function(input_obj,
                     window_length,
                     step     = NULL,
                     channels = "eeg",
                     exclude  = character(0),
                     verbose  = TRUE) {
  # ---- input checks ----
  input_class <- class(input_obj)[1L]
  if (!input_class %in% c("eeg", "eeg_epochs", "eeg_evoked")) {
    stop("eeg_stft() takes a continuous recording (class 'eeg'), epochs ",
         "('eeg_epochs') or averaged data ('eeg_evoked'). Got: '", input_class,
         "'.", call. = FALSE)
  }
  if (input_class == "eeg_epochs" &&
      length(dim(input_obj[["data"]])) != 3L) {
    stop("Epoch data not loaded. Set preload = TRUE in epoch_eeg().",
         call. = FALSE)
  }
  if (input_class == "eeg_evoked") {
    # one matrix for each condition, all of the same size
    shapes <- lapply(input_obj[["evoked"]], dim)
    if (length(shapes) == 0L || is.null(names(shapes)) ||
        length(unique(shapes)) != 1L || length(shapes[[1L]]) != 2L) {
      stop("The averaged data must hold in $evoked a named list with one ",
           "channels x time points matrix for each condition, all of the same ",
           "size, as average_epochs() makes it.", call. = FALSE)
    }
  }
  if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
    stop("verbose must be TRUE or FALSE.", call. = FALSE)
  }
  if (missing(window_length)) {
    stop("window_length is needed: the length of one window in seconds, for ",
         "example window_length = 1.", call. = FALSE)
  }
  sr      <- input_obj[["sampling_rate"]]
  samples <- .stft_samples(window_length, step, sr)

  # ---- the data ----
  obj <- .select_spectrum_channels(input_obj, channels, exclude, "eeg_stft",
                                   verbose)
  n_part <- .stft_count(obj)        # 1, or the epochs, or the conditions
  n_t    <- if (n_part > 0L) ncol(.stft_signal(obj, 1L)) else 0L
  if (n_t == 0L) {
    stop("eeg_stft(): there is nothing to transform, the data holds no ",
         "samples.", call. = FALSE)
  }
  chan_names <- obj[["channels"]]
  spoiled <- logical(length(chan_names))
  for (i in seq_len(n_part)) {
    spoiled <- spoiled | rowSums(!is.finite(.stft_signal(obj, i))) > 0L
  }
  if (any(spoiled)) {
    warning("eeg_stft(): missing or infinite values in ",
            .name_list(chan_names[spoiled]), ". The time steps whose window ",
            "holds such a value have no usable numbers for that channel.",
            call. = FALSE)
  }

  # ---- the transform ----
  if (input_class == "eeg") {
    values <- .stft(obj[["data"]], samples$window, samples$step)
    dimnames(values) <- list(chan_names, NULL, NULL)
  } else {
    # a fourth dimension: the epochs, or the conditions under their names
    values <- array(0i, dim = c(length(chan_names), samples$window / 2 + 1,
                                ceiling(n_t / samples$step), n_part))
    for (i in seq_len(n_part)) {
      values[, , , i] <- .stft(.stft_signal(obj, i), samples$window,
                               samples$step)
    }
    dimnames(values) <- list(chan_names, NULL, NULL, names(obj[["evoked"]]))
  }

  # the middle of each window, on the time axis of the data
  start <- if (length(obj[["times"]]) > 0L) obj[["times"]][1L] else 0
  steps <- seq_len(dim(values)[3L]) - 1
  times <- start + (steps * samples$step + samples$step / 2 - 0.5) / sr

  structure(
    list(values         = values,
         frequencies    = (seq_len(dim(values)[2L]) - 1) * sr / samples$window,
         times          = times,
         channels       = chan_names,
         channel_types  = obj[["channel_types"]],
         window_length  = samples$window / sr,
         step           = samples$step / sr,
         window_samples = samples$window,
         step_samples   = samples$step,
         n_times        = n_t,
         sampling_rate  = sr,
         original       = input_obj),
    class = "eeg_stft"
  )
}


# ----------------------------------------------------------------------------
# The signals an object holds: the recording itself, one epoch after another,
# or the average of one condition after another. .stft_count() says how many,
# .stft_signal() gives the i-th as a channels x samples matrix.
# ----------------------------------------------------------------------------
.stft_count <- function(obj) {
  switch(class(obj)[1L],
         eeg        = 1L,
         eeg_epochs = dim(obj[["data"]])[3L],
         eeg_evoked = length(obj[["evoked"]]))
}

.stft_signal <- function(obj, i) {
  switch(class(obj)[1L],
         eeg        = obj[["data"]],
         eeg_epochs = matrix(obj[["data"]][, , i], nrow = nrow(obj[["data"]])),
         eeg_evoked = obj[["evoked"]][[i]])
}


# ----------------------------------------------------------------------------
# The window and the step in samples, from seconds. The rules are the
# reference's: the window a multiple of 4; the step even, a divider of the
# window and at most half of it (NULL = half). A length that does not fit is an
# error that names the lengths that would.
# ----------------------------------------------------------------------------
.stft_samples <- function(window_length, step, sr) {
  one_length <- function(v) {
    is.numeric(v) && length(v) == 1L && is.finite(v) && v > 0
  }
  if (!one_length(window_length)) {
    stop("window_length must be a single number of seconds above 0.",
         call. = FALSE)
  }
  if (!is.null(step) && !one_length(step)) {
    stop("step must be a single number of seconds above 0, or NULL (half the ",
         "window).", call. = FALSE)
  }
  in_seconds <- function(n) paste0(signif(n / sr, 7), " s")
  # a number of samples within rounding of a whole number is that number
  whole <- function(n) abs(n - round(n)) < 1e-6

  n <- window_length * sr
  if (!whole(n) || round(n) < 4 || round(n) %% 4 != 0) {
    low  <- 4 * floor(n / 4)
    fits <- c(if (low >= 4) low, low + 4)
    stop("window_length = ", window_length, " s is ", signif(n, 7),
         " samples at ", sr, " Hz. The window must be a whole number of ",
         "samples that is a multiple of 4. The nearest that fit: ",
         paste0(in_seconds(fits), " (", fits, " samples)", collapse = " or "),
         ".", call. = FALSE)
  }
  window <- round(n)
  if (is.null(step)) return(list(window = window, step = window / 2))

  m       <- step * sr
  half    <- seq_len(window / 4) * 2          # the even numbers up to half
  allowed <- half[window %% half == 0]
  if (!whole(m) || !(round(m) %in% allowed)) {
    stop("step = ", step, " s is ", signif(m, 7), " samples at ", sr, " Hz. ",
         "With a window of ", window, " samples the step must be one of: ",
         paste(in_seconds(allowed), collapse = ", "), ".", call. = FALSE)
  }
  list(window = window, step = round(m))
}


# ----------------------------------------------------------------------------
# The transform itself. 'x' is channels x samples; 'wsize' and 'hop' are the
# window and the step in samples, already checked. Returns a complex array of
# channels x (wsize / 2 + 1) frequencies x ceiling(samples / hop) time steps.
#
# As in the reference: the window is sin(pi * (n + 0.5) / wsize); (wsize -
# hop) / 2 zeros are put in front of the recording and enough behind it; and at
# every sample the window is divided by the square root of wsize times the sum
# of the squared windows that lie there. So every sample counts exactly once,
# at the two ends too, and the transform can be turned back.
#
#   max_values  about how many Fourier values to hold at once: the time steps
#               are done in blocks, so that a long recording with a short step
#               does not need all its windows in memory together
# ----------------------------------------------------------------------------
.stft <- function(x, wsize, hop, max_values = 4e6) {
  n_ch   <- nrow(x)
  n_t    <- ncol(x)
  n_step <- ceiling(n_t / hop)
  n_f    <- wsize / 2 + 1
  win    <- .stft_window(wsize)
  cover  <- .stft_cover(win, hop, n_step)
  len    <- length(cover)
  norm   <- sqrt(wsize * cover)

  # time down the rows, with the zeros in front and behind
  padded <- matrix(0, len, n_ch)
  padded[(wsize - hop) / 2 + seq_len(n_t), ] <- t(x)

  out       <- array(0i, dim = c(n_ch, n_f, n_step))
  per_block <- max(1, floor(max_values / (wsize * n_ch)))
  blocks    <- split(seq_len(n_step), ceiling(seq_len(n_step) / per_block))
  for (b in blocks) {
    at     <- rep((b - 1) * hop, each = wsize) + seq_len(wsize)
    frames <- padded[at, , drop = FALSE] * (win / norm[at])
    # one column for each time step of each channel
    dim(frames) <- c(wsize, length(b) * n_ch)
    ft <- stats::mvfft(frames)[seq_len(n_f), , drop = FALSE]
    dim(ft) <- c(n_f, length(b), n_ch)
    out[, , b] <- aperm(ft, c(3L, 1L, 2L))
  }
  out
}


# The sine window of 'wsize' samples
.stft_window <- function(wsize) sin((seq_len(wsize) - 0.5) / wsize * pi)


# How much the squared windows add up at each sample, over the whole stretch
# that the 'n_step' windows cover: (n_step - 1) * hop + length(win) samples
.stft_cover <- function(win, hop, n_step) {
  cover <- numeric((n_step - 1) * hop + length(win))
  for (s in seq_len(n_step)) {
    at        <- (s - 1) * hop + seq_along(win)
    cover[at] <- cover[at] + win^2
  }
  cover
}


#' Back From the Short-Time Fourier Transform to the Recording
#'
#' Works the signal out from the values of \code{\link{eeg_stft}} and puts it
#' back into the recording, the epochs or the averaged data they were made from:
#' the channels that were transformed are replaced, everything else is as it
#' was. With values that were not changed you get your data back, to rounding.
#'
#' \strong{What you can change.} Change numbers inside \code{values}, for
#' example set some to zero or scale them. The array must keep its shape and
#' stay complex. For epochs and averaged data it has a fourth dimension, so
#' \code{values[, k, s, ]} is every epoch or condition. At frequency 0 and at
#' half the sampling rate only the real part counts, because the signal is real.
#'
#' \strong{What you get after a change.} A change in one time step reaches only
#' the samples of its window, and overlapping windows blend into each other. The
#' changed values need not be the transform of any signal. The result is then
#' the signal whose own values are closest to them. Setting a frequency to zero
#' is therefore not the same as filtering it out, least of all at the two ends
#' of the recording, where the signal starts and stops abruptly. To filter a
#' whole recording, use \code{\link{eeg_bandpass}} or \code{\link{eeg_notch}}.
#'
#' \strong{Missing values.} A value that is missing or infinite spoils every
#' sample of its window. A channel that had a few missing samples therefore
#' comes back with a longer missing stretch, and the function warns.
#'
#' \strong{Epochs and averaged data.} The baseline of epochs is not corrected
#' again, so a change can move the mean of the baseline window away from zero.
#' The standard errors of averaged data (\code{se}) are left as they were: after
#' a change they still describe the old average.
#'
#' One line is added to \code{preprocessing_history}.
#'
#' @param stft_obj The result of \code{\link{eeg_stft}}.
#' @param verbose Logical. If \code{TRUE} (the default), says how many channels
#'   were rebuilt.
#'
#' @return The object that \code{eeg_stft()} was given (class \code{'eeg'},
#'   \code{'eeg_epochs'} or \code{'eeg_evoked'}), with the data of the
#'   transformed channels worked out from the values.
#'
#' @examples
#' \dontrun{
#'   st <- eeg_stft(eeg, window_length = 1)
#'
#'   # Set 45 to 55 Hz to zero in the time steps from 10 to 12 seconds
#'   # (their windows reach a little beyond)
#'   hz   <- st$frequencies >= 45 & st$frequencies <= 55
#'   when <- st$times >= 10 & st$times <= 12
#'   st$values[, hz, when] <- 0
#'
#'   eeg_new <- eeg_istft(st)
#' }
#'
#' @seealso \code{\link{eeg_stft}}
#' @export
eeg_istft <- function(stft_obj, verbose = TRUE) {
  # ---- input checks ----
  if (!inherits(stft_obj, "eeg_stft")) {
    stop("eeg_istft() takes the result of eeg_stft() (class 'eeg_stft'). ",
         "Got: '", class(stft_obj)[1L], "'.", call. = FALSE)
  }
  if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
    stop("verbose must be TRUE or FALSE.", call. = FALSE)
  }
  original    <- stft_obj[["original"]]
  input_class <- class(original)[1L]
  if (!input_class %in% c("eeg", "eeg_epochs", "eeg_evoked")) {
    stop("eeg_istft(): the data the values were made from is not in ",
         "'stft_obj'. Run eeg_stft() again.", call. = FALSE)
  }
  values     <- stft_obj[["values"]]
  chan_names <- stft_obj[["channels"]]
  n_t        <- stft_obj[["n_times"]]
  wsize      <- stft_obj[["window_samples"]]
  hop        <- stft_obj[["step_samples"]]

  # the rows of the data that the values belong to
  all_names <- original[["channels"]]
  rows      <- match(chan_names, all_names)
  n_part    <- .stft_count(original)
  if (anyNA(rows) || n_part == 0L || ncol(.stft_signal(original, 1L)) != n_t) {
    stop("eeg_istft(): the values do not fit the data in 'stft_obj' (other ",
         "channel names or another length). Run eeg_stft() again.",
         call. = FALSE)
  }

  # epochs and averaged data have a fourth dimension
  shape <- c(length(chan_names), wsize / 2 + 1, ceiling(n_t / hop),
             if (input_class != "eeg") n_part)
  conditions <- names(original[["evoked"]])          # NULL without any
  in_order <- function(k, want) {
    have <- dimnames(values)[[k]]
    is.null(have) || identical(have, want)
  }
  if (!is.complex(values) || length(dim(values)) != length(shape) ||
      any(dim(values) != shape) || !in_order(1L, chan_names) ||
      (input_class == "eeg_evoked" && !in_order(4L, conditions))) {
    fourth <- switch(input_class, eeg_epochs = " x epochs",
                     eeg_evoked = " x conditions", "")
    stop("eeg_istft(): 'values' must still be a complex array of ",
         paste(shape, collapse = " x "), " (channels x frequencies x time ",
         "steps", fourth, "), with the channels",
         if (input_class == "eeg_evoked") " and conditions",
         " in the order eeg_stft() gave them. Change the numbers inside it, ",
         "for example values[, frequencies > 40, ",
         if (input_class != "eeg") ", ", "] <- 0.", call. = FALSE)
  }
  twice <- intersect(chan_names, all_names[duplicated(all_names)])
  if (length(twice) > 0L) {
    stop("eeg_istft(): two channels of the recording are called ",
         .name_list(twice), ". Give every channel its own name ",
         "(rename_channels()) and run eeg_stft() again.", call. = FALSE)
  }

  # ---- back to the signal ----
  # the data is changed in a variable of its own and put back once, so that R
  # does not copy the whole object for every epoch
  data    <- original[["data"]]
  evoked  <- original[["evoked"]]
  spoiled <- logical(length(chan_names))
  for (i in seq_len(n_part)) {
    piece <- if (input_class == "eeg") {
      values
    } else {
      array(values[, , , i], dim = shape[1:3])
    }
    signal  <- .istft(piece, n_t, hop)
    spoiled <- spoiled | rowSums(!is.finite(signal)) > 0L
    if (input_class == "eeg") {
      data[rows, ] <- signal
    } else if (input_class == "eeg_epochs") {
      data[rows, , i] <- signal
    } else {
      evoked[[i]][rows, ] <- signal
    }
  }
  if (any(spoiled)) {
    warning("eeg_istft(): missing or infinite values in ",
            .name_list(chan_names[spoiled]), ". A value that cannot be used ",
            "spoils every sample of its window.", call. = FALSE)
  }

  out <- original
  if (input_class == "eeg_evoked") {
    out[["evoked"]] <- evoked
  } else {
    out[["data"]] <- data
  }
  out$preprocessing_history <- c(out$preprocessing_history, list(paste0(
    "eeg_istft(): rebuilt ", length(rows), " channel(s) from their short-time ",
    "Fourier transform (window ", signif(stft_obj[["window_length"]], 7),
    " s, step ", signif(stft_obj[["step"]], 7), " s).")))

  if (verbose) {
    message("eeg_istft(): ", length(rows), " of ", length(all_names),
            " channels rebuilt from the values; the others are as they were.")
  }
  out
}


# ----------------------------------------------------------------------------
# The way back. 'values' is what .stft() gives (changed or not), 'n_t' the
# number of samples wanted, 'hop' the step in samples. Returns a matrix of
# channels x n_t.
#
# Every time step is turned back into a piece of signal as long as the window,
# multiplied by the window divided by the square root of (the sum of the
# squared windows there, over the window length), and added where it lies. The
# zeros that .stft() put in front and behind are cut off.
# ----------------------------------------------------------------------------
.istft <- function(values, n_t, hop, max_values = 4e6) {
  n_ch   <- dim(values)[1L]
  n_f    <- dim(values)[2L]
  n_step <- dim(values)[3L]
  wsize  <- 2 * (n_f - 1)
  win    <- .stft_window(wsize)
  cover  <- .stft_cover(win, hop, n_step)
  syn    <- sqrt(cover / wsize)

  out       <- matrix(0, length(cover), n_ch)
  mirror    <- rev(seq_len(n_f)[-c(1L, n_f)])   # the frequencies below zero
  per_block <- max(1, floor(max_values / (wsize * n_ch)))
  blocks    <- split(seq_len(n_step), ceiling(seq_len(n_step) / per_block))
  for (b in blocks) {
    half <- aperm(values[, , b, drop = FALSE], c(2L, 3L, 1L))
    dim(half) <- c(n_f, length(b) * n_ch)
    full   <- rbind(half, Conj(half[mirror, , drop = FALSE]))
    frames <- Re(stats::mvfft(full, inverse = TRUE)) / wsize
    dim(frames) <- c(wsize, length(b), n_ch)
    for (j in seq_along(b)) {
      at       <- (b[j] - 1) * hop + seq_len(wsize)
      out[at, ] <- out[at, ] + frames[, j, ] * (win / syn[at])
    }
  }
  t(out[(wsize - hop) / 2 + seq_len(n_t), , drop = FALSE])
}


#' Print Method for eeg_stft Objects
#'
#' @param x An object of class 'eeg_stft'.
#' @param ... Not used.
#'
#' @return Invisibly, \code{x}.
#' @export
print.eeg_stft <- function(x, ...) {
  size <- dim(x[["values"]])
  num  <- function(v) signif(v, 6)

  cat("\n")
  cat(strrep("=", 60), "\n")
  cat("EEG Short-Time Fourier Transform\n")
  cat(strrep("=", 60), "\n\n")

  cat("Channels:          ", size[1L], "\n")
  cat("Frequencies:       ", size[2L],
      paste0("(0 to ", num(max(x[["frequencies"]])), " Hz, every ",
             num(x[["sampling_rate"]] / x[["window_samples"]]), " Hz)"), "\n")
  cat("Time steps:        ", size[3L],
      paste0("(", num(x[["times"]][1L]), " to ", num(x[["times"]][size[3L]]),
             " s, the middle of each window)"), "\n")
  cat("Window:            ", num(x[["window_length"]]), "s",
      paste0("(", x[["window_samples"]], " samples), sine shape"), "\n")
  cat("Step:              ", num(x[["step"]]), "s",
      paste0("(", x[["step_samples"]], " samples)"), "\n")
  cat("Sampling rate:     ", x[["sampling_rate"]], "Hz\n")
  fourth <- ""
  if (length(size) == 4L) {
    if (inherits(x[["original"]], "eeg_evoked")) {
      cat("Conditions:        ", size[4L],
          paste0("(", .name_list(names(x[["original"]][["evoked"]])), ")"), "\n")
      fourth <- " x conditions"
    } else {
      cat("Epochs:            ", size[4L], "\n")
      fourth <- " x epochs"
    }
  }
  cat("Complex array:     ", paste(size, collapse = " x "),
      paste0("(channels x frequencies x time steps", fourth, ")"), "\n")
  cat("The values are not in uV and not power.\n")

  cat("\n")
  cat(strrep("=", 60), "\n\n")
  invisible(x)
}
