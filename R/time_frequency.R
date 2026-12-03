# ============================================================================
#                          Time-Frequency Analysis
# ============================================================================
#
# A spectrum says which frequencies are in a signal. A time-frequency analysis
# also says WHEN: one number for every frequency at every moment.
#
# The method built here is the Morlet wavelet method. A wavelet is a short piece
# of a wave of one frequency that fades in and out. It is slid along the signal,
# and where the signal matches it the result is large.
#
# So far this file holds two internal helpers: .morlet_wavelets(), which makes
# the wavelets, and .convolve_wavelets(), which slides them along the signal.
# The function that a user calls is not built yet.
#
# Author: Christos Dalamarinis
# Date: Dec - 2026
# Status: In development
# ============================================================================

#' Make Morlet Wavelets
#'
#' Builds one complex Morlet wavelet for each frequency: a wave of that
#' frequency multiplied by a bell curve (a Gaussian), so that it fades in and
#' out.
#'
#' @param sfreq Numeric. The sampling rate of the signal, in Hz.
#' @param freqs Numeric vector. The frequencies to make a wavelet for, in Hz,
#'   all greater than 0.
#' @param n_cycles Numeric. How wide the wavelet is, counted in cycles of its
#'   own frequency: one number for all frequencies, or one number for each.
#'   Default 7. More cycles tell neighbouring frequencies apart better and tell
#'   neighbouring moments apart worse.
#' @param zero_mean Logical. If \code{TRUE} (default) the wave is shifted so
#'   that the finished wavelet has a mean of zero. The shift is far too small to
#'   see at 7 cycles and clear below about 3 cycles.
#'
#' @return A list with one complex vector for each frequency, in the order of
#'   \code{freqs}. Each vector has an odd number of samples, with time 0 in the
#'   middle.
#'
#' @details
#' For a frequency \eqn{f} the width of the bell is
#' \eqn{\sigma_t = n / (2 \pi f)} seconds, where \eqn{n} is the number of
#' cycles. The wavelet reaches up to \eqn{5 \sigma_t} on each side of time 0,
#' where the bell has practically died away. It is scaled so that the squared
#' sizes of its samples add up to 2.
#'
#' @keywords internal
.morlet_wavelets <- function(sfreq, freqs, n_cycles = 7, zero_mean = TRUE) {
  # ---- input checks ----
  if (!is.numeric(sfreq) || length(sfreq) != 1L || !is.finite(sfreq) ||
      sfreq <= 0) {
    stop("'sfreq' must be one number greater than 0.", call. = FALSE)
  }
  if (!is.numeric(freqs) || length(freqs) == 0L || !all(is.finite(freqs)) ||
      any(freqs <= 0)) {
    stop("All frequencies in 'freqs' must be numbers greater than 0.",
         call. = FALSE)
  }
  if (!is.numeric(n_cycles) || length(n_cycles) == 0L ||
      !all(is.finite(n_cycles)) || any(n_cycles <= 0)) {
    stop("'n_cycles' must be greater than 0.", call. = FALSE)
  }
  if (length(n_cycles) != 1L && length(n_cycles) != length(freqs)) {
    stop("'n_cycles' must be one number, or one number for each frequency.",
         call. = FALSE)
  }
  if (!is.logical(zero_mean) || length(zero_mean) != 1L || is.na(zero_mean)) {
    stop("'zero_mean' must be TRUE or FALSE.", call. = FALSE)
  }
  n_cycles <- rep_len(n_cycles, length(freqs))

  lapply(seq_along(freqs), function(k) {
    f       <- freqs[k]
    sigma_t <- n_cycles[k] / (2 * pi * f)       # width of the bell, in seconds

    # Time points in seconds: from 0 up to (not including) 5 * sigma_t, then
    # mirrored to the negative side, so that one sample sits exactly at t = 0.
    step <- 1 / sfreq
    n    <- ceiling((5 * sigma_t) / step)
    half <- (seq_len(n) - 1) * step
    t    <- c(-rev(half), half[-1])

    # The two ingredients of a wavelet:
    #   oscillation: a wave of f cycles per second, as complex numbers (the
    #                real part is a cosine, the imaginary part a sine)
    #   envelope:    a bell curve, exactly 1 at t = 0, whose standard deviation
    #                is sigma_t seconds
    oscillation <- exp(2i * pi * f * t)
    envelope    <- exp(-t^2 / (2 * sigma_t^2))

    # Shift the wave so that the finished wavelet has a mean of zero.
    if (zero_mean) oscillation <- oscillation - exp(-2 * (pi * f * sigma_t)^2)

    w <- oscillation * envelope
    # Scale: the squared sizes of the samples add up to 2.
    w / (sqrt(0.5) * sqrt(sum(Mod(w)^2)))
  })
}

#' Slide Wavelets Along a Signal
#'
#' Convolves every channel of \code{data} with every wavelet and keeps the part
#' of the result that lines up with the signal, so that value number \code{i}
#' belongs to time point number \code{i}.
#'
#' @param data Numeric matrix, channels x time points. A numeric vector is taken
#'   as one channel.
#' @param wavelets List of wavelets, as made by \code{\link{.morlet_wavelets}}.
#' @param decim Whole number. Keep only every \code{decim}-th time point of the
#'   result: points 1, 1 + \code{decim}, 1 + 2 * \code{decim}, and so on.
#'   Default 1 keeps them all.
#'
#' @return A complex array, channels x wavelets x kept time points. The row
#'   names of \code{data} are kept. For each value, \code{Mod(value)^2} is the
#'   power and \code{Arg(value)} the phase.
#'
#' @details
#' The convolution is done through the fast Fourier transform: the signal and
#' the wavelet are padded with zeros, their transforms multiplied, and the
#' product transformed back. The result of a full convolution is longer than the
#' signal by the length of the wavelet minus 1, and its middle part is kept.
#'
#' Near the two ends of the signal a part of the wavelet has no signal under it,
#' so the values within half a wavelet of an end are less reliable than the
#' others.
#'
#' No wavelet may be longer than the signal. \code{data} must not contain
#' \code{NA}, \code{NaN} or \code{Inf}, because one such value would spread to
#' every result of its channel.
#'
#' \code{decim} only drops results after they are computed. It does not filter,
#' so it saves memory but not time, and a large value can miss fast changes.
#'
#' @keywords internal
.convolve_wavelets <- function(data, wavelets, decim = 1) {
  # ---- input checks ----
  if (is.null(dim(data))) data <- matrix(data, nrow = 1L)
  if (!is.numeric(data) || length(dim(data)) != 2L || length(data) == 0L) {
    stop("'data' must be a numeric matrix, channels x time points.",
         call. = FALSE)
  }
  if (!all(is.finite(data))) {
    stop("'data' must not contain NA, NaN or Inf.", call. = FALSE)
  }
  if (!is.list(wavelets) || length(wavelets) == 0L ||
      !all(vapply(wavelets, function(w) {
        (is.complex(w) || is.numeric(w)) && length(w) > 0L
      }, logical(1)))) {
    stop("'wavelets' must be a list of wavelets.", call. = FALSE)
  }
  if (!is.numeric(decim) || length(decim) != 1L || !is.finite(decim) ||
      decim < 1 || decim != round(decim)) {
    stop("'decim' must be a whole number, 1 or more.", call. = FALSE)
  }

  n_times <- ncol(data)
  longest <- max(lengths(wavelets))          # every wavelet is looked at
  if (longest > n_times) {
    stop("A wavelet of ", longest, " samples is longer than the signal of ",
         n_times, " samples. Use a longer signal, higher frequencies or ",
         "fewer cycles.", call. = FALSE)
  }

  # ---- Fourier transform of the signals ----
  # Long enough that the end of the convolution does not wrap round to its start.
  n_fft  <- stats::nextn(n_times + longest - 1L)
  padded <- matrix(0, n_fft, nrow(data))     # time points x channels
  padded[seq_len(n_times), ] <- t(data)
  X <- stats::mvfft(padded)

  keep <- seq(1L, n_times, by = decim)       # the time points that are wanted
  out  <- array(0i, dim = c(nrow(data), length(wavelets), length(keep)),
                dimnames = list(rownames(data), NULL, NULL))

  # ---- one wavelet at a time ----
  for (k in seq_along(wavelets)) {
    w <- wavelets[[k]]
    W <- stats::fft(c(w, numeric(n_fft - length(w))))
    # multiply the transforms (every channel by the same wavelet), then go back
    full <- stats::mvfft(X * W, inverse = TRUE) / n_fft
    # The middle part of the full result lines up with the signal.
    start      <- (length(w) - 1L) %/% 2L
    out[, k, ] <- t(full[start + keep, , drop = FALSE])
  }

  out
}
