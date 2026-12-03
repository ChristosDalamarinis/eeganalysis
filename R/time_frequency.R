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
# So far this file holds only the first step: .morlet_wavelets(), which makes
# the wavelets.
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
