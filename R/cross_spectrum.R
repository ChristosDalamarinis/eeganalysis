# ============================================================================
#                       Cross-Spectral Density of Epochs
# ============================================================================
#
# The cross-spectral density (CSD) of epochs says, for every PAIR of channels
# and every frequency, how much the two channels share that rhythm and which of
# them is ahead. It is one complex number for each pair and frequency: the
# size is the shared power, the angle is the lead. Its diagonal (a channel with
# itself) is the ordinary power spectrum. It is one answer for the whole time
# stretch, averaged over all trials, so it does not change over time.
#
# This module has three methods. The Fourier method takes one Hann-windowed
# Fourier transform of each trial. The multitaper method takes several, each
# with another Slepian window (taper), and adds their cross-spectra with
# weights. Both rest on one helper, .xspec_tapered(), that slides any set of
# windows over the trials. The Morlet method slides a wavelet of each wanted
# frequency along the trials and averages the products over time
# (.xspec_morlet()); its frequencies are chosen by the user and need not lie on
# the steps of a Fourier transform. The numbers follow the reference
# implementation exactly, so they can be compared with it to rounding.
#
# What to do with the result is in R/cross_spectrum_tools.R: the mean over
# frequency bands, coherence and phase lag, and a picture of the matrices.
#
# Not to be confused with compute_csd() in R/csd.R: that one is the current
# source density (the surface Laplacian), a different thing with the same
# three letters.
#
# Author: Christos Dalamarinis
# Date: Dec - 2026
# Status: In development
# ============================================================================

#' Cross-Spectral Density of Epochs
#'
#' Computes, for every pair of channels and every frequency, one complex
#' number that tells how much the two channels share that rhythm (its size)
#' and which of them is ahead (its angle). The values on the diagonal, a
#' channel with itself, are the ordinary power spectrum. The result is one
#' answer for the whole time stretch, averaged over all trials. It does not
#' change over time.
#'
#' Do not confuse it with \code{\link{compute_csd}}, which makes the
#' \emph{current} source density (the surface Laplacian) of the voltage.
#'
#' \strong{Which data.} Epochs only (class \code{'eeg_epochs'}). The average
#' over trials is what makes the numbers mean something: the angle between two
#' channels stays the same from trial to trial only if they really work
#' together. Continuous data and averaged data give an error. Cut continuous
#' data into epochs first with \code{\link{epoch_eeg}}.
#'
#' \strong{Method \code{"fourier"}.} In each trial and each channel the mean is
#' removed, the values are multiplied by a Hann window (symmetric, so its first
#' and last values are 0), and a Fourier transform is taken. The cross-spectrum
#' of two channels at one frequency is
#' \code{2 * X_i * Conj(X_j) * (8 / 3) / n_times / sampling_rate}, averaged
#' over the trials. The factor 8/3 gives back the power that the Hann window
#' takes away, and the division by the sampling rate makes the unit
#' power per Hz. The zero frequency is never part of the result.
#'
#' \strong{Method \code{"multitaper"}.} In each trial and each channel the mean
#' is removed. Then not one window but several are used, the Slepian windows
#' (tapers). Each taper gives its own Fourier transform of the trial, and the
#' cross-spectra of the tapers are added with weights. The weight of a taper is
#' its concentration ratio: the share of its energy that stays inside the
#' band (between 0 and 1). The cross-spectrum of two channels at one frequency
#' is \code{2 * sum(r_k * X_ik * Conj(X_jk)) / sum(r_k) / sampling_rate},
#' averaged over the trials, where \code{r_k} is the ratio of taper k and
#' \code{X_ik} is the Fourier value of channel i with taper k. There is no
#' factor 8/3: the squared values of a taper add up to 1 or a little less, so
#' they take no power away the way the Hann window does. The
#' diagonal is the multitaper power spectrum. Every taper looks at the trial in
#' another way, so the average over the tapers is steadier than the value of
#' one window.
#'
#' The width of the band of the tapers is set by \code{bandwidth}, in Hz. What
#' counts is the time-bandwidth product, \code{bandwidth * n_times / (2 *
#' sampling_rate)}. Its default is 4, which is a bandwidth of 8 Hz for a
#' stretch of 1 s. A trial gets twice that number of tapers (8 for the
#' default), and with \code{low_bias = TRUE} the tapers with a ratio of 0.9 or
#' less are left out (usually the last one, so 7). A larger bandwidth gives
#' more tapers and a smoother result, but each frequency then mixes in more of
#' the frequencies around it. The product must be at least 0.5, which is a
#' bandwidth of at least the step between the frequencies.
#'
#' \strong{Method \code{"morlet"}.} The frequencies are not those of a Fourier
#' transform: you choose them with \code{frequencies}. For each one a complex
#' Morlet wavelet is made (the one of \code{\link{eeg_tfr}}, but not shifted to
#' a mean of zero): a wave of that frequency multiplied by a bell curve, so that
#' it fades in and out. It is slid along each channel of a trial, which gives
#' one complex value \code{psi} for every time point. The cross-spectrum of two
#' channels at one frequency is
#' \code{mean(psi_i * Conj(psi_j)) / sampling_rate}, where the mean runs over
#' the time points of the stretch and the result is then averaged over the
#' trials. There is no factor 2 and no window factor: a wavelet is scaled so
#' that its squared values add up to 2, which does the same, so white noise
#' gives the same power as with the other two methods. The mean of a trial is
#' not removed, so a constant offset or a slow drift reaches the result, most
#' strongly near the ends of the trial where the wavelet lies partly over empty
#' space. Correct the baseline of the epochs or high-pass the recording first.
#'
#' How wide a wavelet is, is set by \code{n_cycles}: its bell is
#' \code{n_cycles / (2 * pi * frequency)} seconds wide (one standard deviation)
#' and the wavelet reaches 5 bell widths to each side. More cycles tell
#' neighbouring frequencies apart better and neighbouring moments apart worse.
#' With \code{tmin} or \code{tmax} the wavelets use the data just outside the
#' stretch too, as far as half of the longest wavelet on each side, and only
#' the stretch itself is averaged. The reference implementation finds that
#' length from the wavelet of the lowest frequency, and so does this function.
#' It is the longest one unless \code{n_cycles} grows faster than the
#' frequency. A wavelet that is longer than the data it is slid along is
#' allowed, with a warning: part of it then lies over empty space and the
#' values near the ends are less reliable.
#'
#' \strong{Which frequencies (Fourier and multitaper).} Every step of the
#' Fourier transform between
#' \code{fmin} and \code{fmax}. The step is the sampling rate divided by
#' \code{n_fft}. With the default \code{n_fft} (the number of time points of
#' the stretch) it is 1 divided by the length of the stretch in seconds:
#' 256 time points at 256 Hz (1 s) give frequencies 1 Hz apart, 128 time points
#' at 256 Hz (0.5 s) give frequencies 2 Hz apart. Both \code{tmin} and
#' \code{tmax} belong to the stretch, so a stretch from 0 to 1 s at 256 Hz has
#' 257 time points. A larger \code{n_fft} pads the trials with zeros and
#' makes the steps finer. It adds no information.
#'
#' \strong{Sign of the angle.} The value of the pair (i, j) is the average of
#' \code{X_i * Conj(X_j)}, so its angle is the phase of channel i minus the
#' phase of channel j. A positive angle means that channel i is ahead of
#' channel j at that frequency. The value of (j, i) is its complex conjugate.
#'
#' \strong{Missing values.} A trial with a missing value (\code{NA}) in the
#' stretch that is used is left out of the average, with a warning, for all
#' channels. With the Morlet method the data that the wavelets use around the
#' stretch count too. If no trial is left, the function stops.
#'
#' \strong{Slow drifts.} A slow drift in the data adds power that is not a
#' rhythm. The function warns when the epochs were not baseline corrected and
#' the history of the data shows no high-pass filter of 0.1 Hz or more.
#'
#' \strong{Size.} The result holds channels x channels x frequencies complex
#' numbers of 16 bytes each. 64 channels and 128 frequencies are 8 MB. 256
#' channels and 128 frequencies are 134 MB.
#'
#' @param input_obj Epochs, class \code{'eeg_epochs'}, with the data loaded.
#' @param method \code{"fourier"} (the default, one Hann window),
#'   \code{"multitaper"} (several Slepian windows) or \code{"morlet"} (Morlet
#'   wavelets, at frequencies that you choose).
#' @param fmin,fmax Numeric. The lowest and the highest frequency of the result,
#'   in Hz. Defaults: 0 and \code{Inf} (up to half the sampling rate). The zero
#'   frequency is never part of the result. \code{fmax} must be larger than
#'   \code{fmin}. Not for \code{method = "morlet"}, where the frequencies are
#'   given with \code{frequencies}: giving them there is an error.
#' @param tmin,tmax Numeric or \code{NULL}. The start and the end of the time
#'   stretch to use, in seconds, on the time axis of the epochs. A time point
#'   exactly at \code{tmax} is part of the stretch. \code{NULL} (the default)
#'   uses the whole epoch. A shorter stretch gives frequencies that are further
#'   apart.
#' @param n_fft A whole number or \code{NULL}. The length of the Fourier
#'   transform. The default (\code{NULL}) is the number of time points of the
#'   stretch. It cannot be smaller than that. Not for \code{method =
#'   "morlet"}: giving it there is an error.
#' @param bandwidth Numeric or \code{NULL}. Only for \code{method =
#'   "multitaper"}. The width of the frequency band of the tapers, in Hz. The
#'   default (\code{NULL}) is a time-bandwidth product of 4. It must be at
#'   least the sampling rate divided by the number of time points of the
#'   stretch (a product of 0.5). Giving it with \code{method = "fourier"} or
#'   \code{"morlet"} is an error.
#' @param low_bias Logical. Only for \code{method = "multitaper"}. If
#'   \code{TRUE} (the default), tapers with a concentration ratio of 0.9 or
#'   less are left out. If \code{FALSE}, all tapers are used, each weighted by
#'   its ratio. Giving it with \code{method = "fourier"} or \code{"morlet"} is
#'   an error, even with its default value.
#' @param frequencies Numeric vector or \code{NULL}. Only for \code{method =
#'   "morlet"}, where it is required: the frequencies to compute the
#'   cross-spectral density for, in Hz, each above 0 and at most half the
#'   sampling rate. They can be any numbers, in any order; the result keeps
#'   their order. Giving it with another method is an error.
#' @param n_cycles Numeric. Only for \code{method = "morlet"}. How many cycles
#'   wide each wavelet is, counted in cycles of its own frequency: one number for
#'   all frequencies or one number for each. Default 7. Giving it with another
#'   method is an error, even with its default value.
#' @param channels Which channels to use: channel names, channel types
#'   (\code{"eeg"}, \code{"eog"}, ..., or \code{"all"}) or row numbers. The
#'   default is \code{"eeg"}.
#' @param exclude \code{"bads"} or channel names to leave out of the channels
#'   chosen. Default: none.
#' @param verbose Logical. If \code{TRUE} (the default), says which channels
#'   were left out.
#'
#' @return An object of class \code{'eeg_cross_spectrum'}, a list with:
#' \describe{
#'   \item{csd}{Complex array, channels x channels x frequencies, with the
#'     channel names as the first two dimnames. The matrix of one frequency is
#'     Hermitian: the value of (j, i) is the conjugate of the value of (i, j).
#'     Unit: power per Hz (uV^2/Hz).}
#'   \item{frequencies}{The frequencies of the third dimension, in Hz.}
#'   \item{channels}{Channel names.}
#'   \item{channel_types}{Channel types of those channels.}
#'   \item{method}{\code{"fourier"}, \code{"multitaper"} or \code{"morlet"}.}
#'   \item{n_fft}{The length of the Fourier transform. Not there for the Morlet
#'     method.}
#'   \item{tmin, tmax}{The first and the last time point of the stretch used,
#'     in seconds.}
#'   \item{n_times}{The number of time points of the stretch.}
#'   \item{n_epochs}{The number of trials in the average.}
#'   \item{sampling_rate}{Sampling rate in Hz.}
#'   \item{units}{\code{"uV^2/Hz"}.}
#'   \item{n_tapers, time_bandwidth, bandwidth}{Only for the multitaper method:
#'     the number of tapers used, the time-bandwidth product and the
#'     bandwidth in Hz.}
#'   \item{n_cycles}{Only for the Morlet method: the number of cycles of each
#'     frequency, one number for each, in the order of \code{frequencies}.}
#' }
#'
#' @examples
#' \dontrun{
#'   # Epochs from -0.2 to 1 s, baseline corrected
#'   epochs <- epoch_eeg(eeg, events = 1, tmin = -0.2, tmax = 1)
#'   cs <- eeg_cross_spectrum(epochs)
#'   dim(cs$csd)                       # channels x channels x frequencies
#'   cs$frequencies[1:3]               # sampling rate / number of time points
#'
#'   # How much Cz and Pz share the 10 Hz rhythm (0 to 1), and who is ahead
#'   k  <- which.min(abs(cs$frequencies - 10))        # nearest to 10 Hz
#'   S  <- cs$csd[c("Cz", "Pz"), c("Cz", "Pz"), k]
#'   Mod(S[1, 2]) / sqrt(Re(S[1, 1]) * Re(S[2, 2]))   # coherence
#'   Arg(S[1, 2]) * 180 / pi                         # degrees, > 0: Cz ahead
#'
#'   # The same for every pair and frequency at once, and the mean over a band
#'   coh   <- eeg_coherence(cs)
#'   alpha <- eeg_cross_spectrum_mean(cs, fmin = 8, fmax = 12)
#'   plot(alpha, mode = "coh")
#'
#'   # Only 8 to 12 Hz, from the first half second. n_fft = 1024 pads the
#'   # trials with zeros, so the frequencies are sampling rate / 1024 apart
#'   cs <- eeg_cross_spectrum(epochs, fmin = 8, fmax = 12, tmax = 0.5,
#'                            n_fft = 1024)
#'
#'   # The multitaper method. Its default band is 8 Hz wide for a stretch of
#'   # 1 s; here a narrower band of 4 Hz
#'   cs <- eeg_cross_spectrum(epochs, method = "multitaper", bandwidth = 4)
#'   cs$n_tapers                       # how many tapers were used
#'
#'   # The Morlet method: you choose the frequencies, here 6, 10 and 20 Hz,
#'   # with wavelets of 3 cycles, short enough for epochs of 1.2 s
#'   cs <- eeg_cross_spectrum(epochs, method = "morlet",
#'                            frequencies = c(6, 10, 20), n_cycles = 3)
#'   cs$frequencies
#' }
#'
#' @seealso \code{\link{eeg_cross_spectrum_mean}}, \code{\link{eeg_coherence}},
#'   \code{\link{plot.eeg_cross_spectrum}}, \code{\link{eeg_psd_welch}},
#'   \code{\link{eeg_multitaper}}, \code{\link{eeg_tfr}},
#'   \code{\link{epoch_eeg}}
#' @export
eeg_cross_spectrum <- function(input_obj,
                               method      = c("fourier", "multitaper", "morlet"),
                               fmin        = 0,
                               fmax        = Inf,
                               tmin        = NULL,
                               tmax        = NULL,
                               n_fft       = NULL,
                               bandwidth   = NULL,
                               low_bias    = TRUE,
                               frequencies = NULL,
                               n_cycles    = 7,
                               channels    = "eeg",
                               exclude     = character(0),
                               verbose     = TRUE) {
  # ---- input checks ----
  method      <- match.arg(method)
  input_class <- class(input_obj)[1L]
  if (input_class == "eeg") {
    stop("eeg_cross_spectrum() takes epochs (class 'eeg_epochs'), not ",
         "continuous data: the cross-spectral density is an average over ",
         "trials. Cut the data into epochs first with epoch_eeg().",
         call. = FALSE)
  }
  if (input_class == "eeg_evoked") {
    stop("eeg_cross_spectrum() takes epochs (class 'eeg_epochs'), not ",
         "averaged data: an average no longer holds the single trials.",
         call. = FALSE)
  }
  if (input_class != "eeg_epochs") {
    stop("eeg_cross_spectrum() takes epochs (class 'eeg_epochs'). Got: '",
         input_class, "'.", call. = FALSE)
  }
  if (is.null(input_obj$data) || length(dim(input_obj$data)) != 3L) {
    stop("Epoch data not loaded. Set preload = TRUE in epoch_eeg().",
         call. = FALSE)
  }
  if (!is.numeric(fmin) || length(fmin) != 1L || is.na(fmin) || fmin < 0) {
    stop("fmin must be a single number, 0 or more.", call. = FALSE)
  }
  if (!is.numeric(fmax) || length(fmax) != 1L || is.na(fmax) || fmax <= fmin) {
    stop("fmax must be a single number larger than fmin.", call. = FALSE)
  }
  if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
    stop("verbose must be TRUE or FALSE.", call. = FALSE)
  }
  # the arguments of one method are an error with another, not ignored
  if (method != "multitaper") {
    if (!is.null(bandwidth)) {
      stop("'bandwidth' is only used with method = \"multitaper\".",
           call. = FALSE)
    }
    if (!missing(low_bias)) {
      stop("'low_bias' is only used with method = \"multitaper\".",
           call. = FALSE)
    }
  } else {
    if (!is.logical(low_bias) || length(low_bias) != 1L || is.na(low_bias)) {
      stop("low_bias must be TRUE or FALSE.", call. = FALSE)
    }
    if (!is.null(bandwidth) && (!is.numeric(bandwidth) ||
        length(bandwidth) != 1L || !is.finite(bandwidth))) {
      stop("bandwidth must be a single number (Hz) or NULL.", call. = FALSE)
    }
  }
  if (method == "morlet") {
    # the frequencies come from 'frequencies', not from a Fourier transform
    if (!missing(fmin) || !missing(fmax)) {
      stop("'fmin' and 'fmax' are not used with method = \"morlet\": give the ",
           "frequencies with 'frequencies'.", call. = FALSE)
    }
    if (!is.null(n_fft)) {
      stop("'n_fft' is only used with method = \"fourier\" or ",
           "\"multitaper\".", call. = FALSE)
    }
  } else {
    if (!is.null(frequencies)) {
      stop("'frequencies' is only used with method = \"morlet\".",
           call. = FALSE)
    }
    if (!missing(n_cycles)) {
      stop("'n_cycles' is only used with method = \"morlet\".", call. = FALSE)
    }
  }

  sr    <- input_obj$sampling_rate
  n_tp  <- dim(input_obj$data)[2L]
  times <- input_obj$times
  if (is.null(times)) times <- (seq_len(n_tp) - 1L) / sr
  if (length(times) != n_tp) {
    stop("The epochs have ", length(times), " time points in $times but ",
         n_tp, " in $data.", call. = FALSE)
  }

  # ---- the time stretch ----
  use_t <- .xspec_stretch(times, sr, tmin, tmax)
  n_t   <- length(use_t)
  if (n_t < 2L) {
    stop("The time stretch holds ", n_t, " time point",
         if (n_t != 1L) "s", ". At least 2 are needed.", call. = FALSE)
  }
  # ---- the frequencies, and the tapers or wavelets that go with them ----
  fr <- mt <- ml <- NULL
  if (method == "morlet") {
    ml <- .xspec_morlet_args(frequencies, n_cycles, sr)
  } else {
    if (is.null(n_fft)) n_fft <- n_t
    if (!is.numeric(n_fft) || length(n_fft) != 1L || !is.finite(n_fft) ||
        n_fft != round(n_fft)) {
      stop("n_fft must be a whole number.", call. = FALSE)
    }
    if (n_fft < n_t) {
      stop("n_fft (", n_fft, ") is smaller than the number of time points of ",
           "the stretch (", n_t, "). A shorter transform would cut off the ",
           "end of every trial. Use n_fft = ", n_t, " or more, or a shorter ",
           "stretch with tmin and tmax.", call. = FALSE)
    }
    n_fft <- as.integer(n_fft)
    fr <- .xspec_frequencies(n_fft, sr, fmin, fmax)
    if (method == "multitaper") mt <- .xspec_tapers(n_t, sr, bandwidth, low_bias)
  }

  # ---- the rows of the epochs that are used ----
  # Fourier and multitaper use the stretch. The wavelets of the Morlet method
  # also use the data around it, so that they have signal on both sides.
  rows <- use_t
  if (method == "morlet") {
    wave_length <- length(ml$wavelets[[which.min(ml$frequencies)]]) %/% 2L
    rows        <- .xspec_morlet_rows(times, tmin, tmax, wave_length, use_t)
    longest     <- max(lengths(ml$wavelets))
    if (longest > length(rows)) {
      warning("At least one of the wavelets (", longest, " samples) is longer ",
              "than the data it is slid along (", length(rows), " samples). ",
              "Part of it lies over empty space, so the values near the ends ",
              "are less reliable. Use a longer stretch, higher frequencies or ",
              "fewer cycles.", call. = FALSE)
    }
  }

  # ---- slow drifts (the reference warns the same way) ----
  .xspec_warn_unfiltered(input_obj)

  # ---- which channels ----
  input_obj <- .select_spectrum_channels(input_obj, channels, exclude,
                                         "eeg_cross_spectrum", verbose)
  x <- input_obj$data[, rows, , drop = FALSE]
  storage.mode(x) <- "double"

  # ---- trials with missing values ----
  has_na <- apply(x, 3L, anyNA)
  if (any(has_na)) {
    where <- if (method == "morlet") {
      "the time stretch that is used and the data around it that the wavelets use"
    } else {
      "the time stretch that is used"
    }
    if (all(has_na)) {
      stop("Every trial holds a missing value in ", where, ".", call. = FALSE)
    }
    warning("eeg_cross_spectrum(): ", sum(has_na), " of ", length(has_na),
            " trials hold a missing value in ", where, " and are left out of ",
            "the average.", call. = FALSE)
    x <- x[, , !has_na, drop = FALSE]
  }

  # ---- the cross-spectral density ----
  csd <- if (method == "fourier") {
    .xspec_fourier(x, sr, n_fft, fr$bins)
  } else if (method == "multitaper") {
    .xspec_multitaper(x, sr, n_fft, fr$bins, mt$tapers, mt$weights)
  } else {
    .xspec_morlet(x, use_t - rows[1L] + 1L, sr, ml$wavelets)
  }
  csd <- .xspec_real_diagonal(csd)
  chan_names <- input_obj$channels
  dimnames(csd) <- list(chan_names, chan_names, NULL)

  out <- c(
    list(csd           = csd,
         frequencies   = if (method == "morlet") ml$frequencies else fr$freqs,
         channels      = chan_names,
         channel_types = input_obj$channel_types,
         method        = method),
    if (method != "morlet") list(n_fft = n_fft),    # a wavelet has no transform length
    list(tmin          = times[use_t[1L]],
         tmax          = times[use_t[n_t]],
         n_times       = n_t,
         n_epochs      = dim(x)[3L],
         sampling_rate = sr,
         units         = "uV^2/Hz")
  )
  if (method == "multitaper") {
    out$n_tapers       <- ncol(mt$tapers)
    out$time_bandwidth <- mt$half_nbw
    out$bandwidth      <- mt$bandwidth
  }
  if (method == "morlet") out$n_cycles <- ml$n_cycles
  structure(out, class = "eeg_cross_spectrum")
}


# ----------------------------------------------------------------------------
# The diagonal of the result (a channel with itself) is the power of the
# channel, a real number. The matrix product that makes it gives it an
# imaginary part of exactly 0 on some computers and of about 5e-17 of the power
# on others (those that multiply and add in one step, as the Apple M chips do).
# Here the imaginary part is set to 0, so that the diagonal is real everywhere,
# its angle is 0 and a mean of it stays real. The other pairs are not touched.
# ----------------------------------------------------------------------------
.xspec_real_diagonal <- function(csd) {
  n_ch <- dim(csd)[1L]
  n_f  <- dim(csd)[3L]
  at   <- cbind(rep(seq_len(n_ch), n_f), rep(seq_len(n_ch), n_f),
                rep(seq_len(n_f), each = n_ch))
  csd[at] <- Re(csd[at])
  csd
}


# ----------------------------------------------------------------------------
# The time points between tmin and tmax (both included), as row numbers of
# 'times'. The checks are the reference's: tmax above tmin, and both within one
# time step of the epoch. A rounding margin of 1e-10 s keeps a time point that
# lies exactly on tmin or tmax.
# ----------------------------------------------------------------------------
.xspec_stretch <- function(times, sr, tmin, tmax) {
  for (v in list(tmin, tmax)) {
    if (!is.null(v) && (!is.numeric(v) || length(v) != 1L || !is.finite(v))) {
      stop("tmin and tmax must each be a single number (seconds) or NULL.",
           call. = FALSE)
    }
  }
  step <- 1 / sr
  n    <- length(times)
  lo   <- if (is.null(tmin)) times[1L] else tmin
  hi   <- if (is.null(tmax)) times[n] else tmax
  if (hi <= lo) stop("tmax must be larger than tmin.", call. = FALSE)
  if (lo < times[1L] - step) {
    stop("tmin (", lo, " s) is before the start of the epochs (",
         times[1L], " s).", call. = FALSE)
  }
  if (hi > times[n] + step) {
    stop("tmax (", hi, " s) is after the end of the epochs (", times[n],
         " s).", call. = FALSE)
  }
  which(times >= lo - 1e-10 & times < hi + 1e-10)
}


# ----------------------------------------------------------------------------
# The frequencies of a Fourier transform of length n_fft that lie between fmin
# and fmax, without the zero frequency. 'bins' counts from 0 (the zero
# frequency). The frequencies are made the way the reference makes them
# (step times number), so a frequency that lies on fmin or fmax is on the
# same side of it.
# ----------------------------------------------------------------------------
.xspec_frequencies <- function(n_fft, sr, fmin, fmax) {
  k    <- 0:(n_fft %/% 2L)
  f    <- k * (1 / (n_fft * (1 / sr)))
  keep <- f > 0 & f >= fmin & f <= fmax
  if (!any(keep)) {
    stop("No Fourier frequency lies between fmin and fmax. The frequencies ",
         "are ", signif(sr / n_fft, 4), " Hz apart. Widen the range, use a ",
         "longer time stretch or a larger n_fft.", call. = FALSE)
  }
  list(freqs = f[keep], bins = k[keep])
}


# ----------------------------------------------------------------------------
# A warning when slow drifts can reach the result: the epochs are not baseline
# corrected AND no high-pass of 0.1 Hz or more is recorded in the history. The
# history of the filters holds text such as "Bandpass (1 - 40 Hz)" or
# "Highpass (0.1 Hz)", so the low edge is read from there.
# ----------------------------------------------------------------------------
.xspec_warn_unfiltered <- function(input_obj) {
  # [[ ]] and not $, because $ would take 'baseline_method' for a 'baseline'
  # that is missing
  corrected <- !is.null(input_obj[["baseline"]]) &&
    !identical(input_obj[["baseline_method"]], "none")
  if (corrected) return(invisible())
  entries <- unlist(input_obj[["preprocessing_history"]], use.names = FALSE)
  edges   <- numeric(0)
  if (length(entries) > 0L) {
    hits  <- regmatches(entries,
                        regexec("(Bandpass|Highpass) \\(([0-9.eE+-]+)", entries))
    edges <- suppressWarnings(as.numeric(vapply(
      hits, function(h) if (length(h) == 3L) h[3L] else NA_character_, "")))
  }
  if (any(edges >= 0.1, na.rm = TRUE)) return(invisible())
  warning("The epochs are not baseline corrected and the history of the data ",
          "shows no high-pass filter of 0.1 Hz or more. Slow drifts can make ",
          "the cross-spectral density inaccurate. Correct the baseline in ",
          "epoch_eeg(), or high-pass the recording first with eeg_bandpass().",
          call. = FALSE)
  invisible()
}


# ----------------------------------------------------------------------------
# The sum over trials and tapers of weight_k * X_i * Conj(X_j), the part that
# the two methods share. A "taper" is a window: the Fourier method has one (the
# Hann window), the multitaper method several.
#   x        channels x time points x trials (numbers, no NA)
#   n_fft    length of the Fourier transform (not less than the time points)
#   bins     the bins to keep, counted from 0 (the zero frequency)
#   tapers   time points x number of tapers
#   weights  one number for each taper: what its cross-spectrum is multiplied by
#   max_values  about how many Fourier values to hold at once (see below)
# In each trial and each channel the mean is removed first, then each taper is
# multiplied in, the end is padded with zeros up to n_fft and the transform is
# taken. Returns a complex array channels x channels x length(bins) that is not
# yet scaled (the methods scale it differently).
# The trials are done in blocks, so the Fourier values of all trials never
# have to sit in memory at once: a block holds about 'max_values' of them (16
# bytes each) for one taper, but always at least one trial. The block size does
# not change the result, beyond the order in which the trials are added.
# ----------------------------------------------------------------------------
.xspec_tapered <- function(x, n_fft, bins, tapers, weights, max_values = 4e6) {
  n_ch <- dim(x)[1L]
  n_t  <- dim(x)[2L]
  n_ep <- dim(x)[3L]
  n_f  <- length(bins)

  # An even n_fft has a bin at half the sampling rate. It is the only bin of a
  # one-sided spectrum that has no mirror image, so the reference divides it
  # by sqrt(2) to keep the power right.
  nyq_row <- if (n_fft %% 2L == 0L) which(bins == n_fft %/% 2L) else integer(0)

  out   <- array(0 + 0i, dim = c(n_ch, n_ch, n_f))
  block <- max(1L, floor(max_values / (n_fft * n_ch)))
  for (start in seq(1L, n_ep, by = block)) {
    ep <- start:min(start + block - 1L, n_ep)
    m  <- length(ep)
    # one column for each channel of each trial, time down the rows
    mat <- matrix(aperm(x[, , ep, drop = FALSE], c(2L, 1L, 3L)), nrow = n_t)
    mat <- mat - rep(colMeans(mat), each = n_t)
    for (k in seq_len(ncol(tapers))) {
      tap <- mat * tapers[, k]
      if (n_fft > n_t) tap <- rbind(tap, matrix(0, n_fft - n_t, ncol(tap)))
      ft <- stats::mvfft(tap)[bins + 1L, , drop = FALSE]
      if (length(nyq_row) == 1L) ft[nyq_row, ] <- ft[nyq_row, ] / sqrt(2)
      dim(ft) <- c(n_f, n_ch, m)
      for (f in seq_len(n_f)) {
        xf <- matrix(ft[f, , ], nrow = n_ch, ncol = m)
        out[, , f] <- out[, , f] + weights[k] * (xf %*% Conj(t(xf)))
      }
    }
  }
  out
}


# ----------------------------------------------------------------------------
# The Fourier cross-spectral density: the average over the trials of
# 2 * X_i * Conj(X_j) * (8 / 3) / n_times / sr, with one Hann window (its first
# and last value at 0). The 8/3 gives back the power that the window takes
# away. The arguments are those of .xspec_tapered().
# ----------------------------------------------------------------------------
.xspec_fourier <- function(x, sr, n_fft, bins, max_values = 4e6) {
  n_t <- dim(x)[2L]
  n_ep <- dim(x)[3L]
  win <- 0.5 - 0.5 * cos(2 * pi * (0:(n_t - 1L)) / (n_t - 1L))
  out <- .xspec_tapered(x, n_fft, bins, matrix(win, ncol = 1L), 1, max_values)
  out * (2 * (8 / 3) / n_t / sr / n_ep)
}


# ----------------------------------------------------------------------------
# The multitaper cross-spectral density: the average over the trials of
# 2 * sum(r_k * X_ik * Conj(X_jk)) / sum(r_k) / sr, where r_k is the
# concentration ratio of taper k (its 'weights') and X_ik the Fourier value of
# channel i with taper k. The squared values of a taper add up to 1 or a little
# less (the end point that makes it periodic is dropped), so there is no 8/3.
# 'tapers' (time points x number of tapers) and 'weights' come from
# .xspec_tapers().
# ----------------------------------------------------------------------------
.xspec_multitaper <- function(x, sr, n_fft, bins, tapers, weights,
                              max_values = 4e6) {
  n_ep <- dim(x)[3L]
  out  <- .xspec_tapered(x, n_fft, bins, tapers, weights, max_values)
  out * (2 / sum(weights) / sr / n_ep)
}


# ----------------------------------------------------------------------------
# The Slepian tapers of the multitaper method, for a stretch of n_t time points.
# The time-bandwidth product is bandwidth * n_t / (2 * sr), or 4 when no
# bandwidth is given. A stretch gets floor(2 * product) tapers; with low_bias
# the ones with a ratio of 0.9 or less are left out. Returns the tapers (time
# points x number of tapers), their ratios ('weights'), the product and the
# bandwidth in Hz that goes with it.
# ----------------------------------------------------------------------------
.xspec_tapers <- function(n_t, sr, bandwidth, low_bias) {
  half_nbw <- if (is.null(bandwidth)) 4 else bandwidth * n_t / (2 * sr)
  if (half_nbw < 0.5) {
    stop("A bandwidth of ", bandwidth, " Hz gives a time-bandwidth product of ",
         signif(half_nbw, 4), ", below 0.5. Use a bandwidth of at least ",
         signif(sr / n_t, 4), " Hz (the sampling rate divided by the number ",
         "of time points).", call. = FALSE)
  }
  if (n_t < 4L || half_nbw >= (n_t + 1) / 2) {
    stop("A stretch of ", n_t, " time points is too short for ",
         if (is.null(bandwidth)) "the default" else "this", " bandwidth (a ",
         "time-bandwidth product of ", signif(half_nbw, 4), "): it needs at ",
         "least 4 time points and more than 2 * product - 1. Use a longer ",
         "stretch or a smaller bandwidth.", call. = FALSE)
  }
  mt <- .mtaper_windows(n_t, half_nbw, as.integer(2 * half_nbw), low_bias)
  list(tapers    = mt$tapers,
       weights   = mt$weights,
       half_nbw  = half_nbw,
       bandwidth = 2 * half_nbw * sr / n_t)
}


# ----------------------------------------------------------------------------
# The checks on 'frequencies' and 'n_cycles' of the Morlet method, and the
# wavelets that go with them. A frequency above half the sampling rate is an
# error (the reference accepts it, but a wave of that frequency cannot be told
# from a slower one), like in eeg_tfr(). The wavelets are not shifted to a mean
# of zero, as in the reference. Returns the frequencies, one number of cycles
# for each of them, and the wavelets.
# ----------------------------------------------------------------------------
.xspec_morlet_args <- function(frequencies, n_cycles, sr) {
  if (is.null(frequencies)) {
    stop("method = \"morlet\" needs 'frequencies': the frequencies to compute ",
         "the cross-spectral density for, in Hz.", call. = FALSE)
  }
  if (!is.numeric(frequencies) || length(frequencies) == 0L ||
      !all(is.finite(frequencies)) || any(frequencies <= 0)) {
    stop("frequencies must be numbers above 0 (Hz).", call. = FALSE)
  }
  if (any(frequencies > sr / 2)) {
    stop("frequencies must not go above half the sampling rate (", sr / 2,
         " Hz). Got ", max(frequencies), " Hz.", call. = FALSE)
  }
  if (!is.numeric(n_cycles) || !all(is.finite(n_cycles)) ||
      any(n_cycles <= 0) || !(length(n_cycles) %in% c(1L, length(frequencies)))) {
    stop("n_cycles must be one number above 0, or one number for each ",
         "frequency.", call. = FALSE)
  }
  n_cycles <- rep_len(n_cycles, length(frequencies))
  list(frequencies = frequencies,
       n_cycles    = n_cycles,
       wavelets    = .morlet_wavelets(sr, frequencies, n_cycles,
                                      zero_mean = FALSE))
}


# ----------------------------------------------------------------------------
# The rows of the epochs that the Morlet method slides its wavelets along: the
# stretch and 'wave_length' (half the length of the wavelet of the lowest
# frequency) more on each side, cut off at the ends of the epoch. They are found
# exactly as the reference finds them, with two consequences:
#   - the margin on the right is wave_length rows counted from the first time
#     point that is not before tmax (no rounding margin of 1e-10 s here). When
#     tmax lies exactly on a time point, that is one row less than the wavelet
#     needs, so the last value of the stretch is made without the last sample of
#     its wavelet (a difference of about 1e-7 of the result);
#   - the wavelet of the lowest frequency is the longest one only if 'n_cycles'
#     does not grow faster than the frequency. If it does, the margin is shorter
#     than the longest wavelet needs (1 percent of the result in the setup of
#     the tests, 10 and 40 Hz with 2 and 30 cycles).
# 'use_t' (the rows of the stretch) are always inside the result.
# ----------------------------------------------------------------------------
.xspec_morlet_rows <- function(times, tmin, tmax, wave_length, use_t) {
  n     <- length(times)
  first <- if (is.null(tmin)) 1L else max(0L, sum(times < tmin) - wave_length) + 1L
  last  <- if (is.null(tmax)) n else min(n, sum(times < tmax) + wave_length)
  min(first, use_t[1L]):max(last, use_t[length(use_t)])
}


# ----------------------------------------------------------------------------
# The Morlet cross-spectral density: for each wavelet the average over trials
# and over the time points of the stretch of psi_i * Conj(psi_j) / sr, where
# psi are the values of the wavelet slid along the data.
#   x         channels x rows x trials (numbers, no NA): the stretch and the
#             data around it (see .xspec_morlet_rows())
#   rel       which of those rows make up the stretch
#   wavelets  a list of complex wavelets, one for each frequency
# Each wavelet is slid along every channel with the Fourier transform. The
# transform is as long as the rows plus half the longest wavelet (and at least
# as long as the wavelet): the end of the full convolution then wraps round only
# onto values that are not kept, so the kept values are those of a full
# convolution, to rounding (see .conv_size()). A wavelet may be longer than the
# rows; the part that lies outside counts as zeros, as in the reference.
# The sum over time and trials of psi_i * Conj(psi_j) is one product of a
# (time points x trials) by channels matrix with its own conjugate.
# The trials are done in blocks of about 'max_values' Fourier values, so that
# the values of all trials never sit in memory at once. Returns a complex array
# channels x channels x wavelets.
# ----------------------------------------------------------------------------
.xspec_morlet <- function(x, rel, sr, wavelets, max_values = 2e6) {
  n_ch <- dim(x)[1L]
  n_s  <- dim(x)[2L]
  n_ep <- dim(x)[3L]
  n_f  <- length(wavelets)

  lens    <- lengths(wavelets)
  # the part of a full convolution that lines up with the signal starts here
  offsets <- (lens - 1L) %/% 2L
  n_fft   <- stats::nextn(max(n_s + max(lens) %/% 2L, max(lens)))
  # transform of each wavelet, already divided by n_fft (the inverse transform
  # of R leaves that division to the user)
  W <- vapply(wavelets, function(w) {
    stats::fft(c(w, numeric(n_fft - length(w)))) / n_fft
  }, complex(n_fft))

  out   <- array(0 + 0i, dim = c(n_ch, n_ch, n_f))
  block <- max(1L, floor(max_values / (n_fft * n_ch)))
  for (start in seq(1L, n_ep, by = block)) {
    ep <- start:min(start + block - 1L, n_ep)
    # one column for each channel and trial, time down the rows; the trials of
    # a channel sit side by side
    mat <- matrix(aperm(x[, , ep, drop = FALSE], c(2L, 3L, 1L)), nrow = n_s)
    ft  <- stats::mvfft(rbind(mat, matrix(0, n_fft - n_s, ncol(mat))))
    for (k in seq_len(n_f)) {
      vals <- stats::mvfft(ft * W[, k], inverse = TRUE)[offsets[k] + rel, ,
                                                         drop = FALSE]
      # (time points x trials) by channels
      dim(vals) <- c(length(rel) * length(ep), n_ch)
      out[, , k] <- out[, , k] + crossprod(vals, Conj(vals))
    }
  }
  out / (length(rel) * n_ep * sr)
}


# ----------------------------------------------------------------------------
# Small helpers for the printed text (plain comments, no help page). They work
# on a result of eeg_cross_spectrum() and on a mean over bands of it
# (eeg_cross_spectrum_mean()), which has a matrix 'bands' of the lowest and the
# highest frequency of each band.
#   .xspec_from_to(v)         "3" for one value, "1 to 32" for a range
#   .xspec_band_labels(x)     one label for each band: "8-12", or "10" for a
#                             band of one frequency
#   .xspec_frequency_text(x)  what follows "Frequencies:" in the printed text
# ----------------------------------------------------------------------------
.xspec_from_to <- function(v) {
  v <- round(v, 3)
  if (min(v) == max(v)) paste(v[1L]) else paste(min(v), "to", max(v))
}

.xspec_band_labels <- function(x) {
  low  <- round(x[["bands"]][, 1L], 3)
  high <- round(x[["bands"]][, 2L], 3)
  ifelse(low == high, as.character(low), paste0(low, "-", high))
}

.xspec_frequency_text <- function(x) {
  if (!is.null(x[["bands"]])) {
    labels <- .xspec_band_labels(x)
    shown  <- if (length(labels) > 5L) c(labels[1:5], "...") else labels
    return(paste0(length(labels), if (length(labels) == 1L) " band" else " bands",
                  ", the mean over ", paste(shown, collapse = ", "), " Hz"))
  }
  steps <- unique(round(diff(x[["frequencies"]]), 6))
  paste0(length(x[["frequencies"]]), " (", .xspec_from_to(x[["frequencies"]]),
         " Hz", if (length(steps) == 1L) paste0(", every ", steps, " Hz"), ")")
}


#' Print Method for eeg_cross_spectrum Objects
#'
#' Prints a short summary of a cross-spectral density, as made by
#' \code{\link{eeg_cross_spectrum}}, instead of all its numbers.
#'
#' @param x   An object of class 'eeg_cross_spectrum'.
#' @param ... Additional arguments (unused).
#' @return Invisibly returns x.
#' @export
print.eeg_cross_spectrum <- function(x, ...) {
  from_to <- .xspec_from_to

  cat("\n")
  cat(strrep("=", 60), "\n")
  cat("EEG Cross-Spectral Density Object\n")
  cat(strrep("=", 60), "\n\n")

  cat("Method:            ", toupper(x$method), "\n")
  cat("Channels:          ", length(x$channels), "\n")
  cat("Frequencies:       ", .xspec_frequency_text(x), "\n")
  cat("Time stretch:      ", x$n_times, "time points",
      paste0("(", from_to(c(x$tmin, x$tmax)), " s)"), "\n")
  if (!is.null(x$n_fft)) {                          # not for Morlet
    cat("Fourier length:    ", x$n_fft, "\n")
  }
  if (!is.null(x$n_cycles)) {                       # Morlet only
    cat("Wavelet cycles:    ", from_to(x$n_cycles), "\n")
  }
  if (!is.null(x$n_tapers)) {                       # multitaper only
    cat("Tapers:            ", x$n_tapers,
        paste0("(time-bandwidth ", signif(x$time_bandwidth, 4),
               ", bandwidth ", signif(x$bandwidth, 4), " Hz)"), "\n")
  }
  cat("Trials:            ", x$n_epochs, "\n")
  cat("Sampling rate:     ", x$sampling_rate, "Hz\n")
  cat("Unit:              ", x$units, "\n")
  cat("Complex array:     ", paste(dim(x$csd), collapse = " x "),
      "(channels x channels x frequencies)\n")

  cat("\n")
  cat(strrep("=", 60), "\n\n")
  invisible(x)
}
