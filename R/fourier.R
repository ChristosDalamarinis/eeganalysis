#' ============================================================================
#'                    Fourier / Spectral Analysis Functions
#' ============================================================================
#'
#' This module provides functions for frequency-domain analysis of EEG data,
#' implementing four complementary spectral estimation approaches:
#'
#'   eeg_fft()        - Raw FFT: amplitude, power, and phase spectra using the
#'                      Fast Fourier Transform with optional windowing.
#'                      Supports fmin/fmax trimming and DC removal.
#'                      Best for short, stationary segments or ERPs.
#'
#'   eeg_psd_welch()  - Welch averaged periodogram (PSD in uV^2/Hz). Reduces
#'                      spectral variance by averaging overlapping windowed
#'                      segments. Supports mean or median averaging; median
#'                      averaging applies automatic bias correction for
#'                      robustness against artefact-contaminated segments.
#'                      Supports fmin/fmax trimming and DC removal.
#'                      The standard method for resting-state EEG.
#'
#'   eeg_multitaper() - Multitaper spectral estimation using Discrete Prolate
#'                      Spheroidal Sequences (DPSS / Slepian tapers). Provides
#'                      an optimal bias-variance trade-off via multiple
#'                      orthogonal tapers. Low-bias mode (default) retains only
#'                      tapers with a spectral concentration ratio above 0.9.
#'                      Supports fmin/fmax trimming and DC removal.
#'                      Output in uV^2/Hz.
#'
#'   eeg_band_power() - Gives, per channel, the total power (uV^2), the average
#'                      PSD height (uV^2/Hz) or the relative power in the
#'                      canonical EEG frequency bands (delta, theta, alpha,
#'                      beta, gamma).
#'                      Accepts raw EEG objects or a pre-computed eeg_spectrum.
#'
#' All four functions accept objects of class 'eeg', 'eeg_epochs', and
#' 'eeg_evoked', enabling seamless integration with the eeganalysis pipeline.
#' All return objects of class 'eeg_spectrum' (except eeg_band_power which
#' returns a data frame or list of data frames for multi-condition evoked data).
#'
#' Return object structure (eeg_spectrum):
#'
#'   Core fields (all methods):
#'   $power         - matrix \[channels x frequencies] or named list for evoked
#'   $amplitude     - sqrt(power) for Welch and multitaper; for eeg_fft the
#'                    height of each wave in uV (power = amplitude^2 / 2)
#'   $phase         - phase angles in radians (eeg_fft only; NULL otherwise)
#'   $frequencies   - numeric vector of frequencies in Hz (trimmed to fmin/fmax)
#'   $channels      - character vector of channel names
#'   $sampling_rate - recording sampling rate in Hz
#'   $method        - "fft" | "welch" | "multitaper"
#'   $input_class   - "eeg" | "eeg_epochs" | "eeg_evoked"
#'   $n_fft         - FFT length used
#'   $window_type   - window function applied ("hann", "hamming", "dpss", etc.)
#'   $per_epoch     - logical; TRUE if per-epoch spectra were computed
#'   $epoch_power   - 3D array \[channels x freqs x epochs] (per_epoch = TRUE)
#'   $n_epochs      - number of epochs (eeg_epochs input only)
#'   $conditions    - condition names (eeg_evoked input only)
#'
#'   Welch-specific fields:
#'   $window_length - segment length in seconds
#'   $overlap       - fractional overlap between segments (0 to <1)
#'   $n_segments    - number of segments used
#'   $average       - aggregation method used: "mean" or "median"
#'
#'   Multitaper-specific fields:
#'   $time_bandwidth - time-bandwidth product NW
#'   $n_tapers       - number of tapers actually used (after low_bias filtering)
#'   $segment_length - segment length in seconds actually used (eeg input only)
#'   $overlap        - fractional overlap between segments (eeg input only)
#'   $n_segments     - number of segments used (eeg input only)
#'
#  Author: Christos Dalamarinis
#  Date: March 2026
#  Status: Tested
#' ============================================================================
#'
#'
#' ============================================================================
#'                          INTERNAL HELPER FUNCTIONS
#' ============================================================================
#'
#' Generate a spectral window vector
#'
#' @param n       Integer. Window length in samples.
#' @param type    Character. One of "hann", "hamming", "blackman", "none".
#' @return Numeric vector of length n.
#' @keywords internal
.make_window <- function(n, type = c("hann", "hamming", "blackman", "none")) {
  type <- match.arg(type)
  # A one-sample window is just 1 (the cosine formulas would give 0, or 0 / 0
  # for hann). Welch meets this on a clean stretch of a single sample.
  if (n == 1L) return(1.0)
  idx  <- 0:(n - 1)
  # Periodic windows: divide by n, not n - 1. The FFT treats each piece as if
  # it repeats forever, so the window must be exactly one cosine cycle over
  # the n samples; two copies side by side then join into one smooth wave.
  # This is the symmetric window of n + 1 samples with its last zero dropped.
  # (Dividing by n - 1 gives the symmetric window used for filter design.)
  switch(type,
         hann     = {
           w <- 0.5 * (1 - cos(2 * pi * idx / n))
           w / max(w)                          # normalise to unit peak
         },
         hamming  = 0.54 - 0.46 * cos(2 * pi * idx / n),
         blackman = {
           w <- 0.42 - 0.50 * cos(2 * pi * idx / n) +
             0.08 * cos(4 * pi * idx / n)
           pmax(w, 0)
         },
         none     = rep(1.0, n)
  )
}


#' Identify channels containing NaN or Inf values
#'
#' Scans a data matrix \[channels x samples] or 3-D array
#' \[channels x samples x epochs] for non-finite values. Issues a warning
#' listing the affected channel names, then returns their indices so the
#' caller can zero them out before computation and restore NaN afterwards.
#'
#' @param data       Numeric matrix or array. First dimension must be channels.
#' @param chan_names Character vector of channel names (length = dim(data)\[1\]).
#' @return Integer vector of bad channel indices (length 0 if none found).
#' @keywords internal
.find_bad_channels <- function(data, chan_names) {
  bad <- which(apply(!is.finite(data), 1L, any))
  if (length(bad) > 0L) {
    warning(length(bad), " channel(s) contain NaN/Inf values and will be ",
            "set to NaN in the output: ",
            paste(chan_names[bad], collapse = ", "), call. = FALSE)
  }
  bad
}


# Which rows get a spectrum (plain comments, no help page).
#
# eeg_fft(), eeg_psd_welch(), eeg_multitaper() and eeg_band_power() take two
# settings that say which channels get a spectrum:
#
#   channels  Which rows to use. The default "eeg" keeps the rows of type
#             "eeg" (input_obj$channel_types), so the eye, heart, muscle, misc
#             and status rows are left out. "all" keeps every row. A character
#             vector can also hold channel names ("Cz") or other types
#             ("eog"), and a numeric vector row numbers: the same rules as the
#             'channels' of eeg_bandpass() (names and types are not mixed in
#             one call). Names and row numbers come out in the order they
#             are written; types and "all" come out in the order of the
#             data table.
#   exclude   Channels to leave out although 'channels' picked them: channel
#             names, and "bads" for the ones in input_obj$bads. The default
#             leaves nothing out, so a channel marked bad still gets a spectrum.
#
# An object with no channel_types (one built by hand) counts every channel as
# "eeg" except one named "Status" (.types_of()), so nothing changes for it.
#
# The function cuts the input object down to the rows that are used, so the
# code of each branch below works on those rows only (a NaN in a channel that
# is left out gives no warning, and costs no time). eeg_band_power() given an
# eeg_spectrum cuts nothing: the channels were chosen when that spectrum was
# made.
#
# Returns the (cut) input object. With verbose = TRUE, a message names the
# channels that were left out.
.select_spectrum_channels <- function(input_obj, channels, exclude, fn_name,
                                      verbose) {
  chan_names <- input_obj$channels
  n_ch       <- length(chan_names)
  if (n_ch == 0L) return(input_obj)    # no names to choose from

  if (!(is.character(channels) || is.numeric(channels)) ||
      length(channels) == 0L || anyNA(channels)) {
    stop("channels must be channel names, channel types (\"eeg\", \"eog\", ",
         "..., or \"all\") or row numbers. The default is \"eeg\"; use ",
         "\"all\" for every row.", call. = FALSE)
  }
  if (!is.null(exclude) && (!is.character(exclude) || anyNA(exclude))) {
    stop("exclude must be NULL, character(0), \"bads\" or a character ",
         "vector of channel names.", call. = FALSE)
  }

  # The rows asked for. .resolve_filter_channels() only reads the number of
  # rows, the names and the types, so a stand-in object is enough (an epochs
  # or evoked object has no 2-D $data).
  stand_in <- list(data          = matrix(0, nrow = n_ch, ncol = 1L),
                   channels      = chan_names,
                   channel_types = input_obj$channel_types)
  # The rows keep the order that .resolve_filter_channels() gives them:
  # names and row numbers in the order they were written, types and "all"
  # in the order of the data. The cut below keeps that order too. (Sorting
  # the rows here would put them back in the order of the data and lose the
  # order that was asked for.)
  keep <- unique(.resolve_filter_channels(stand_in, channels))

  # The rows left out although they were asked for
  if (length(exclude) > 0L) {
    unknown <- setdiff(exclude, c("bads", chan_names))
    if (length(unknown) > 0L) {
      stop("exclude: channel(s) not found: ", paste(unknown, collapse = ", "),
           ". exclude takes \"bads\" or channel names.", call. = FALSE)
    }
    out_names <- c(setdiff(exclude, "bads"),
                   if ("bads" %in% exclude) as.character(input_obj$bads))
    keep <- keep[!(chan_names[keep] %in% out_names)]
  }
  if (length(keep) == 0L) {
    stop("No channel is left to analyse after 'channels' and 'exclude'. ",
         "Choose other channels, or use channels = \"all\".", call. = FALSE)
  }

  left_out <- setdiff(seq_len(n_ch), keep)
  # Stop here only when there is nothing to do: every row is used AND in the
  # order of the data. Naming every row in another order leaves no row out,
  # but the rows still have to be put in that order below.
  if (length(left_out) == 0L && !is.unsorted(keep)) return(input_obj)

  if (verbose && length(left_out) > 0L) {
    message(fn_name, "(): ", length(keep), " of ", n_ch, " channels used. ",
            "Left out: ", .name_list(chan_names[left_out]), ".",
            if (identical(channels, "eeg") && length(exclude) == 0L)
              " (channels = \"all\" keeps every row.)" else "")
  }

  # Cut the data down to the rows that are used
  input_class <- class(input_obj)[1L]
  if (input_class == "eeg") {
    input_obj$data <- input_obj$data[keep, , drop = FALSE]
  } else if (input_class == "eeg_epochs") {
    if (!is.null(input_obj$data)) {
      input_obj$data <- input_obj$data[keep, , , drop = FALSE]
    }
  } else if (input_class == "eeg_evoked") {
    input_obj$evoked <- lapply(input_obj$evoked,
                               function(m) m[keep, , drop = FALSE])
  }
  input_obj$channels <- chan_names[keep]
  if (length(input_obj$channel_types) == n_ch) {
    input_obj$channel_types <- input_obj$channel_types[keep]
  }
  input_obj
}


#' Validate and resolve fmin / fmax against the Nyquist frequency
#'
#' @param fmin Numeric. Lower frequency bound in Hz (>= 0).
#' @param fmax Numeric or NULL. Upper frequency bound. NULL defaults to Nyquist.
#' @param sr   Numeric. Sampling rate in Hz.
#' @return Numeric vector c(fmin, fmax) with fmax resolved and clamped.
#' @keywords internal
.check_freq_range <- function(fmin, fmax, sr) {
  if (!is.numeric(fmin) || length(fmin) != 1L || fmin < 0)
    stop("fmin must be a single non-negative number.", call. = FALSE)
  if (is.null(fmax)) fmax <- sr / 2
  if (!is.numeric(fmax) || length(fmax) != 1L || fmax <= 0)
    stop("fmax must be a single positive number.", call. = FALSE)
  if (fmax > sr / 2) {
    warning("fmax (", fmax, " Hz) exceeds Nyquist (", sr / 2, " Hz). ",
            "Clamping to Nyquist.", call. = FALSE)
    fmax <- sr / 2
  }
  if (fmin >= fmax)
    stop("fmin (", fmin, ") must be less than fmax (", fmax, ").", call. = FALSE)
  c(fmin, fmax)
}


# One-sided spectrum helpers (plain comments, no help page).
#
# The FFT of n_fft points spaces its bins sr / n_fft apart, and the one-sided
# spectrum keeps bins 0 .. floor(n_fft / 2). The last kept bin is exactly
# sr / 2 (the Nyquist bin) only when n_fft is even; when n_fft is odd it sits
# just below sr / 2 (255.5 Hz for 513 points at 512 Hz).
#
# .rfft_freqs(): the frequency of each kept bin, k * sr / n_fft.
.rfft_freqs <- function(n_fft, sr) {
  (seq_len(floor(n_fft / 2) + 1) - 1) * sr / n_fft
}

# .mirror_bins(): the kept bins that have a mirror twin in the dropped half,
# so their power (or amplitude) must be doubled to put the twin's share back.
# Bin 0 (DC) never has a twin. The last kept bin has none only when n_fft is
# even (the Nyquist bin is its own twin); when n_fft is odd it has one too.
.mirror_bins <- function(n_fft) {
  n_half <- floor(n_fft / 2) + 1
  last   <- if (n_fft %% 2 == 0) n_half - 1 else n_half
  seq_len(last)[-1L]
}


#' Compute one-sided FFT amplitude, power, and phase for a single channel
#'
#' The steps, in this order: keep the samples that are used (the first
#' \code{n_fft} if the signal is longer), remove their mean if asked, multiply
#' them by the window, add zeros up to \code{n_fft} if the signal is shorter,
#' and take the FFT. The window is made for the samples that are used, so
#' cutting never leaves half a window, and the zeros come after the window.
#'
#' Amplitude: |X| divided by the sum of the window over the real samples (not
#' by \code{n_fft}), doubled on every bin that has a mirror twin in the dropped
#' half. So neither the window nor the added zeros make a wave smaller: a sine
#' of amplitude A (uV) that falls on a bin reads A with any window and any
#' \code{n_fft}.
#'
#' Power: the mean square of each wave, |X|^2 divided by the square of the sum
#' of the window, doubled on the same bins (the "spectrum" scaling of SciPy's
#' periodogram). A sine of amplitude A has power A^2 / 2, its variance; the
#' bin at 0 Hz and, for an even \code{n_fft}, the top bin have no twin, and
#' there power = amplitude^2. With no window and no zeros added, the power
#' added up over all bins equals the mean square of the signal.
#'
#' Phase = Arg(FFT).
#'
#' @param x         Numeric vector. Signal, not windowed.
#' @param sr        Numeric. Sampling rate in Hz.
#' @param n_fft     Integer. FFT length. A longer signal is cut to its first
#'   \code{n_fft} samples before the window; a shorter one gets zeros added
#'   after the window.
#' @param window    Character. "hann", "hamming", "blackman" or "none"
#'   (default), see \code{.make_window()}.
#' @param remove_dc Logical. Subtract the mean of the samples that are used,
#'   before the window (default FALSE).
#' @return Named list: power, amplitude, phase (all length floor(n_fft/2)+1),
#'         and freqs (frequency vector in Hz).
#' @keywords internal
.fft_one_sided <- function(x, sr, n_fft, window = "none", remove_dc = FALSE) {
  # 1. The samples that are used: cut first, so that the window fits them
  if (n_fft < length(x)) x <- x[seq_len(n_fft)]
  n <- length(x)
  if (remove_dc) x <- x - mean(x)

  # 2. Window the real samples, 3. then add the zeros
  w <- .make_window(n, window)
  x <- x * w
  if (n_fft > n) x <- c(x, rep(0.0, n_fft - n))

  X      <- fft(x)
  n_half <- floor(n_fft / 2L) + 1L
  X_os   <- X[seq_len(n_half)]

  # 4. Divide by the sum of the window over the real samples (n with no
  # window), then double every bin that has a mirror twin in the dropped half
  sum_w    <- sum(w)
  dbl      <- .mirror_bins(n_fft)
  amp      <- Mod(X_os) / sum_w
  amp[dbl] <- 2.0 * amp[dbl]
  pwr      <- Mod(X_os)^2 / sum_w^2
  pwr[dbl] <- 2.0 * pwr[dbl]

  list(
    power     = pwr,
    amplitude = amp,
    phase     = Arg(X_os),
    freqs     = .rfft_freqs(n_fft, sr)
  )
}


#' Slepian tapers and their weights for eeg_multitaper()
#'
#' Builds the tapers for segments of \code{n} samples with
#' \code{.dpss_tapers()} (in filter1.R): periodic Slepian windows, i.e. the
#' symmetric window of \code{n + 1} points with its last point dropped. Each
#' taper comes with its concentration ratio, the share of its energy that lies
#' inside the half-bandwidth (between 0 and 1). The ratios are the weights
#' with which \code{.mtaper_psd()} averages the spectra of the tapered copies.
#' With \code{low_bias = TRUE}, tapers with a ratio of 0.9 or less are dropped
#' (if that would drop all of them, the best one is kept, with a warning).
#'
#' @param n        Integer. Segment length in samples.
#' @param nw       Numeric. Time-bandwidth product NW.
#' @param k        Integer. Number of tapers requested.
#' @param low_bias Logical. Drop the tapers with a ratio of 0.9 or less.
#' @return A list with \code{tapers} (numeric matrix \[n x k], one taper per
#'   column) and \code{weights} (numeric, length k, the ratios of those
#'   tapers).
#' @keywords internal
.mtaper_windows <- function(n, nw, k, low_bias) {
  if (n < 4L || nw >= (n + 1) / 2) {
    stop("Segments of ", n, " samples are too short for time_bandwidth = ",
         nw, ": a segment needs at least 4 samples and more than ",
         "2 * time_bandwidth - 1 samples. Use longer segments or a smaller ",
         "time_bandwidth.", call. = FALSE)
  }
  dp      <- .dpss_tapers(n, nw, k, ratios = TRUE)
  tapers  <- t(dp$tapers)
  weights <- dp$ratios
  if (low_bias) {
    keep <- weights > 0.9
    if (!any(keep)) {
      warning("low_bias = TRUE removed all tapers; retaining the best one.",
              call. = FALSE)
      keep[which.max(weights)] <- TRUE
    }
    tapers  <- tapers[, keep, drop = FALSE]
    weights <- weights[keep]
  }
  list(tapers = tapers, weights = weights)
}


#' Apply pre-computed DPSS tapers to a signal and return multitaper PSD
#'
#' The spectra of the tapered copies are averaged with the given weights:
#' taper j counts \code{weights[j] / sum(weights)}.
#'
#' @param x       Numeric vector of length n (must match nrow of tapers).
#' @param sr      Numeric. Sampling rate in Hz.
#' @param tapers  Numeric matrix \[n x k] from .mtaper_windows().
#' @param weights Numeric vector of length k: the weight of each taper (its
#'   concentration ratio, from .mtaper_windows()). Default: all equal.
#' @return Numeric vector of PSD estimates (uV^2/Hz), length floor(n/2)+1.
#' @keywords internal
.mtaper_psd <- function(x, sr, tapers, weights = rep(1, ncol(tapers))) {
  n      <- length(x)
  k      <- ncol(tapers)
  n_half <- floor(n / 2L) + 1L
  dbl    <- .mirror_bins(n)
  acc    <- numeric(n_half)

  for (j in seq_len(k)) {
    X   <- fft(x * tapers[, j])[seq_len(n_half)]
    # Each taper has unit energy over its n + 1 points (sum(taper^2) = 1) and
    # almost unit energy over the n points used here, so the 1/n of the
    # length normalisation is already inside it: divide by sr only. Dividing
    # by n * sr here made the PSD n times too small (1024x for 2 s at 512 Hz).
    p   <- (Mod(X)^2) / sr
    # Double every bin that has a mirror twin: not DC, and not the last bin
    # when n is even (the Nyquist bin); when n is odd the last bin is doubled
    p[dbl] <- 2 * p[dbl]
    acc <- acc + weights[j] * p
  }

  acc / sum(weights)    # weighted average across tapers
}


#' Compute median bias correction factors for Welch PSD
#'
#' The median of chi-squared-distributed periodogram values is a biased
#' estimator of the true PSD.  This function returns a look-up vector of
#' length \code{n + 1} where element \code{k + 1} (1-indexed) is the bias
#' correction factor for a median computed from \code{k} segments.  Dividing
#' the raw per-frequency median by \code{biases[k + 1]} removes the bias.
#' The formula matches the SciPy / MNE implementation.
#'
#' @param n Integer. Maximum number of segments (sets vector length to n + 1).
#' @return Numeric vector of length \code{n + 1}. All values are >= 1.
#' @keywords internal
.median_biases <- function(n) {
  biases <- rep(1.0, n + 1L)
  if (n >= 3L) {
    ii_2          <- 2L * seq_len((n - 1L) %/% 2L)         # 2, 4, 6, ...
    sums          <- 1 + cumsum(1 / (ii_2 + 1) - 1 / ii_2) # running correction
    k_seq         <- seq(2L, n - 1L)                        # segment counts 2..(n-1)
    biases[4L:(n + 1L)] <- sums[k_seq %/% 2L]              # map counts -> correction
  }
  biases
}


# .welch_spans(): the clean stretches of a continuous recording and how the
# Welch estimate uses each one (plain comments, no help page). eeg_multitaper()
# uses the same stretches (start, end, n_seg) to lay out its segments, and
# leaves out the stretches that are shorter than one segment.
#
# bad_mask is TRUE for every sample inside a "bad" annotation; win_samp and
# step are the segment length and the samples between segment starts. Returns
# one row per run of clean samples:
#   start, end - first and last sample of the stretch
#   win_samp   - segment length used there: the normal one, or the whole
#                stretch when the stretch is shorter than one segment
#   step       - samples between segment starts in that stretch
#   n_seg      - number of segments that fit
#   weight     - samples the segments cover; a tail that does not fill a
#                whole step is not used. The stretches are averaged with
#                these weights.
# Example: 5120 samples, bad 1537..2048, win_samp 1024, step 1024 ->
#   stretch 1..1536    : 1 segment,  weight 1024 (the last 512 are not used)
#   stretch 2049..5120 : 3 segments, weight 3072
.welch_spans <- function(bad_mask, win_samp, step) {
  runs  <- rle(!bad_mask)
  end   <- cumsum(runs$lengths)
  start <- end - runs$lengths + 1L
  start <- start[runs$values]
  end   <- end[runs$values]
  len   <- end - start + 1L
  short <- len < win_samp
  n_seg <- ifelse(short, 1L, (len - win_samp) %/% step + 1L)
  data.frame(start    = start,
             end      = end,
             win_samp = ifelse(short, len, win_samp),
             step     = ifelse(short, len, step),
             n_seg    = n_seg,
             weight   = ifelse(short, len, win_samp + step * (n_seg - 1L)))
}


# ============================================================================
#                         RAW FFT SPECTRUM  (eeg_fft)
# ============================================================================

#' Compute FFT Amplitude, Power, and Phase Spectra of EEG Data
#'
#' Applies the Fast Fourier Transform to each channel of an EEG object,
#' returning amplitude, power, and phase spectra. Supports optional spectral
#' windowing to control spectral leakage. Accepts 'eeg', 'eeg_epochs', and
#' 'eeg_evoked' objects.
#'
#' For 'eeg_epochs' input the behaviour is controlled by \code{per_epoch}:
#' \itemize{
#'   \item FALSE (default): epochs are averaged in the time domain first
#'         (equivalent to FFT of the ERP), suitable for phase-locked activity.
#'         Only what is locked in time to the epoch is left; waves that start
#'         at a different moment in each epoch cancel out. The result has
#'         \code{$phase}.
#'   \item TRUE: FFT is computed per epoch; the mean power across epochs is
#'         stored in \code{$power} and individual epoch power in
#'         \code{$epoch_power} (3-D array). This is the total power in the
#'         epochs, but there is no \code{$phase} (it is NULL), because a mean
#'         of phases of waves that start at different moments means nothing.
#' }
#' \code{eeg_fft()} keeps \code{per_epoch = FALSE} as its default because of
#' the phase. The PSD functions \code{\link{eeg_psd_welch}} and
#' \code{\link{eeg_multitaper}}, and \code{\link{eeg_band_power}}, default to
#' \code{per_epoch = TRUE}: for epochs of resting data, or of any activity
#' that is not locked in time to the epoch, \code{per_epoch = FALSE} gives a
#' result close to the noise floor (see "Epochs: two ways" in
#' \code{\link{eeg_psd_welch}}).
#' For 'eeg_evoked' input one spectrum is computed per condition.
#'
#' Bad annotations. For 'eeg' input, \code{eeg_fft()} makes one FFT of all the
#' samples it is given, so it cannot leave a stretch out. Samples inside an
#' annotation whose description starts with "bad" (any case) are part of the
#' result, and the function gives a warning that says how many of the samples
#' used lie inside such annotations. An example: 12 s at 512 Hz with a 10 Hz
#' wave of 20 uV, noise (SD 5 uV) and two movement artefacts of 0.5 s (a 3 Hz
#' wave of 400 uV) marked "BAD_movement": the delta total (0-4 Hz) is 0.4 uV^2
#' without the artefacts and 12778 uV^2 with them. Use
#' \code{\link{eeg_psd_welch}} or \code{\link{eeg_multitaper}}, which leave
#' such stretches out by default (\code{reject_by_annotation = TRUE}), or cut
#' the clean part of the recording out first. Only the samples that are used
#' count: when \code{n_fft} is shorter than the signal, only the first
#' \code{n_fft} samples go into the FFT. The result is the same with or
#' without the warning. The warning has its own class,
#' \code{"eeganalysis_fft_bad_annotation"} (besides \code{"warning"} and
#' \code{"condition"}), so that a function that knows what it is doing can
#' mute exactly this warning with a calling handler. For epochs and evoked
#' input there is nothing to warn about: \code{epoch_eeg()} already leaves out
#' the epochs that overlap a "bad" annotation.
#'
#' Units. \code{$amplitude} is the height (peak value) of each wave in uV: a
#' 5 uV sine that falls on a frequency point reads 5 uV with every window and
#' every \code{n_fft}, because the spectrum is divided by the sum of the
#' window over the real samples (not by \code{n_fft}). A sine that falls
#' between two frequency points reads less (down to 4.24 uV with "hann" when
#' it is exactly halfway). \code{$power} is the mean square of each wave in
#' uV^2, the "spectrum" scaling of SciPy's periodogram: a sine of amplitude A
#' has power A^2 / 2 (12.5 uV^2 for 5 uV), which is its variance; at 0 Hz,
#' and at the top frequency when \code{n_fft} is even, power is
#' amplitude^2. With \code{window = "none"} and no zeros added, the power
#' added up over all frequencies equals the variance of the signal. With a
#' window it adds up to more for noise (about 1.5 times with "hann"),
#' because the correction is made for the height of single waves; for the
#' power in frequency bands use \code{\link{eeg_psd_welch}} or
#' \code{\link{eeg_multitaper}}.
#'
#' Which channels get a spectrum. By default only the channels of type "eeg"
#' (\code{input_obj$channel_types}, see \code{\link{set_channel_types}}): the
#' eye, heart, muscle, misc and status rows are left out, because they are not
#' brain signals and would mix into every table or average made from the
#' result. Channels marked bad stay in by default, so that they can still be
#' looked at. \code{channels = "all"} gives every row. \code{channels} also
#' takes channel names (\code{c("Cz", "Pz")}), other types (\code{"eog"}) and
#' row numbers, with the same rules as the \code{channels} of
#' \code{\link{eeg_bandpass}}; names and row numbers come out in the order
#' you write them (\code{c("Cz", "C3")} gives Cz, then C3), types and
#' \code{"all"} in the order of the data table. \code{exclude} leaves channels
#' out although \code{channels} picked
#' them: \code{"bads"} stands for the channels in \code{input_obj$bads}, and
#' channel names can be given too. An example: 7 channels, C3, Cz and C4 (C4
#' marked bad), VEOG (eog), ECG (ecg), MISC1 (misc) and Status (status). The
#' default gives 3 rows (C3, Cz, C4), \code{exclude = "bads"} gives 2 (C3, Cz)
#' and \code{channels = "all"} gives all 7. An object without stored channel
#' types (built by hand) counts every channel as "eeg" except one named
#' "Status". With \code{verbose = TRUE} a message names the channels that were
#' left out.
#'
#' @param input_obj An object of class 'eeg', 'eeg_epochs', or 'eeg_evoked'.
#' @param n_fft     Integer or NULL. FFT length. NULL (default) uses the signal
#'                  length. A larger value adds zeros after the window: the
#'                  frequency points come closer together, and the height of a
#'                  wave does not change. A smaller value uses only the first
#'                  \code{n_fft} samples, and the window is made for those.
#' @param window    Character. Spectral window: "hann" (default), "hamming",
#'                  "blackman", or "none". Windowing reduces spectral leakage
#'                  at the cost of frequency resolution. Use "none" only when
#'                  the signal length is an exact multiple of the frequency of
#'                  interest. The amplitudes are corrected for the window (see
#'                  Details).
#' @param per_epoch Logical. Only relevant for 'eeg_epochs' input. If TRUE,
#'                  compute FFT per epoch and store results in $epoch_power
#'                  (total power, no phase). If FALSE (default), average the
#'                  epochs first and take the FFT of the averaged wave (only
#'                  what is locked in time, with phase). See Details.
#' @param fmin      Numeric. Lower frequency bound in Hz for the returned
#'                  spectrum (default: 0). Must be >= 0 and less than fmax.
#' @param fmax      Numeric or NULL. Upper frequency bound in Hz. NULL
#'                  (default) retains all frequencies up to the Nyquist limit.
#'                  Values above Nyquist are clamped with a warning.
#' @param remove_dc Logical. If TRUE (default), subtract the mean of the
#'                  samples that are used before applying the window. This
#'                  prevents DC energy from leaking into adjacent
#'                  low-frequency bins.
#' @param channels  Character or numeric. Which rows get a spectrum: channel
#'                  types (\code{"eeg"} (default), \code{"eog"}, ..., or
#'                  \code{"all"} for every row), channel names, or row numbers.
#'                  Names and types are not mixed in one call. See Details.
#' @param exclude   Character or NULL. Channels to leave out although
#'                  \code{channels} picked them: channel names, and
#'                  \code{"bads"} for the channels in \code{input_obj$bads}.
#'                  Default: nothing is left out (a channel marked bad still
#'                  gets a spectrum). See Details.
#' @param verbose   Logical. Print a processing summary. Default: TRUE.
#'
#' @return An object of class 'eeg_spectrum'. See module header for full field
#'   descriptions. The \code{$phase} field is populated for raw FFT output;
#'   it is NULL for Welch and multitaper outputs.
#'
#' @examples
#' \dontrun{
#'   # Continuous EEG
#'   spec <- eeg_fft(eeg, window = "hann")
#'
#'   # Epoched data - FFT of the averaged wave (what is locked in time, with phase)
#'   spec <- eeg_fft(epochs)
#'
#'   # Epoched data - total power per epoch (no phase)
#'   spec <- eeg_fft(epochs, per_epoch = TRUE)
#'
#'   # Evoked (condition-wise spectra)
#'   spec <- eeg_fft(evoked_obj)
#'   spec$power[["cond1"]]   # [channels x frequencies]
#' }
#'
#' @seealso \code{\link{eeg_psd_welch}}, \code{\link{eeg_multitaper}},
#'   \code{\link{eeg_band_power}}
#' @export
eeg_fft <- function(input_obj,
                    n_fft     = NULL,    #NOTE -> decides how many labels there are and how far apart they should be.
                    window    = c("hann", "hamming", "blackman", "none"),
                    per_epoch = FALSE,
                    fmin      = 0,
                    fmax      = NULL,
                    remove_dc = TRUE,
                    channels  = "eeg",
                    exclude   = character(0),
                    verbose   = TRUE) {
  
  window      <- match.arg(window)
  valid_cls   <- c("eeg", "eeg_epochs", "eeg_evoked")
  input_class <- class(input_obj)[1L]
  
  # ========== INPUT VALIDATION ==========
  if (!input_class %in% valid_cls) {
    stop("Input must be one of: ", paste(valid_cls, collapse = ", "),
         ". Got: '", input_class, "'.", call. = FALSE)
  }
  
  if (!is.null(n_fft) && (!is.numeric(n_fft) || n_fft < 1)) {
    stop("n_fft must be a positive integer or NULL.", call. = FALSE)
  }
  
  # ========== WHICH CHANNELS GET A SPECTRUM ==========
  # Only the rows of type "eeg" unless 'channels' and 'exclude' say otherwise.
  # The object is cut down here, so every branch below works on the rows that
  # are used and on nothing else (see .select_spectrum_channels()).
  input_obj <- .select_spectrum_channels(input_obj, channels, exclude,
                                         "eeg_fft", verbose)

  # ========== DISPATCH: eeg ==========
  if (input_class == "eeg") {
    
    sr         <- input_obj$sampling_rate
    data_mat   <- input_obj$data           # [channels x timepoints]
    chan_names <- input_obj$channels
    n_ch       <- nrow(data_mat)
    n_tp       <- ncol(data_mat)
    n_fft_use  <- if (is.null(n_fft)) n_tp else as.integer(n_fft)
    n_half     <- floor(n_fft_use / 2L) + 1L
    freqs      <- .rfft_freqs(n_fft_use, sr)
    bad_ch  <- .find_bad_channels(data_mat, chan_names)
    if (length(bad_ch) > 0L) data_mat[bad_ch, ] <- 0.0

    # eeg_fft() makes ONE FFT of the samples it is given, so it cannot leave a
    # stretch out the way eeg_psd_welch() and eeg_multitaper() do (they split
    # the recording into clean stretches and work on each). Samples inside a
    # "bad..." annotation are therefore part of the result, and the caller is
    # told, once, with a warning of its own class so that a function that
    # knows what it is doing can mute exactly this warning. Only the samples
    # that are used count: when n_fft is shorter than the signal, only the
    # first n_fft samples go into the FFT.
    ann <- input_obj$annotations
    if (!is.null(ann) && nrow(ann) > 0L) {
      if (is.null(input_obj$times)) input_obj$times <- (seq_len(n_tp) - 1L) / sr
      n_used <- min(n_fft_use, n_tp)
      n_bad  <- sum(.annotation_bad_mask(input_obj)[seq_len(n_used)])
      if (n_bad > 0L) {
        # Built by hand instead of with warningCondition(), which needs R 3.6.
        msg <- paste0("eeg_fft(): ", n_bad, " of the ", n_used, " samples used ",
                      "(", round(100 * n_bad / n_used, 1), " percent) lie inside ",
                      "'bad' annotations, but eeg_fft() makes one FFT of all the ",
                      "samples it is given, so they are part of the result. ",
                      "eeg_psd_welch() and eeg_multitaper() leave such stretches ",
                      "out (reject_by_annotation = TRUE), or cut the clean part ",
                      "of the recording out first.")
        warning(structure(class = c("eeganalysis_fft_bad_annotation",
                                    "warning", "condition"),
                          list(message = msg, call = NULL)))
      }
    }

    if (verbose) {
      cat("\n", strrep("=", 60), "\n", sep = "")
      cat("FFT Spectral Analysis  [eeg]\n")
      cat(strrep("=", 60), "\n")
      cat("  Channels:          ", n_ch, "\n")
      cat("  Signal length:     ", n_tp, "samples (", round(n_tp / sr, 2), "s)\n")
      cat("  FFT length:        ", n_fft_use, "\n")
      cat("  Window:            ", window, "\n")
      cat("  Freq. resolution:  ", round(freqs[2L], 4), "Hz\n")
      cat(strrep("=", 60), "\n\n")
    }
    
    pwr_mat   <- matrix(0, nrow = n_ch, ncol = n_half,
                        dimnames = list(chan_names, NULL))
    amp_mat   <- matrix(0, nrow = n_ch, ncol = n_half,
                        dimnames = list(chan_names, NULL))
    phase_mat <- matrix(0, nrow = n_ch, ncol = n_half,
                        dimnames = list(chan_names, NULL))
    
    for (i in seq_len(n_ch)) {
      res              <- .fft_one_sided(data_mat[i, ], sr, n_fft_use,
                                         window, remove_dc)
      pwr_mat[i, ]   <- res$power
      amp_mat[i, ]   <- res$amplitude
      phase_mat[i, ] <- res$phase
    }

    if (length(bad_ch) > 0L) {
      pwr_mat[bad_ch, ]   <- NA_real_
      amp_mat[bad_ch, ]   <- NA_real_
      phase_mat[bad_ch, ] <- NA_real_
    }

    ff        <- .check_freq_range(fmin, fmax, sr)
    freq_idx  <- which(freqs >= ff[1] & freqs <= ff[2])
    freqs     <- freqs[freq_idx]
    pwr_mat   <- pwr_mat[,   freq_idx, drop = FALSE]
    amp_mat   <- amp_mat[,   freq_idx, drop = FALSE]
    phase_mat <- phase_mat[, freq_idx, drop = FALSE]

    return(structure(
      list(
        power         = pwr_mat,
        amplitude     = amp_mat,
        phase         = phase_mat,
        frequencies   = freqs,
        channels      = chan_names,
        sampling_rate = sr,
        method        = "fft",
        input_class   = input_class,
        n_fft         = n_fft_use,
        window_type   = window,
        per_epoch     = FALSE,
        epoch_power   = NULL,
        conditions    = NULL
      ),
      class = "eeg_spectrum"
    ))
  }

  # ========== DISPATCH: eeg_epochs ==========
  if (input_class == "eeg_epochs") {
    
    if (is.null(input_obj$data)) {
      stop("Epoch data not loaded. Set preload = TRUE in epoch_eeg().", call. = FALSE)
    }
    
    sr         <- input_obj$sampling_rate
    data_arr   <- input_obj$data      # [channels x samples x epochs]
    chan_names <- input_obj$channels
    n_ch       <- dim(data_arr)[1L]
    n_samp     <- dim(data_arr)[2L]
    n_ep       <- dim(data_arr)[3L]
    n_fft_use  <- if (is.null(n_fft)) n_samp else as.integer(n_fft)
    n_half     <- floor(n_fft_use / 2L) + 1L
    freqs      <- .rfft_freqs(n_fft_use, sr)
    bad_ch  <- .find_bad_channels(data_arr, chan_names)
    if (length(bad_ch) > 0L) data_arr[bad_ch, , ] <- 0.0

    if (verbose) {
      cat("\n", strrep("=", 60), "\n", sep = "")
      cat("FFT Spectral Analysis  [eeg_epochs]\n")
      cat(strrep("=", 60), "\n")
      cat("  Channels:          ", n_ch, "\n")
      cat("  Samples per epoch: ", n_samp, "\n")
      cat("  Epochs:            ", n_ep, "\n")
      cat("  FFT length:        ", n_fft_use, "\n")
      cat("  Window:            ", window, "\n")
      cat("  Per epoch:         ", per_epoch, "\n")
      cat("  Freq. resolution:  ", round(freqs[2L], 4), "Hz\n")
      cat(strrep("=", 60), "\n\n")
    }
    
    if (per_epoch) {
      # Compute FFT for every epoch; store 3-D array [channels x freqs x epochs]
      epoch_pwr   <- array(0, dim = c(n_ch, n_half, n_ep))
      epoch_amp   <- array(0, dim = c(n_ch, n_half, n_ep))
      epoch_phase <- array(0, dim = c(n_ch, n_half, n_ep))
      dimnames(epoch_pwr)[[1L]] <- chan_names
      
      for (ep in seq_len(n_ep)) {
        for (i in seq_len(n_ch)) {
          res                    <- .fft_one_sided(data_arr[i, , ep], sr,
                                                   n_fft_use, window, remove_dc)
          epoch_pwr[i, , ep]   <- res$power
          epoch_amp[i, , ep]   <- res$amplitude
          epoch_phase[i, , ep] <- res$phase
        }
      }
      
      # Mean power and amplitude across epochs
      pwr_mat   <- apply(epoch_pwr,   c(1L, 2L), mean)
      amp_mat   <- apply(epoch_amp,   c(1L, 2L), mean)
      rownames(pwr_mat) <- rownames(amp_mat) <- chan_names
      
    } else {
      # Average time domain first, then FFT
      avg_data  <- apply(data_arr, c(1L, 2L), mean)   # [channels x samples]
      pwr_mat   <- matrix(0, nrow = n_ch, ncol = n_half,
                          dimnames = list(chan_names, NULL))
      amp_mat   <- matrix(0, nrow = n_ch, ncol = n_half,
                          dimnames = list(chan_names, NULL))
      phase_mat <- matrix(0, nrow = n_ch, ncol = n_half,
                          dimnames = list(chan_names, NULL))
      
      for (i in seq_len(n_ch)) {
        res              <- .fft_one_sided(avg_data[i, ], sr, n_fft_use,
                                           window, remove_dc)
        pwr_mat[i, ]   <- res$power
        amp_mat[i, ]   <- res$amplitude
        phase_mat[i, ] <- res$phase
      }
      epoch_pwr <- NULL
    }

    if (length(bad_ch) > 0L) {
      pwr_mat[bad_ch, ] <- NA_real_
      amp_mat[bad_ch, ] <- NA_real_
      if (per_epoch) {
        epoch_pwr[bad_ch, , ] <- NA_real_
      } else {
        phase_mat[bad_ch, ] <- NA_real_
      }
    }

    ff       <- .check_freq_range(fmin, fmax, sr)
    freq_idx <- which(freqs >= ff[1] & freqs <= ff[2])
    freqs    <- freqs[freq_idx]
    pwr_mat  <- pwr_mat[, freq_idx, drop = FALSE]
    amp_mat  <- amp_mat[, freq_idx, drop = FALSE]
    if (per_epoch) {
      epoch_pwr <- epoch_pwr[, freq_idx, , drop = FALSE]
    } else {
      phase_mat <- phase_mat[, freq_idx, drop = FALSE]
    }

    return(structure(
      list(
        power         = pwr_mat,
        amplitude     = amp_mat,
        phase         = if (per_epoch) NULL else phase_mat,
        frequencies   = freqs,
        channels      = chan_names,
        sampling_rate = sr,
        method        = "fft",
        input_class   = input_class,
        n_fft         = n_fft_use,
        window_type   = window,
        per_epoch     = per_epoch,
        epoch_power   = if (per_epoch) epoch_pwr else NULL,
        n_epochs      = n_ep,
        conditions    = NULL
      ),
      class = "eeg_spectrum"
    ))
  }

  # ========== DISPATCH: eeg_evoked ==========
  if (input_class == "eeg_evoked") {
    
    conditions <- input_obj$conditions
    sr         <- input_obj$sampling_rate
    chan_names <- input_obj$channels
    n_ch       <- length(chan_names)
    n_samp     <- ncol(input_obj$evoked[[1L]])
    n_fft_use  <- if (is.null(n_fft)) n_samp else as.integer(n_fft)
    n_half     <- floor(n_fft_use / 2L) + 1L
    freqs      <- .rfft_freqs(n_fft_use, sr)

    if (verbose) {
      cat("\n", strrep("=", 60), "\n", sep = "")
      cat("FFT Spectral Analysis  [eeg_evoked]\n")
      cat(strrep("=", 60), "\n")
      cat("  Channels:          ", n_ch, "\n")
      cat("  Conditions:        ", paste(conditions, collapse = ", "), "\n")
      cat("  FFT length:        ", n_fft_use, "\n")
      cat("  Window:            ", window, "\n")
      cat("  Freq. resolution:  ", round(freqs[2L], 4), "Hz\n")
      cat(strrep("=", 60), "\n\n")
    }
    
    pwr_list   <- list()
    amp_list   <- list()
    phase_list <- list()
    
    for (cond in conditions) {
      cond_data   <- input_obj$evoked[[cond]]   # [channels x times]
      bad_ch_cond <- .find_bad_channels(cond_data, chan_names)
      if (length(bad_ch_cond) > 0L) cond_data[bad_ch_cond, ] <- 0.0

      pwr_c   <- matrix(0, nrow = n_ch, ncol = n_half,
                        dimnames = list(chan_names, NULL))
      amp_c   <- matrix(0, nrow = n_ch, ncol = n_half,
                        dimnames = list(chan_names, NULL))
      phase_c <- matrix(0, nrow = n_ch, ncol = n_half,
                        dimnames = list(chan_names, NULL))

      for (i in seq_len(n_ch)) {
        res            <- .fft_one_sided(cond_data[i, ], sr, n_fft_use,
                                         window, remove_dc)
        pwr_c[i, ]   <- res$power
        amp_c[i, ]   <- res$amplitude
        phase_c[i, ] <- res$phase
      }

      if (length(bad_ch_cond) > 0L) {
        pwr_c[bad_ch_cond, ]   <- NA_real_
        amp_c[bad_ch_cond, ]   <- NA_real_
        phase_c[bad_ch_cond, ] <- NA_real_
      }

      pwr_list[[cond]]   <- pwr_c
      amp_list[[cond]]   <- amp_c
      phase_list[[cond]] <- phase_c
    }
    
    ff         <- .check_freq_range(fmin, fmax, sr)
    freq_idx   <- which(freqs >= ff[1] & freqs <= ff[2])
    freqs      <- freqs[freq_idx]
    pwr_list   <- lapply(pwr_list,   function(m) m[, freq_idx, drop = FALSE])
    amp_list   <- lapply(amp_list,   function(m) m[, freq_idx, drop = FALSE])
    phase_list <- lapply(phase_list, function(m) m[, freq_idx, drop = FALSE])

    return(structure(
      list(
        power         = pwr_list,
        amplitude     = amp_list,
        phase         = phase_list,
        frequencies   = freqs,
        channels      = chan_names,
        sampling_rate = sr,
        method        = "fft",
        input_class   = input_class,
        n_fft         = n_fft_use,
        window_type   = window,
        per_epoch     = FALSE,
        epoch_power   = NULL,
        conditions    = conditions
      ),
      class = "eeg_spectrum"
    ))
  }
}


# ============================================================================
#                    WELCH POWER SPECTRAL DENSITY  (eeg_psd_welch)
# ============================================================================

#' Compute Welch Power Spectral Density of EEG Data
#'
#' Estimates the Power Spectral Density (PSD) using the Welch averaged
#' periodogram method. The signal is divided into segments (side by side by
#' default); each segment is windowed and FFT'd, and the resulting power
#' spectra are averaged. This substantially reduces spectral variance
#' compared to a single FFT, making it the recommended method for
#' resting-state EEG.
#'
#' Output is in uV^2/Hz, calibrated by the window power and sampling rate.
#'
#' Epochs: two ways. For 'eeg_epochs' input the \code{per_epoch} argument
#' chooses between two different questions:
#' \itemize{
#'   \item \code{per_epoch = TRUE} (default) makes the Welch PSD of every epoch
#'     on its own and then averages these PSDs. Every epoch counts with its own
#'     size, whatever the moment at which a wave starts in it, so this is the
#'     total power in the epochs. It is also what other EEG software does by
#'     default for epochs, and the way to get band power from epochs.
#'   \item \code{per_epoch = FALSE} averages the epochs into one wave first and
#'     makes the PSD of that wave. Only what appears at the same moment in
#'     every epoch is left (for example a brain response locked to a
#'     stimulus). Waves that start at a different moment in each epoch cancel
#'     out, like + and -.
#' }
#' An example with 40 epochs of 2 s, each holding noise (SD 5 uV) and a 10 Hz
#' wave that starts at a random moment in each epoch: the alpha PSD (8-12 Hz)
#' is 20.50 uV^2/Hz with \code{per_epoch = TRUE} and 1.12 uV^2/Hz with
#' \code{per_epoch = FALSE}, about 5 percent. At 30-100 Hz the noise cancels
#' as well, and \code{per_epoch = FALSE} keeps about 2 percent, close to
#' 1 / 40 epochs. If the wave starts at the same moment in every epoch, both
#' ways give about the same (20.9 and 20.8 uV^2/Hz).
#'
#' Use \code{per_epoch = FALSE} only when the part that is locked in time is
#' what you want: for epochs of resting data, or of any activity that is not
#' locked in time to the epoch, it gives a result close to the noise floor,
#' and nothing warns you.
#'
#' For continuous 'eeg' input, stretches marked with a "bad" annotation are
#' left out by default (see \code{reject_by_annotation}).
#'
#' Which channels get a spectrum. By default only the channels of type "eeg"
#' (\code{input_obj$channel_types}, see \code{\link{set_channel_types}}): the
#' eye, heart, muscle, misc and status rows are left out, because they are not
#' brain signals and would mix into every table or average made from the
#' result. Channels marked bad stay in by default, so that they can still be
#' looked at. \code{channels = "all"} gives every row. \code{channels} also
#' takes channel names (\code{c("Cz", "Pz")}), other types (\code{"eog"}) and
#' row numbers, with the same rules as the \code{channels} of
#' \code{\link{eeg_bandpass}}; names and row numbers come out in the order
#' you write them (\code{c("Cz", "C3")} gives Cz, then C3), types and
#' \code{"all"} in the order of the data table. \code{exclude} leaves channels
#' out although \code{channels} picked
#' them: \code{"bads"} stands for the channels in \code{input_obj$bads}, and
#' channel names can be given too. An example: 7 channels, C3, Cz and C4 (C4
#' marked bad), VEOG (eog), ECG (ecg), MISC1 (misc) and Status (status). The
#' default gives 3 rows (C3, Cz, C4), \code{exclude = "bads"} gives 2 (C3, Cz)
#' and \code{channels = "all"} gives all 7. An object without stored channel
#' types (built by hand) counts every channel as "eeg" except one named
#' "Status". With \code{verbose = TRUE} a message names the channels that were
#' left out.
#'
#' @param input_obj     An object of class 'eeg', 'eeg_epochs', or 'eeg_evoked'.
#' @param window_length Numeric or NULL. Segment length in seconds. NULL
#'   (default) uses segments of \code{n_fft} samples when \code{n_fft} is
#'   given, otherwise segments of 2048 samples; in both cases the whole
#'   signal (the whole epoch for 'eeg_epochs') is used when it is shorter.
#'   2048 samples is a sample count, so the length in seconds depends on the
#'   sampling rate: 8 s at 256 Hz, 4 s at 512 Hz, 2 s at 1024 Hz, 1 s at
#'   2048 Hz.
#'   The segment length sets the frequency resolution:
#'   delta_f = 1 / segment length in seconds. Longer segments give finer
#'   resolution but fewer segments (more variance). If a given window_length
#'   exceeds the signal length, the whole signal is used as one segment and a
#'   warning is issued. If \code{n_fft} is given and is shorter than
#'   window_length, the segments are shortened to \code{n_fft} samples and a
#'   message says so.
#' @param overlap  Numeric in [0, 1). Fractional overlap between consecutive
#'   segments (default: 0 = segments side by side, no sample used twice).
#'   Higher overlap smooths the PSD estimate but does not increase effective
#'   degrees of freedom proportionally.
#' @param window   Character. Spectral window: "hann" (default), "hamming",
#'   "blackman", or "none". The window is applied per-segment before FFT.
#' @param n_fft    Integer or NULL. FFT length per segment, in samples. NULL
#'   (default) uses the segment length. A given n_fft works like this:
#'   \itemize{
#'     \item window_length is NULL: n_fft also sets the segment length, so
#'       the segments are n_fft samples long. When the signal is shorter
#'       than n_fft, the whole signal is one segment, zero-padded to n_fft.
#'     \item n_fft is larger than the segment: each segment is zero-padded
#'       to n_fft, which puts the dots of the spectrum closer together
#'       (it does not increase the true resolution).
#'     \item n_fft is smaller than the segment given by window_length: the
#'       segment is shortened to n_fft samples, because an FFT of n_fft
#'       points cannot hold a longer segment, and a message says so.
#'   }
#' @param per_epoch Logical. Only for 'eeg_epochs'. TRUE (default): the Welch
#'   PSD of each epoch is computed on its own and these PSDs are averaged (the
#'   individual PSDs are kept in \code{$epoch_power}). FALSE: the epochs are
#'   averaged in the time domain first, and the PSD of the averaged wave is
#'   computed, which keeps only what is locked in time to the epoch. See
#'   "Epochs: two ways" in Details.
#' @param fmin      Numeric. Lower frequency bound in Hz for the returned
#'   spectrum (default: 0). Must be >= 0 and less than fmax.
#' @param fmax      Numeric or NULL. Upper frequency bound in Hz. NULL
#'   (default) retains all frequencies up to the Nyquist limit. Values above
#'   Nyquist are clamped with a warning.
#' @param remove_dc Logical. If TRUE (default), subtract the segment mean
#'   before applying the window on every Welch segment. Prevents DC energy
#'   from leaking into adjacent low-frequency bins.
#' @param average   Character. How to combine periodograms across Welch
#'   segments: \code{"mean"} (default) or \code{"median"}. The median is more
#'   robust to artefact-contaminated segments but is a slightly biased
#'   estimator; a bias correction factor is applied automatically so the
#'   result remains unbiased.
#' @param reject_by_annotation Logical. Only used for continuous 'eeg' input.
#'   If TRUE (default), every sample covered by an annotation whose
#'   description starts with "bad" (any case, e.g. "BAD_peak" from
#'   \code{\link{annotate_amplitude}}) is left out. The recording is split
#'   into the clean stretches between those annotations, each clean stretch
#'   gets its own Welch estimate, and the stretches are then averaged,
#'   weighted by the number of samples each one used (samples at the end of a
#'   stretch that do not fill a whole segment step are not used). A clean
#'   stretch shorter than one segment is analysed as a single shorter segment
#'   (zero-padded to the same FFT length, so the frequencies stay the same).
#'   The annotation's channel column is ignored: a bad stretch is left out
#'   for every channel, the same rule \code{\link{fit_ica}} and
#'   \code{\link{epoch_eeg}} use. FALSE uses every sample. 'eeg_epochs' and
#'   'eeg_evoked' input are not affected (\code{\link{epoch_eeg}} already
#'   drops epochs that touch a bad stretch).
#' @param channels  Character or numeric. Which rows get a spectrum: channel
#'   types (\code{"eeg"} (default), \code{"eog"}, ..., or \code{"all"} for
#'   every row), channel names, or row numbers. Names and types are not mixed
#'   in one call. See Details.
#' @param exclude   Character or NULL. Channels to leave out although
#'   \code{channels} picked them: channel names, and \code{"bads"} for the
#'   channels in \code{input_obj$bads}. Default: nothing is left out (a channel
#'   marked bad still gets a spectrum). See Details.
#' @param verbose   Logical. Print processing summary. Default: TRUE.
#'
#' @return An object of class 'eeg_spectrum'. \code{$power} contains the PSD
#'   in uV^2/Hz. The \code{$phase} field is NULL (not meaningful for Welch).
#'
#' @examples
#' \dontrun{
#'   # Default: 2048-sample segments, no overlap, Hann window, bad
#'   # annotations left out
#'   psd <- eeg_psd_welch(eeg)
#'
#'   # 2 s segments with 50% overlap
#'   psd <- eeg_psd_welch(eeg, window_length = 2, overlap = 0.5)
#'
#'   # 512-sample segments (1 s at 512 Hz), set through n_fft
#'   psd <- eeg_psd_welch(eeg, n_fft = 512)
#'
#'   # Use every sample, even inside "bad" annotations
#'   psd <- eeg_psd_welch(eeg, reject_by_annotation = FALSE)
#'
#'   # Epochs: the PSD of each epoch, then the average (the default)
#'   psd <- eeg_psd_welch(epochs)
#'
#'   # Epochs: the PSD of the averaged wave, only what is locked in time
#'   psd_locked <- eeg_psd_welch(epochs, per_epoch = FALSE)
#' }
#'
#' @seealso \code{\link{eeg_fft}}, \code{\link{eeg_multitaper}},
#'   \code{\link{eeg_band_power}}
#' @export
eeg_psd_welch <- function(input_obj,
                          window_length = NULL,
                          overlap       = 0,
                          window        = c("hann", "hamming", "blackman", "none"),
                          n_fft         = NULL,
                          per_epoch     = TRUE,
                          fmin          = 0,
                          fmax          = NULL,
                          remove_dc     = TRUE,
                          average       = c("mean", "median"),
                          reject_by_annotation = TRUE,
                          channels      = "eeg",
                          exclude       = character(0),
                          verbose       = TRUE) {

  window      <- match.arg(window)
  average     <- match.arg(average)
  valid_cls   <- c("eeg", "eeg_epochs", "eeg_evoked")
  input_class <- class(input_obj)[1L]
  
  # ========== INPUT VALIDATION ==========
  if (!input_class %in% valid_cls) {
    stop("Input must be one of: ", paste(valid_cls, collapse = ", "),
         ". Got: '", input_class, "'.", call. = FALSE)
  }
  
  if (!is.null(window_length) &&
      (!is.numeric(window_length) || length(window_length) != 1 || window_length <= 0)) {
    stop("window_length must be NULL or a single positive number (seconds).",
         call. = FALSE)
  }

  if (!is.null(n_fft) &&
      (!is.numeric(n_fft) || length(n_fft) != 1 || is.na(n_fft) ||
       n_fft < 1 || n_fft != round(n_fft))) {
    stop("n_fft must be NULL or a single positive whole number (samples).",
         call. = FALSE)
  }
  
  if (!is.numeric(overlap) || length(overlap) != 1 || overlap < 0 || overlap >= 1) {
    stop("overlap must be a single number in [0, 1).", call. = FALSE)
  }

  if (!is.logical(reject_by_annotation) || length(reject_by_annotation) != 1 ||
      is.na(reject_by_annotation)) {
    stop("reject_by_annotation must be TRUE or FALSE.", call. = FALSE)
  }

  # ========== WHICH CHANNELS GET A SPECTRUM ==========
  # Only the rows of type "eeg" unless 'channels' and 'exclude' say otherwise.
  # The object is cut down here, so every branch below works on the rows that
  # are used and on nothing else (see .select_spectrum_channels()).
  input_obj <- .select_spectrum_channels(input_obj, channels, exclude,
                                         "eeg_psd_welch", verbose)
  
  # ========== INTERNAL WELCH WORKER ==========
  # Computes Welch PSD for a single channel time series x.
  # Returns numeric vector of length n_half = floor(n_fft_w/2) + 1.
  .welch_channel <- function(x, sr, win_samp, step, win_vec, n_fft_w) {
    n        <- length(x)
    n_half   <- floor(n_fft_w / 2L) + 1L
    dbl      <- .mirror_bins(n_fft_w)
    win_norm <- sum(win_vec^2) * sr   # = Fs * sum(w^2), normalises to uV^2/Hz

    starts <- seq(1L, n - win_samp + 1L, by = step)
    if (length(starts) < 1L) {
      stop("Signal too short for window_length = ", window_length,
           " s. Reduce window_length or shorten overlap.", call. = FALSE)
    }

    n_seg   <- length(starts)
    seg_mat <- matrix(0.0, nrow = n_half, ncol = n_seg)

    for (j in seq_len(n_seg)) {
      seg <- x[starts[j]:(starts[j] + win_samp - 1L)]
      if (remove_dc) seg <- seg - mean(seg)
      seg <- seg * win_vec
      if (n_fft_w > win_samp) seg <- c(seg, rep(0.0, n_fft_w - win_samp))

      X   <- fft(seg)[seq_len(n_half)]
      p   <- (Mod(X)^2) / win_norm
      # Double every bin that has a mirror twin: not DC, and not the last
      # bin when n_fft_w is even (the Nyquist bin); when odd it is doubled
      p[dbl] <- 2.0 * p[dbl]
      seg_mat[, j] <- p
    }

    if (average == "mean") {
      rowMeans(seg_mat)
    } else {
      # Median with bias correction (matches MNE / SciPy _median_biases)
      bias_val <- .median_biases(n_seg)[n_seg + 1L]
      apply(seg_mat, 1L, median) / bias_val
    }
  }
  
  # ========== SHARED SETUP HELPER ==========
  .welch_setup <- function(sr, n_samp) {
    if (is.null(window_length)) {
      # No segment length given: segments of n_fft samples when n_fft is
      # given, otherwise of 2048 samples; never longer than the signal
      win_samp <- min(if (is.null(n_fft)) 2048L else as.integer(n_fft), n_samp)
    } else {
      asked    <- round(window_length * sr)
      win_samp <- asked
      if (win_samp > n_samp) {
        warning("window_length (", window_length, " s = ", win_samp, " samples) ",
                "exceeds signal length (", n_samp, " samples). ",
                "Using full signal as a single segment.", call. = FALSE)
        win_samp <- n_samp
      }
      # An FFT of n_fft points cannot hold a longer segment, so the segment
      # is shortened to n_fft samples, and the user is told
      if (!is.null(n_fft) && n_fft < win_samp) {
        message("eeg_psd_welch(): n_fft = ", n_fft, " is shorter than ",
                "window_length = ", window_length, " s (", asked, " samples), ",
                "so each segment is shortened to ", n_fft, " samples (",
                round(n_fft / sr, 4), " s).")
        win_samp <- as.integer(n_fft)
      }
    }
    step     <- max(1L, round(win_samp * (1 - overlap)))
    n_fft_w  <- if (is.null(n_fft)) win_samp else as.integer(n_fft)
    win_vec  <- .make_window(win_samp, window)
    n_half   <- floor(n_fft_w / 2L) + 1L
    freqs    <- .rfft_freqs(n_fft_w, sr)
    list(win_samp = win_samp, step = step, n_fft_w = n_fft_w,
         win_vec = win_vec, n_half = n_half, freqs = freqs)
  }
  
  # ========== DISPATCH: eeg ==========
  if (input_class == "eeg") {
    
    sr         <- input_obj$sampling_rate
    data_mat   <- input_obj$data
    chan_names <- input_obj$channels
    n_ch       <- nrow(data_mat)
    n_tp       <- ncol(data_mat)
    s      <- .welch_setup(sr, n_tp)

    # Samples inside a "bad..." annotation are left out (all FALSE when
    # reject_by_annotation = FALSE or there is no such annotation)
    bad_mask <- rep(FALSE, n_tp)
    if (reject_by_annotation) {
      if (is.null(input_obj$times)) input_obj$times <- (seq_len(n_tp) - 1L) / sr
      bad_mask <- .annotation_bad_mask(input_obj)
    }
    if (all(bad_mask)) {
      stop("Every sample lies inside a 'bad' annotation, so nothing is left ",
           "to analyse. Use reject_by_annotation = FALSE to keep all samples.",
           call. = FALSE)
    }
    spans  <- .welch_spans(bad_mask, s$win_samp, s$step)
    n_seg  <- sum(spans$n_seg)
    bad_ch <- .find_bad_channels(data_mat[, !bad_mask, drop = FALSE], chan_names)
    if (length(bad_ch) > 0L) data_mat[bad_ch, ] <- 0.0

    if (verbose) {
      cat("\n", strrep("=", 60), "\n", sep = "")
      cat("Welch PSD  [eeg]\n")
      cat(strrep("=", 60), "\n")
      cat("  Channels:          ", n_ch, "\n")
      cat("  Signal length:     ", n_tp, "samples (", round(n_tp / sr, 2), "s)\n")
      cat("  Window length:     ", round(s$win_samp / sr, 4), "s (", s$win_samp, "samples)\n")
      cat("  Overlap:           ", overlap * 100, "%\n")
      if (any(bad_mask)) {
        cat("  Bad annotations:   ", sum(bad_mask), "of", n_tp, "samples left out (",
            round(100 * mean(bad_mask), 1), "%),", nrow(spans), "clean stretch(es)\n")
        n_short <- sum(spans$win_samp < s$win_samp)
        if (n_short > 0L) {
          cat("  Short stretches:   ", n_short, "shorter than one segment,",
              "each analysed as one shorter segment\n")
        }
      }
      cat("  Segments:          ", n_seg, "\n")
      cat("  FFT length:        ", s$n_fft_w, "\n")
      cat("  Freq. resolution:  ", round(sr / s$n_fft_w, 4), "Hz\n")
      cat("  Window:            ", window, "\n")
      cat("  Averaging:         ", average, "\n")
      cat(strrep("=", 60), "\n\n")
    }

    # One Welch estimate per clean stretch, averaged with weights = samples
    # used. With no bad annotation there is one stretch and its share is
    # exactly 1, so the result is the plain Welch estimate.
    share   <- spans$weight / sum(spans$weight)
    psd_mat <- matrix(0, nrow = n_ch, ncol = s$n_half,
                      dimnames = list(chan_names, NULL))
    for (k in seq_len(nrow(spans))) {
      idx   <- spans$start[k]:spans$end[k]
      win_k <- if (spans$win_samp[k] == s$win_samp) s$win_vec else
        .make_window(spans$win_samp[k], window)
      for (i in seq_len(n_ch)) {
        psd_mat[i, ] <- psd_mat[i, ] + share[k] *
          .welch_channel(data_mat[i, idx], sr, spans$win_samp[k],
                         spans$step[k], win_k, s$n_fft_w)
      }
    }

    if (length(bad_ch) > 0L) psd_mat[bad_ch, ] <- NA_real_

    ff       <- .check_freq_range(fmin, fmax, sr)
    freqs    <- s$freqs
    freq_idx <- which(freqs >= ff[1] & freqs <= ff[2])
    freqs    <- freqs[freq_idx]
    psd_mat  <- psd_mat[, freq_idx, drop = FALSE]

    return(structure(
      list(
        power         = psd_mat,
        amplitude     = sqrt(psd_mat),
        phase         = NULL,
        frequencies   = freqs,
        channels      = chan_names,
        sampling_rate = sr,
        method        = "welch",
        input_class   = input_class,
        n_fft         = s$n_fft_w,
        window_type   = window,
        window_length = s$win_samp / sr,
        overlap       = overlap,
        n_segments    = n_seg,
        average       = average,
        per_epoch     = FALSE,
        epoch_power   = NULL,
        conditions    = NULL
      ),
      class = "eeg_spectrum"
    ))
  }

  # ========== DISPATCH: eeg_epochs ==========
  if (input_class == "eeg_epochs") {
    
    if (is.null(input_obj$data)) {
      stop("Epoch data not loaded. Set preload = TRUE in epoch_eeg().", call. = FALSE)
    }
    
    sr         <- input_obj$sampling_rate
    data_arr   <- input_obj$data    # [channels x samples x epochs]
    chan_names <- input_obj$channels
    n_ch       <- dim(data_arr)[1L]
    n_samp     <- dim(data_arr)[2L]
    n_ep       <- dim(data_arr)[3L]
    s      <- .welch_setup(sr, n_samp)
    bad_ch <- .find_bad_channels(data_arr, chan_names)
    if (length(bad_ch) > 0L) data_arr[bad_ch, , ] <- 0.0

    if (verbose) {
      cat("\n", strrep("=", 60), "\n", sep = "")
      cat("Welch PSD  [eeg_epochs]\n")
      cat(strrep("=", 60), "\n")
      cat("  Channels:          ", n_ch, "\n")
      cat("  Epochs:            ", n_ep, "\n")
      cat("  Samples per epoch: ", n_samp, "\n")
      cat("  Window length:     ", round(s$win_samp / sr, 4), "s (", s$win_samp, "samples)\n")
      cat("  Overlap:           ", overlap * 100, "%\n")
      cat("  Averaging:         ", average, "\n")
      cat("  Per epoch:         ", per_epoch, "\n")
      cat(strrep("=", 60), "\n\n")
    }
    
    if (per_epoch) {
      epoch_pwr <- array(0, dim = c(n_ch, s$n_half, n_ep))
      dimnames(epoch_pwr)[[1L]] <- chan_names
      
      for (ep in seq_len(n_ep)) {
        for (i in seq_len(n_ch)) {
          epoch_pwr[i, , ep] <- .welch_channel(data_arr[i, , ep], sr,
                                               s$win_samp, s$step,
                                               s$win_vec, s$n_fft_w)
        }
      }
      
      psd_mat <- apply(epoch_pwr, c(1L, 2L), mean)
      rownames(psd_mat) <- chan_names
      
    } else {
      avg_data <- apply(data_arr, c(1L, 2L), mean)   # [channels x samples]
      psd_mat  <- matrix(0, nrow = n_ch, ncol = s$n_half,
                         dimnames = list(chan_names, NULL))
      for (i in seq_len(n_ch)) {
        psd_mat[i, ] <- .welch_channel(avg_data[i, ], sr,
                                       s$win_samp, s$step, s$win_vec, s$n_fft_w)
      }
      epoch_pwr <- NULL
    }

    if (length(bad_ch) > 0L) {
      psd_mat[bad_ch, ] <- NA_real_
      if (per_epoch) epoch_pwr[bad_ch, , ] <- NA_real_
    }

    ff       <- .check_freq_range(fmin, fmax, sr)
    freqs    <- s$freqs
    freq_idx <- which(freqs >= ff[1] & freqs <= ff[2])
    freqs    <- freqs[freq_idx]
    psd_mat  <- psd_mat[, freq_idx, drop = FALSE]
    if (per_epoch) epoch_pwr <- epoch_pwr[, freq_idx, , drop = FALSE]

    return(structure(
      list(
        power         = psd_mat,
        amplitude     = sqrt(psd_mat),
        phase         = NULL,
        frequencies   = freqs,
        channels      = chan_names,
        sampling_rate = sr,
        method        = "welch",
        input_class   = input_class,
        n_fft         = s$n_fft_w,
        window_type   = window,
        window_length = s$win_samp / sr,
        overlap       = overlap,
        n_segments    = floor((n_samp - s$win_samp) / s$step) + 1L,
        average       = average,
        per_epoch     = per_epoch,
        epoch_power   = if (per_epoch) epoch_pwr else NULL,
        n_epochs      = n_ep,
        conditions    = NULL
      ),
      class = "eeg_spectrum"
    ))
  }

  # ========== DISPATCH: eeg_evoked ==========
  if (input_class == "eeg_evoked") {
    
    conditions <- input_obj$conditions
    sr         <- input_obj$sampling_rate
    chan_names <- input_obj$channels
    n_ch       <- length(chan_names)
    n_samp     <- ncol(input_obj$evoked[[1L]])
    s          <- .welch_setup(sr, n_samp)
    
    if (verbose) {
      cat("\n", strrep("=", 60), "\n", sep = "")
      cat("Welch PSD  [eeg_evoked]\n")
      cat(strrep("=", 60), "\n")
      cat("  Channels:    ", n_ch, "\n")
      cat("  Conditions:  ", paste(conditions, collapse = ", "), "\n")
      cat("  Window:      ", round(s$win_samp / sr, 4), "s, overlap", overlap * 100, "%\n")
      cat("  Averaging:   ", average, "\n")
      cat(strrep("=", 60), "\n\n")
    }
    
    psd_list <- list()
    for (cond in conditions) {
      cond_data   <- input_obj$evoked[[cond]]   # [channels x times]
      bad_ch_cond <- .find_bad_channels(cond_data, chan_names)
      if (length(bad_ch_cond) > 0L) cond_data[bad_ch_cond, ] <- 0.0

      psd_c <- matrix(0, nrow = n_ch, ncol = s$n_half,
                      dimnames = list(chan_names, NULL))
      for (i in seq_len(n_ch)) {
        psd_c[i, ] <- .welch_channel(cond_data[i, ], sr,
                                     s$win_samp, s$step, s$win_vec, s$n_fft_w)
      }

      if (length(bad_ch_cond) > 0L) psd_c[bad_ch_cond, ] <- NA_real_
      psd_list[[cond]] <- psd_c
    }

    ff       <- .check_freq_range(fmin, fmax, sr)
    freqs    <- s$freqs
    freq_idx <- which(freqs >= ff[1] & freqs <= ff[2])
    freqs    <- freqs[freq_idx]
    psd_list <- lapply(psd_list, function(m) m[, freq_idx, drop = FALSE])

    return(structure(
      list(
        power         = psd_list,
        amplitude     = lapply(psd_list, sqrt),
        phase         = NULL,
        frequencies   = freqs,
        channels      = chan_names,
        sampling_rate = sr,
        method        = "welch",
        input_class   = input_class,
        n_fft         = s$n_fft_w,
        window_type   = window,
        window_length = s$win_samp / sr,
        overlap       = overlap,
        n_segments    = floor((n_samp - s$win_samp) / s$step) + 1L,
        average       = average,
        per_epoch     = FALSE,
        epoch_power   = NULL,
        conditions    = conditions
      ),
      class = "eeg_spectrum"
    ))
  }
}


# ============================================================================
#                   MULTITAPER PSD  (eeg_multitaper)
# ============================================================================

#' Compute Multitaper Power Spectral Density of EEG Data
#'
#' Estimates the PSD using the multitaper method (Thomson, 1982). Multiple
#' orthogonal Discrete Prolate Spheroidal Sequences (DPSS / Slepian tapers)
#' are applied to the signal; the resulting periodograms are averaged (with
#' weights, see below). This approach simultaneously controls spectral leakage
#' (bias) and reduces variance without the frequency-resolution loss of simple
#' averaging.
#'
#' The tapers are periodic Slepian windows: each one is the symmetric window
#' of n + 1 points with its last point dropped, the usual form for spectra.
#' Every taper has a concentration ratio, the share of its energy that stays
#' inside the half-bandwidth W (between 0 and 1; the closer to 1, the less
#' power from other frequencies leaks in). The periodograms are averaged with
#' these ratios as weights, so a taper that leaks more counts a little less.
#' For example, with NW = 4 and a 1 s epoch at 512 Hz the seven ratios are
#' 1.000, 1.000, 1.000, 1.000, 0.999, 0.993 and 0.937, so the seventh taper
#' counts about 6 percent less than the first.
#'
#' The key parameter is \code{time_bandwidth} (NW): larger values give more
#' spectral smoothing but coarser frequency resolution. For EEG, NW = 4
#' (7 tapers used) is a common default. The spectral half-bandwidth is
#' W = NW * Fs / n Hz, where n is the number of samples in one segment (or
#' epoch): W is NW divided by the segment length in seconds. A wave at
#' frequency f is spread over f - W to f + W, so frequencies closer together
#' than about 2W cannot be told apart. With NW = 4, a 2 s segment gives
#' W = 2 Hz and a 1 s epoch gives W = 4 Hz.
#'
#' For 'eeg' input the signal is divided into segments of length
#' \code{segment_length} seconds (with \code{overlap}) and multitaper PSD
#' is computed per segment then averaged. For 'eeg_epochs' input multitaper
#' PSD is computed on the full epoch (no segmentation).
#'
#' Epochs: two ways. For 'eeg_epochs' input the \code{per_epoch} argument
#' chooses between two different questions:
#' \itemize{
#'   \item \code{per_epoch = TRUE} (default) makes the multitaper PSD of every
#'     epoch on its own and then averages these PSDs. Every epoch counts with
#'     its own size, whatever the moment at which a wave starts in it, so this
#'     is the total power in the epochs. It is also what other EEG software
#'     does by default for epochs, and the way to get band power from epochs.
#'   \item \code{per_epoch = FALSE} averages the epochs into one wave first and
#'     makes the PSD of that wave. Only what appears at the same moment in
#'     every epoch is left (for example a brain response locked to a
#'     stimulus). Waves that start at a different moment in each epoch cancel
#'     out, like + and -.
#' }
#' An example with 40 epochs of 2 s, each holding noise (SD 5 uV) and a 10 Hz
#' wave that starts at a random moment in each epoch: the alpha PSD (8-12 Hz)
#' is 19.83 uV^2/Hz with \code{per_epoch = TRUE} and 1.08 uV^2/Hz with
#' \code{per_epoch = FALSE}, about 5 percent. At 30-100 Hz the noise cancels
#' as well, and \code{per_epoch = FALSE} keeps about 2 percent, close to
#' 1 / 40 epochs. If the wave starts at the same moment in every epoch, both
#' ways give about the same (19.97 and 19.79 uV^2/Hz). Use
#' \code{per_epoch = FALSE} only when the part that is locked in time is what
#' you want: for epochs of resting data, or of any activity that is not locked
#' in time to the epoch, it gives a result close to the noise floor, and
#' nothing warns you.
#'
#' For 'eeg' input the result depends on \code{segment_length}. Short
#' segments (the default, 2 s) give a steady spectrum: W = NW / 2 s = 2 Hz,
#' a frequency point every 0.5 Hz, and the average over many segments changes
#' little from one recording to the next. But a peak narrower than about 2W
#' comes out lower and wider than it really is (in a test with an alpha peak
#' 2 Hz wide, the value at the top of the peak was about 40 percent too low).
#' Setting \code{segment_length} to the length of the recording (or any
#' larger value) uses one set of tapers over the whole recording, as some
#' other software does by default: W is then NW divided by the length of the
#' recording (0.067 Hz for 60 s), and peaks keep their real height on
#' average, but every value is much noisier (with 7 tapers it jumps by about
#' 40 percent from one frequency to the next). Power added up over a
#' frequency band differs much less between the two (by about 7 percent for
#' 8-12 Hz in the same test). \code{$segment_length} in the result is the
#' length that was actually used.
#'
#' Bad annotations. For 'eeg' input, every sample inside an annotation whose
#' description starts with "bad" (any case) is left out, the same way
#' \code{\link{eeg_psd_welch}} does it (see \code{reject_by_annotation}). The
#' recording is split into the clean stretches between the bad ones, segments
#' of \code{segment_length} seconds (with \code{overlap}) are laid out inside
#' each clean stretch, and every segment counts the same in the average. A
#' clean stretch shorter than one segment holds no whole segment and is not
#' used: the tapers are made for one segment length, so a shorter piece cannot
#' be analysed with them (\code{eeg_psd_welch()} can analyse a shorter piece,
#' multitaper cannot). Without a bad annotation the segments are exactly the
#' same as before. An example: 12 s at 512 Hz with a 10 Hz wave of 20 uV, noise
#' (SD 5 uV) and two movement artefacts of 0.5 s (a 3 Hz wave of 400 uV, at 4.0
#' and 5.0 s) marked "BAD_movement". The delta total (0-4 Hz) was 0.49 uV^2
#' with the marked stretches left out (the same recording without the
#' artefacts gives 0.45 uV^2) and 5610 uV^2 without leaving them out
#' (\code{reject_by_annotation = FALSE}), more than 10000 times too much.
#' Other EEG software cannot do this with multitaper at all: it stops with an
#' error when a recording has bad annotations.
#'
#' The result is a power spectral density in uV^2 per Hz, the same unit as
#' \code{\link{eeg_psd_welch}}: adding it up over all frequencies (each value
#' times the frequency step) gives back the power of the signal (the mean of
#' its squared values, after removing its mean). For example, a 10 Hz sine
#' wave of 20 uV has a power of 20^2 / 2 = 200 uV^2, and its multitaper PSD
#' adds up to 200 uV^2 at any sampling rate.
#'
#' Which channels get a spectrum. By default only the channels of type "eeg"
#' (\code{input_obj$channel_types}, see \code{\link{set_channel_types}}): the
#' eye, heart, muscle, misc and status rows are left out, because they are not
#' brain signals and would mix into every table or average made from the
#' result. Channels marked bad stay in by default, so that they can still be
#' looked at. \code{channels = "all"} gives every row. \code{channels} also
#' takes channel names (\code{c("Cz", "Pz")}), other types (\code{"eog"}) and
#' row numbers, with the same rules as the \code{channels} of
#' \code{\link{eeg_bandpass}}; names and row numbers come out in the order
#' you write them (\code{c("Cz", "C3")} gives Cz, then C3), types and
#' \code{"all"} in the order of the data table. \code{exclude} leaves channels
#' out although \code{channels} picked
#' them: \code{"bads"} stands for the channels in \code{input_obj$bads}, and
#' channel names can be given too. An example: 7 channels, C3, Cz and C4 (C4
#' marked bad), VEOG (eog), ECG (ecg), MISC1 (misc) and Status (status). The
#' default gives 3 rows (C3, Cz, C4), \code{exclude = "bads"} gives 2 (C3, Cz)
#' and \code{channels = "all"} gives all 7. An object without stored channel
#' types (built by hand) counts every channel as "eeg" except one named
#' "Status". With \code{verbose = TRUE} a message names the channels that were
#' left out.
#'
#' @param input_obj      An object of class 'eeg', 'eeg_epochs', or 'eeg_evoked'.
#' @param time_bandwidth Numeric. Time-bandwidth product NW (default: 4).
#'   Controls bias-variance trade-off. Larger values = more smoothing.
#'   Typical EEG range: 2-8.
#' @param n_tapers       Integer or NULL. Number of tapers to ask for. NULL
#'   (default) asks for floor(2 * time_bandwidth) tapers, 8 for NW = 4. With
#'   \code{low_bias = TRUE} (the default) the last of them is usually dropped,
#'   because its ratio is about 0.7 (below 0.9), so NW = 4 uses 7 tapers; with
#'   \code{low_bias = FALSE} all of them are used, each weighted by its ratio.
#'   Must be >= 1. Asking for more than floor(2 * time_bandwidth) gives a
#'   warning: the tapers after that keep less than a third of their energy
#'   inside the half-bandwidth.
#' @param segment_length Numeric. Segment length in seconds for 'eeg' input
#'   (default: 2.0). Ignored for 'eeg_epochs' and 'eeg_evoked'. A value as
#'   long as the recording, or longer, makes the whole recording one segment
#'   (see Details).
#' @param overlap        Numeric in [0, 1). Fractional overlap between segments
#'   for 'eeg' input (default: 0.5). Ignored for epochs/evoked.
#' @param per_epoch      Logical. For 'eeg_epochs': TRUE (default) computes the
#'   multitaper PSD of each epoch on its own and averages these PSDs (the
#'   individual PSDs are kept in \code{$epoch_power}); FALSE averages the
#'   epochs in the time domain first and computes the PSD of the averaged
#'   wave, which keeps only what is locked in time to the epoch. See "Epochs:
#'   two ways" in Details.
#' @param fmin           Numeric. Lower frequency bound in Hz for the returned
#'   spectrum (default: 0). Must be >= 0 and less than fmax.
#' @param fmax           Numeric or NULL. Upper frequency bound in Hz. NULL
#'   (default) retains all frequencies up to the Nyquist limit. Values above
#'   Nyquist are clamped with a warning.
#' @param remove_dc      Logical. If TRUE (default), subtract the segment mean
#'   before applying tapers on every analysis segment. Prevents DC energy from
#'   leaking into adjacent low-frequency bins.
#' @param low_bias       Logical. If TRUE (default), discard any DPSS taper
#'   whose spectral concentration ratio is 0.9 or less. Higher-order tapers
#'   with low ratios leak energy from outside the target band, biasing the
#'   PSD estimate. Keeping only well-concentrated tapers reduces bias at a small
#'   variance cost (fewer tapers = slightly less averaging). The tapers that
#'   are kept are averaged with their ratios as weights.
#' @param reject_by_annotation Logical. Only used for continuous 'eeg' input.
#'   If TRUE (default), every sample covered by an annotation whose
#'   description starts with "bad" (any case, e.g. "BAD_peak" from
#'   \code{\link{annotate_amplitude}}) is left out: the segments are laid out
#'   only inside the clean stretches between those annotations, and a clean
#'   stretch shorter than one segment is not used. The annotation's channel
#'   column is ignored: a bad stretch is left out for every channel, the same
#'   rule \code{\link{eeg_psd_welch}} uses. It is an error when every sample is
#'   bad, or when no clean stretch is as long as one segment. FALSE uses every
#'   sample. See "Bad annotations" in Details.
#' @param channels       Character or numeric. Which rows get a spectrum:
#'   channel types (\code{"eeg"} (default), \code{"eog"}, ..., or \code{"all"}
#'   for every row), channel names, or row numbers. Names and types are not
#'   mixed in one call. See Details.
#' @param exclude        Character or NULL. Channels to leave out although
#'   \code{channels} picked them: channel names, and \code{"bads"} for the
#'   channels in \code{input_obj$bads}. Default: nothing is left out (a channel
#'   marked bad still gets a spectrum). See Details.
#' @param verbose        Logical. Print processing summary. Default: TRUE.
#'
#' @return An object of class 'eeg_spectrum'. Output units are uV^2/Hz.
#'   \code{$phase} is NULL. Additional fields: \code{$time_bandwidth},
#'   \code{$n_tapers}, \code{$segment_length} (for 'eeg' input).
#'
#' @references
#'   Thomson, D. J. (1982). Spectrum estimation and harmonic analysis.
#'   \emph{Proc. IEEE}, 70, 1055--1096.
#'
#'   Slepian, D. (1978). Prolate spheroidal wave functions, Fourier analysis,
#'   and uncertainty V. \emph{Bell Syst. Tech. J.}, 57, 1371--1430.
#'
#' @examples
#' \dontrun{
#'   # Default: NW = 4, 8 tapers asked for, 7 used (low_bias = TRUE)
#'   psd <- eeg_multitaper(eeg)
#'
#'   # More smoothing (wider half-bandwidth)
#'   psd <- eeg_multitaper(eeg, time_bandwidth = 6)
#'
#'   # Epochs: the PSD of each epoch, then the average (the default)
#'   psd <- eeg_multitaper(epochs)
#'
#'   # Epochs: the PSD of the averaged wave, only what is locked in time
#'   psd_locked <- eeg_multitaper(epochs, per_epoch = FALSE)
#'
#'   # Continuous EEG: stretches marked "bad" are left out (the default); use
#'   # every sample, also inside the "bad" annotations
#'   psd_all <- eeg_multitaper(eeg, reject_by_annotation = FALSE)
#' }
#'
#' @seealso \code{\link{eeg_fft}}, \code{\link{eeg_psd_welch}},
#'   \code{\link{eeg_band_power}}
#' @export
eeg_multitaper <- function(input_obj,
                           time_bandwidth = 4,
                           n_tapers       = NULL,
                           segment_length = 2.0,
                           overlap        = 0.5,
                           per_epoch      = TRUE,
                           fmin           = 0,
                           fmax           = NULL,
                           remove_dc      = TRUE,
                           low_bias       = TRUE,
                           reject_by_annotation = TRUE,
                           channels       = "eeg",
                           exclude        = character(0),
                           verbose        = TRUE) {
  
  valid_cls   <- c("eeg", "eeg_epochs", "eeg_evoked")
  input_class <- class(input_obj)[1L]
  
  # ========== INPUT VALIDATION ==========
  if (!input_class %in% valid_cls) {
    stop("Input must be one of: ", paste(valid_cls, collapse = ", "),
         ". Got: '", input_class, "'.", call. = FALSE)
  }
  
  if (!is.numeric(time_bandwidth) || time_bandwidth <= 0) {
    stop("time_bandwidth must be a positive number (e.g. 4).", call. = FALSE)
  }
  
  # Ask for floor(2 * NW) tapers; with low_bias = TRUE the last one is usually
  # dropped again (its ratio is about 0.7)
  if (is.null(n_tapers)) {
    n_tapers <- max(1L, floor(2 * time_bandwidth))
  }
  
  n_tapers <- as.integer(n_tapers)
  if (n_tapers < 1L) {
    stop("n_tapers must be a positive integer.", call. = FALSE)
  }
  
  max_tapers <- max(1L, floor(2 * time_bandwidth))
  if (n_tapers > max_tapers) {
    warning("n_tapers (", n_tapers, ") exceeds the recommended maximum ",
            "(floor(2 * time_bandwidth) = ", max_tapers, "). ",
            "Excess tapers have poor spectral concentration.", call. = FALSE)
  }
  
  if (!is.numeric(overlap) || overlap < 0 || overlap >= 1) {
    stop("overlap must be a number in [0, 1).", call. = FALSE)
  }
  
  if (!is.logical(reject_by_annotation) || length(reject_by_annotation) != 1 ||
      is.na(reject_by_annotation)) {
    stop("reject_by_annotation must be TRUE or FALSE.", call. = FALSE)
  }

  # ========== WHICH CHANNELS GET A SPECTRUM ==========
  # Only the rows of type "eeg" unless 'channels' and 'exclude' say otherwise.
  # The object is cut down here, so every branch below works on the rows that
  # are used and on nothing else (see .select_spectrum_channels()).
  input_obj <- .select_spectrum_channels(input_obj, channels, exclude,
                                         "eeg_multitaper", verbose)
  
  # ========== DISPATCH: eeg ==========
  if (input_class == "eeg") {
    
    sr         <- input_obj$sampling_rate
    data_mat   <- input_obj$data
    chan_names <- input_obj$channels
    n_ch       <- nrow(data_mat)
    n_tp       <- ncol(data_mat)
    
    win_samp <- min(round(segment_length * sr), n_tp)
    # Report the length actually used: the whole recording when it is shorter
    # than the segment length that was asked for
    segment_length <- win_samp / sr
    step     <- max(1L, round(win_samp * (1 - overlap)))

    # Samples inside a "bad..." annotation are left out (all FALSE when
    # reject_by_annotation = FALSE or there is no such annotation)
    bad_mask <- rep(FALSE, n_tp)
    if (reject_by_annotation) {
      if (is.null(input_obj$times)) input_obj$times <- (seq_len(n_tp) - 1L) / sr
      bad_mask <- .annotation_bad_mask(input_obj)
    }
    if (all(bad_mask)) {
      stop("Every sample lies inside a 'bad' annotation, so nothing is left ",
           "to analyse. Use reject_by_annotation = FALSE to keep all samples.",
           call. = FALSE)
    }

    # The segments are laid out inside each clean stretch (the same stretches
    # eeg_psd_welch() uses, from .welch_spans()), one after the other with the
    # step given by overlap, starting at the first clean sample of the stretch.
    # A clean stretch shorter than one segment holds no whole segment and is
    # not used: the tapers are made for one segment length, so a shorter piece
    # would need other tapers (eeg_psd_welch() can analyse a shorter piece with
    # the same window, multitaper cannot). Every segment counts the same in the
    # average. With no bad annotation there is one stretch from the first to
    # the last sample, and the segments are exactly those of
    # seq(1, n_tp - win_samp + 1, by = step).
    spans    <- .welch_spans(bad_mask, win_samp, step)
    long     <- (spans$end - spans$start + 1L) >= win_samp
    if (!any(long)) {
      stop("No clean stretch is as long as one segment (", segment_length,
           " s), so no segment fits between the 'bad' annotations. Use a ",
           "shorter segment_length, or reject_by_annotation = FALSE to keep ",
           "all samples.", call. = FALSE)
    }
    starts   <- unlist(Map(function(first, n_seg) first + step * (seq_len(n_seg) - 1L),
                           spans$start[long], spans$n_seg[long]))
    n_half   <- floor(win_samp / 2L) + 1L
    freqs    <- .rfft_freqs(win_samp, sr)
    mt           <- .mtaper_windows(win_samp, time_bandwidth, n_tapers, low_bias)
    tapers       <- mt$tapers
    weights      <- mt$weights
    n_tapers_req <- n_tapers
    n_tapers     <- ncol(tapers)
    h_bw   <- round(time_bandwidth / win_samp * sr, 3)
    bad_ch <- .find_bad_channels(data_mat[, !bad_mask, drop = FALSE], chan_names)
    if (length(bad_ch) > 0L) data_mat[bad_ch, ] <- 0.0

    if (verbose) {
      cat("\n", strrep("=", 60), "\n", sep = "")
      cat("Multitaper PSD  [eeg]\n")
      cat(strrep("=", 60), "\n")
      cat("  Channels:          ", n_ch, "\n")
      cat("  Signal length:     ", n_tp, "samples (", round(n_tp / sr, 2), "s)\n")
      cat("  Time-bandwidth NW: ", time_bandwidth, "\n")
      cat("  Tapers requested:  ", n_tapers_req, "\n")
      cat("  Tapers kept:       ", n_tapers,
          if (low_bias) "(low_bias: ratio > 0.9)" else "", "\n")
      cat("  Spectral half-bw:  +-", h_bw, "Hz\n")
      cat("  Segment length:    ", segment_length, "s (", win_samp, "samples)\n")
      if (any(bad_mask)) {
        cat("  Bad annotations:   ", sum(bad_mask), "of", n_tp, "samples left out (",
            round(100 * mean(bad_mask), 1), "%),", nrow(spans), "clean stretch(es)\n")
        if (any(!long)) {
          cat("  Short stretches:   ", sum(!long), "shorter than one segment, not used (",
              sum(spans$end[!long] - spans$start[!long] + 1L), "samples)\n")
        }
      }
      cat("  Segments:          ", length(starts), "\n")
      cat("  Freq. resolution:  ", round(sr / win_samp, 4), "Hz\n")
      cat(strrep("=", 60), "\n\n")
    }
    
    psd_mat <- matrix(0, nrow = n_ch, ncol = n_half,
                      dimnames = list(chan_names, NULL))
    
    for (i in seq_len(n_ch)) {
      seg_acc <- numeric(n_half)
      for (s_start in starts) {
        seg <- data_mat[i, s_start:(s_start + win_samp - 1L)]
        if (remove_dc) seg <- seg - mean(seg)
        seg_acc  <- seg_acc + .mtaper_psd(seg, sr, tapers, weights)
      }
      psd_mat[i, ] <- seg_acc / length(starts)
    }

    if (length(bad_ch) > 0L) psd_mat[bad_ch, ] <- NA_real_

    ff       <- .check_freq_range(fmin, fmax, sr)
    freq_idx <- which(freqs >= ff[1] & freqs <= ff[2])
    freqs    <- freqs[freq_idx]
    psd_mat  <- psd_mat[, freq_idx, drop = FALSE]

    return(structure(
      list(
        power          = psd_mat,
        amplitude      = sqrt(psd_mat),
        phase          = NULL,
        frequencies    = freqs,
        channels       = chan_names,
        sampling_rate  = sr,
        method         = "multitaper",
        input_class    = input_class,
        n_fft          = win_samp,
        window_type    = "dpss",
        time_bandwidth = time_bandwidth,
        n_tapers       = n_tapers,
        segment_length = segment_length,
        overlap        = overlap,
        n_segments     = length(starts),
        per_epoch      = FALSE,
        epoch_power    = NULL,
        conditions     = NULL
      ),
      class = "eeg_spectrum"
    ))
  }

  # ========== DISPATCH: eeg_epochs ==========
  if (input_class == "eeg_epochs") {
    
    if (is.null(input_obj$data)) {
      stop("Epoch data not loaded. Set preload = TRUE in epoch_eeg().", call. = FALSE)
    }
    
    sr         <- input_obj$sampling_rate
    data_arr   <- input_obj$data
    chan_names <- input_obj$channels
    n_ch       <- dim(data_arr)[1L]
    n_samp     <- dim(data_arr)[2L]
    n_ep       <- dim(data_arr)[3L]
    n_half     <- floor(n_samp / 2L) + 1L
    freqs      <- .rfft_freqs(n_samp, sr)
    mt           <- .mtaper_windows(n_samp, time_bandwidth, n_tapers, low_bias)
    tapers       <- mt$tapers
    weights      <- mt$weights
    n_tapers_req <- n_tapers
    n_tapers     <- ncol(tapers)
    bad_ch <- .find_bad_channels(data_arr, chan_names)
    if (length(bad_ch) > 0L) data_arr[bad_ch, , ] <- 0.0

    if (verbose) {
      cat("\n", strrep("=", 60), "\n", sep = "")
      cat("Multitaper PSD  [eeg_epochs]\n")
      cat(strrep("=", 60), "\n")
      cat("  Channels:          ", n_ch, "\n")
      cat("  Epochs:            ", n_ep, "\n")
      cat("  Samples per epoch: ", n_samp, "\n")
      cat("  Time-bandwidth NW: ", time_bandwidth, "\n")
      cat("  Tapers requested:  ", n_tapers_req, "\n")
      cat("  Tapers kept:       ", n_tapers,
          if (low_bias) "(low_bias: ratio > 0.9)" else "", "\n")
      cat("  Per epoch:         ", per_epoch, "\n")
      cat(strrep("=", 60), "\n\n")
    }
    
    if (per_epoch) {
      epoch_pwr <- array(0, dim = c(n_ch, n_half, n_ep))
      dimnames(epoch_pwr)[[1L]] <- chan_names
      
      for (ep in seq_len(n_ep)) {
        for (i in seq_len(n_ch)) {
          seg <- data_arr[i, , ep]
          if (remove_dc) seg <- seg - mean(seg)
          epoch_pwr[i, , ep] <- .mtaper_psd(seg, sr, tapers, weights)
        }
      }
      
      psd_mat <- apply(epoch_pwr, c(1L, 2L), mean)
      rownames(psd_mat) <- chan_names
      
    } else {
      avg_data <- apply(data_arr, c(1L, 2L), mean)
      psd_mat  <- matrix(0, nrow = n_ch, ncol = n_half,
                         dimnames = list(chan_names, NULL))
      for (i in seq_len(n_ch)) {
        sig <- avg_data[i, ]
        if (remove_dc) sig <- sig - mean(sig)
        psd_mat[i, ] <- .mtaper_psd(sig, sr, tapers, weights)
      }
      epoch_pwr <- NULL
    }

    if (length(bad_ch) > 0L) {
      psd_mat[bad_ch, ] <- NA_real_
      if (per_epoch) epoch_pwr[bad_ch, , ] <- NA_real_
    }

    ff       <- .check_freq_range(fmin, fmax, sr)
    freq_idx <- which(freqs >= ff[1] & freqs <= ff[2])
    freqs    <- freqs[freq_idx]
    psd_mat  <- psd_mat[, freq_idx, drop = FALSE]
    if (per_epoch) epoch_pwr <- epoch_pwr[, freq_idx, , drop = FALSE]

    return(structure(
      list(
        power          = psd_mat,
        amplitude      = sqrt(psd_mat),
        phase          = NULL,
        frequencies    = freqs,
        channels       = chan_names,
        sampling_rate  = sr,
        method         = "multitaper",
        input_class    = input_class,
        n_fft          = n_samp,
        window_type    = "dpss",
        time_bandwidth = time_bandwidth,
        n_tapers       = n_tapers,
        per_epoch      = per_epoch,
        epoch_power    = if (per_epoch) epoch_pwr else NULL,
        n_epochs       = n_ep,
        conditions     = NULL
      ),
      class = "eeg_spectrum"
    ))
  }

  # ========== DISPATCH: eeg_evoked ==========
  if (input_class == "eeg_evoked") {
    
    conditions <- input_obj$conditions
    sr         <- input_obj$sampling_rate
    chan_names <- input_obj$channels
    n_ch       <- length(chan_names)
    n_samp     <- ncol(input_obj$evoked[[1L]])
    n_half     <- floor(n_samp / 2L) + 1L
    freqs      <- .rfft_freqs(n_samp, sr)
    mt           <- .mtaper_windows(n_samp, time_bandwidth, n_tapers, low_bias)
    tapers       <- mt$tapers
    weights      <- mt$weights
    n_tapers_req <- n_tapers
    n_tapers     <- ncol(tapers)

    if (verbose) {
      cat("\n", strrep("=", 60), "\n", sep = "")
      cat("Multitaper PSD  [eeg_evoked]\n")
      cat(strrep("=", 60), "\n")
      cat("  Channels:          ", n_ch, "\n")
      cat("  Conditions:        ", paste(conditions, collapse = ", "), "\n")
      cat("  Time-bandwidth NW: ", time_bandwidth, "\n")
      cat("  Tapers requested:  ", n_tapers_req, "\n")
      cat("  Tapers kept:       ", n_tapers,
          if (low_bias) "(low_bias: ratio > 0.9)" else "", "\n")
      cat(strrep("=", 60), "\n\n")
    }
    
    psd_list <- list()
    for (cond in conditions) {
      cond_data   <- input_obj$evoked[[cond]]
      bad_ch_cond <- .find_bad_channels(cond_data, chan_names)
      if (length(bad_ch_cond) > 0L) cond_data[bad_ch_cond, ] <- 0.0

      psd_c <- matrix(0, nrow = n_ch, ncol = n_half,
                      dimnames = list(chan_names, NULL))
      for (i in seq_len(n_ch)) {
        sig <- cond_data[i, ]
        if (remove_dc) sig <- sig - mean(sig)
        psd_c[i, ] <- .mtaper_psd(sig, sr, tapers, weights)
      }

      if (length(bad_ch_cond) > 0L) psd_c[bad_ch_cond, ] <- NA_real_
      psd_list[[cond]] <- psd_c
    }

    ff       <- .check_freq_range(fmin, fmax, sr)
    freq_idx <- which(freqs >= ff[1] & freqs <= ff[2])
    freqs    <- freqs[freq_idx]
    psd_list <- lapply(psd_list, function(m) m[, freq_idx, drop = FALSE])

    return(structure(
      list(
        power          = psd_list,
        amplitude      = lapply(psd_list, sqrt),
        phase          = NULL,
        frequencies    = freqs,
        channels       = chan_names,
        sampling_rate  = sr,
        method         = "multitaper",
        input_class    = input_class,
        n_fft          = n_samp,
        window_type    = "dpss",
        time_bandwidth = time_bandwidth,
        n_tapers       = n_tapers,
        per_epoch      = FALSE,
        epoch_power    = NULL,
        conditions     = conditions
      ),
      class = "eeg_spectrum"
    ))
  }
}


# ============================================================================
#                        BAND POWER  (eeg_band_power)
# ============================================================================

#' Extract EEG Frequency Band Power
#'
#' Gives one number per channel for each EEG frequency band (delta, theta,
#' alpha, beta, gamma by default). Accepts either a pre-computed
#' \code{eeg_spectrum} object or a raw EEG object (in which case a Welch PSD
#' is computed internally). With \code{measure} you choose which number: the
#' total power in the band (default, in uV^2) or the average height of the
#' PSD inside the band (in uV^2/Hz). See "Total or average" below.
#'
#' Default frequency bands (the same bands that other widely used EEG software
#' uses for its band maps):
#' \itemize{
#'   \item delta: 0-4 Hz
#'   \item theta: 4-8 Hz
#'   \item alpha: 8-12 Hz
#'   \item beta:  12-30 Hz
#'   \item gamma: 30-45 Hz
#' }
#' Custom bands can be supplied as a named list of \code{c(low_hz, high_hz)} pairs.
#'
#' Default bands. Other bands are also in use: alpha 8-13 Hz, beta 13-30 Hz,
#' delta starting at 0.5 Hz and gamma going up to 100 Hz are common too. Neither
#' choice is wrong, but they give different numbers for the same recording.
#' The default bands above were chosen for two reasons. First, gamma stops at
#' 45 Hz, below the 50 Hz (or 60 Hz) hum of the mains and below most muscle
#' activity, so these do not end up in gamma. In a test on simulated EEG
#' (5 minutes, 500 Hz), gamma from 30 to 100 Hz held about 3 times the power of
#' gamma from 30 to 45 Hz (18.5 against 6.25 uV^2), and a 50 Hz hum of 3 uV, a
#' power of 3^2 / 2 = 4.5 uV^2, raised the first to 23.1 uV^2 and left the
#' second at 6.25 uV^2. Second, the numbers can be compared with those of
#' other EEG software that uses the same bands. Delta starts at 0 Hz, so very
#' slow drift in the signal counts in delta: filter the data first (see
#' \code{\link{eeg_bandpass}}) if the recording has such drift. To use the
#' other bands, give them with \code{bands} (see the last example). In the same
#' test, at Fz and O1, those other bands gave a delta total 14 to 15 percent
#' lower (0.5-4 against 0-4 Hz), an alpha total 2 to 10 percent higher (8-13
#' against 8-12 Hz) and a beta total 8 to 10 percent lower (13-30 against
#' 12-30 Hz), and the same theta total (4-8 Hz in both).
#'
#' Total or average. A PSD from \code{eeg_psd_welch()} or
#' \code{eeg_multitaper()} gives, for every frequency point, the power in a
#' 1 Hz wide piece of the spectrum at that frequency (uV^2/Hz). A band can be
#' turned into one number from these values in two ways:
#' \itemize{
#'   \item \code{measure = "total"} (default) adds the pieces up: the area
#'     under the PSD from one band edge to the other (see "Band edges"
#'     below). The unit is uV^2. It says how much power the band holds: a
#'     20 uV sine at 10 Hz has a power of 20^2 / 2 = 200 uV^2, and the alpha
#'     total is about 200 uV^2 however wide the band is made.
#'   \item \code{measure = "average"} takes the plain average of the PSD
#'     values at the frequency points strictly inside the band (a point
#'     exactly on an edge is left out). The unit stays uV^2/Hz. It says how
#'     high the PSD is, on average, inside the band. This is the number some
#'     other EEG software colours its band maps with.
#' }
#' The two answer different questions, so a total and an average cannot be
#' compared with each other. An example with 60 s of noise plus a 20 uV sine
#' at 10 Hz (Welch, frequency points 0.25 Hz apart), alpha band 8-12 Hz (the
#' default): the total is 199.6 uV^2 and the average is 53.2 uV^2/Hz. The
#' average depends on the width of the band: the same sine in a wider 8-13 Hz
#' band gives an average of 42.0 uV^2/Hz (the same power shared over more Hz),
#' while the total stays near 200 uV^2 (199.7). With noise alone (a flat PSD)
#' it is the other way round: the averages of all bands are about the same,
#' and the total of a wide band is larger (beta, 18 Hz wide, holds about 4.5
#' times the total of theta, 4 Hz wide).
#'
#' Average x band width is roughly the total: very close for a flat PSD, and a
#' little higher for a sharp peak (213 instead of 200 uV^2 in the example
#' above), because the 15 points strictly inside 8-12 Hz cover only
#' 15 x 0.25 = 3.75 Hz, not 4 Hz.
#'
#' Band edges. The PSD has values only at fixed frequency points, for example
#' every 0.25 Hz (Welch with its default pieces of 2048 samples at 512 Hz) or
#' every 1 Hz (the same pieces at 2048 Hz). A band edge often falls between
#' two points. For the total, each point stands for the stretch of
#' frequencies around it (from half way to the point below to half way to the
#' point above), and the band adds up, for every point, its PSD value x the
#' part of its stretch that lies inside the band. An example with points
#' every 1.25 Hz and the theta band 4-8 Hz: the point at 3.75 Hz stands for
#' 3.125-4.375 Hz, of which 0.375 Hz lies inside theta; the points at 5 and
#' 6.25 Hz count fully (1.25 Hz each); the point at 7.5 Hz stands for
#' 6.875-8.125 Hz, of which 1.125 Hz lies inside; together 4 Hz, the whole
#' band. Adding up only from the first point inside the band (5 Hz) to the
#' last one (7.5 Hz) would cover 5-7.5 Hz and lose the rest: with a flat PSD
#' of 1 uV^2/Hz, theta would come out 2.5 instead of 4 uV^2. Bands that touch
#' (theta 4-8 and alpha 8-12 Hz) share the stretch at their common edge, so
#' no frequency is lost and none is counted twice. When both edges of a band
#' sit exactly on frequency points, the total is the same as the area made of
#' trapezoids between neighbouring points. A band reaching past the last
#' frequency of the PSD (for example gamma up to 45 Hz when the sampling
#' rate is 64 Hz, so the PSD ends at 32 Hz) is counted only up to that last
#' frequency.
#'
#' With the default bands (edges at 0, 4, 8, 12, 30 and 45 Hz) and the default
#' Welch pieces (2048 samples), every band edge sits on a frequency point at
#' 256, 512, 1024 and 2048 Hz (the points are then 0.125, 0.25, 0.5 and 1 Hz
#' apart). At other sampling rates, for example 500 Hz (points 0.244 Hz
#' apart), some edges fall between two points and are counted as described
#' above. Longer pieces put the points closer together:
#' \code{eeg_band_power(eeg, window_length = 4)} gives points every 0.25 Hz.
#'
#' Method "fft". \code{eeg_fft()} gives, at each frequency point, the power
#' of the wave there (uV^2): a 20 uV sine reads 200 uV^2 at its frequency,
#' however long the recording is. These values are not power per Hz, so they
#' cannot be added up over a band as they are: multiplied by the Hz each
#' point stands for, the same sine would give an alpha total of 75, 30 and
#' 7.5 uV^2 for recordings of 4, 10 and 40 s (with the default "hann" window)
#' instead of 200 uV^2, because the points come closer together as the
#' recording gets longer. With \code{method = "fft"} the values are
#' therefore turned into power per Hz first, from the same single FFT of the
#' whole recording (the "density" scaling of SciPy's periodogram), and the
#' alpha total is 200 uV^2 at every length. \code{eeg_fft()} itself still
#' gives the power at each point; its options (\code{window}, \code{n_fft},
#' \code{remove_dc}, \code{per_epoch}) can be given through \code{...}. Because the whole
#' recording is one piece, nothing is averaged: for noise-like signals the
#' numbers vary more than with Welch, which averages many pieces. A spectrum
#' already made with \code{eeg_fft()} is not accepted (it stops with a
#' message): it does not record how many real samples went into it, so it
#' cannot be turned into power per Hz.
#'
#' Epochs. For 'eeg_epochs' input the band power is worked out from the
#' spectrum of each epoch, and these spectra are then averaged
#' (\code{per_epoch = TRUE}), with every method ("welch", "multitaper" and
#' "fft"; \code{eeg_fft()} has \code{per_epoch = FALSE} as its own default
#' because of the phase, but here it is set to TRUE). This is the total power
#' in the epochs. Averaging the epochs into one wave first
#' (\code{per_epoch = FALSE}, given through \code{...}) keeps only what is
#' locked in time to the epoch: waves that start at a different moment in each
#' epoch, such as alpha in resting data, cancel out, and the band power comes
#' out close to the noise floor, with no warning. In a test with 40 epochs of
#' 2 s, each holding noise and a 10 Hz wave that starts at a random moment, the
#' alpha total (8-12 Hz) at one channel was 71.8 uV^2 with
#' \code{per_epoch = TRUE} and 3.9 uV^2 with \code{per_epoch = FALSE}. A
#' spectrum that was already made keeps the choice that was made when it was
#' computed. See "Epochs: two ways" in \code{\link{eeg_psd_welch}}.
#'
#' Bad annotations. For continuous 'eeg' input, samples inside an annotation
#' whose description starts with "bad" (any case) are left out with the
#' methods "welch" and "multitaper" (\code{reject_by_annotation = TRUE}, which
#' can be given through \code{...}): the recording is split into the clean
#' stretches between the bad ones and each stretch is analysed on its own. The
#' method "fft" makes one FFT of all the samples and cannot leave a stretch
#' out, so it uses every sample and gives a warning when some of them lie
#' inside "bad" annotations. In a test with 12 s at 512 Hz and two movement
#' artefacts marked "BAD_movement", the delta total (0-4 Hz) was 0.5 uV^2 with
#' "welch" and 0.49 uV^2 with "multitaper" (0.45 uV^2 for the same recording
#' without the artefacts), and 12778 uV^2 with "fft". A spectrum that was
#' already made keeps what was done when it was computed.
#'
#' Relative power. With \code{relative = TRUE} the function gives, for each
#' band, its share of the power: the total of the band divided by another
#' total. Which other total is chosen with \code{relative_to}, and the two
#' choices give different numbers. An example with made-up round numbers (one
#' channel; how much of all the power sits in each place, out of 100):
#' \tabular{lr}{
#'   delta (0-4 Hz) \tab 20 \cr
#'   theta (4-8 Hz) \tab 6 \cr
#'   alpha (8-12 Hz) \tab 47 \cr
#'   beta (12-30 Hz) \tab 8 \cr
#'   gamma (30-45 Hz) \tab 4 \cr
#'   above 45 Hz \tab 15 \cr
#' }
#' \itemize{
#'   \item \code{relative_to = "bands"} (default) adds up only the bands that
#'     were asked for: 20 + 6 + 47 + 8 + 4 = 85. It then divides alpha by that:
#'     47 / 85 = about 0.55.
#'   \item \code{relative_to = "spectrum"} divides by everything, including
#'     the 15 that sit outside the bands: 47 / 100 = 0.47. This is how some
#'     other EEG software works out its relative band power (small differences
#'     remain, because that software adds up only the frequency points strictly
#'     inside a band).
#' }
#' Neither is wrong. They just divide by different totals. What follows from
#' that:
#' \enumerate{
#'   \item With \code{"bands"} the shares always add up to 1. With
#'     \code{"spectrum"} they add up to less (0.85 in the example), because
#'     the power outside the bands is part of the total but is never given to
#'     any band. If the bands cover the whole spectrum, nothing lies outside
#'     and both choices give the same numbers.
#'   \item With \code{"bands"} the total depends on which bands you ask for. If
#'     you ask for only alpha and beta, alpha becomes 47 / (47 + 8) = 0.85.
#'     With \code{"spectrum"} alpha stays 0.47 whichever bands you ask for.
#'   \item Power outside the bands, with the default bands the power above
#'     45 Hz (for example the 50 Hz hum of the mains, or muscle activity), is
#'     left out of the total with \code{"bands"} and is part of it with
#'     \code{"spectrum"}. In a test on simulated EEG, adding a 50 Hz hum of
#'     3 uV left alpha at O1 at 0.555 with \code{"bands"}, and moved it from
#'     0.469 to 0.457 with \code{"spectrum"}.
#'   \item Slow drift in the signal (for example in a recording that was not
#'     filtered) puts power near 0 Hz. With the default bands delta starts at
#'     0 Hz, so the drift counts in delta with both choices, and every other
#'     share gets smaller: in a test with a 40 uV drift at 0.1 Hz, alpha at O1
#'     went from 0.555 to 0.302 with \code{"bands"} and from 0.469 to 0.275
#'     with \code{"spectrum"}. A high-pass filter before the spectrum is
#'     computed takes most of such drift away. If delta starts higher, as in
#'     the bands that were the default before (delta 0.5-4, theta 4-8, alpha
#'     8-13, beta 13-30, gamma 30-100 Hz), \code{"bands"} leaves the drift out
#'     of the total, so alpha moved only from 0.54 to 0.52 in the same test,
#'     while \code{"spectrum"} still counts it and alpha dropped from 0.48 to
#'     0.28.
#'   \item With \code{"bands"}, bands that overlap (for example alpha 8-12 Hz
#'     and upper alpha 10-12 Hz) are counted twice in the total, so every
#'     share comes out too small. The function then gives a warning that names
#'     the bands. Bands that only touch (4-8 Hz and 8-12 Hz) are fine. With
#'     \code{"spectrum"} overlap does no harm, because every band is divided by
#'     the same total.
#' }
#' "The whole spectrum" runs from the first to the last frequency in the
#' spectrum. With the default Welch spectrum that is from 0 Hz up to half the
#' sampling rate (250 Hz for a 500 Hz recording), so anything high up, such as
#' muscle activity or amplifier noise, is part of the total. If the spectrum
#' was limited with \code{fmin} and \code{fmax} (for example \code{fmax = 45}),
#' only that range counts, and the shares are shares of the power between
#' \code{fmin} and \code{fmax}. A missing value anywhere in the spectrum of a
#' channel makes the total of that channel, and so all its shares, missing.
#'
#' Which one to use. Use \code{"bands"} (the default, and what the function
#' always did) when the question is how the power inside the bands is split
#' between them. Use \code{"spectrum"} when you want each band's share of all
#' the power, for example to compare with numbers made that way by other EEG
#' software. \code{relative_to} is used only together with
#' \code{relative = TRUE}; given without it, the function warns and gives the
#' totals in uV^2.
#'
#' Which channels. A raw 'eeg', 'eeg_epochs' or 'eeg_evoked' object gets a
#' row for the channels of type "eeg" only (\code{input_obj$channel_types}, see
#' \code{\link{set_channel_types}}), because the eye, heart, muscle, misc and
#' status rows are not brain signals and spoil any average or map made from
#' the table: in a test with three brain channels and a trigger row of 0 and
#' 255, the delta total was 0.2 to 0.3 uV^2 in the brain channels and 15400
#' uV^2 in the trigger row. Channels marked bad stay in by default.
#' \code{channels = "all"} gives every row; \code{channels} also takes channel
#' names, other types and row numbers, and \code{exclude = "bads"} leaves out
#' the channels in \code{input_obj$bads} (see \code{\link{eeg_psd_welch}} for
#' the rules). Both are handed to the function that makes the spectrum, so
#' they have no effect on an \code{eeg_spectrum} given as input (the function
#' warns): choose the channels when that spectrum is made.
#'
#' @param input_obj An \code{eeg_spectrum} object (output of
#'   \code{eeg_psd_welch()} or \code{eeg_multitaper()}; not of
#'   \code{eeg_fft()}, see "Method fft" in Details), or a raw 'eeg',
#'   'eeg_epochs', or 'eeg_evoked' object.
#' @param bands A named list where each element is \code{c(low_hz, high_hz)}.
#'   Defaults to the five bands delta 0-4, theta 4-8, alpha 8-12, beta 12-30 and
#'   gamma 30-45 Hz (see "Default bands" in Details). Custom example:
#'   \code{list(low_alpha = c(8, 10), high_alpha = c(10, 12))}.
#' @param method  Character. Method used when \code{input_obj} is a raw EEG
#'   object: "welch" (default), "fft", or "multitaper". Ignored when
#'   \code{input_obj} is already an \code{eeg_spectrum}. "fft" uses one FFT
#'   of the whole recording, turned into power per Hz (see "Method fft" in
#'   Details).
#' @param relative Logical. If TRUE, return relative band power: the total of
#'   each band divided by another total, chosen with \code{relative_to} (by
#'   default the sum of the totals of all requested bands). Works with
#'   \code{measure = "total"} only. Default: FALSE (absolute power in uV^2).
#' @param verbose  Logical. Print a band power summary table. Default: TRUE.
#' @param measure  Character. Which number to give for each band:
#'   "total" (default) - the total power in the band, in uV^2 (the area under
#'   the PSD between the band edges); "average" - the average height of the
#'   PSD at the frequency points strictly inside the band, in uV^2/Hz. See
#'   "Total or average" and "Band edges" in Details. With "average", a band
#'   with no frequency point strictly inside it gives NA; with "total", only
#'   a band that lies completely outside the frequencies of the PSD gives NA.
#' @param relative_to Character, used only with \code{relative = TRUE}. What
#'   the total of each band is divided by: "bands" (default) - the sum of the
#'   totals of all requested bands, so the shares add up to 1; "spectrum" - the
#'   total power of the whole spectrum, from its first to its last frequency
#'   (the power outside the bands counts too), so the shares add up to less
#'   than 1 whenever some power lies outside the bands. With "bands", bands that
#'   overlap give a warning, because the overlapping part is counted twice.
#'   Given without \code{relative = TRUE} it is ignored, with a warning. See
#'   "Relative power" in Details, with an example and what follows from the
#'   choice.
#' @param channels Character or numeric. Which rows get a band power: channel
#'   types (\code{"eeg"} (default), \code{"eog"}, ..., or \code{"all"} for
#'   every row), channel names, or row numbers. Names and types are not mixed
#'   in one call. Used when \code{input_obj} is a raw EEG object; ignored, with
#'   a warning, for an \code{eeg_spectrum}. See "Which channels" in Details.
#' @param exclude  Character or NULL. Channels to leave out although
#'   \code{channels} picked them: channel names, and \code{"bads"} for the
#'   channels in \code{input_obj$bads}. Default: nothing is left out (a channel
#'   marked bad still gets a row). Used and ignored like \code{channels}.
#' @param ...      Additional arguments passed to the underlying spectral
#'   function when \code{input_obj} is a raw EEG object (e.g. window_length,
#'   \code{per_epoch} for epochs: TRUE by default, see "Epochs" in Details, or
#'   \code{reject_by_annotation} for continuous data with "welch" and
#'   "multitaper": TRUE by default, see "Bad annotations" in Details).
#'
#' @return For 'eeg' and 'eeg_epochs' input (or an \code{eeg_spectrum} derived
#'   from them): a data frame with one row per channel and one column per band.
#'   For 'eeg_evoked' input: a named list of such data frames, one per condition.
#'   The numbers are in uV^2 with \code{measure = "total"}, in uV^2/Hz with
#'   \code{measure = "average"}, and shares between 0 and 1 with
#'   \code{relative = TRUE} (adding up to 1 with \code{relative_to = "bands"},
#'   to less than 1 with \code{relative_to = "spectrum"} when some power lies
#'   outside the bands).
#'
#' @examples
#' \dontrun{
#'   # From raw EEG (Welch PSD computed internally)
#'   bp <- eeg_band_power(eeg)
#'
#'   # Average height of the PSD in each band (uV^2/Hz) instead of the total
#'   bp_avg <- eeg_band_power(eeg, measure = "average")
#'
#'   # From a pre-computed spectrum
#'   psd  <- eeg_psd_welch(eeg)
#'   bp   <- eeg_band_power(psd)
#'
#'   # Epochs: band power from the spectrum of each epoch (the default), or
#'   # from the averaged wave, which keeps only what is locked in time
#'   bp_ep     <- eeg_band_power(epochs)
#'   bp_locked <- eeg_band_power(epochs, per_epoch = FALSE)
#'
#'   # Relative band power: each band's share of the sum of the bands asked for
#'   # (the shares add up to 1)
#'   bp_rel <- eeg_band_power(eeg, relative = TRUE)
#'
#'   # Relative band power as a share of ALL the power in the spectrum (the
#'   # power above 45 Hz counts in the total, so the shares add up to less
#'   # than 1)
#'   bp_rel_all <- eeg_band_power(eeg, relative = TRUE, relative_to = "spectrum")
#'
#'   # Custom bands
#'   bp_custom <- eeg_band_power(eeg,
#'     bands = list(low_alpha = c(8, 10), high_alpha = c(10, 12)))
#'
#'   # The other common bands: delta from 0.5 Hz, alpha 8-13 Hz, beta 13-30 Hz
#'   # and gamma up to 100 Hz (gamma then also holds the 50 or 60 Hz hum of
#'   # the mains and muscle activity, see "Default bands" in Details)
#'   bands_wide <- list(delta = c(0.5, 4), theta = c(4, 8), alpha = c(8, 13),
#'                      beta = c(13, 30), gamma = c(30, 100))
#'   bp_wide <- eeg_band_power(eeg, bands = bands_wide)
#'
#'   # Channels: by default only the brain channels (type "eeg") get a row.
#'   # Leave out the ones marked bad as well, or keep every row
#'   bp_good <- eeg_band_power(eeg, exclude = "bads")
#'   bp_all  <- eeg_band_power(eeg, channels = "all")
#' }
#'
#' @seealso \code{\link{eeg_fft}}, \code{\link{eeg_psd_welch}},
#'   \code{\link{eeg_multitaper}}
#' @export
eeg_band_power <- function(input_obj,
                           bands = list(
                             delta = c(0,    4),
                             theta = c(4,    8),
                             alpha = c(8,   12),
                             beta  = c(12,  30),
                             gamma = c(30,  45)),
                           method   = c("welch", "fft", "multitaper"),
                           relative = FALSE,
                           verbose  = TRUE,
                           measure  = c("total", "average"),
                           relative_to = c("bands", "spectrum"),
                           channels = "eeg",
                           exclude  = character(0),
                           ...) {
  
  # Did the caller write relative_to themselves? Asked before match.arg(),
  # because missing() no longer tells once the argument has been reassigned.
  relative_to_given <- !missing(relative_to)
  # Same for channels / exclude: they choose the channels of a spectrum that
  # is made here, so they mean nothing for a spectrum that is already made.
  channels_given <- !missing(channels) || !missing(exclude)
  
  method      <- match.arg(method)
  measure     <- match.arg(measure)
  relative_to <- match.arg(relative_to)
  valid_raw   <- c("eeg", "eeg_epochs", "eeg_evoked")
  input_class <- class(input_obj)[1L]
  
  # ========== INPUT VALIDATION ==========
  if (!input_class %in% c("eeg_spectrum", valid_raw)) {
    stop("Input must be an 'eeg_spectrum' object or one of: ",
         paste(valid_raw, collapse = ", "), ".", call. = FALSE)
  }
  
  # A spectrum made with eeg_fft() holds the power at each frequency point
  # (uV^2), not power per Hz, so it cannot be added up over a band. It does
  # not record how many real samples went into it (zeros may have been added
  # with n_fft), so it cannot be turned into power per Hz here either.
  if (input_class == "eeg_spectrum" && identical(input_obj$method, "fft")) {
    stop("This spectrum was made with eeg_fft(): its values are the power at ",
         "each frequency point (uV^2), not power per Hz, so they cannot be ",
         "added up over a band. Give the EEG data itself with ",
         "method = \"fft\", or a spectrum from eeg_psd_welch() or ",
         "eeg_multitaper().", call. = FALSE)
  }

  if (!is.list(bands) || length(bands) == 0) {
    stop("bands must be a non-empty named list of c(low_hz, high_hz) pairs.",
         call. = FALSE)
  }
  
  for (nm in names(bands)) {
    b <- bands[[nm]]
    if (length(b) != 2L || !is.numeric(b) || b[1L] >= b[2L] || any(b < 0)) {
      stop("Band '", nm, "' must be c(low_hz, high_hz) with 0 <= low < high.",
           call. = FALSE)
    }
  }

  # Relative power is each band's share of a total power; shares of averages
  # (uV^2/Hz) would weigh narrow bands up, so they are not offered.
  if (isTRUE(relative) && measure == "average") {
    stop("relative = TRUE needs measure = \"total\": the shares are made ",
         "from the total power of each band.", call. = FALSE)
  }
  
  # ========== RELATIVE POWER: WHAT IS EACH BAND DIVIDED BY? ==========
  # A relative band power is the total of a band divided by another total.
  # relative_to says which other total:
  #   "bands"    (default) the sum of the totals of the bands that were asked
  #              for. The shares of the bands always add up to 1.
  #   "spectrum" the total power of the whole spectrum, from its first to its
  #              last frequency (the power outside the bands counts too). The
  #              shares add up to less than 1 when some power lies outside the
  #              bands.
  # Example with made-up round numbers (how much of all the power of one
  # channel sits in each place, out of 100):
  #   delta 20 | theta 6 | alpha 47 | beta 8 | gamma 4 | above 45 Hz 15
  #   "bands":    20 + 6 + 47 + 8 + 4 = 85, alpha = 47 / 85  = about 0.55
  #   "spectrum": the total is 100,         alpha = 47 / 100 = 0.47
  # Neither is wrong, they divide by different totals. What follows from it:
  #   - "bands": the total depends on which bands are asked for. Only alpha
  #     and beta: alpha = 47 / (47 + 8) = 0.85. "spectrum": alpha stays 0.47
  #     whichever bands are asked for.
  #   - Power outside the bands (with the default bands: above 45 Hz, for
  #     example the 50 Hz hum of the mains or muscle activity). "bands" leaves
  #     it out of the total, "spectrum" counts it: a 50 Hz hum of 3 uV left
  #     alpha at 0.555 with "bands" and moved it from 0.469 to 0.457 with
  #     "spectrum".
  #   - Slow drift puts power near 0 Hz. The default delta starts at 0 Hz, so
  #     the drift counts in delta with both choices and the other shares get
  #     smaller (alpha 0.555 to 0.302 with "bands", 0.469 to 0.275 with
  #     "spectrum", with a 40 uV drift at 0.1 Hz). If delta starts higher
  #     (the bands used before this: delta 0.5-4 ... gamma 30-100 Hz),
  #     "bands" leaves the drift out (alpha 0.54 to 0.52) and "spectrum"
  #     counts it (0.48 to 0.28).
  #   - "bands": bands that overlap (alpha 8-12 Hz and upper alpha 10-12 Hz)
  #     are counted twice in the total, see the warning below. "spectrum":
  #     overlap does no harm, every band is divided by the same total.
  # relative_to only matters together with relative = TRUE; asked for without
  # it, nothing changes, so say so instead of staying silent (the numbers
  # would be the totals in uV^2 and not the shares the caller may expect).
  if (relative_to_given && !isTRUE(relative)) {
    warning("relative_to is only used with relative = TRUE, so it is ignored ",
            "here: the numbers are totals in uV^2, not shares.", call. = FALSE)
  }

  # With "bands", bands that overlap make the total too big: the overlapping
  # part is counted once for each band it lies in, so every share comes out too
  # small and no longer means "part of the power in the bands". Bands that only
  # touch (4-8 Hz and 8-12 Hz, as in the default bands) do not overlap. The
  # warning names the bands, and says what to do.
  if (isTRUE(relative) && relative_to == "bands" && length(bands) > 1L) {
    band_lows  <- vapply(bands, function(b) b[1L], numeric(1L))
    band_highs <- vapply(bands, function(b) b[2L], numeric(1L))
    # bands i and j overlap when each one starts before the other one ends
    clash <- outer(band_lows, band_highs, "<") & outer(band_highs, band_lows, ">")
    clash[lower.tri(clash, diag = TRUE)] <- FALSE   # each pair once, not itself
    clash_at <- which(clash, arr.ind = TRUE)
    if (nrow(clash_at) > 0L) {
      describe <- function(k) {
        paste0(names(bands)[k], " (", band_lows[k], "-", band_highs[k], " Hz)")
      }
      pairs_text <- paste0(describe(clash_at[, 1L]), " and ",
                           describe(clash_at[, 2L]), collapse = "; ")
      warning("These bands overlap: ", pairs_text, ". With relative_to = ",
              "\"bands\" each band is divided by the sum of all the bands, ",
              "so the overlapping part is counted twice in that sum and every ",
              "share comes out too small. Use bands that do not overlap, or ",
              "relative_to = \"spectrum\" (each band is then divided by the ",
              "power of the whole spectrum, so overlap does no harm).",
              call. = FALSE)
    }
  }

  # ========== COMPUTE SPECTRUM IF GIVEN RAW INPUT ==========
  # For epochs, band power is worked out from the spectrum of each epoch, then
  # averaged (per_epoch = TRUE): averaging the epochs into one wave first keeps
  # only what is locked in time to the epoch, and waves that start at a
  # different moment in each epoch (alpha in resting data) cancel out, so the
  # band power would come out close to the noise floor. eeg_psd_welch() and
  # eeg_multitaper() have per_epoch = TRUE as their default. eeg_fft() keeps
  # FALSE as its default (it gives the phase of the averaged wave), so for
  # method "fft" on epochs the default is set here, unless the caller gave
  # per_epoch (then the caller's value is used, for every method).
  if (input_class != "eeg_spectrum") {
    if (verbose) cat("Computing", method, "PSD for band power extraction...\n")
    dots <- list(...)
    if (method == "fft" && input_class == "eeg_epochs" &&
        !"per_epoch" %in% names(dots)) {
      dots$per_epoch <- TRUE
    }
    spectrum_obj <- switch(method,
                           welch      = eeg_psd_welch(input_obj, channels = channels,
                                                      exclude = exclude,
                                                      verbose = verbose, ...),
                           fft        = do.call(eeg_fft, c(list(input_obj,
                                                                channels = channels,
                                                                exclude = exclude,
                                                                verbose = verbose), dots)),
                           multitaper = eeg_multitaper(input_obj, channels = channels,
                                                       exclude = exclude,
                                                       verbose = verbose, ...)
    )
  } else {
    if (channels_given) {
      warning("channels and exclude choose the channels of a spectrum that is ",
              "made here, so they are ignored for a spectrum that is already ",
              "made. Choose the channels when you make it, with ",
              "eeg_psd_welch() or eeg_multitaper().", call. = FALSE)
    }
    spectrum_obj <- input_obj
  }

  # ========== METHOD "fft": FROM POWER AT EACH POINT TO POWER PER HZ ==========
  # eeg_fft() gives, at each frequency point, the power of the wave there
  # (uV^2): a 20 uV sine reads 200 uV^2 at its frequency, however long the
  # recording is. Adding up a band multiplies each value by the Hz its point
  # stands for, and that needs power per Hz (uV^2/Hz), which is what Welch
  # and multitaper give. So the values are turned into power per Hz here,
  # from the same single FFT of the whole recording (of the epoch average or
  # of each epoch with per_epoch = TRUE, of each condition): multiplied by
  # sum(w)^2 / (sampling rate x sum(w^2)), where w is the window over the
  # real samples. eeg_fft() divides by sum(w)^2 (the "spectrum" scaling of
  # SciPy's periodogram); this turns it into the "density" scaling, which
  # divides by sampling rate x sum(w^2). eeg_fft() itself is not changed.
  if (input_class != "eeg_spectrum" && method == "fft") {
    n_samp    <- switch(input_class,
                        eeg        = ncol(input_obj$data),
                        eeg_epochs = dim(input_obj$data)[2L],
                        eeg_evoked = ncol(input_obj$evoked[[1L]]))
    # eeg_fft() uses only the first n_fft samples when n_fft is shorter
    n_real    <- min(spectrum_obj$n_fft, n_samp)
    w         <- .make_window(n_real, spectrum_obj$window_type)
    to_per_hz <- sum(w)^2 / (spectrum_obj$sampling_rate * sum(w^2))
    if (is.list(spectrum_obj$power)) {
      spectrum_obj$power <- lapply(spectrum_obj$power, function(m) m * to_per_hz)
    } else {
      spectrum_obj$power <- spectrum_obj$power * to_per_hz
    }
  }

  freqs      <- spectrum_obj$frequencies
  band_names <- names(bands)
  
  # ========== TOTAL HELPER (measure = "total") ==========
  # The PSD has values only at fixed frequency points. Each point stands for
  # the stretch of frequencies around it: from half way to the point below
  # to half way to the point above (the first and the last point stand only
  # for the half stretch on their inner side). The total of a band adds up,
  # for every point, its PSD value x the part of its stretch that lies inside
  # the band (in Hz), so the unit is uV^2.
  # - A band edge that falls between two points is counted exactly: the
  #   point just outside the band gives the part of its stretch that is
  #   inside. (Adding up only from the first point inside the band to the
  #   last one would lose the pieces between each edge and its nearest point.)
  # - Bands that touch (4-8 and 8-12 Hz) share the stretch at their common
  #   edge, so no frequency is lost and none is counted twice.
  # - With both edges on frequency points the result equals the area made of
  #   trapezoids between neighbouring points.
  # - A band reaching past the first or last frequency is counted only up to
  #   there. NA when the band lies completely outside the frequencies.
  n_freq   <- length(freqs)
  half_way <- (freqs[-1L] + freqs[-n_freq]) / 2
  cell_lo  <- c(freqs[1L], half_way)        # where the stretch of each point starts
  cell_hi  <- c(half_way, freqs[n_freq])    # where it ends
  .integrate_band <- function(pwr_vec, f_low, f_high) {
    # Hz of each point's stretch that lies inside the band (0 or less: none)
    inside <- pmin(cell_hi, f_high) - pmax(cell_lo, f_low)
    idx    <- which(inside > 0)
    if (length(idx) == 0L) return(NA_real_)
    sum(inside[idx] * pwr_vec[idx])
  }

  # ========== AVERAGE HELPER (measure = "average") ==========
  # The plain average of the PSD values at the frequency points strictly
  # inside the band: low < f < high, so a point exactly on an edge is left
  # out (the rule other EEG software uses for its band maps). The unit stays
  # uV^2/Hz. NA when no point lies strictly inside the band.
  .average_band <- function(pwr_vec, f_low, f_high) {
    idx <- which(freqs > f_low & freqs < f_high)
    if (length(idx) == 0L) return(NA_real_)
    mean(pwr_vec[idx])
  }
  band_fun <- if (measure == "total") .integrate_band else .average_band
  
  # ========== BUILD BAND POWER DATA FRAME ==========
  .make_bp_df <- function(pwr_mat) {
    # pwr_mat: [channels x frequencies]
    bp <- data.frame(channel = rownames(pwr_mat), stringsAsFactors = FALSE)
    for (nm in band_names) {
      b       <- bands[[nm]]
      bp[[nm]] <- apply(pwr_mat, 1L, band_fun,
                        f_low = b[1L], f_high = b[2L])
    }
    
    if (relative) {
      # What every band is divided by (one number per channel), see
      # "RELATIVE POWER: WHAT IS EACH BAND DIVIDED BY?" above:
      if (relative_to == "bands") {
        # the sum of the totals of the requested bands (a band without a
        # value is left out of the sum)
        divisor <- rowSums(bp[, band_names, drop = FALSE], na.rm = TRUE)
      } else {
        # the total power of the whole spectrum: the same stretch-by-stretch
        # adding up as for a band, but from the first to the last frequency
        # point, so that every point counts, also the ones outside all the
        # bands. If the spectrum was limited with fmin / fmax, only that range
        # counts. (A missing value anywhere in the PSD makes this total, and
        # so every share of that channel, missing: the whole is then unknown.)
        divisor <- apply(pwr_mat, 1L, .integrate_band,
                         f_low = freqs[1L], f_high = freqs[n_freq])
      }
      for (nm in band_names) {
        bp[[nm]] <- bp[[nm]] / divisor
      }
    }
    bp
  }
  
  # ========== EVOKED: one data frame per condition ==========
  if (spectrum_obj$input_class == "eeg_evoked") {
    result <- lapply(spectrum_obj$conditions, function(cond) {
      .make_bp_df(spectrum_obj$power[[cond]])
    })
    names(result) <- spectrum_obj$conditions
    return(result)
  }
  
  # ========== EEG / EPOCHS: single data frame ==========
  bp_df <- .make_bp_df(spectrum_obj$power)
  
  if (verbose) {
    units <- if (relative) {
      if (relative_to == "bands") "(relative to the sum of the bands)"
      else "(relative to the whole spectrum)"
    } else if (measure == "average") "(average, uV^2/Hz)" else "(total, uV^2)"
    cat("\nBand Power Summary ", units, "\n", sep = "")
    cat(strrep("-", 60), "\n")
    print(bp_df, digits = 4)
    cat("\n")
  }
  
  invisible(bp_df)
}


# ============================================================================
#                     S3 PRINT METHOD  (print.eeg_spectrum)
# ============================================================================

#' Print Method for eeg_spectrum Objects
#'
#' Displays a formatted summary of an \code{eeg_spectrum} object, including
#' method parameters, frequency range, and spectral resolution.
#'
#' @param x   An object of class 'eeg_spectrum'.
#' @param ... Additional arguments (unused).
#' @return Invisibly returns x.
#' @export
print.eeg_spectrum <- function(x, ...) {
  cat("\n")
  cat(strrep("=", 60), "\n")
  cat("EEG Spectrum Object\n")
  cat(strrep("=", 60), "\n\n")
  
  cat("Method:            ", toupper(x$method), "\n")
  cat("Input class:       ", x$input_class, "\n")
  cat("Channels:          ", length(x$channels), "\n")
  
  n_f     <- length(x$frequencies)
  f_res   <- if (n_f > 1) round(x$frequencies[2L] - x$frequencies[1L], 4) else NA
  cat("Frequency bins:    ", n_f, "\n")
  cat("Frequency range:   ", round(min(x$frequencies), 2), "-",
      round(max(x$frequencies), 2), "Hz\n")
  cat("Freq. resolution:  ", f_res, "Hz\n")
  cat("Sampling rate:     ", x$sampling_rate, "Hz\n")
  
  if (x$method == "welch") {
    cat("\nWelch parameters:\n")
    cat("  Window length:   ", x$window_length, "s\n")
    cat("  Overlap:         ", x$overlap * 100, "%\n")
    cat("  Segments:        ", x$n_segments, "\n")
    cat("  Window function: ", x$window_type, "\n")
    cat("  FFT length:      ", x$n_fft, "\n")
  } else if (x$method == "multitaper") {
    h_bw <- round(x$time_bandwidth / x$n_fft * x$sampling_rate, 3)
    cat("\nMultitaper parameters:\n")
    cat("  Time-bandwidth:  ", x$time_bandwidth, "\n")
    cat("  Tapers (K):      ", x$n_tapers, "\n")
    cat("  Half-bandwidth:  +-", h_bw, "Hz\n")
    cat("  FFT length:      ", x$n_fft, "\n")
  } else if (x$method == "fft") {
    cat("\nFFT parameters:\n")
    cat("  FFT length:      ", x$n_fft, "\n")
    cat("  Window function: ", x$window_type, "\n")
    cat("  Phase stored:    ", !is.null(x$phase), "\n")
  }
  
  if (!is.null(x$conditions)) {
    cat("\nConditions:        ", paste(x$conditions, collapse = ", "), "\n")
  }
  
  if (!is.null(x$n_epochs)) {
    cat("Epochs:            ", x$n_epochs, "\n")
    cat("Per-epoch spectra: ", x$per_epoch, "\n")
  }
  
  cat("\n")
  cat(strrep("=", 60), "\n\n")
  invisible(x)
}

# ============================================================================
# END OF FILE
# ============================================================================