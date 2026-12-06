# ============================================================================
#                          Time-Frequency Analysis
# ============================================================================
#
# A spectrum says which frequencies are in a signal. A time-frequency analysis
# also says WHEN: one number for every frequency at every moment.
#
# The usual method is the Morlet wavelet method. A wavelet is a short piece of a
# wave of one frequency that fades in and out. It is slid along the signal, and
# where the signal matches it the result is large.
#
# The user calls eeg_tfr(). It takes continuous data, epochs and averaged data.
# It rests on two internal helpers: .morlet_wavelets(), which makes the
# wavelets, and .convolve_wavelets(), which slides them along the signal. For
# epochs, .tfr_epochs() averages over the trials. Averaged data goes through it
# too, with each condition counting as a single trial. It leaves the sliding to
# .tfr_group(), which does the same as .convolve_wavelets() for a group of
# trials of one channel, but keeps only the sums that the average needs, so that
# it is faster and uses less memory.
#
# A second method, multitaper, looks at every moment through several differently
# shaped windows ("tapers") and puts what they give together. Its wavelets are
# made by .multitaper_wavelets(), and .tfr_wavelets() hands eeg_tfr() those of
# either method in one form. Both methods take all three kinds of data.
#
# The result can then be given to eeg_tfr_baseline(), which compares the power
# with the power in a stretch of time called the baseline. It works on one array
# at a time through .tfr_rescale().
#
# plot() draws a result as a picture, time against frequency, with the help of
# .tfr_edges() and .tfr_colour_bar().
#
# Author: Christos Dalamarinis
# Date: Dec - 2026
# Status: Tested
# ============================================================================

# The checks on the settings that both wavelet makers take (plain comments, no
# help page). It stops with a message at the first setting that cannot be used.
.check_wavelet_args <- function(sfreq, freqs, n_cycles, zero_mean) {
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
  invisible(NULL)
}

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
  .check_wavelet_args(sfreq, freqs, n_cycles, zero_mean)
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

#' Make Multitaper Wavelets
#'
#' Builds several complex wavelets for each frequency, all of the same length:
#' a wave of that frequency multiplied by one of several Slepian windows
#' ("tapers"). The tapers have different shapes, so each wavelet looks at the
#' same stretch of signal in its own way.
#'
#' @param sfreq Numeric. The sampling rate of the signal, in Hz.
#' @param freqs Numeric vector. The frequencies to make wavelets for, in Hz,
#'   all greater than 0.
#' @param n_cycles Numeric. How long the window is, counted in cycles of its own
#'   frequency: one number for all frequencies, or one number for each. Default
#'   7.
#' @param time_bandwidth Numeric. The time-bandwidth product NW, 1.5 or more,
#'   with the same meaning as in \code{\link{eeg_multitaper}}. Default 2, which
#'   gives 3 tapers. A larger value gives more tapers and mixes a wider band of
#'   frequencies.
#' @param zero_mean Logical. If \code{TRUE} (default) the mean of each finished
#'   wavelet is taken off it.
#'
#' @return A list with two parts:
#'   \describe{
#'     \item{wavelets}{A list with one element for each taper. Each element is a
#'       list with one complex vector for each frequency, in the order of
#'       \code{freqs}, which can be given to \code{\link{.convolve_wavelets}}.}
#'     \item{ratios}{A matrix, tapers x frequencies: the concentration ratio of
#'       each taper at each frequency, a number from 0 to 1 (see
#'       \code{\link{.dpss_tapers}}).}
#'   }
#'
#' @details
#' There are \code{floor(2 * time_bandwidth - 1)} tapers, so at least 2.
#'
#' For a frequency \eqn{f} and \eqn{n} cycles the window is \eqn{n / f} seconds
#' long, and the wavelet has no samples outside it. The number of samples is
#' rounded up and can be even or odd. The wave is at the start of its cycle half
#' a window after the first sample. A window needs more than
#' \code{2 * time_bandwidth} samples.
#'
#' The frequencies that one window mixes lie in a band of about
#' \eqn{2 \cdot NW \cdot f / n}{2 * NW * f / n} Hz, where \eqn{NW} is
#' \code{time_bandwidth}: with the defaults about 5.7 Hz at 10 Hz.
#'
#' Each wavelet is scaled so that the squared sizes of its samples add up to 2.
#'
#' @keywords internal
.multitaper_wavelets <- function(sfreq, freqs, n_cycles = 7,
                                 time_bandwidth = 2, zero_mean = TRUE) {
  # ---- input checks ----
  .check_wavelet_args(sfreq, freqs, n_cycles, zero_mean)
  # below 1.5 there would be a single taper
  if (!is.numeric(time_bandwidth) || length(time_bandwidth) != 1L ||
      !is.finite(time_bandwidth) || time_bandwidth < 1.5) {
    stop("'time_bandwidth' must be one number, 1.5 or more.", call. = FALSE)
  }
  n_cycles <- rep_len(n_cycles, length(freqs))
  n_tapers <- floor(2 * time_bandwidth - 1)

  # The length of each window in samples. All are checked before any is made.
  step  <- 1 / sfreq
  n     <- ceiling((n_cycles / freqs) / step)
  short <- n <= 2 * time_bandwidth
  if (any(short)) {
    stop("The window is too short at ",
         paste(freqs[short], collapse = ", "), " Hz: it needs more than ",
         "2 * time_bandwidth = ", 2 * time_bandwidth, " samples. Use lower ",
         "frequencies, more cycles or a smaller 'time_bandwidth'.",
         call. = FALSE)
  }

  # ---- one frequency at a time: its tapers, then one wavelet for each ----
  per_freq <- lapply(seq_along(freqs), function(k) {
    f     <- freqs[k]
    t_win <- n_cycles[k] / f                    # length of the window, seconds
    t     <- (seq_len(n[k]) - 1) * step

    # The wave starts its cycle at the middle of the window.
    oscillation <- exp(2i * pi * f * (t - t_win / 2))
    # the tapers (one per row) and how well each keeps to its band
    dpss <- .dpss_tapers(n[k], time_bandwidth, n_tapers, ratios = TRUE)

    wavelets <- lapply(seq_len(n_tapers), function(m) {
      w <- oscillation * dpss$tapers[m, ]
      if (zero_mean) w <- w - mean(w)
      # Scale: the squared sizes of the samples add up to 2.
      w / (sqrt(0.5) * sqrt(sum(Mod(w)^2)))
    })
    list(wavelets = wavelets, ratios = dpss$ratios)
  })

  # ---- sorted by taper: wavelets[[taper]][[frequency]] ----
  list(
    wavelets = lapply(seq_len(n_tapers), function(m) {
      lapply(per_freq, function(one) one$wavelets[[m]])
    }),
    ratios = vapply(per_freq, function(one) one$ratios, numeric(n_tapers))
  )
}

# The wavelets of either method in one form (plain comments, no help page):
#   tapers   a list with one element for each taper, each a list with one
#            wavelet for each frequency. Morlet has a single "taper".
#   weights  a matrix, tapers x frequencies: what the squared sizes that a
#            taper gives are multiplied by before they are added up. Morlet:
#            1. Multitaper: 2 * its ratio / the sum of the ratios of that
#            frequency, so that a taper that keeps better to its frequency band
#            counts more.
.tfr_wavelets <- function(sfreq, freqs, n_cycles, method, time_bandwidth) {
  if (method == "morlet") {
    return(list(tapers  = list(.morlet_wavelets(sfreq, freqs, n_cycles)),
                weights = matrix(1, 1L, length(freqs))))
  }
  made <- .multitaper_wavelets(sfreq, freqs, n_cycles, time_bandwidth)
  list(tapers  = made$wavelets,
       weights = 2 * sweep(made$ratios, 2L, colSums(made$ratios), "/"))
}

# The length of the Fourier transform for a signal of 'n_times' samples and
# wavelets of up to 'longest' samples (plain comments, no help page). A full
# convolution is longer than the signal, so its end wraps round onto the start
# of the transform. As long as the transform holds the signal plus half of the
# longest wavelet, that end lands only on values that are not kept, because the
# kept part starts half a wavelet in. One sample less would spoil the first kept
# value of the longest wavelet. Padding with the whole wavelet, as was done
# before, gives the same values to rounding but a longer, slower transform.
.conv_size <- function(n_times, longest) {
  stats::nextn(n_times + longest %/% 2L)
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
#' The transform is as long as the signal plus half of the longest wavelet, not
#' the whole wavelet. The end of the full convolution then wraps round onto the
#' start of the transform, but only onto values that are not kept, so the kept
#' values are the same as with a longer transform, to rounding.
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
  # Long enough that the end of the convolution wraps round only onto values
  # that are not kept (see .conv_size()).
  n_fft  <- .conv_size(n_times, longest)
  padded <- matrix(0, n_fft, nrow(data))     # time points x channels
  padded[seq_len(n_times), ] <- t(data)
  X <- stats::mvfft(padded)

  keep <- seq(1L, n_times, by = decim)       # the time points that are wanted
  out  <- array(0i, dim = c(nrow(data), length(wavelets), length(keep)),
                dimnames = list(rownames(data), NULL, NULL))

  # ---- one wavelet at a time ----
  for (k in seq_along(wavelets)) {
    w <- wavelets[[k]]
    # The inverse transform needs a division by n_fft. It is done here, on the
    # one column of the wavelet, and not on the result of every channel.
    W <- stats::fft(c(w, numeric(n_fft - length(w)))) / n_fft
    # multiply the transforms (every channel by the same wavelet), then go back
    full <- stats::mvfft(X * W, inverse = TRUE)
    # The middle part of the full result lines up with the signal.
    start      <- (length(w) - 1L) %/% 2L
    out[, k, ] <- t(full[start + keep, , drop = FALSE])
  }

  out
}

# What .tfr_epochs() needs from one group of trials of one channel (plain
# comments, no help page). 'signals' is time points x trials, and 'made' holds
# the wavelets and the weights of the tapers, as .tfr_wavelets() gives them.
#
# Like .convolve_wavelets() it slides every wavelet along every trial through
# the Fourier transform, but it does not keep the values of every trial. For
# each taper it gives three matrices, frequencies x kept time points, that add
# up the trials:
#   squared  the squared sizes of the values.
#   re, im   the real and the imaginary part of the values after each is divided
#            by its own size, so that only its angle (the phase) is left.
# A value of size 0 has no angle and gives NaN, as 0 / 0 does.
#
# The transform of the trials is made once and used for every taper and
# frequency. Nothing is checked here: the data must be finite and no wavelet
# longer than the signal, and eeg_tfr() and .tfr_epochs() have seen to both.
.tfr_group <- function(signals, made, decim) {
  n_times <- nrow(signals)
  keep    <- seq(1L, n_times, by = decim)       # the time points wanted
  lens    <- lengths(made$tapers[[1L]])         # the same for every taper
  n_f     <- length(lens)
  n_fft   <- .conv_size(n_times, max(lens))

  padded <- matrix(0, n_fft, ncol(signals))     # time points x trials
  padded[seq_len(n_times), ] <- signals
  X <- stats::mvfft(padded)

  lapply(made$tapers, function(wavelets) {
    squared <- matrix(0, n_f, length(keep))
    phase_re <- squared
    phase_im <- squared
    for (k in seq_len(n_f)) {
      w <- wavelets[[k]]
      # the division that the inverse transform needs is done on the wavelet
      W    <- stats::fft(c(w, numeric(n_fft - length(w)))) / n_fft
      full <- stats::mvfft(X * W, inverse = TRUE)
      # the middle part lines up with the signal: kept time points x trials
      values <- full[(length(w) - 1L) %/% 2L + keep, , drop = FALSE]
      x_re   <- Re(values)
      x_im   <- Im(values)
      square <- x_re * x_re + x_im * x_im
      size   <- sqrt(square)
      squared[k, ]  <- rowSums(square)
      phase_re[k, ] <- rowSums(x_re / size)
      phase_im[k, ] <- rowSums(x_im / size)
    }
    list(squared = squared, re = phase_re, im = phase_im)
  })
}

# What eeg_tfr() does with epochs (plain comments, no help page).
#
# 'data' is channels x time points x trials, and 'conditions' a named list that
# holds the trial numbers of each condition. 'made' holds the wavelets and the
# weights of the tapers, as .tfr_wavelets() gives them. Every trial is analysed
# on its own, and only then are the results averaged:
#   power  the mean of the squared sizes.
#   itc    inter-trial coherence. Each value is divided by its own size, so that
#          only its angle (the phase) is left; these are averaged, and the size
#          of that average is taken. 1 means the same phase in every trial.
#
# Multitaper gives every trial one value for each taper. For the power the
# tapers are added up with their weights, as for continuous data. The ITC is
# worked out for each taper on its own and the tapers are then averaged, each
# counting the same; phases of different tapers are never averaged with each
# other. Morlet is the case of one taper with a weight of 1.
#
# Averaged data is given here too: each condition is then one "trial", so
# 'power' is the power of that average. Its 'itc' would be 1 everywhere, which
# says nothing, and eeg_tfr() throws it away.
.tfr_epochs <- function(data, chan_names, conditions, made, decim) {
  n_tp  <- dim(data)[2L]
  empty <- array(NA_real_,
                 dim = c(length(chan_names), ncol(made$weights),
                         length(seq(1L, n_tp, by = decim))),
                 dimnames = list(chan_names, NULL, NULL))
  power <- itc <- stats::setNames(rep(list(empty), length(conditions)),
                                  names(conditions))
  unusable <- character(0)
  n_tapers <- length(made$tapers)

  for (j in seq_along(conditions)) {
    trials <- conditions[[j]]
    # a group of up to 50 trials at a time, so that little memory is used
    groups <- split(trials, ceiling(seq_along(trials) / 50))
    for (i in seq_along(chan_names)) {
      # NaN or Inf in any trial of the condition: there is no average to give
      if (!all(is.finite(data[i, , trials]))) {
        unusable <- c(unusable, paste0(chan_names[i], " in condition ",
                                       names(conditions)[j]))
        next
      }
      # The sums over all trials of the condition, for each taper: the sums of
      # the groups are added up. The phases are added up before their size is
      # taken, so a taper's ITC does not depend on how the trials were grouped.
      total <- NULL
      for (group in groups) {
        # time points x trials
        got <- .tfr_group(matrix(data[i, , group], nrow = n_tp), made, decim)
        if (is.null(total)) {
          total <- got
        } else {
          for (m in seq_len(n_tapers)) {
            for (part in c("squared", "re", "im")) {
              total[[m]][[part]] <- total[[m]][[part]] + got[[m]][[part]]
            }
          }
        }
      }
      power_sum <- 0
      itc_sum   <- 0
      for (m in seq_len(n_tapers)) {
        # one weight for each frequency (a row of 'squared' is a frequency)
        power_sum <- power_sum + made$weights[m, ] * total[[m]]$squared
        itc_sum   <- itc_sum +
          sqrt(total[[m]]$re^2 + total[[m]]$im^2) / length(trials)
      }
      power[[j]][i, , ] <- power_sum / length(trials)
      itc[[j]][i, , ]   <- itc_sum / n_tapers
    }
  }

  if (length(unusable) > 0L) {
    warning("NaN or Inf in the data, so the result is NA for: ",
            paste(unusable, collapse = ", "), ".", call. = FALSE)
  }
  list(power = power, itc = itc)
}

#' Time-Frequency Analysis With Morlet Wavelets or Multitaper
#'
#' Gives the power of every channel at every frequency in \code{freqs} and at
#' every time point: not only which frequencies are in the signal, but also
#' when. For continuous data this is one result for the whole recording. For
#' epochs it is the average over the trials of each condition, together with the
#' inter-trial coherence. For averaged data it is the power of the average of
#' each condition.
#'
#' @param input_obj An object of class 'eeg' (continuous data), 'eeg_epochs'
#'   (from \code{\link{epoch_eeg}}) or 'eeg_evoked' (averaged data, from
#'   \code{\link{average_epochs}}).
#' @param freqs Numeric vector. The frequencies to analyse, in Hz, each above 0
#'   and at most half the sampling rate. There is no default.
#' @param n_cycles Numeric. The width of the Morlet wavelets, or for multitaper
#'   the length of the window, counted in cycles of their own frequency: one
#'   number for all frequencies, or one for each. Default 7. See Details.
#' @param decim Whole number. Keep only every \code{decim}-th time point of the
#'   result: points 1, 1 + \code{decim}, 1 + 2 * \code{decim}, and so on.
#'   Default 1 keeps them all.
#' @param reject_by_annotation Logical. Only used for continuous data. If
#'   \code{TRUE} (default), a value that depends on a sample inside an
#'   annotation whose description starts with "bad" (any case) is set to
#'   \code{NA}. See Details. (\code{\link{epoch_eeg}} already drops the epochs
#'   that touch a bad stretch.)
#' @param by Character. Only used for epochs. \code{"event_type"} (default)
#'   gives one average for each event type, as \code{\link{average_epochs}}
#'   does; \code{"all"} averages all trials together. Averaged data keeps the
#'   conditions it already has.
#' @param channels Character or numeric. Which rows are analysed: channel types
#'   (\code{"eeg"} (default), \code{"eog"}, ..., or \code{"all"} for every row),
#'   channel names, or row numbers. Names and types are not mixed in one call.
#' @param exclude Character or NULL. Channels to leave out although
#'   \code{channels} picked them: channel names, and \code{"bads"} for the
#'   channels in \code{input_obj$bads}. Default: nothing is left out (a channel
#'   marked bad is still analysed).
#' @param method Character. \code{"morlet"} (default) or \code{"multitaper"}.
#'   Both take all three kinds of data. See Details.
#' @param time_bandwidth Numeric or NULL. Only for \code{method =
#'   "multitaper"}: the time-bandwidth product NW, 1.5 or more, with the same
#'   meaning as in \code{\link{eeg_multitaper}}. \code{NULL} (default) means 2,
#'   which gives 3 tapers. MNE-Python's \code{time_bandwidth} is twice this
#'   number, so give half of it here: for its 4, give 2. See Details.
#' @param verbose Logical. Print a summary. Default: TRUE.
#'
#' @return An object of class 'eeg_tfr', a list with:
#'   \describe{
#'     \item{power}{For continuous data, an array, channels x frequencies x time
#'       points, with the channel names as row names. For epochs and averaged
#'       data, a list with one such array for each condition, named after the
#'       conditions.}
#'     \item{frequencies}{The frequencies in Hz, in the order given.}
#'     \item{times}{The time of each kept time point, in seconds. For epochs and
#'       averaged data it is counted from the event.}
#'     \item{channels}{The channel names.}
#'     \item{n_cycles}{The number of cycles of each frequency.}
#'     \item{sampling_rate}{The sampling rate of the recording, in Hz.}
#'     \item{decim}{The \code{decim} that was used.}
#'     \item{method}{"morlet" or "multitaper".}
#'     \item{time_bandwidth, n_tapers}{Multitaper only. The
#'       \code{time_bandwidth} that was used and the number of tapers.}
#'     \item{input_class}{"eeg", "eeg_epochs" or "eeg_evoked".}
#'     \item{itc}{Epochs only. Inter-trial coherence, a list like \code{power},
#'       with numbers from 0 to 1.}
#'     \item{conditions}{Epochs and averaged data. The condition names.}
#'     \item{n_trials}{Epochs and averaged data. The number of trials of each
#'       condition; for averaged data, the number that went into each average.}
#'   }
#'
#' @details
#' With \code{method = "morlet"}, for each frequency a Morlet wavelet, a short
#' wave that fades in and out, is slid along every channel. The power at a time
#' point is the squared size of the result there.
#'
#' \strong{Multitaper.} With \code{method = "multitaper"} each frequency has
#' several wavelets of the same length instead of one: a wave multiplied by
#' differently shaped windows, the tapers. There are
#' \code{floor(2 * time_bandwidth - 1)} of them. The squared sizes that they
#' give are added up, a taper counting more the better it keeps to its frequency
#' band, and the sum is multiplied by 2. Putting several tapers together gives
#' a less noisy result than a single window of the same length, and mixes the
#' frequencies within a band about
#' \eqn{2 \cdot NW \cdot f / n}{2 * NW * f / n} Hz wide, where \eqn{NW} is
#' \code{time_bandwidth} and \eqn{n} the number of cycles. The window is
#' \eqn{n / f} seconds long, shorter than the Morlet wavelet of the same number
#' of cycles. Because of the way the windows are cut, a value belongs to a
#' moment half a sample to one sample before its time point. For epochs the
#' power of every trial is put together from the tapers in this way. The
#' inter-trial coherence is worked out for each taper on its own, and the tapers
#' are then averaged, each counting the same. This coherence is lower than that
#' of Morlet, so do not compare the two: every second taper hardly sees a steady
#' wave at the very frequency analysed, so its phase there is mostly noise. A
#' 10 Hz wave with the same phase in every trial, with some noise, gave about
#' 0.7 at 10 Hz with the default 3 tapers, where Morlet gave 1.
#'
#' \strong{Epochs.} The power is worked out for every trial on its own and then
#' averaged over the trials of a condition. This keeps activity that starts at a
#' different point of its cycle from trial to trial, which would cancel if the
#' trials were averaged first. Only the averages are kept, not the single
#' trials.
#'
#' \strong{Baseline.} \code{eeg_tfr} applies no baseline correction. Give its
#' result to \code{\link{eeg_tfr_baseline}} for that.
#'
#' \strong{Inter-trial coherence (ITC).} For each channel, frequency and time
#' point it says how alike the phase (the point in the cycle) is across the
#' trials: 1 means the same in every trial, near 0 means spread evenly. With few
#' trials it is high by chance: random phases give about
#' \eqn{0.9 / \sqrt{n}} for \eqn{n} trials, and one trial always gives 1. So
#' compare ITC only between conditions with similar numbers of trials. It is
#' \code{NaN} where the signal is exactly zero, such as a reference channel kept
#' as zeros.
#'
#' \strong{Averaged data.} The wavelets are slid along the average itself. Only
#' what happens at the same moment after the event and at the same point of its
#' cycle in every trial survives averaging, so activity that is not locked to the
#' event in this way is largely gone. To see it, give \code{eeg_tfr} the epochs
#' instead. There is no inter-trial coherence, because there are no single trials
#' left. What is left of the noise is larger the fewer trials an average has, so
#' compare conditions with similar numbers of trials.
#'
#' \strong{Width of the wavelets.} At \eqn{f} Hz and \eqn{n} cycles the Morlet
#' wavelet is a wave under a bell curve with a standard deviation of
#' \eqn{n / (2 \pi f)} seconds. More cycles tell neighbouring frequencies apart
#' better and neighbouring moments worse. With 7 cycles a 4 Hz wavelet is about
#' 2.8 s long and a 30 Hz wavelet about 0.37 s. \code{n_cycles = freqs / 2}
#' gives every wavelet the same width in time. No wavelet may be longer than
#' the recording, an epoch or the averaged data.
#'
#' \strong{What the numbers are.} The power is not in uV^2. Each wavelet is
#' scaled so that the squared sizes of its samples add up to 2, so a wave of a
#' given size gives a larger value the more samples its wavelet has: at lower
#' frequencies, with more cycles and with a higher sampling rate. Compare values
#' between moments, channels or recordings only at the same frequency, number of
#' cycles and sampling rate. On the same noise, multitaper power is about twice
#' the Morlet power, so do not compare values of the two methods, or of
#' different \code{time_bandwidth}.
#'
#' \strong{The ends.} Within half a wavelet of the start or the end of the
#' recording, of each epoch or of an average, part of the wavelet has no signal
#' under it, so
#' those values are less reliable. They are not set to \code{NA}. Cut epochs
#' longer than the time you care about, by at least half of the longest wavelet
#' on each side (at 4 Hz with 7 cycles, 1.4 s for Morlet and 0.9 s for
#' multitaper). The data are not filtered and their mean is not taken off, so
#' data with a large offset or slow drift should be high-pass filtered first
#' (\code{\link{eeg_bandpass}}): otherwise the values at the ends can be far too
#' large.
#'
#' \strong{Bad stretches.} For continuous data with
#' \code{reject_by_annotation = TRUE} a value is \code{NA} when its wavelet
#' reaches a sample inside a bad annotation, so a low frequency (a long wavelet)
#' loses more time around a stretch than a high one.
#' All other values are what they would be without the annotation. The
#' annotation's channel column is ignored: the stretch counts for every channel.
#' An annotation of length 0, such as the "BAD_boundary" that
#' \code{\link{eeg_concatenate}} puts at a join, covers no sample, so nothing is
#' set to \code{NA} there, although wavelets that cross the join mix both sides.
#'
#' \strong{Unusable values.} In continuous data, a channel with \code{NA},
#' \code{NaN} or \code{Inf} outside the bad stretches is \code{NA} everywhere,
#' with a warning. In epochs, a channel with such a value in any trial of a
#' condition is \code{NA} for that condition, with a warning, and so is a channel
#' with such a value in the average of a condition.
#'
#' \strong{Size.} The result of continuous data holds channels x frequencies x
#' time points numbers of 8 bytes each. 64 channels, 27 frequencies and 10
#' minutes at 512 Hz are 4.2 GB. For epochs it holds twice that for each
#' condition (power and ITC), with the time points of one epoch; for averaged
#' data, once that for each condition. Use
#' \code{decim}, fewer frequencies or fewer channels to make it smaller.
#' \code{decim} only drops values after they are computed. It does not filter,
#' so a large \code{decim} can miss fast changes.
#'
#' @examples
#' \dontrun{
#'   # Power from 4 to 30 Hz, with wavelets of 7 cycles
#'   tfr <- eeg_tfr(eeg, freqs = 4:30)
#'   dim(tfr$power)                  # channels x frequencies x time points
#'
#'   # The picture of one channel: time against frequency
#'   plot(tfr, channels = "Cz")
#'
#'   # The 10 Hz power of Cz over time
#'   plot(tfr$times, tfr$power["Cz", tfr$frequencies == 10, ], type = "l")
#'
#'   # A smaller result: every 4th time point
#'   tfr <- eeg_tfr(eeg, freqs = 4:30, decim = 4)
#'
#'   # Multitaper: 3 tapers, or 7 with a wider band
#'   tfr <- eeg_tfr(eeg, freqs = 4:30, method = "multitaper")
#'   tfr <- eeg_tfr(eeg, freqs = 4:30, method = "multitaper",
#'                  time_bandwidth = 4)
#'
#'   # The same width in time at every frequency
#'   tfr <- eeg_tfr(eeg, freqs = 8:30, n_cycles = (8:30) / 2)
#'
#'   # Epochs, cut long enough for 4 Hz: one average for each event type
#'   epochs <- epoch_eeg(eeg, events = c(1, 2), tmin = -1.5, tmax = 2.5)
#'   tfr <- eeg_tfr(epochs, freqs = 4:30)
#'   tfr$conditions                            # "1" "2"
#'   dim(tfr$power[["1"]])                     # channels x frequencies x times
#'   plot(tfr$times, tfr$itc[["1"]]["Cz", tfr$frequencies == 10, ], type = "l")
#'
#'   # The same epochs with multitaper
#'   tfr_mt <- eeg_tfr(epochs, freqs = 4:30, method = "multitaper")
#'
#'   # Averaged data: the power of what is locked to the event
#'   evoked <- average_epochs(epochs)
#'   tfr <- eeg_tfr(evoked, freqs = 4:30)
#'   plot(tfr$times, tfr$power[["1"]]["Cz", tfr$frequencies == 10, ], type = "l")
#' }
#'
#' @seealso \code{\link{eeg_tfr_baseline}}, \code{\link{plot.eeg_tfr}},
#'   \code{\link{eeg_psd_welch}}, \code{\link{eeg_multitaper}},
#'   \code{\link{average_epochs}}
#' @export
eeg_tfr <- function(input_obj,
                    freqs,
                    n_cycles             = 7,
                    decim                = 1,
                    reject_by_annotation = TRUE,
                    by                   = c("event_type", "all"),
                    channels             = "eeg",
                    exclude              = character(0),
                    method               = c("morlet", "multitaper"),
                    time_bandwidth       = NULL,
                    verbose              = TRUE) {
  # ---- input checks ----
  by          <- match.arg(by)
  method      <- match.arg(method)
  input_class <- class(input_obj)[1L]
  if (!input_class %in% c("eeg", "eeg_epochs", "eeg_evoked")) {
    stop("eeg_tfr() takes continuous data (class 'eeg'), epochs (class ",
         "'eeg_epochs') or averaged data (class 'eeg_evoked'). Got: '",
         input_class, "'.", call. = FALSE)
  }
  if (input_class == "eeg_epochs" && is.null(input_obj$data)) {
    stop("Epoch data not loaded. Set preload = TRUE in epoch_eeg().",
         call. = FALSE)
  }
  if (input_class == "eeg_evoked") {
    # one matrix for each condition, all of the same size
    shapes <- lapply(input_obj$evoked, dim)
    if (length(shapes) == 0L || is.null(names(shapes)) ||
        length(unique(shapes)) != 1L || length(shapes[[1L]]) != 2L) {
      stop("The averaged data must hold in $evoked a named list with one ",
           "channels x time points matrix for each condition, all of the same ",
           "size, as average_epochs() makes it.", call. = FALSE)
    }
  }
  if (missing(freqs)) {
    stop("Give the frequencies to analyse in 'freqs', for example ",
         "freqs = 4:30.", call. = FALSE)
  }
  if (!is.numeric(decim) || length(decim) != 1L || !is.finite(decim) ||
      decim < 1 || decim != round(decim)) {
    stop("'decim' must be a whole number, 1 or more.", call. = FALSE)
  }
  if (!is.logical(reject_by_annotation) || length(reject_by_annotation) != 1L ||
      is.na(reject_by_annotation)) {
    stop("reject_by_annotation must be TRUE or FALSE.", call. = FALSE)
  }
  if (method == "morlet" && !is.null(time_bandwidth)) {
    stop("'time_bandwidth' is only used with method = \"multitaper\".",
         call. = FALSE)
  }
  if (method == "multitaper" && is.null(time_bandwidth)) time_bandwidth <- 2

  # The wavelets of each frequency (this also checks 'freqs', 'n_cycles' and
  # 'time_bandwidth')
  sr       <- input_obj$sampling_rate
  made     <- .tfr_wavelets(sr, freqs, n_cycles, method, time_bandwidth)
  # every taper of a frequency has the same length, so one set shows the lengths
  wavelets <- made$tapers[[1L]]
  if (any(freqs > sr / 2)) {
    stop("'freqs' must not go above half the sampling rate (", sr / 2,
         " Hz). Got ", max(freqs), " Hz.", call. = FALSE)
  }

  # ---- which channels ----
  input_obj  <- .select_spectrum_channels(input_obj, channels, exclude,
                                          "eeg_tfr", verbose)
  data_mat   <- input_obj$data
  # averaged data: put the matrices of the conditions behind one another, which
  # gives channels x time points x conditions, the shape that epochs have
  if (input_class == "eeg_evoked") {
    data_mat <- array(unlist(input_obj$evoked, use.names = FALSE),
                      dim = c(dim(input_obj$evoked[[1L]]),
                              length(input_obj$evoked)))
  }
  chan_names <- input_obj$channels
  n_ch       <- nrow(data_mat)
  n_tp       <- ncol(data_mat)
  n_f        <- length(freqs)
  keep       <- seq(1L, n_tp, by = decim)    # the time points of the result

  times <- input_obj$times
  if (is.null(times)) times <- (seq_len(n_tp) - 1L) / sr

  # ---- epochs and averaged data: one result for each condition ----
  # Epochs: each trial on its own, then the average of each condition.
  # Averaged data: the one signal that each condition already is.
  if (input_class != "eeg") {
    is_epochs <- input_class == "eeg_epochs"
    if (!is_epochs) {
      cond_names <- names(input_obj$evoked)
      conditions <- stats::setNames(as.list(seq_along(cond_names)), cond_names)
      # how many trials went into each average
      n_in_cond  <- input_obj$n_trials[match(cond_names, input_obj$conditions)]
    } else {
      n_trials <- dim(data_mat)[3L]
      if (by == "all") {
        conditions <- list(all = seq_len(n_trials))
      } else {
        types <- input_obj$events$type
        if (length(types) != n_trials || anyNA(types)) {
          stop("The epochs have no event type for every trial. Use ",
               "by = \"all\".", call. = FALSE)
        }
        # one group of trials for each type, in the order the types first
        # appear, as in average_epochs()
        conditions <- lapply(unique(types), function(et) which(types == et))
        names(conditions) <- as.character(unique(types))
      }
      n_in_cond <- unname(lengths(conditions))
    }

    longest <- max(lengths(wavelets))
    if (longest > n_tp) {
      stop("A wavelet of ", longest, " samples is longer than ",
           if (is_epochs) "an epoch of " else "the averaged data of ",
           n_tp, " samples. Cut longer epochs",
           if (!is_epochs) " before averaging",
           " (tmin and tmax in epoch_eeg()), or use higher frequencies or ",
           "fewer cycles.", call. = FALSE)
    }

    if (verbose) {
      # power and ITC for epochs, power only for averaged data
      size_mb <- (if (is_epochs) 16 else 8) *
        length(conditions) * n_ch * n_f * length(keep) / 1e6
      trials_text <- if (is.null(n_in_cond)) "" else
        paste0(" (", if (!is_epochs) "average of ", n_in_cond, " trials)")
      cat("\n", strrep("=", 60), "\n", sep = "")
      cat("Time-frequency, ",
          if (method == "morlet") "Morlet wavelets" else "multitaper",
          "  [", input_class, "]\n", sep = "")
      cat(strrep("=", 60), "\n")
      cat("  Channels:          ", n_ch, "\n")
      cat("  Conditions:        ",
          paste0(names(conditions), trials_text, collapse = ", "), "\n")
      cat(if (is_epochs) "  Epoch length:      " else "  Signal length:     ",
          n_tp, "samples (", round(n_tp / sr, 2), "s)\n")
      cat("  Frequencies:       ", n_f, "from", min(freqs), "to", max(freqs),
          "Hz\n")
      cat("  Longest wavelet:   ", longest, "samples (", round(longest / sr, 2),
          "s)\n")
      if (method == "multitaper") {
        cat("  Tapers:            ", length(made$tapers),
            paste0("(time_bandwidth ", time_bandwidth, ")"), "\n")
      }
      # half a wavelet; with an even number of samples, the larger half
      cat("  Less reliable:      up to",
          round(ceiling((longest - 1) / 2) / sr, 2),
          "s at each end", if (is_epochs) "of an epoch", "\n")
      cat("  Result:            ",
          if (is_epochs) "power and ITC," else "power,",
          length(conditions), "x", n_ch, "x", n_f, "x", length(keep),
          paste0("(", signif(size_mb, 3), " MB)"), "\n")
      if (!is_epochs) {
        cat("  Note:               power of the average, so only what is locked",
            "to the event\n")
      }
      cat(strrep("=", 60), "\n\n")
    }

    res <- .tfr_epochs(data_mat, chan_names, conditions, made, decim)

    out <- structure(
      list(
        power         = res$power,
        frequencies   = freqs,
        times         = times[keep],
        channels      = chan_names,
        n_cycles      = rep_len(n_cycles, n_f),
        sampling_rate = sr,
        decim         = decim,
        method        = method,
        input_class   = input_class,
        itc           = res$itc,
        conditions    = names(conditions),
        n_trials      = n_in_cond
      ),
      class = "eeg_tfr"
    )
    # an average is a single signal: there is nothing to compare phases between
    if (!is_epochs) out$itc <- NULL
    if (method == "multitaper") {
      out$time_bandwidth <- time_bandwidth
      out$n_tapers       <- length(made$tapers)
    }
    return(out)
  }

  # ---- continuous data from here on ----
  # ---- bad stretches ----
  bad_mask <- rep(FALSE, n_tp)               # one TRUE/FALSE for each sample
  if (reject_by_annotation) {
    input_obj$times <- times
    bad_mask <- .annotation_bad_mask(input_obj)
  }
  if (all(bad_mask)) {
    stop("Every sample lies inside a 'bad' annotation, so nothing is left ",
         "to analyse. Use reject_by_annotation = FALSE to keep all samples.",
         call. = FALSE)
  }

  # A value depends on the samples around its time point that its wavelet covers.
  # 'blank' (frequencies x kept time points) marks the values for which one of
  # those samples is bad.
  n_bad_so_far <- c(0, cumsum(bad_mask))     # bad samples before each point
  blank <- matrix(FALSE, n_f, length(keep))
  for (k in seq_len(n_f)) {
    len    <- length(wavelets[[k]])
    # as .convolve_wavelets() lines the result up with the signal: with an even
    # number of samples, one more is used before the time point than after it
    after  <- (len - 1L) %/% 2L
    before <- len - 1L - after
    first  <- pmax(keep - before, 1)         # first sample the value uses
    last   <- pmin(keep + after, n_tp)       # last sample the value uses
    blank[k, ] <- n_bad_so_far[last + 1] - n_bad_so_far[first] > 0
  }

  # A channel with NaN or Inf outside the bad stretches is NA everywhere
  bad_ch <- .find_bad_channels(data_mat[, !bad_mask, drop = FALSE], chan_names)
  # The samples inside the bad stretches are set to 0. No value that is kept
  # uses them, and a NaN there would otherwise spread to the whole channel.
  data_mat[, bad_mask] <- 0

  if (verbose) {
    longest <- max(lengths(wavelets))
    cat("\n", strrep("=", 60), "\n", sep = "")
    cat("Time-frequency, ",
        if (method == "morlet") "Morlet wavelets" else "multitaper",
        "  [eeg]\n", sep = "")
    cat(strrep("=", 60), "\n")
    cat("  Channels:          ", n_ch, "\n")
    cat("  Signal length:     ", n_tp, "samples (", round(n_tp / sr, 2), "s)\n")
    cat("  Frequencies:       ", n_f, "from", min(freqs), "to", max(freqs),
        "Hz\n")
    cat("  Longest wavelet:   ", longest, "samples (", round(longest / sr, 2),
        "s)\n")
    if (method == "multitaper") {
      cat("  Tapers:            ", length(made$tapers),
          paste0("(time_bandwidth ", time_bandwidth, ")"), "\n")
    }
    if (any(bad_mask)) {
      cat("  Bad annotations:   ", sum(bad_mask), "of", n_tp, "samples (",
          round(100 * mean(bad_mask), 1), "%)\n")
      cat("  Set to NA:         ", round(100 * mean(blank), 1),
          "% of the values of each channel\n")
    }
    cat("  Result:            ", n_ch, "x", n_f, "x", length(keep),
        paste0("(", signif(8 * n_ch * n_f * length(keep) / 1e6, 3), " MB)"),
        "\n")
    cat(strrep("=", 60), "\n\n")
  }

  # ---- power, one channel at a time ----
  power <- array(NA_real_, dim = c(n_ch, n_f, length(keep)),
                 dimnames = list(chan_names, NULL, NULL))
  for (i in setdiff(seq_len(n_ch), bad_ch)) {
    # power = squared size; for multitaper, added up over the tapers
    p <- 0
    for (m in seq_along(made$tapers)) {
      coefs <- .convolve_wavelets(data_mat[i, , drop = FALSE],
                                  made$tapers[[m]], decim)
      squared      <- Mod(coefs)^2
      dim(squared) <- c(n_f, length(keep))
      p <- p + made$weights[m, ] * squared   # one weight for each frequency
    }
    p[blank]     <- NA_real_
    power[i, , ] <- p
  }

  nothing_left <- rowSums(!blank) == 0
  if (any(nothing_left)) {
    warning("No value is left for ",
            paste(freqs[nothing_left], collapse = ", "), " Hz: every time ",
            "point is within half a wavelet of a 'bad' annotation.",
            call. = FALSE)
  }

  out <- structure(
    list(
      power         = power,
      frequencies   = freqs,
      times         = times[keep],
      channels      = chan_names,
      n_cycles      = rep_len(n_cycles, n_f),
      sampling_rate = sr,
      decim         = decim,
      method        = method,
      input_class   = input_class
    ),
    class = "eeg_tfr"
  )
  if (method == "multitaper") {
    out$time_bandwidth <- time_bandwidth
    out$n_tapers       <- length(made$tapers)
  }
  out
}

# Baseline correction of one power array (plain comments, no help page).
#
# 'power' is channels x frequencies x time points, 'inside' marks the time points
# of the baseline (TRUE/FALSE), and 'mode' says what is done with them. Every
# channel at every frequency has a baseline of its own. NA values inside the
# baseline are left out. The result is a list:
#   power     the corrected array
#   no_value  channels x frequencies, TRUE where there are values, but not
#             enough of them inside the baseline, so that all became NA
#   flat      channels x frequencies, TRUE where the baseline is zero or does not
#             change, so that the mode cannot divide by it
.tfr_rescale <- function(power, inside, mode) {
  shape <- dim(power)
  # one row for each channel and frequency, one column for each time point
  m    <- matrix(power, shape[1L] * shape[2L], shape[3L])
  base <- m[, inside, drop = FALSE]

  # the z modes need a spread, so at least two values; the others need one
  needed <- if (mode %in% c("zscore", "zlogratio")) 2L else 1L
  n_used <- rowSums(!is.na(base))
  mu     <- rowMeans(base, na.rm = TRUE)
  mu[n_used < needed] <- NA_real_

  # standard deviation of each row, dividing by the number of values (sd() would
  # divide by one less)
  spread <- function(v) sqrt(rowMeans((v - rowMeans(v, na.rm = TRUE))^2,
                                      na.rm = TRUE))
  flat <- !is.na(mu) & mu == 0 & mode != "mean"

  if (mode == "mean") {
    out <- m - mu
  } else if (mode == "ratio") {
    out <- m / mu
  } else if (mode == "logratio") {
    out <- log10(m / mu)
  } else if (mode == "percent") {
    out <- (m - mu) / mu
  } else if (mode == "zscore") {
    s    <- spread(base)
    flat <- flat | (!is.na(mu) & s == 0)
    out  <- (m - mu) / s
  } else {                                                     # "zlogratio"
    out  <- log10(m / mu)
    s    <- spread(out[, inside, drop = FALSE])
    flat <- flat | (!is.na(mu) & s == 0)
    out  <- out / s
  }

  by_row <- function(v) matrix(v, shape[1L], shape[2L])
  list(power    = array(out, dim = shape, dimnames = dimnames(power)),
       no_value = by_row(n_used < needed & rowSums(!is.na(m)) > 0),
       flat     = by_row(flat))
}

#' Baseline Correction of a Time-Frequency Result
#'
#' Compares the power at every time point with the power in a stretch of time
#' called the baseline, for example the half second before the event. Each
#' channel at each frequency is compared with its own baseline.
#'
#' @param tfr An object of class 'eeg_tfr', made by \code{\link{eeg_tfr}}.
#' @param baseline Numeric vector \code{c(start, end)}: the baseline in seconds,
#'   on the same clock as \code{tfr$times}. Both ends are included. \code{NA}
#'   stands for the first time point (as \code{start}) or the last one (as
#'   \code{end}). There is no default.
#' @param mode Character. What is done with the mean of the baseline values.
#'   \code{"mean"} (default), \code{"ratio"}, \code{"logratio"},
#'   \code{"percent"}, \code{"zscore"} or \code{"zlogratio"}. See Details.
#' @param verbose Logical. Print a summary. Default: TRUE.
#'
#' @return The same object with its \code{power} corrected, and two more parts:
#'   \describe{
#'     \item{baseline}{\code{c(start, end)} in seconds, with an \code{NA} replaced
#'       by the first or last time point.}
#'     \item{baseline_mode}{The \code{mode} that was used.}
#'   }
#'   Everything else, including \code{itc}, is unchanged.
#'
#' @details
#' With \eqn{P} the power at a time point and \eqn{B} the mean of the power over
#' the time points of the baseline:
#' \describe{
#'   \item{"mean"}{\eqn{P - B}. 0 means as in the baseline.}
#'   \item{"ratio"}{\eqn{P / B}. 1 means as in the baseline.}
#'   \item{"logratio"}{\eqn{log10(P / B)}. 0 means as in the baseline. Times 10
#'     it is in decibels.}
#'   \item{"percent"}{\eqn{(P - B) / B}. 0 means as in the baseline, and 0.5
#'     means 50 percent more (the number is not multiplied by 100).}
#'   \item{"zscore"}{\eqn{(P - B) / S}, where \eqn{S} is the standard deviation
#'     of the power inside the baseline.}
#'   \item{"zlogratio"}{\eqn{log10(P / B) / S}, where \eqn{S} is the standard
#'     deviation of \eqn{log10(P / B)} inside the baseline.}
#' }
#' The standard deviations divide by the number of values, not by one less.
#'
#' All modes but \code{"mean"} divide by the baseline, so the result no longer
#' depends on how large the power was to begin with. This helps to compare
#' frequencies, whose power differs a lot in size.
#'
#' \strong{Epochs and averaged data.} Each condition is corrected with its own
#' baseline. For epochs the power was already averaged over the trials, and that
#' average is corrected. Except for \code{"mean"}, this gives other numbers than
#' correcting every trial and averaging afterwards would. The inter-trial
#' coherence is not corrected.
#'
#' \strong{Choosing the baseline.} A value of the power depends on the signal up
#' to half a wavelet before and after its time point. So a baseline that ends at
#' the event also holds some of what comes after it, mostly at low frequencies,
#' and one that starts at the beginning of an epoch holds values that are less
#' reliable (see \code{\link{eeg_tfr}}). With enough time before the event, end
#' the baseline some way before 0 and start it away from the first time point.
#'
#' \strong{Missing values.} \code{NA} values inside the baseline, such as those of
#' bad stretches in continuous data, are left out of its mean and standard
#' deviation. A channel and frequency with no value inside the baseline (fewer
#' than two for the z modes) is \code{NA} everywhere, with a warning.
#'
#' \strong{A baseline of zero.} A channel that is zero everywhere, such as a
#' reference channel kept as zeros, gives \code{NaN} in every mode but
#' \code{"mean"}, with a warning.
#'
#' The correction can be applied only once. To try another baseline or mode,
#' start again from the result of \code{\link{eeg_tfr}}.
#'
#' @examples
#' \dontrun{
#'   epochs <- epoch_eeg(eeg, events = c(1, 2), tmin = -1.5, tmax = 2.5)
#'   tfr <- eeg_tfr(epochs, freqs = 4:30)
#'
#'   # Change from the baseline, on a log scale
#'   tfr_bl <- eeg_tfr_baseline(tfr, baseline = c(-0.8, -0.3), mode = "logratio")
#'   plot(tfr_bl$times, tfr_bl$power[["1"]]["Cz", tfr_bl$frequencies == 10, ],
#'        type = "l")
#'
#'   # The picture: one panel for each condition
#'   plot(tfr_bl, channels = "Cz")
#'
#'   # In decibels
#'   db <- 10 * tfr_bl$power[["1"]]
#'
#'   # Another choice starts from 'tfr' again, not from 'tfr_bl'
#'   tfr_pc <- eeg_tfr_baseline(tfr, baseline = c(NA, -0.3), mode = "percent")
#' }
#'
#' @seealso \code{\link{eeg_tfr}}, \code{\link{plot.eeg_tfr}}
#' @export
eeg_tfr_baseline <- function(tfr,
                             baseline,
                             mode    = c("mean", "ratio", "logratio",
                                         "percent", "zscore", "zlogratio"),
                             verbose = TRUE) {
  # ---- input checks ----
  mode <- match.arg(mode)
  if (!inherits(tfr, "eeg_tfr")) {
    stop("eeg_tfr_baseline() takes the result of eeg_tfr(). Got: '",
         class(tfr)[1L], "'.", call. = FALSE)
  }
  if (!is.null(tfr$baseline_mode)) {
    stop("This power is already baseline corrected ('", tfr$baseline_mode,
         "'). Start again from the result of eeg_tfr().", call. = FALSE)
  }
  if (missing(baseline)) {
    stop("Give the baseline in seconds, for example baseline = c(-0.5, -0.1).",
         call. = FALSE)
  }
  if (length(baseline) != 2L ||
      !(is.numeric(baseline) || all(is.na(baseline)))) {
    stop("'baseline' must be c(start, end) in seconds. NA stands for the ",
         "first or the last time point.", call. = FALSE)
  }

  # ---- which time points ----
  times <- tfr$times
  start <- if (is.na(baseline[1L])) times[1L] else baseline[1L]
  end   <- if (is.na(baseline[2L])) times[length(times)] else baseline[2L]
  if (start > end) {
    stop("The baseline must not start (", start, " s) after it ends (", end,
         " s).", call. = FALSE)
  }
  # 'slack' takes care of rounding in the stored times
  slack <- 1e-8
  step  <- tfr$decim / tfr$sampling_rate        # from one time point to the next
  if (start < times[1L] - step - slack ||
      end > times[length(times)] + step + slack) {
    stop("The baseline (", start, " to ", end, " s) reaches outside the data, ",
         "which goes from ", signif(times[1L], 4), " to ",
         signif(times[length(times)], 4), " s.", call. = FALSE)
  }
  inside <- times >= start - slack & times <= end + slack
  if (!any(inside)) {
    stop("No time point lies between ", start, " and ", end, " s. Make the ",
         "baseline longer.", call. = FALSE)
  }
  if (mode %in% c("zscore", "zlogratio") && sum(inside) < 2L) {
    stop("mode = '", mode, "' needs at least 2 time points in the baseline, ",
         "and there is 1.", call. = FALSE)
  }

  # ---- one array at a time: one, or one for each condition ----
  by_condition <- is.list(tfr$power)
  powers <- if (by_condition) tfr$power else list(tfr$power)
  results <- lapply(powers, .tfr_rescale, inside = inside, mode = mode)

  # which channels and frequencies, in any condition
  anywhere <- function(what) Reduce(`|`, lapply(results, `[[`, what))
  no_value <- anywhere("no_value")
  flat     <- anywhere("flat")
  if (any(no_value)) {
    warning("Not enough values inside the baseline, so the result is NA at: ",
            paste(tfr$frequencies[colSums(no_value) > 0], collapse = ", "),
            " Hz.", call. = FALSE)
  }
  if (any(flat)) {
    warning("The baseline is zero or does not change, so the result holds NaN ",
            "or Inf for: ",
            paste(tfr$channels[rowSums(flat) > 0], collapse = ", "), ".",
            call. = FALSE)
  }

  out <- tfr
  out$power <- if (by_condition) lapply(results, `[[`, "power")
               else results[[1L]]$power
  out$baseline      <- unname(c(start, end))
  out$baseline_mode <- mode

  if (verbose) {
    meaning <- c(mean      = "power - baseline mean",
                 ratio     = "power / baseline mean",
                 logratio  = "log10(power / baseline mean)",
                 percent   = "(power - baseline mean) / baseline mean",
                 zscore    = "(power - baseline mean) / baseline SD",
                 zlogratio = "log10(power / baseline mean) / SD of that")
    cat("\n", strrep("=", 60), "\n", sep = "")
    cat("Time-frequency baseline correction  [", mode, "]\n", sep = "")
    cat(strrep("=", 60), "\n")
    cat("  Baseline:          ", signif(start, 4), "to", signif(end, 4), "s (",
        sum(inside), "time points )\n")
    cat("  Each value is now: ", meaning[[mode]], "\n")
    n_na <- sum(vapply(powers, function(p) sum(is.na(p[, , inside])),
                       numeric(1)))
    if (n_na > 0) {
      cat("  Missing values:    ", n_na, "inside the baseline were left out\n")
    }
    if (!is.null(tfr$itc)) cat("  ITC:                not changed\n")
    cat(strrep("=", 60), "\n\n")
  }
  out
}

# The edges of the cells of a picture whose centres are 'v' (plain comments, no
# help page): halfway between neighbours, and as far beyond the first and last
# centre. 'half' is only used when there is one centre. On a logarithmic axis the
# same is done with the logarithms.
.tfr_edges <- function(v, half, log_scale = FALSE) {
  if (log_scale) return(exp(.tfr_edges(log(v), half)))
  n <- length(v)
  if (n == 1L) return(v + c(-half, half))
  middle <- (v[-1L] + v[-n]) / 2
  c(2 * v[1L] - middle[1L], middle, 2 * v[n] - middle[n - 1L])
}

# The colour bar, drawn in the right margin beside the picture that was just
# made, so that it does not disturb how the page is divided into panels.
# Positions across and up are given as parts of the picture (0 to 1).
.tfr_colour_bar <- function(col, zlim, label) {
  across <- function(v) grconvertX(v, "npc", "user")
  up     <- function(v) grconvertY(v, "npc", "user")
  steps  <- seq(0, 1, length.out = length(col) + 1L)
  rect(across(1.03), up(steps[-length(steps)]), across(1.07), up(steps[-1L]),
       col = col, border = NA, xpd = NA)
  rect(across(1.03), up(0), across(1.07), up(1), xpd = NA)

  ticks <- pretty(zlim, 5)
  ticks <- ticks[ticks >= zlim[1L] & ticks <= zlim[2L]]
  at    <- up((ticks - zlim[1L]) / (zlim[2L] - zlim[1L]))
  text(across(1.08), at, labels = format(ticks), adj = 0, cex = 0.75, xpd = NA)
  text(across(1.03), up(1.04), labels = label, adj = c(0, 0), cex = 0.75,
       xpd = NA)
}

#' Plot a Time-Frequency Result
#'
#' Draws the result of \code{\link{eeg_tfr}} or \code{\link{eeg_tfr_baseline}}
#' as a picture: time from left to right, frequency from bottom to top, and the
#' value as a colour.
#'
#' @param x An object of class 'eeg_tfr'.
#' @param channels Character or numeric. Which channels to show: names or numbers
#'   in \code{x$channels}. Several are averaged into one picture. Default
#'   \code{NULL}: the average of all of them.
#' @param condition Character. Only for epochs and averaged data: which
#'   conditions to show. Default \code{NULL}: all of them, one panel each.
#' @param what Character. \code{"power"} (default) or \code{"itc"}, the
#'   inter-trial coherence of epochs.
#' @param tmin,tmax Numeric or NULL. The first and last time to show, in seconds.
#'   Default: everything.
#' @param fmin,fmax Numeric or NULL. The lowest and highest frequency to show, in
#'   Hz. Default: everything.
#' @param zlim Numeric vector \code{c(low, high)} or NULL. The values at the two
#'   ends of the colours. See Details for the default.
#' @param col Character vector of colours or NULL, from low to high.
#' @param main Character or NULL. A title in place of the one that is made from
#'   the channels and the condition.
#' @param ... Passed on to \code{\link[graphics]{plot.default}}, which draws the
#'   axes, for example \code{xlab} or \code{cex.main}.
#'
#' @return Invisibly, a list with what was drawn: \code{times}, \code{frequencies}
#'   (from low to high), \code{values} (a matrix, frequencies x times, or a list
#'   of them with one for each condition), \code{zlim} and \code{channels}.
#'
#' @details
#' \strong{Colours.} Power that was not baseline corrected, and the inter-trial
#' coherence, go from white at 0 to dark red at the largest value. Power that was
#' corrected with \code{\link{eeg_tfr_baseline}} goes from blue through white to
#' red, with white at "as in the baseline" (0, or 1 for \code{mode = "ratio"})
#' and the same distance to both ends. All panels of one plot share the colours,
#' so that conditions can be compared. A value beyond \code{zlim} gets the colour
#' of that end. Missing values are grey.
#'
#' \strong{The part that is shown} also sets the colours: the largest value is
#' looked for only between \code{tmin} and \code{tmax} and between \code{fmin}
#' and \code{fmax}. Values near the two ends of the data are less reliable and can
#' be very large (see \code{\link{eeg_tfr}}), so leaving them out often makes the
#' rest much easier to see.
#'
#' \strong{Several channels} are averaged at every frequency and time point. A
#' channel without any value in the part that is shown is left out of every
#' panel, with a warning, so that all panels are the mean of the same channels.
#' Where only some of the channels have no value, the mean is missing. If every
#' channel lacks values in one panel or another, there is no common set to
#' average, and the plot stops with an error.
#'
#' \strong{The frequency axis} is logarithmic when each frequency is the same
#' number of times the one before it, and linear otherwise. Each value covers the
#' space halfway to its neighbours. For epochs and averaged data a dashed line
#' marks the event, at 0 s.
#'
#' @examples
#' \dontrun{
#'   epochs <- epoch_eeg(eeg, events = c(1, 2), tmin = -1.5, tmax = 2.5)
#'   tfr <- eeg_tfr(epochs, freqs = 4:30)
#'   tfr_bl <- eeg_tfr_baseline(tfr, c(-0.8, -0.3), mode = "logratio")
#'
#'   plot(tfr_bl, channels = "Cz")                      # a panel per condition
#'   plot(tfr_bl, channels = c("C3", "C4"), condition = "1",
#'        tmin = -0.5, tmax = 1.5, zlim = c(-0.5, 0.5))
#'   plot(tfr, what = "itc")                            # mean of all channels
#' }
#'
#' @seealso \code{\link{eeg_tfr}}, \code{\link{eeg_tfr_baseline}}
#' @importFrom graphics box grconvertX grconvertY rect
#' @importFrom grDevices n2mfrow
#' @export
plot.eeg_tfr <- function(x,
                         channels  = NULL,
                         condition = NULL,
                         what      = c("power", "itc"),
                         tmin      = NULL,
                         tmax      = NULL,
                         fmin      = NULL,
                         fmax      = NULL,
                         zlim      = NULL,
                         col       = NULL,
                         main      = NULL,
                         ...) {
  # ---- what is shown ----
  what <- match.arg(what)
  if (what == "itc" && is.null(x$itc)) {
    stop("This result has no inter-trial coherence: only a result of epochs ",
         "has one.", call. = FALSE)
  }
  by_condition <- is.list(x$power)
  if (!by_condition) {
    if (!is.null(condition)) {
      stop("'condition' is for epochs and averaged data. Continuous data has ",
           "no conditions.", call. = FALSE)
    }
    arrays <- list(x$power)
  } else {
    arrays <- x[[what]]
    if (!is.null(condition)) {
      unknown <- setdiff(as.character(condition), names(arrays))
      if (length(unknown) > 0L || length(condition) == 0L) {
        stop("No condition called: ", paste(unknown, collapse = ", "),
             ". There are: ", paste(names(arrays), collapse = ", "), ".",
             call. = FALSE)
      }
      arrays <- arrays[as.character(condition)]
    }
  }

  # ---- channels ----
  if (is.null(channels)) {
    picked <- seq_along(x$channels)
  } else if (is.character(channels)) {
    picked <- match(channels, x$channels)
  } else if (is.numeric(channels)) {
    picked <- match(channels, seq_along(x$channels))
  } else {
    picked <- NA_integer_                    # neither names nor numbers
  }
  if (length(picked) == 0L || anyNA(picked)) {
    stop("No channel called: ",
         paste(channels[is.na(picked)], collapse = ", "), ". There are: ",
         paste(x$channels, collapse = ", "), ".", call. = FALSE)
  }
  picked <- unique(picked)

  # ---- the part of the times and frequencies ----
  # TRUE for the values of 'v' from 'low' to 'high'; NULL means no limit
  within <- function(v, low, high, names) {
    for (limit in list(low, high)) {
      if (!is.null(limit) &&
          (!is.numeric(limit) || length(limit) != 1L || is.na(limit))) {
        stop(names, " must each be one number, or NULL.", call. = FALSE)
      }
    }
    inside <- rep(TRUE, length(v))
    if (!is.null(low))  inside <- inside & v >= low - 1e-8
    if (!is.null(high)) inside <- inside & v <= high + 1e-8
    if (!any(inside)) {
      stop("Nothing lies between ", names, ". The data go from ",
           signif(min(v), 4), " to ", signif(max(v), 4), ".", call. = FALSE)
    }
    inside
  }
  keep_t <- which(within(x$times, tmin, tmax, "'tmin' and 'tmax'"))
  keep_f <- which(within(x$frequencies, fmin, fmax, "'fmin' and 'fmax'"))
  # from low to high, each frequency once
  keep_f <- keep_f[order(x$frequencies[keep_f])]
  keep_f <- keep_f[!duplicated(x$frequencies[keep_f])]
  times  <- x$times[keep_t]
  freqs  <- x$frequencies[keep_f]

  # ---- one matrix, frequencies x times, for each panel ----
  arrays <- lapply(arrays, function(a) a[picked, keep_f, keep_t, drop = FALSE])
  # A channel without any value is left out. It is left out of every panel, so
  # that all panels are the mean of the same channels. (A panel in which no
  # channel has a value says nothing about any of them.)
  empty <- lapply(arrays, function(a) rowSums(!is.na(a)) == 0)
  left  <- Reduce(`|`, Filter(function(e) !all(e), empty),
                  logical(length(picked)))
  if (all(left)) {
    stop("No channel has values in every condition that is shown. Draw one ",
         "condition at a time with 'condition'.", call. = FALSE)
  }
  if (any(left)) {
    warning("Left out of the mean because they have no value: ",
            paste(x$channels[picked[left]], collapse = ", "), ".",
            call. = FALSE)
  }
  used <- x$channels[picked[!left]]
  values <- lapply(arrays, function(a) {
    unname(colMeans(a[!left, , , drop = FALSE], dims = 1L))
  })

  # ---- colours ----
  finite <- unlist(values, use.names = FALSE)
  finite <- finite[is.finite(finite)]
  if (length(finite) == 0L) {
    stop("There is nothing to draw: no value in this part is a number.",
         call. = FALSE)
  }
  mode <- if (what == "power") x$baseline_mode
  # 'centre' is the value that is drawn white between blue and red
  centre <- if (!is.null(mode)) {
    if (mode == "ratio") 1 else 0
  } else if (min(finite) < 0) {
    0
  }
  if (is.null(zlim)) {
    if (is.null(centre)) {
      zlim <- c(0, max(finite))
    } else {
      zlim <- centre + c(-1, 1) * max(abs(finite - centre))
    }
    if (zlim[1L] == zlim[2L]) zlim <- zlim + c(-0.5, 0.5)    # all the same
  } else if (!is.numeric(zlim) || length(zlim) != 2L ||
             !all(is.finite(zlim)) || zlim[1L] >= zlim[2L]) {
    stop("'zlim' must be two numbers, c(low, high).", call. = FALSE)
  }
  if (is.null(col)) {
    # from white to red, or from blue through white to red
    anchors <- if (is.null(centre)) {
      c("#FFF5F0", "#FEE0D2", "#FCBBA1", "#FC9272", "#FB6A4A", "#EF3B2C",
        "#CB181D", "#A50F15", "#67000D")
    } else {
      c("#053061", "#2166AC", "#4393C3", "#92C5DE", "#D1E5F0", "#F7F7F7",
        "#FDDBC7", "#F4A582", "#D6604D", "#B2182B", "#67001F")
    }
    col <- colorRampPalette(anchors)(255L)   # an odd number: one in the middle
  }
  label <- if (what == "itc") {
    "ITC"
  } else if (is.null(mode)) {
    "Power"
  } else {
    c(mean = "P - B", ratio = "P / B", logratio = "log10(P/B)",
      percent = "(P - B)/B", zscore = "z-score",
      zlogratio = "z of log")[[mode]]
  }

  # ---- the edges of the cells ----
  ratio <- freqs[-1L] / freqs[-length(freqs)]
  log_axis <- length(ratio) > 0L &&
    all(abs(ratio - ratio[1L]) <= 1e-8 + 1e-5 * ratio[1L])
  x_edges <- .tfr_edges(times, half = x$decim / x$sampling_rate / 2)
  y_edges <- .tfr_edges(freqs, half = 0.5, log_scale = log_axis)
  y_edges <- pmax(y_edges, 0)                  # no frequency below 0 Hz

  # ---- drawing ----
  # only what is changed here is put back afterwards
  old_par <- par(mar = c(4.5, 4.5, 3, 6))
  on.exit(par(old_par), add = TRUE)
  if (length(values) > 1L) {
    old_layout <- par(mfrow = n2mfrow(length(values)))
    on.exit(par(old_layout), add = TRUE)
  }
  which_channels <- if (length(used) == 1L) used else
    paste("Mean of", length(used), "channels")

  for (j in seq_along(values)) {
    title <- if (!is.null(main)) {
      main
    } else if (by_condition) {
      paste0(which_channels, ", condition ", names(values)[j])
    } else {
      which_channels
    }
    frame <- list(x = NA_real_, y = NA_real_, type = "n",
                  xlim = range(x_edges), ylim = range(y_edges),
                  xaxs = "i", yaxs = "i", log = if (log_axis) "y" else "",
                  xlab = "Time (s)", ylab = "Frequency (Hz)", main = title)
    do.call(plot, utils::modifyList(frame, list(...)))

    # grey underneath, which stays visible where a value is missing
    rect(grconvertX(0, "npc", "user"), grconvertY(0, "npc", "user"),
         grconvertX(1, "npc", "user"), grconvertY(1, "npc", "user"),
         col = "grey75", border = NA)
    # values beyond the limits get the colour of the end (image() would leave
    # them empty)
    shown <- pmin(pmax(values[[j]], zlim[1L]), zlim[2L])
    dim(shown) <- dim(values[[j]])
    image(x_edges, y_edges, t(shown), col = col, zlim = zlim, add = TRUE)
    if (x$input_class != "eeg") abline(v = 0, lty = 2)
    box()
    .tfr_colour_bar(col, zlim, label)
  }

  invisible(list(times = times, frequencies = freqs,
                 values = if (by_condition) values else values[[1L]],
                 zlim = zlim,
                 channels = used))
}

#' Print Method for eeg_tfr Objects
#'
#' Prints a short summary of a time-frequency result, as made by
#' \code{\link{eeg_tfr}}, instead of all its numbers.
#'
#' @param x   An object of class 'eeg_tfr'.
#' @param ... Additional arguments (unused).
#' @return Invisibly returns x.
#' @export
print.eeg_tfr <- function(x, ...) {
  # "4 to 30", or just "7" when all values are the same
  from_to <- function(v) {
    v <- round(v, 3)
    if (min(v) == max(v)) paste(v[1L]) else paste(min(v), "to", max(v))
  }

  cat("\n")
  cat(strrep("=", 60), "\n")
  cat("EEG Time-Frequency Object\n")
  cat(strrep("=", 60), "\n\n")

  by_condition <- is.list(x$power)   # epochs, averaged data: one per condition
  powers       <- if (by_condition) x$power else list(x$power)

  cat("Method:            ", toupper(x$method), "\n")
  cat("Input class:       ", x$input_class, "\n")
  if (by_condition) {
    trials_text <- if (is.null(x$n_trials)) "" else
      paste0(" (", if (x$input_class == "eeg_evoked") "average of ",
             x$n_trials, " trials)")
    cat("Conditions:        ",
        paste0(x$conditions, trials_text, collapse = ", "), "\n")
  }
  cat("Channels:          ", length(x$channels), "\n")
  cat("Frequencies:       ", length(x$frequencies),
      paste0("(", from_to(x$frequencies), " Hz)"), "\n")
  cat("Cycles:            ", from_to(x$n_cycles), "\n")
  if (!is.null(x$n_tapers)) {                       # multitaper only
    cat("Tapers:            ", x$n_tapers,
        paste0("(time_bandwidth ", x$time_bandwidth, ")"), "\n")
  }
  cat("Time points:       ", length(x$times),
      paste0("(", from_to(x$times), " s)"), "\n")
  cat("Sampling rate:     ", x$sampling_rate, "Hz\n")
  cat("Decim:             ", x$decim, "\n")
  if (!is.null(x$baseline_mode)) {
    cat("Baseline:          ", paste0(x$baseline_mode, ", ",
        signif(x$baseline[1L], 4), " to ", signif(x$baseline[2L], 4), " s"),
        "\n")
  }
  cat(if (!by_condition) "Power array:       "
      else if (is.null(x$itc)) "Power:              one array per condition,"
      else "Power and ITC:      one array per condition,",
      paste(dim(powers[[1L]]), collapse = " x "),
      "(channels x frequencies x time points)\n")
  cat("Missing values:    ",
      if (any(vapply(powers, anyNA, logical(1)))) "yes" else "no", "\n")

  cat("\n")
  cat(strrep("=", 60), "\n\n")
  invisible(x)
}
