# ============================================================================
#            What to Do with a Cross-Spectral Density of Epochs
# ============================================================================
#
# eeg_cross_spectrum() gives one complex number for every pair of channels and
# every frequency. Three things are often wanted from it, and each is a
# function here:
#
#   eeg_cross_spectrum_mean()  the mean over one or several bands of
#                              frequencies (8 to 12 Hz, ...), so that there is
#                              one matrix for each band and not one for each
#                              frequency
#   eeg_coherence()            how much two channels share a rhythm (0 to 1)
#                              and which of them is ahead (the angle), for
#                              every pair and frequency at once
#   plot()                     a picture of the matrices, one panel for each
#                              frequency or band
#
# The mean and the picture follow the reference implementation (the mean and
# the plot of its cross-spectral density class), so the numbers can be
# compared with it to rounding. Its picture of the coherence is the SQUARED
# coherence; here that is the choice squared = TRUE, because the plain
# (not squared) coherence is what the help page of eeg_cross_spectrum() calls
# coherence.
#
# Author: Christos Dalamarinis
# Date: Dec - 2026
# Status: In development
# ============================================================================

# ----------------------------------------------------------------------------
# Checks that 'x' is the result of eeg_cross_spectrum() (or a mean of it): the
# class and a complex array of three dimensions. 'fun' names the caller in the
# message.
# ----------------------------------------------------------------------------
.xspec_check_result <- function(x, fun) {
  if (!inherits(x, "eeg_cross_spectrum") || !is.array(x[["csd"]]) ||
      length(dim(x[["csd"]])) != 3L) {
    stop(fun, ": x must be the result of eeg_cross_spectrum().", call. = FALSE)
  }
}

# One TRUE or FALSE
.xspec_is_flag <- function(v) {
  is.logical(v) && length(v) == 1L && !is.na(v)
}


# ============================================================================
# 1. The mean over frequency bands
# ============================================================================

#' Mean of a Cross-Spectral Density over Frequency Bands
#'
#' Averages the cross-spectral density made by
#' \code{\link{eeg_cross_spectrum}} over one or several bands of frequencies,
#' for example 8 to 12 Hz. The result has one matrix for each band instead of
#' one for each frequency, which is easier to look at and to compare.
#'
#' \strong{The bands.} \code{fmin} is the lower end and \code{fmax} the upper
#' end of a band, and both frequencies belong to the band. Give one number each
#' for one band, or several numbers each (of the same length) for several
#' bands: \code{fmin = c(4, 8, 13), fmax = c(7, 12, 30)} gives three bands,
#' 4 to 7, 8 to 12 and 13 to 30 Hz. If there is no frequency exactly at an end,
#' the nearest one is taken (when two are equally near, the lower one), but only
#' if it is no more than 1 Hz away; further away is an error. Leaving out
#' \code{fmin} starts at the lowest frequency of \code{x}, leaving out
#' \code{fmax} ends at the highest, and leaving out both gives one band with
#' everything.
#'
#' \strong{The mean} of each band is the mean of the complex numbers of its
#' frequencies, pair by pair, and the unit stays power per Hz (uV^2/Hz). The
#' frequencies of \code{x} must increase from the first to the last, as they do
#' for the Fourier and multitaper methods; a Morlet result made with
#' unordered \code{frequencies} has to be made again with them in order.
#'
#' \strong{Coherence of a band.} Use \code{\link{eeg_coherence}} on the result
#' to get the coherence of a band. It is made from the mean cross-spectrum of
#' the band, which is not the same as the mean of the coherences of its
#' frequencies.
#'
#' A mean cannot be taken again: the result of this function is refused as
#' \code{x}.
#'
#' @param x An object of class 'eeg_cross_spectrum', from
#'   \code{\link{eeg_cross_spectrum}}.
#' @param fmin Numeric vector or NULL. The lower end of each band, in Hz.
#'   Default \code{NULL}: the lowest frequency of \code{x}.
#' @param fmax Numeric vector or NULL. The upper end of each band, in Hz, as many
#'   as \code{fmin}. Default \code{NULL}: the highest frequency of \code{x}.
#'
#' @return An object of class \code{'eeg_cross_spectrum'} like \code{x}, with
#'   these fields changed or added; all others stay as they were (for the Morlet
#'   method \code{n_cycles} still has one number for each frequency of
#'   \code{x}):
#' \describe{
#'   \item{csd}{Complex array, channels x channels x bands.}
#'   \item{frequencies}{The mean of the frequencies in each band, in Hz.}
#'   \item{bands}{A matrix with the columns \code{fmin} and \code{fmax}: the
#'     lowest and the highest frequency of \code{x} that went into each band.}
#'   \item{n_frequencies}{How many frequencies went into each band.}
#' }
#'
#' @examples
#' \dontrun{
#'   epochs <- epoch_eeg(eeg, events = 1, tmin = -0.2, tmax = 1)
#'   cs <- eeg_cross_spectrum(epochs)
#'
#'   alpha <- eeg_cross_spectrum_mean(cs, fmin = 8, fmax = 12)
#'   dim(alpha$csd)                    # channels x channels x 1
#'
#'   # Three bands at once
#'   bands <- eeg_cross_spectrum_mean(cs, fmin = c(4, 8, 13),
#'                                    fmax = c(7, 12, 30))
#'   bands$bands                       # the frequencies that were averaged
#'   plot(bands, mode = "coh")
#' }
#'
#' @seealso \code{\link{eeg_cross_spectrum}}, \code{\link{eeg_coherence}},
#'   \code{\link{plot.eeg_cross_spectrum}}
#' @export
eeg_cross_spectrum_mean <- function(x, fmin = NULL, fmax = NULL) {
  .xspec_check_result(x, "eeg_cross_spectrum_mean()")
  if (!is.null(x[["bands"]])) {
    stop("eeg_cross_spectrum_mean(): x is already a mean over frequency bands, ",
         "so no frequency can be picked from it.", call. = FALSE)
  }
  freqs <- x[["frequencies"]]
  if (is.unsorted(freqs, strictly = TRUE)) {
    stop("eeg_cross_spectrum_mean(): the frequencies of x must increase from ",
         "the first to the last. Make the cross-spectral density again with ",
         "them in order.", call. = FALSE)
  }
  for (nm in c("fmin", "fmax")) {
    v <- get(nm)
    if (!is.null(v) && (!is.numeric(v) || length(v) == 0L ||
                        !all(is.finite(v)))) {
      stop("eeg_cross_spectrum_mean(): ", nm, " must be one number for each ",
           "band (finite, in Hz), or NULL for the ",
           if (nm == "fmin") "lowest" else "highest", " frequency.",
           call. = FALSE)
    }
  }

  if (is.null(fmin) && is.null(fmax)) {
    fmin <- freqs[1L]
    fmax <- freqs[length(freqs)]
  } else {
    if (is.null(fmin)) fmin <- rep(freqs[1L], length(fmax))
    if (is.null(fmax)) fmax <- rep(freqs[length(freqs)], length(fmin))
  }
  if (length(fmin) != length(fmax)) {
    stop("eeg_cross_spectrum_mean(): fmin and fmax must have the same length: ",
         "a lower and an upper end for each band.", call. = FALSE)
  }
  if (any(fmin > fmax)) {
    stop("eeg_cross_spectrum_mean(): some lower ends are higher than the ",
         "upper ends they belong to.", call. = FALSE)
  }

  # the nearest frequency of x, if it is at most 1 Hz away; the lower one wins
  # a tie
  nearest <- function(f) {
    d <- abs(freqs - f)
    i <- which.min(d)
    if (d[i] > 1) {
      stop("eeg_cross_spectrum_mean(): the frequency ", f, " Hz is not ",
           "available. The nearest is ", freqs[i], " Hz, more than 1 Hz away.",
           call. = FALSE)
    }
    i
  }
  first <- vapply(fmin, nearest, integer(1L))
  last  <- vapply(fmax, nearest, integer(1L))

  S      <- x[["csd"]]
  n_ch   <- dim(S)[1L]
  n_bins <- length(first)
  means  <- array(0 + 0i, dim = c(n_ch, n_ch, n_bins),
                  dimnames = list(dimnames(S)[[1L]], dimnames(S)[[2L]], NULL))
  for (b in seq_len(n_bins)) {
    idx <- first[b]:last[b]
    means[, , b] <- rowSums(S[, , idx, drop = FALSE], dims = 2L) / length(idx)
  }

  out <- x
  out[["csd"]]           <- means
  out[["frequencies"]]   <- vapply(seq_len(n_bins), function(b) {
    mean(freqs[first[b]:last[b]])
  }, numeric(1L))
  out[["bands"]]         <- cbind(fmin = freqs[first], fmax = freqs[last])
  out[["n_frequencies"]] <- last - first + 1L
  out
}


# ============================================================================
# 2. Coherence and phase lag
# ============================================================================

#' Coherence and Phase Lag from a Cross-Spectral Density
#'
#' For every pair of channels and every frequency (or band), says how much the
#' two channels share that rhythm (the coherence, from 0 to 1) and which of them
#' is ahead (the phase lag, an angle in degrees). Both come from the complex
#' numbers of \code{\link{eeg_cross_spectrum}}, whose size and angle they
#' separate.
#'
#' \strong{Coherence.} For channels i and j the coherence is
#' \code{Mod(S_ij) / sqrt(S_ii * S_jj)}, where \code{S_ij} is their
#' cross-spectrum and \code{S_ii}, \code{S_jj} are the power of each channel (the
#' diagonal). It is 1 when the two channels keep the same angle to each other in
#' every trial and 0 when the angle is different every time. With
#' \code{squared = TRUE} it is the square of that, \code{Mod(S_ij)^2 / (S_ii *
#' S_jj)}, the magnitude-squared coherence, which is what the picture of the
#' reference implementation shows. The diagonal is 1.
#'
#' \strong{Few trials.} Coherence is high by chance when it is made from few
#' trials. With the Fourier method and a single trial it is always 1, whatever
#' the data are. Trust it only with many trials.
#'
#' \strong{Phase lag.} The angle of \code{S_ij} in degrees, from -180 to 180.
#' Positive means that the first channel (i) is ahead of the second (j), by that
#' fraction of a turn of the rhythm. The value for (j, i) is the same with the
#' opposite sign, and the diagonal is 0. An angle of 180 degrees cannot tell
#' ahead from behind. The angle only means something where the coherence is not
#' close to 0.
#'
#' \strong{Missing values.} A channel with no power at a frequency (a flat
#' channel) has no coherence with anything there: the value is NA, for the
#' coherence and for the phase lag, with a warning that names the channels. The
#' phase lag is also NA where a cross-spectrum is exactly 0.
#'
#' A mean over bands (\code{\link{eeg_cross_spectrum_mean}}) can be used as
#' \code{x}; the coherence is then made from the mean cross-spectrum of each
#' band, which is not the mean of the coherences of its frequencies.
#'
#' @param x An object of class 'eeg_cross_spectrum', from
#'   \code{\link{eeg_cross_spectrum}} or \code{\link{eeg_cross_spectrum_mean}}.
#' @param squared Logical. \code{FALSE} (default): the coherence. \code{TRUE}:
#'   the magnitude-squared coherence.
#'
#' @return An object of class \code{'eeg_coherence'}, a list with:
#' \describe{
#'   \item{coherence}{Array, channels x channels x frequencies (or bands), with
#'     the channel names as the first two dimnames. 0 to 1.}
#'   \item{phase_lag}{Array of the same size: the angle in degrees. Positive:
#'     the channel of the row is ahead of the channel of the column.}
#'   \item{frequencies}{The frequencies of the third dimension, in Hz (for a
#'     mean over bands, the mean frequency of each band).}
#'   \item{bands}{For a mean over bands, the matrix of the lowest and highest
#'     frequency of each band; otherwise \code{NULL}.}
#'   \item{channels}{Channel names.}
#'   \item{squared}{Whether the coherence is squared.}
#'   \item{method}{The method of \code{x}.}
#'   \item{n_epochs}{The number of trials in the average.}
#' }
#'
#' @examples
#' \dontrun{
#'   epochs <- epoch_eeg(eeg, events = 1, tmin = -0.2, tmax = 1)
#'   cs  <- eeg_cross_spectrum(epochs)
#'   res <- eeg_coherence(cs)
#'
#'   k <- which(res$frequencies == 10)
#'   res$coherence["Cz", "Pz", k]      # how much they share 10 Hz
#'   res$phase_lag["Cz", "Pz", k]      # degrees, > 0: Cz ahead
#'
#'   # Coherence of the alpha band
#'   alpha <- eeg_cross_spectrum_mean(cs, fmin = 8, fmax = 12)
#'   eeg_coherence(alpha)$coherence[, , 1]
#' }
#'
#' @seealso \code{\link{eeg_cross_spectrum}},
#'   \code{\link{eeg_cross_spectrum_mean}}, \code{\link{plot.eeg_cross_spectrum}}
#' @export
eeg_coherence <- function(x, squared = FALSE) {
  .xspec_check_result(x, "eeg_coherence()")
  if (!.xspec_is_flag(squared)) {
    stop("eeg_coherence(): squared must be TRUE or FALSE.", call. = FALSE)
  }
  S    <- x[["csd"]]
  n_ch <- dim(S)[1L]
  n_f  <- dim(S)[3L]

  power <- matrix(0, n_ch, n_f)               # the diagonal: power of a channel
  for (i in seq_len(n_ch)) power[i, ] <- Re(S[i, i, ])
  flat <- which(rowSums(!(power > 0)) > 0L)
  if (length(flat) > 0L) {
    names_flat <- if (is.null(dimnames(S)[[1L]])) flat else dimnames(S)[[1L]][flat]
    warning("eeg_coherence(): no power at some frequency in ",
            paste(names_flat, collapse = ", "), ". The coherence and the ",
            "phase lag with ", if (length(flat) == 1L) "it are" else "them are",
            " NA there.", call. = FALSE)
  }

  coherence <- array(NA_real_, dim = dim(S), dimnames = dimnames(S))
  phase_lag <- coherence
  for (k in seq_len(n_f)) {
    s   <- matrix(S[, , k], n_ch, n_ch)
    msc <- Mod(s)^2 / outer(power[, k], power[, k])
    msc[!is.finite(msc)] <- NA_real_
    coherence[, , k] <- if (squared) msc else sqrt(msc)
    ph <- Arg(s) * 180 / pi
    ph[is.na(msc) | Mod(s) == 0] <- NA_real_
    phase_lag[, , k] <- ph
  }

  structure(
    list(coherence   = coherence,
         phase_lag   = phase_lag,
         frequencies = x[["frequencies"]],
         bands       = x[["bands"]],
         channels    = x[["channels"]],
         squared     = squared,
         method      = x[["method"]],
         n_epochs    = x[["n_epochs"]]),
    class = "eeg_coherence")
}


#' Print Method for eeg_coherence Objects
#'
#' Prints a short summary of the coherence and phase lag made by
#' \code{\link{eeg_coherence}}, instead of all its numbers.
#'
#' @param x   An object of class 'eeg_coherence'.
#' @param ... Additional arguments (unused).
#' @return Invisibly returns x.
#' @export
print.eeg_coherence <- function(x, ...) {
  cat("\n")
  cat(strrep("=", 60), "\n")
  cat("EEG Coherence Object\n")
  cat(strrep("=", 60), "\n\n")

  cat("Made from:         cross-spectral density, method", toupper(x$method), "\n")
  cat("Channels:          ", length(x$channels), "\n")
  cat("Frequencies:       ", .xspec_frequency_text(x), "\n")
  cat("Coherence:         ",
      if (x$squared) "squared (0 to 1)" else "not squared (0 to 1)", "\n")
  cat("Phase lag:          degrees; positive: the channel of the row is ahead\n")
  cat("Trials:            ", x$n_epochs, "\n")
  cat("Arrays:            ", paste(dim(x$coherence), collapse = " x "),
      "(channels x channels x frequencies)\n")

  cat("\n")
  cat(strrep("=", 60), "\n\n")
  invisible(x)
}


# ============================================================================
# 3. The picture
# ============================================================================

# The colour bar, drawn in the right margin of the whole page after the panels
# were made. Positions are worked out in inches from the edges of the page, so
# that they do not depend on the panel that was drawn last.
.xspec_colour_bar <- function(col, zlim, label) {
  right  <- par("din")[1L]
  margin <- par("omi")[4L]
  bottom <- par("omi")[1L]
  height <- par("din")[2L] - par("omi")[3L] - bottom
  across <- function(v) grconvertX(v, "inches", "user")
  up     <- function(v) grconvertY(v, "inches", "user")

  x0 <- right - 0.80 * margin
  x1 <- right - 0.60 * margin
  y0 <- bottom + 0.10 * height
  y1 <- bottom + 0.80 * height
  steps <- seq(y0, y1, length.out = length(col) + 1L)
  rect(across(x0), up(steps[-length(steps)]), across(x1), up(steps[-1L]),
       col = col, border = NA, xpd = NA)
  rect(across(x0), up(y0), across(x1), up(y1), xpd = NA)

  ticks <- pretty(zlim, 5)
  ticks <- ticks[ticks >= zlim[1L] & ticks <= zlim[2L]]
  at    <- y0 + (ticks - zlim[1L]) / (zlim[2L] - zlim[1L]) * (y1 - y0)
  text(across(x1 + 0.05), up(at), labels = format(ticks), adj = 0,
       cex = 0.7, xpd = NA)
  text(across(x0), up(y1 + 0.12), labels = label, adj = c(0, 0), cex = 0.75,
       xpd = NA)
}

#' Plot a Cross-Spectral Density
#'
#' Draws the matrices of \code{\link{eeg_cross_spectrum}} (or of
#' \code{\link{eeg_cross_spectrum_mean}}) as pictures: one panel for each
#' frequency or band, with the channels along both sides and the value of each
#' pair as a colour.
#'
#' \strong{What is shown.} With \code{mode = "csd"} (default) the colour is the
#' size of the cross-spectrum, \code{Mod(S_ij)}, in uV^2/Hz; the diagonal is the
#' power of each channel and is mostly the brightest. With \code{mode = "coh"} it
#' is the coherence of \code{\link{eeg_coherence}}, from 0 to 1 (squared if
#' \code{squared = TRUE}, which is what the picture of the reference
#' implementation shows). The first channel is at the top and at the left. The
#' pictures are symmetric: the pair (i, j) and the pair (j, i) have the same
#' size; the angle that tells them apart is not drawn.
#'
#' \strong{Colours.} All panels of one plot share the same colours, from 0 at
#' the lowest to the largest value at the highest (always 1 for the coherence),
#' so that frequencies can be compared. Missing values are left blank.
#'
#' \strong{Layout.} The panels are put in a grid with as many columns as the
#' square root of their number, rounded up, unless \code{n_cols} says
#' otherwise. The plot sets its own grid on the current device and puts the old
#' settings back when it is done. The channel names are written along the
#' pictures when there are 20 channels or fewer.
#'
#' @param x An object of class 'eeg_cross_spectrum'.
#' @param mode Character. \code{"csd"} (default) or \code{"coh"}.
#' @param squared Logical. Only for \code{mode = "coh"}: \code{FALSE} (default)
#'   for the coherence, \code{TRUE} for the magnitude-squared coherence.
#' @param n_cols Integer or NULL. How many panels side by side before a new row
#'   is started. Default: the square root of the number of panels, rounded up.
#' @param colorbar Logical. Draw the colour bar? Default \code{TRUE}.
#' @param col Character vector of two or more colours, from low to high, between
#'   which the colours are mixed. Default \code{NULL}: the viridis colours.
#' @param main Character or NULL. A title in place of the one that is made from
#'   the mode. \code{""} for none.
#' @param ... Not used. Anything given here is an error, so that a misspelt
#'   argument is not lost.
#'
#' @return Invisibly, a list with what was drawn: \code{values} (a list with one
#'   matrix of channels x channels for each panel, named after its frequency or
#'   band), \code{frequencies}, \code{mode}, \code{zlim} (the two ends of the
#'   colours), \code{n_cols}, \code{n_rows} and \code{channels}.
#'
#' @examples
#' \dontrun{
#'   epochs <- epoch_eeg(eeg, events = 1, tmin = -0.2, tmax = 1)
#'   cs <- eeg_cross_spectrum(epochs)
#'
#'   # A panel for every frequency: here only 8 to 12 Hz, 5 panels. All the
#'   # frequencies of cs are too many panels for an ordinary figure
#'   plot(eeg_cross_spectrum(epochs, fmin = 8, fmax = 12))
#'   bands <- eeg_cross_spectrum_mean(cs, fmin = c(4, 8, 13),
#'                                    fmax = c(7, 12, 30))
#'   plot(bands, mode = "coh")         # three panels
#'   plot(bands, mode = "coh", n_cols = 3, col = c("white", "darkred"))
#' }
#'
#' @seealso \code{\link{eeg_cross_spectrum}},
#'   \code{\link{eeg_cross_spectrum_mean}}, \code{\link{eeg_coherence}}
#' @importFrom graphics axis box grconvertX grconvertY image mtext par rect text
#'   title
#' @importFrom grDevices colorRampPalette
#' @export
plot.eeg_cross_spectrum <- function(x,
                                    mode     = c("csd", "coh"),
                                    squared  = FALSE,
                                    n_cols   = NULL,
                                    colorbar = TRUE,
                                    col      = NULL,
                                    main     = NULL,
                                    ...) {
  .xspec_check_result(x, "plot.eeg_cross_spectrum()")
  mode <- match.arg(mode)
  extra <- list(...)
  if (length(extra) > 0L) {
    stop("plot.eeg_cross_spectrum(): unused argument",
         if (length(extra) > 1L) "s", ": ",
         paste(if (is.null(names(extra))) rep("", length(extra)) else names(extra),
               collapse = ", "), call. = FALSE)
  }
  if (!.xspec_is_flag(squared)) {
    stop("plot.eeg_cross_spectrum(): squared must be TRUE or FALSE.",
         call. = FALSE)
  }
  if (!.xspec_is_flag(colorbar)) {
    stop("plot.eeg_cross_spectrum(): colorbar must be TRUE or FALSE.",
         call. = FALSE)
  }
  if (!is.null(n_cols) && (!is.numeric(n_cols) || length(n_cols) != 1L ||
                           !is.finite(n_cols) || n_cols < 1 ||
                           n_cols != round(n_cols))) {
    stop("plot.eeg_cross_spectrum(): n_cols must be a whole number of 1 or ",
         "more, or NULL.", call. = FALSE)
  }
  if (!is.null(col) && (!is.character(col) || length(col) < 2L)) {
    stop("plot.eeg_cross_spectrum(): col must be two or more colours, from ",
         "low to high, or NULL.", call. = FALSE)
  }
  if (!is.null(main) && (!is.character(main) || length(main) != 1L ||
                         is.na(main))) {
    stop("plot.eeg_cross_spectrum(): main must be one piece of text, or NULL.",
         call. = FALSE)
  }

  S    <- x[["csd"]]
  n_ch <- dim(S)[1L]
  n_f  <- dim(S)[3L]
  chan <- if (is.null(x[["channels"]])) as.character(seq_len(n_ch)) else x[["channels"]]
  labels <- if (!is.null(x[["bands"]])) {
    .xspec_band_labels(x)
  } else {
    as.character(round(x[["frequencies"]], 3))
  }

  # what is drawn: one matrix for each frequency or band
  size <- if (mode == "coh") eeg_coherence(x, squared)[["coherence"]] else Mod(S)
  values <- lapply(seq_len(n_f), function(k) {
    matrix(size[, , k], n_ch, n_ch, dimnames = list(chan, chan))
  })
  names(values) <- paste(labels, "Hz")
  top  <- suppressWarnings(max(unlist(values), na.rm = TRUE))
  zlim <- if (mode == "coh") c(0, 1) else c(0, if (is.finite(top) && top > 0) top else 1)

  anchors <- if (is.null(col)) {
    c("#440154", "#472D7B", "#3B528B", "#2C728E", "#21908C", "#27AD81",
      "#5DC863", "#AADC32", "#FDE725")
  } else {
    col
  }
  colours <- colorRampPalette(anchors)(255L)

  if (is.null(n_cols)) n_cols <- ceiling(sqrt(n_f))
  n_cols <- as.integer(n_cols)
  n_rows <- as.integer(ceiling(n_f / n_cols))
  if (is.null(main)) {
    main <- if (mode == "csd") {
      "Cross-spectral density (uV^2/Hz)"
    } else if (squared) {
      "Coherence, squared"
    } else {
      "Coherence"
    }
  }
  has_title <- nzchar(main)
  named     <- n_ch <= 20L

  old_par <- par(mfrow = c(n_rows, n_cols), pty = "s",
                 mar   = if (named) c(3.2, 3.2, 1.6, 0.6) else c(0.6, 0.6, 1.6, 0.6),
                 oma   = c(0, 0, if (has_title) 2.5 else 0.5,
                           if (colorbar) 6 else 0.5))
  on.exit(par(old_par), add = TRUE)

  edges <- seq_len(n_ch + 1L) - 0.5          # row 1 is drawn at the top
  for (k in seq_len(n_f)) {
    image(edges, edges, t(values[[k]])[, n_ch:1L, drop = FALSE],
          col = colours, zlim = zlim, axes = FALSE, xlab = "", ylab = "")
    box()
    title(main = paste(labels[k], "Hz"), line = 0.4, font.main = 1,
          cex.main = 0.9)
    if (named) {
      if (k + n_cols > n_f) {                # the last panel of its column
        axis(1, at = seq_len(n_ch), labels = chan, las = 2, cex.axis = 0.6,
             tick = FALSE, line = -0.5)
      }
      if ((k - 1L) %% n_cols == 0L) {        # the first panel of its row
        axis(2, at = n_ch:1L, labels = chan, las = 1, cex.axis = 0.6,
             tick = FALSE, line = -0.5)
      }
    }
  }
  if (colorbar) {
    .xspec_colour_bar(colours, zlim, if (mode == "csd") "CSD" else "Coherence")
  }
  if (has_title) mtext(main, outer = TRUE, line = 0.6, font = 2)

  invisible(list(values      = values,
                 frequencies = x[["frequencies"]],
                 mode        = mode,
                 zlim        = zlim,
                 n_cols      = n_cols,
                 n_rows      = n_rows,
                 channels    = chan))
}
