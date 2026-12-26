# eeganalysis

<img src="man/figures/logo.png" align="right" height="139"/>

*eeganalysis* gives EEG researchers a straightforward R-native workflow — from raw BioSemi recordings to epoched, analysis-ready data — without leaving the R ecosystem.

Author: Christos Dalamarinis

Contact: [dalamarinischristos\@gmail.com](mailto:dalamarinischristos@gmail.com)

<!-- badges: start -->

[![R-CMD-check](https://github.com/ChristosDalamarinis/eeganalysis/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/ChristosDalamarinis/eeganalysis/actions/workflows/R-CMD-check.yaml) [![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental) ![Version](https://img.shields.io/badge/version-0.0.0.9000-blue) ![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg) ![Last Commit](https://img.shields.io/github/last-commit/ChristosDalamarinis/eeganalysis)

<!-- badges: end -->

## Installation

You can install the *eeganalysis* package from GitHub using the following command:

``` r
# install.packages("devtools") # Uncomment if devtools is not installed
devtools::install_github("dalamarinischristos/eeganalysis")
```

## Status

Version 0.0.0.9000 — under active development. Currently reads BioSemi `.bdf` files; additional formats (`.edf`, `.set`) are planned.

## Features

| Stage | Function(s) | Status |
|------------------------|------------------------|------------------------|
| Import BioSemi `.bdf` | `read_bdf_native()` | ✅ |
| Adding and removing events by hand (add events at the times of a stimulation, a cue or a button press from a log, or a regular schedule for resting-state windows, when the recording has no trigger for them; remove events by code, for example a junk or test trigger) | `add_events()`, `remove_events()` | ✅ |
| Channel inspection & type assignment | `inspect_biosemi_file()`, `detect_external_channels()`, `set_channel_types()` | ✅ |
| Cutting and joining recordings (choose, drop, rename, add and combine channels; trim the start and end; join runs) | `pick_channels()`, `pick_types()`, `drop_channels()`, `rename_channels()`, `add_channels()`, `combine_channels()`, `eeg_crop()`, `eeg_concatenate()` | ✅ |
| Stimulation-artifact removal (replace the few milliseconds after each stimulator pulse or shock with a straight line, zeros or a baseline average; continuous and epoched data) | `fix_stim_artifact()` | ✅ |
| Downsampling / Filtering (FIR or Butterworth IIR bandpass, highpass, lowpass and notch; zero-phase or causal; spectrum-fit removal of line noise) | `downsample()`, `eeg_bandpass()`, `eeg_notch()` | ✅ |
| Filtering plain numbers (a row or a matrix that is not in an `eeg` object; the same filters as `eeg_bandpass()`) | `filter_data()` | ✅ |
| Looking at a filter (impulse response, magnitude in dB and group delay; FIR or IIR, zero-phase or causal) | `plot_filter()` | ✅ |
| Bad-channel detection & repair | `find_bad_channels()`, `interpolate_bads()` | ✅ |
| Electrode bridging (detect and repair neighbouring electrodes shorted together by gel) | `find_bridged_electrodes()`, `interpolate_bridged_electrodes()` | ✅ |
| Time-range annotations (bad stretches) | `annotate_amplitude()`, `annotate_muscle()`, `annotate_nan()`, `annotate_break()` | ✅ |
| Re-referencing (incl. adding back a reference electrode the file never stored) | `eeg_rereference()`, `add_reference_channels()` | ✅ |
| Bipolar referencing (e.g. VEOG/HEOG from a raw electrode pair) | `set_bipolar_reference()` | ✅ |
| ICA artifact removal (fit, auto-detect, exclude, apply) | `fit_ica()`, `find_bads_eog()`, `find_bads_ecg()`, `find_bads_muscle()`, `apply_ica()` | ✅ |
| EOG regression (fast alternative to ICA for eye artifacts; continuous and epoched data) | `fit_eog_regression()`, `apply_eog_regression()`, `subtract_evoked()` | ✅ |
| Epoching & visualization | `epoch_eeg()`, `plot_epochs()` | ✅ |
| Spectral analysis (amplitude, power and phase by FFT; power per Hz by Welch's method or by multitaper; power in the delta, theta, alpha, beta and gamma bands or in bands of your own; continuous, epoched and evoked data; brain channels by default, with `channels` and `exclude` to choose others; "bad" stretches left out of the Welch and multitaper estimates) | `eeg_fft()`, `eeg_psd_welch()`, `eeg_multitaper()`, `eeg_band_power()` | ✅ |
| Time-frequency analysis (power of each channel at each frequency and each moment, by Morlet wavelets or by multitaper; continuous data, where values that depend on a "bad" stretch are set to `NA`, epochs, with the average power and the inter-trial coherence of each condition, and averaged data, with the power of each condition's average; baseline correction of the power, as a difference, ratio, percent change or z-score; a picture of time against frequency) | `eeg_tfr()`, `eeg_tfr_baseline()`, `plot()` | ✅ |
| Short-time Fourier transform and back (each channel cut into short overlapping windows, which gives one complex number for each channel, frequency and time step; change some of them, for example set a few frequencies to zero for a few seconds, and turn them back into the signal; continuous, epoched and averaged data) | `eeg_stft()`, `eeg_istft()` | ✅ |
| Cross-spectral density (for every pair of channels and every frequency, how much the two share that rhythm and which of them is ahead; from epochs, by the Fourier, multitaper or Morlet method; the mean over a band such as 8 to 12 Hz or over several bands; the coherence and the phase lag of each pair; a picture of the matrices, one panel for each frequency or band) | `eeg_cross_spectrum()`, `eeg_cross_spectrum_mean()`, `eeg_coherence()`, `plot()` | ✅ |
| Hilbert transform (amplitude envelope or phase of each channel; continuous and epoched data) | `apply_hilbert()` | ✅ |
| Topography & montage | `plot_topography()`, `create_montage()`, `read_custom_montage()` | ✅ |
| Current source density (reference-free surface Laplacian; continuous and epoched data) | `compute_csd()` | ✅ |
| ERP averaging | `average_epochs()` | ⚠️ in development |

The real-head layouts `colin27_1020` and `colin27_1005` of `create_montage()` use the electrode position tables of the [FieldTrip](https://www.fieldtriptoolbox.org) toolbox (Robert Oostenveld and the FieldTrip developers), included unchanged under the GNU General Public License, version 3 or later.

## Dependencies

- **dbscan** — Local Outlier Factor bad-channel detection
- **geometry** — the typical distance between electrodes, which sets the ring of extra points of the scalp maps
- **MASS** — matrix inverse for bad-channel interpolation
- **plotly** — interactive 3D electrode plots

## Quick Start

``` r
library(eeganalysis)
```

### Import and inspect

``` r
eeg_data <- read_bdf_native("path/to/your/file.bdf")
inspect_biosemi_file("path/to/your/file.bdf")
inspect_triggers(eeg_data)
```

### Downsample and filter

``` r
eeg_data <- downsample(eeg_data, target_rate = 256)
eeg_data <- eeg_bandpass(eeg_data, l_freq = 0.1, h_freq = 40)
eeg_data <- eeg_notch(eeg_data, freqs = 50)
eeg_data <- eeg_notch(eeg_data, method = "spectrum_fit")   # alternative: finds the line noise itself and subtracts it
eeg_data <- eeg_notch(eeg_data, freqs = c(50, 100, 150), method = "spectrum_fit",
                      search_width = c(1, 2, 3), filter_length = "5s")   # same, but only looks within 1, 2 and 3 Hz of the mains and its harmonics: follows a wandering hum, never touches a tagging frequency
```

### Find and repair bad channels

``` r
eeg_data <- set_montage(eeg_data, create_montage())   # scalp positions, needed for repair
eeg_data <- find_bad_channels(eeg_data)
eeg_data <- interpolate_bads(eeg_data)
```

### Re-reference to average

``` r
eeg_data <- eeg_rereference(eeg_data, ref = "average")
```

### Remove artifacts with ICA

``` r
ica <- new_ica(n_components = 20)
ica <- fit_ica(ica, eeg_data)
plot_ica_sources(ica, eeg_data)                 # inspect components
ica <- set_exclude(ica, components = c(1, 3))   # mark eye/muscle artifacts
eeg_data <- apply_ica(ica, eeg_data)
```

### Extract epochs around events

``` r
epochs <- epoch_eeg(eeg_data, events = c(1, 2), tmin = -0.2, tmax = 0.8)
```

### Look at the spectrum

``` r
psd        <- eeg_psd_welch(eeg_data)                     # power per Hz of the brain channels
bands      <- eeg_band_power(eeg_data, exclude = "bads")  # delta, theta, alpha, beta, gamma; channels marked bad left out
everything <- eeg_psd_welch(eeg_data, channels = "all")   # every row, the eye and trigger rows too
```

### Look at when the frequencies appear

``` r
tfr <- eeg_tfr(eeg_data, freqs = 4:30, decim = 4)                   # power: channels x frequencies x times; high-pass filter first
plot(tfr$times, tfr$power[1, tfr$frequencies == 10, ], type = "l")   # 10 Hz power of the first channel over time

long_epochs <- epoch_eeg(eeg_data, events = c(1, 2), tmin = -1.5, tmax = 2.5)   # long enough for the 4 Hz wavelet
tfr_epochs  <- eeg_tfr(long_epochs, freqs = 4:30, decim = 4)                    # power and inter-trial coherence, one array per condition
tfr_evoked  <- eeg_tfr(average_epochs(long_epochs), freqs = 4:30, decim = 4)    # power of each average: only what is locked to the event
tfr_change  <- eeg_tfr_baseline(tfr_epochs, c(-0.8, -0.3), mode = "logratio")  # power compared with the time before the event
plot(tfr_change, channels = 1)                                                  # picture of the first channel: time against frequency, one panel per condition

# The multitaper method instead of Morlet wavelets (do not compare the numbers of the two)
tfr_mt      <- eeg_tfr(long_epochs, freqs = 4:30, decim = 4, method = "multitaper")
```

### Change a chosen time and frequency

``` r
st   <- eeg_stft(eeg_data, window_length = 1)    # short-time Fourier transform: channels x frequencies x time steps
hz   <- st$frequencies >= 20 & st$frequencies <= 40
when <- st$times >= 10 & st$times <= 12
st$values[, hz, when] <- 0                       # 20 to 40 Hz set to zero in the time steps from 10 to 12 s (say a muscle burst); their windows reach a little beyond
eeg_changed <- eeg_istft(st)                     # a recording again; rows that were not transformed are untouched
# This is not a filter: to filter a whole recording use eeg_bandpass() or eeg_notch()

st_epochs <- eeg_stft(epochs, window_length = 0.5)   # epochs and averaged data: a fourth dimension, one entry for each epoch or condition
```

### Look at which channels move together

``` r
cs    <- eeg_cross_spectrum(epochs)                           # every pair of channels at every frequency, all epochs together: channels x channels x frequencies
coh   <- eeg_coherence(cs)                                    # how much each pair shares each frequency (0 to 1) and which channel is ahead (degrees)
alpha <- eeg_cross_spectrum_mean(cs, fmin = 8, fmax = 12)     # the mean over 8 to 12 Hz: one matrix of channels x channels
plot(alpha, mode = "coh")                                     # the coherence of every pair as a picture; the first channel is on top

# Several bands at once, one picture for each
bands <- eeg_cross_spectrum_mean(cs, fmin = c(4, 8, 13), fmax = c(7, 12, 30))

# The multitaper method, and the Morlet method at frequencies of your own (do not compare the numbers of the three)
cs_mt <- eeg_cross_spectrum(epochs, method = "multitaper")
cs_mo <- eeg_cross_spectrum(epochs, method = "morlet", frequencies = c(6, 10, 20), n_cycles = 3)
```

## Contributing

Contributions to the *eeganalysis* package are welcome! If you would like to contribute, please fork the repository and submit a pull request with your changes. Please ensure that your code follows the existing style and includes appropriate documentation and tests. Note: currently focusing on Biosemi files, other formats will be added in future releases.

## Folder structure

``` text
eeganalysis
│
├── R/                                       ← Package source code
│   ├── eeg_class.R                          ← Core EEG data structure
│   │   ├── new_eeg()                        ← Create an eeg object
│   │   └── print.eeg()                      ← Display eeg object nicely
│   │
│   ├── read_bdf_native.R                    ← BioSemi file import
│   │   └── read_bdf_native()                ← Import .bdf files
│   │
│   ├── extract_bdf_events.R                 ← Trigger/event extraction
│   │   ├── extract_bdf_events()             ← Parse trigger codes from status channel
│   │   ├── summary_bdf_events()             ← Summarize extracted events
│   │   └── validate_bdf_events()            ← Validate and report on events
│   │
│   ├── label_bdf_events.R                   ← Event labeling
│   │   ├── label_bdf_events()               ← Attach human-readable labels to trigger codes
│   │   └── apply_trigger_labels()           ← Apply a label scheme to events
│   │
│   ├── events.R                             ← Adding and removing events by hand
│   │   ├── add_events()                     ← Add events (a time and a code each) when the recording has no trigger for them
│   │   └── remove_events()                  ← Remove events by their code (a junk or test trigger, or an event in the way of a new one)
│   │
│   ├── channel_info2.R                      ← Electrode database & channel inspection
│   │   ├── get_electrode_database()         ← Access 64-ch BioSemi electrode database
│   │   ├── get_electrode_position()         ← Get coordinates for a specific electrode
│   │   ├── scan_biosemi_channels()          ← Quick channel-name scan of a .bdf file
│   │   ├── inspect_biosemi_file()           ← Preview a .bdf file without full import
│   │   └── detect_electrode_naming_system() ← Identify naming convention (10-20/10-10/BioSemi)
│   │
│   ├── plot_electrode_3d.R                  ← 3D plots of electrode positions
│   │   ├── plot_electrode_3d()              ← 3D electrode plot, the 64 BioSemi or any layout (Cartesian)
│   │   └── plot_electrode_3d_spherical()    ← 3D electrode plot, the 64 BioSemi or any layout (spherical)
│   │
│   ├── setexchannels.R                      ← External-channel name lookup (suggestion only)
│   │   └── detect_external_channels()       ← Suggest candidates by matching known BioSemi ports
│   │
│   ├── channel_types.R                      ← Channel role assignment
│   │   └── set_channel_types()              ← Set eeg/eog/ecg/emg/.../status type per channel
│   │
│   ├── channels.R                           ← Cutting a recording up and joining it: choose, drop, rename, add, combine channels; crop; join
│   │   ├── pick_channels()                  ← Keep the channels you name
│   │   ├── pick_types()                     ← Keep the channels of a kind (eeg, eog, ...)
│   │   ├── drop_channels()                  ← Remove the channels you name
│   │   ├── rename_channels()                ← Change channel names
│   │   ├── add_channels()                   ← Append the channels of another eeg object
│   │   ├── combine_channels()               ← Merge groups of channels into one channel each
│   │   ├── eeg_crop()                       ← Cut time off the start and the end
│   │   └── eeg_concatenate()                ← Join recordings one after the other
│   │
│   ├── stim_artifact.R                      ← Stimulation-artifact removal (magnetic pulses, electrical shocks)
│   │   └── fix_stim_artifact()              ← Replace the short spike after each stimulation event: straight line, zeros or a baseline average
│   │
│   ├── downsample.R                         ← Smart downsampling
│   │   └── downsample()                     ← Downsample with anti-aliasing filter
│   │
│   ├── filter1.R                            ← FIR and IIR filtering
│   │   ├── eeg_bandpass()                   ← Bandpass/highpass/lowpass: Hamming-window FIR or Butterworth IIR, zero-phase or causal
│   │   ├── eeg_notch()                      ← Notch filter for line noise: multi-band FIR or Butterworth IIR, zero-phase or causal; or spectrum-fit (finds and subtracts the steady waves, finer frequency ruler)
│   │   └── filter_data()                    ← Same filter as eeg_bandpass() on plain numbers (a vector or matrix), no eeg object needed
│   │
│   ├── plot_filter.R                        ← Looking at a filter
│   │   └── plot_filter()                    ← Impulse response, magnitude (dB) and group delay of an eeg_bandpass() or eeg_notch() filter
│   │
│   ├── bad_channels.R                       ← Bad-channel detection
│   │   └── find_bad_channels()              ← Flat/amplitude/outlier + spatial + LOF checks
│   │
│   ├── interpolate.R                        ← Bad-channel repair
│   │   └── interpolate_bads()               ← Spherical-spline interpolation (MNE-matched)
│   │
│   ├── bridging.R                           ← Gel-bridged electrode detection & repair
│   │   ├── find_bridged_electrodes()        ← Find electrode pairs shorted together by gel
│   │   ├── interpolate_bridged_electrodes() ← Rebuild bridged electrodes (adds a virtual electrode)
│   │   └── print.eeg_bridges()              ← Display bridging results nicely
│   │
│   ├── annotations.R                        ← Time-range bad-data marking
│   │   ├── annotate_amplitude()             ← Flag flat/spiking stretches (or bad channels)
│   │   ├── annotate_muscle()                ← Flag EMG bursts (high-freq envelope z-score)
│   │   ├── annotate_nan()                   ← Flag amplifier dropouts (NA runs), per channel
│   │   └── annotate_break()                 ← Flag dead time between experimental blocks
│   │
│   ├── rereference.R                        ← Re-referencing utilities
│   │   ├── eeg_rereference()                ← Change reference scheme (average/custom)
│   │   └── add_reference_channels()         ← Add an unstored reference electrode back as a zero channel
│   │
│   ├── bipolar.R                            ← Bipolar channel derivation
│   │   └── set_bipolar_reference()          ← Derive a channel as anode minus cathode (e.g. VEOG)
│   │
│   ├── ica1.R                               ← ICA artifact removal
│   │   ├── new_ica()                        ← Create an ICA container
│   │   ├── fit_ica()                        ← Decompose data (PCA + FastICA)
│   │   ├── get_sources()                    ← Get component time courses
│   │   ├── plot_ica_sources()               ← Plot component time courses
│   │   ├── get_component_topography()       ← Get a component's scalp topography
│   │   ├── plot_ica_topography()            ← Plot a component's scalp topography
│   │   ├── ica_component_summary()          ← Summary table of components
│   │   ├── set_exclude()                    ← Mark components for removal
│   │   ├── apply_ica()                      ← Reconstruct data without excluded components
│   │   ├── plot_ica_overlay()               ← Before/after overlay for a channel
│   │   └── print.eeg_ica()                  ← Display ICA object nicely
│   │
│   ├── ica_detect.R                         ← ICA Phase 2: automatic bad-component detection
│   │   ├── find_bads_eog()                  ← Flag eye-movement components (EOG correlation)
│   │   ├── find_bads_ecg()                  ← Flag heartbeat components (ECG correlation or CTPS)
│   │   ├── find_bads_muscle()               ← Flag muscle components (spectral slope + topography)
│   │   └── corrmap()                        ← Match a template topography across subjects' ICAs
│   │
│   ├── regression.R                         ← EOG regression for eye artifacts (continuous + epoched)
│   │   ├── new_eog_regression()             ← Create/validate an EOG regression model
│   │   ├── subtract_evoked()                ← Hide each trial's evoked response before fitting
│   │   ├── fit_eog_regression()             ← Learn per-channel weights from the EOG channel(s)
│   │   ├── apply_eog_regression()           ← Subtract weight × EOG from each EEG channel
│   │   └── print.eeg_eog_regression()       ← Display regression model nicely
│   │
│   ├── montage.R                            ← Electrode montage handling
│   │   ├── new_montage()                    ← Create a montage object
│   │   ├── create_montage()                 ← Build a montage from a BioSemi cap layout (16 to 256 channels), the standard 10-20 / 10-10 / 10-05 system or the same systems measured on a real head (colin27)
│   │   ├── set_montage()                    ← Attach a montage, or a built-in layout by name (e.g. "standard_1020"), to an eeg object
│   │   ├── print.montage()                  ← Display montage object nicely
│   │   └── read_custom_montage()            ← Read a montage from an .elc, .sfp, .csv, .tsv or .txt file
│   │
│   ├── montage_templates.R                  ← The front door to the layouts behind create_montage(): the names of the layouts and the table of each
│   │
│   ├── montage_biosemi.R                    ← BioSemi cap layouts (16/32/64/128/160/256) and the BioSemi channels that are not on the scalp (EXG1-8, GSR, Erg, Resp, Plet, Temp, Status)
│   │
│   ├── montage_standard.R                   ← Standard 10-20 (19 electrodes), 10-10 (72) and 10-05 (335) layouts, computed from the rules that define the systems
│   │
│   ├── montage_colin27.R                    ← Real-head 10-10 (94 electrodes) and 10-05 (343) layouts, read from FieldTrip's electrode tables
│   │
│   ├── topography.R                         ← Scalp topography plotting
│   │   └── plot_topography()                ← Interpolated scalp-map plot
│   │
│   ├── topomap_interpolation.R              ← The smooth surface behind the scalp maps: a mesh of triangles between the electrodes with a cubic surface over it, written in R
│   │
│   ├── csd.R                                ← Current source density (surface Laplacian)
│   │   └── compute_csd()                    ← Reference-free spherical-spline Laplacian (continuous or epoched)
│   │
│   ├── epoch2.R                             ← Epoching functions
│   │   ├── inspect_triggers()               ← Inspect event triggers before epoching
│   │   ├── epoch_eeg()                      ← Extract time-locked epochs around events
│   │   └── plot_epochs()                    ← Visualize extracted epochs
│   │
│   ├── erp_analysis.R                       ← ERP averaging (in development)
│   │   └── average_epochs()                 ← Average epochs into an ERP
│   │
│   ├── fourier.R                            ← Spectral analysis of continuous, epoched and evoked data (brain channels by default; `channels` and `exclude` choose others)
│   │   ├── eeg_fft()                        ← One-sided FFT spectrum: amplitude, power and phase, corrected for the window
│   │   ├── eeg_psd_welch()                  ← Welch's method: power per Hz, leaves out "bad" stretches
│   │   ├── eeg_multitaper()                 ← Multitaper (DPSS): power per Hz, leaves out "bad" stretches
│   │   ├── eeg_band_power()                 ← Power in delta, theta, alpha, beta, gamma or your own bands: total or average, absolute or relative
│   │   └── print.eeg_spectrum()             ← Display spectrum object nicely
│   │
│   ├── time_frequency.R                     ← Time-frequency analysis: when each frequency appears (continuous, epoched and averaged data)
│   │   ├── eeg_tfr()                        ← Power at each frequency and moment, by Morlet wavelets or multitaper; for epochs also inter-trial coherence
│   │   ├── eeg_tfr_baseline()               ← Power compared with a baseline: difference, ratio, percent change or z-score
│   │   ├── plot.eeg_tfr()                   ← Picture of a result: time against frequency, the value as a colour
│   │   └── print.eeg_tfr()                  ← Display time-frequency object nicely
│   │
│   ├── stft.R                               ← Short-time Fourier transform and back (continuous, epoched and averaged data)
│   │   ├── eeg_stft()                       ← One complex number for each channel, frequency and time step
│   │   ├── eeg_istft()                      ← The signal again from those numbers, changed or not
│   │   └── print.eeg_stft()                 ← Display short-time Fourier transform object nicely
│   │
│   ├── cross_spectrum.R                     ← Cross-spectral density of epochs: how much each pair of channels shares a rhythm, and which is ahead
│   │   ├── eeg_cross_spectrum()             ← Fourier, multitaper or Morlet method: one complex number for each pair of channels and each frequency
│   │   └── print.eeg_cross_spectrum()       ← Display cross-spectral density object nicely
│   │
│   ├── cross_spectrum_tools.R               ← What to do with a cross-spectral density
│   │   ├── eeg_cross_spectrum_mean()        ← Mean over one band of frequencies or several, such as 8 to 12 Hz
│   │   ├── eeg_coherence()                  ← How much each pair shares a rhythm (0 to 1) and which channel is ahead (phase lag in degrees)
│   │   ├── plot.eeg_cross_spectrum()        ← Picture of the matrices: one panel for each frequency or band, the value as a colour
│   │   └── print.eeg_coherence()            ← Display coherence object nicely
│   │
│   ├── hilbert.R                            ← Hilbert transform (envelope and phase)
│   │   └── apply_hilbert()                  ← Replace channels by their envelope or phase (continuous or epoched)
│   │
│   ├── plot_signal.R                        ← Raw signal plotting
│   │   └── plot_eeg_signal()                ← Plot raw/continuous EEG traces
│   │
│   ├── eeg_summary.R                        ← Dataset diagnostics
│   │   └── eeg_summary()                    ← Print a diagnostic summary of an eeg object
│   │
│   └── imports.R                            ← Centralized @importFrom declarations
│
├── man/                                     ← Auto-generated help files (230, one per exported/internal function)
│   ├── new_eeg.Rd
│   ├── read_bdf_native.Rd
│   ├── find_bad_channels.Rd
│   ├── interpolate_bads.Rd
│   ├── fit_ica.Rd
│   ├── apply_ica.Rd
│   └── ...Rd                                ← Remaining help files
│
├── tests/testthat/                          ← Unit tests (testthat, one file per module, 53 total)
│   ├── test-read_bdf_native.R
│   ├── test-ica1.R
│   ├── test-bad_channels.R
│   ├── test-interpolate.R
│   └── ...R                                 ← Remaining test files
│
├── inst/extdata/fieldtrip/                  ← FieldTrip's electrode tables (standard_1020.elc, standard_1005.elc), unchanged copies behind the colin27 layouts
│
├── vignettes/                               ← Long-form guides (they run on simulated data)
│   └── getting-started.Rmd                  ← A first full pipeline: filter, clean, epoch, map
│
├── NAMESPACE                                ← Exported functions (auto-generated)
├── DESCRIPTION                              ← Package metadata
├── LICENSE.md                               ← License text (GPL-3)
├── README.md                                ← Package overview
├── .gitignore                               ← Git ignore rules
├── .Rbuildignore                            ← Build ignore rules
└── eeganalysis.Rproj                        ← RStudio project file
```

Note: this structure is expanded and updated as new modules are added.
