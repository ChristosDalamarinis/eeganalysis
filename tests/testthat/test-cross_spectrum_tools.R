# ============================================================================
#                 Test File for cross_spectrum_tools.R
# ============================================================================
#
# cross_spectrum_tools.R holds what the user can do with the result of
# eeg_cross_spectrum(): take the mean over frequency bands, get the coherence
# and the phase lag of every pair of channels, and draw the matrices. The
# numbers of the mean, the coherence and the picture are compared with what the
# reference implementation gives for the same trials, and everything else is
# tested on small cross-spectra made by hand, whose answers can be worked out
# on paper.
#
# Functions tested:
#   1. eeg_cross_spectrum_mean()
#   2. eeg_coherence()
#   3. print.eeg_coherence()
#   4. plot.eeg_cross_spectrum()
#   5. print.eeg_cross_spectrum() for a mean over bands (the changed part)
#
# Test suites:
#   1. The mean over bands: reference numbers
#   2. The mean over bands: known answers
#   3. The mean over bands: the ends of the bands, the defaults and the errors
#   4. Coherence and phase lag: reference numbers
#   5. Coherence and phase lag: known answers
#   6. Coherence and phase lag: missing values, arguments and the result
#   7. What is printed
#   8. The picture: reference numbers and what is drawn
#   9. The picture: layout, colours, arguments
# ============================================================================

# ----------------------------------------------------------------------------
# Test data: 3 channels, n_t samples at n_t Hz, 5 trials, made with sin() and
# cos() only, so that the same numbers can be made in any language. The
# reference numbers below come from the same trials.
# ----------------------------------------------------------------------------

ref_data <- function(n_ep = 5L, n_t = 16L) {
  sr <- n_t
  t  <- 0:(n_t - 1L)
  x  <- array(0, dim = c(3L, n_t, n_ep))
  for (e in seq_len(n_ep)) {
    base <- 0.9 * e
    x[1, , e] <- 2.0 * sin(2 * pi * 3 * t / sr + base) +
      0.5 * cos(0.37 * t * e + 0.2)
    x[2, , e] <- 1.5 * sin(2 * pi * 3 * t / sr + base - 0.8) +
      0.7 * sin(0.51 * t + e) + 0.3
    x[3, , e] <- sin(2 * pi * 5 * t / sr + 2 * base) +
      0.6 * cos(0.23 * t * e + 3) + 0.1 * t
  }
  x
}

# Epochs around the data, with the baseline set so that there is no warning
# about slow drifts
cs_epochs <- function(data = ref_data(), sr = 16,
                      times = (seq_len(dim(data)[2L]) - 1L) / sr,
                      channels = c("A", "B", "C", "D")[seq_len(dim(data)[1L])],
                      types = rep("eeg", dim(data)[1L])) {
  dimnames(data) <- list(channels, NULL, NULL)
  structure(list(data = data, channels = channels, times = times,
                 events = data.frame(type = rep(1L, dim(data)[3L])),
                 sampling_rate = sr, channel_types = types,
                 bads = character(0), baseline = c(0, 0.1),
                 baseline_method = "mean"),
            class = "eeg_epochs")
}

cs <- function(ep, ...) eeg_cross_spectrum(ep, verbose = FALSE, ...)

# The biggest difference, relative to the biggest value
rel_diff <- function(a, b) max(Mod(a - b)) / max(Mod(b))

# 64 time points at 64 Hz, 5 trials: 32 frequencies, 1 to 32 Hz in steps of 1
ep64 <- function() cs_epochs(ref_data(5L, 64L), sr = 64)
base_cs <- cs(ep64())

# A cross-spectrum made by hand for two channels, A and B: the power of each
# (s11, s22) and the cross-spectrum (s12), one value for each frequency. The
# other half of the matrix is the conjugate, as in a real result.
two_channels <- function(s11, s22, s12) {
  n <- length(s11)
  a <- array(0 + 0i, dim = c(2L, 2L, n),
             dimnames = list(c("A", "B"), c("A", "B"), NULL))
  a[1, 1, ] <- s11
  a[2, 2, ] <- s22
  a[1, 2, ] <- s12
  a[2, 1, ] <- Conj(s12)
  a
}

# A result made by hand around such an array
fake_cs <- function(csd, frequencies = seq_len(dim(csd)[3L])) {
  channels <- dimnames(csd)[[1L]]
  structure(list(csd = csd, frequencies = frequencies, channels = channels,
                 channel_types = rep("eeg", length(channels)),
                 method = "fourier", n_fft = 64L, tmin = 0, tmax = 1,
                 n_times = 64L, n_epochs = 5L, sampling_rate = 64,
                 units = "uV^2/Hz"),
            class = "eeg_cross_spectrum")
}

# Three channels with a 10 Hz wave (sampling rate 64 Hz, 1 s: 10 Hz is on the
# grid). B is the wave of A delayed by 45 degrees. C is the wave of A with a
# phase that is spread evenly around the circle from trial to trial, so A and
# C do not work together.
lead_data <- function(n_ep = 12L) {
  t <- 0:63
  x <- array(0, dim = c(3L, 64L, n_ep))
  for (e in seq_len(n_ep)) {
    phi <- 0.7 * e
    x[1, , e] <- sin(2 * pi * 10 * t / 64 + phi)
    x[2, , e] <- sin(2 * pi * 10 * t / 64 + phi - pi / 4)
    x[3, , e] <- sin(2 * pi * 10 * t / 64 + phi + 2 * pi * e / n_ep)
  }
  x
}

# ----------------------------------------------------------------------------
# Reference numbers: what the reference implementation gives for the trials of
# ep64() (its voltages in uV, its answers in uV^2/Hz). They are in the file as
# numbers, so the test needs nothing but R.
#
# ref_mean_*: its mean over frequency bands of the Fourier cross-spectrum
# (32 frequencies, 1 to 32 Hz). Each holds, for every band, the number of
# frequencies in it (n_freq), the lowest and highest of them, their mean
# (centre), and the cross-spectrum of A with A (S11), A with B (S12) and B
# with C (S23). ref_mean_morlet is the mean of the Morlet cross-spectrum at 12,
# 16, 24 and 30 Hz (7 cycles) in the bands 11.5 to 16.4 and 23.5 to 30.
# ref_all_*: the coherence (squared) and the phase lag (degrees) of the pairs
# A-B (12), A-C (13) and B-C (23) at the 32 frequencies, from its matrices,
# with the formula of its picture; ref_three_*: the same for the three bands
# 4 to 7, 8 to 12 and 13 to 30 Hz.
# ref_plot_*: the matrices that its picture of the three bands draws (the size
# of the cross-spectrum in V^2/Hz, and the squared coherence), column by
# column, and the largest value that sets its colours.
# ----------------------------------------------------------------------------

ref_mean_all <- list(
  n_freq = c(32L),
  lowest = c(1.0),
  highest = c(32.0),
  centre = c(16.5),
  S11 = complex(real = c(0.060506345207666026),
          imaginary = c(0.0)),
  S12 = complex(real = c(0.03238499187764072),
          imaginary = c(0.03015371937705451)),
  S23 = complex(real = c(-0.004046213060025669),
          imaginary = c(-0.008387293864155824))
)

ref_mean_band <- list(
  n_freq = c(9L),
  lowest = c(4.0),
  highest = c(12.0),
  centre = c(8.0),
  S11 = complex(real = c(0.03785971261209257),
          imaginary = c(0.0)),
  S12 = complex(real = c(0.023402829342551595),
          imaginary = c(0.012207847447365234)),
  S23 = complex(real = c(-0.008151970531102401),
          imaginary = c(-0.02237395662243705))
)

ref_mean_three <- list(
  n_freq = c(4L, 5L, 18L),
  lowest = c(4.0, 8.0, 13.0),
  highest = c(7.0, 12.0, 30.0),
  centre = c(5.5, 10.0, 21.5),
  S11 = complex(real = c(0.07582316059967434, 0.007488954222027167, 0.002742585031390954),
          imaginary = c(0.0, 0.0, 0.0)),
  S12 = complex(real = c(0.05269258285589174, -2.8973468120519865e-05, 1.1503921010343013e-07),
          imaginary = c(0.02750775427956105, -3.207801839141777e-05, -3.8670529581765265e-08)),
  S23 = complex(real = c(-0.018318719023616994, -1.8571737090727876e-05, 8.390063308208585e-08),
          imaginary = c(-0.0503827470985313, 3.307575843834353e-05, -3.401137741784508e-07))
)

ref_mean_fmin <- list(
  n_freq = c(13L),
  lowest = c(20.0),
  highest = c(32.0),
  centre = c(26.0),
  S11 = complex(real = c(0.00019751174750209667),
          imaginary = c(0.0)),
  S12 = complex(real = c(3.7879697352816955e-08),
          imaginary = c(-9.706111304127002e-08)),
  S23 = complex(real = c(-5.19321878057074e-10),
          imaginary = c(-1.422897009522971e-10))
)

ref_mean_fmax <- list(
  n_freq = c(10L),
  lowest = c(1.0),
  highest = c(10.0),
  centre = c(5.5),
  S11 = complex(real = c(0.18637882075888476),
          imaginary = c(0.0)),
  S12 = complex(real = c(0.10363066624643785),
          imaginary = c(0.09649302692644478)),
  S23 = complex(real = c(-0.012948408253476814),
          imaginary = c(-0.02683800775409065))
)

ref_mean_nearest <- list(
  n_freq = c(8L),
  lowest = c(3.0),
  highest = c(10.0),
  centre = c(6.5),
  S11 = complex(real = c(0.1912106335212434),
          imaginary = c(0.0)),
  S12 = complex(real = c(0.10744346528902678),
          imaginary = c(0.09813318391305695)),
  S23 = complex(real = c(-0.014404842169968058),
          imaginary = c(-0.027114800810530085))
)

ref_mean_tie <- list(
  n_freq = c(7L),
  lowest = c(3.0),
  highest = c(9.0),
  centre = c(6.0),
  S11 = complex(real = c(0.21832404092233573),
          imaginary = c(0.0)),
  S12 = complex(real = c(0.12279397598733265),
          imaginary = c(0.1121503726311283)),
  S23 = complex(real = c(-0.016459803153018485),
          imaginary = c(-0.030995179968661666))
)

ref_mean_edge <- list(
  n_freq = c(32L),
  lowest = c(1.0),
  highest = c(32.0),
  centre = c(16.5),
  S11 = complex(real = c(0.060506345207666026),
          imaginary = c(0.0)),
  S12 = complex(real = c(0.03238499187764072),
          imaginary = c(0.03015371937705451)),
  S23 = complex(real = c(-0.004046213060025669),
          imaginary = c(-0.008387293864155824))
)

ref_mean_single <- list(
  n_freq = c(1L),
  lowest = c(10.0),
  highest = c(10.0),
  centre = c(10.0),
  S11 = complex(real = c(0.0014167817135971779),
          imaginary = c(0.0)),
  S12 = complex(real = c(-1.0109599114486709e-05),
          imaginary = c(1.2862886557629892e-05)),
  S23 = complex(real = c(-2.0115288615092708e-05),
          imaginary = c(4.785329639098225e-05))
)

ref_mean_listmin <- list(
  n_freq = c(29L, 13L),
  lowest = c(4.0, 20.0),
  highest = c(32.0, 32.0),
  centre = c(18.0, 26.0),
  S11 = complex(real = c(0.01345186014807125, 0.00019751174750209667),
          imaginary = c(0.0, 0.0)),
  S12 = complex(real = c(0.007263018445020727, 3.7879697352816955e-08),
          imaginary = c(0.003788618309199494, -9.706111304127002e-08)),
  S23 = complex(real = c(-0.0025298698146217513, -5.19321878057074e-10),
          imaginary = c(-0.006943852815992424, -1.422897009522971e-10))
)

ref_mean_listmax <- list(
  n_freq = c(10L, 20L),
  lowest = c(1.0, 1.0),
  highest = c(10.0, 20.0),
  centre = c(5.5, 10.5),
  S11 = complex(real = c(0.18637882075888476, 0.09680992488524764),
          imaginary = c(0.0, 0.0)),
  S12 = complex(real = c(0.10363066624643785, 0.05181598537372717),
          imaginary = c(0.09649302692644478, 0.04824595369664273)),
  S23 = complex(real = c(-0.012948408253476814, -0.006473940657865231),
          imaginary = c(-0.02683800775409065, -0.013419670129011215))
)

ref_mean_morlet <- list(
  n_freq = c(2L, 2L),
  lowest = c(12.0, 24.0),
  highest = c(16.0, 30.0),
  centre = c(14.0, 27.0),
  S11 = complex(real = c(0.008009167974131292, 0.0005383024918388455),
          imaginary = c(0.0, 0.0)),
  S12 = complex(real = c(0.0009814705744791553, 0.00023592200284703346),
          imaginary = c(0.00017832533101411514, 1.6666170562124285e-05)),
  S23 = complex(real = c(0.0004857961849877777, 0.00022227194105276576),
          imaginary = c(-0.00016095925099622626, 4.5801119069832665e-06))
)

ref_all_coh_sq_12 <- c(0.3088899472353183, 0.9998017372548872,
                       0.9952078065733461, 0.9446961944757946,
                       0.12247037777018108, 0.21167293591878064,
                       0.20423213273343613, 0.2124167009362798,
                       0.2407005660007189, 0.1984824669706018,
                       0.1967832089435985, 0.19760944177288434,
                       0.22263149421510897, 0.11826685517699448,
                       0.09785973162222979, 0.09613620873062552,
                       0.11464891669029773, 0.20180751270095384,
                       0.1988544810641782, 0.19882293245461477,
                       0.2100552980767374, 0.239406315181612,
                       0.3002555218502814, 0.4008025254144609,
                       0.5194628994480337, 0.6164133261710601,
                       0.6712014833874328, 0.6839086132584885,
                       0.657571028352243, 0.5931643216418758,
                       0.5064931396448965, 0.45993591151867985)
ref_all_phase_12 <- c(-20.44052255389487, 45.509751281868546,
                      46.135757160470426, 26.358581670029785,
                      164.22206276205537, 47.969039914975305,
                      43.55461738952051, -130.93068705354474,
                      57.509396796392636, 128.16561295811778,
                      -38.55247561659529, 146.45868559655614,
                      -22.44210073710191, 32.42340094267826,
                      -141.34387053075724, 42.51657328530051,
                      120.24986238581099, -72.3258606836822,
                      109.20231304597938, -69.15948987892409,
                      -64.7707731537128, -55.8913507436424,
                      -43.18444202031214, -29.68464248879594,
                      -18.19936588416769, -9.439117372757748,
                      -2.8511842173224147, 2.254368448552472,
                      6.192002868357087, 8.443900916966331,
                      6.963611389673466, 0.0)
ref_all_coh_sq_13 <- c(0.03185773055009598, 0.16564197397889946,
                       0.19213525676005178, 0.17998036984583815,
                       0.22245444645819812, 0.3363556496363444,
                       0.0006985081938138183, 0.0002699821942798124,
                       7.002912011692085e-05, 5.791406130735545e-05,
                       1.5593805427932883e-05, 2.2867254203816302e-06,
                       5.6226327859365186e-05, 0.025145372782502604,
                       0.08983988653711499, 0.1674788337806489,
                       0.5508133350539278, 0.4737130496845002,
                       0.38388333960830145, 0.3151768481056471,
                       0.2685408371481515, 0.24641098920732005,
                       0.24777709632548162, 0.25844889260963927,
                       0.25258877414917397, 0.21792201422390223,
                       0.1652939031705813, 0.11291402819478337,
                       0.07448639157020126, 0.05208790284603208,
                       0.03643896381222313, 0.028067412924971946)
ref_all_phase_13 <- c(-50.532015226999526, -59.282284272024455,
                      -118.63860490403987, -139.85934773451484,
                      150.69343891939104, -13.459553684251816,
                      172.76088533859846, -17.978384955223618,
                      -138.90468259227202, 37.29318472598698,
                      -169.93432395476344, 13.694608375694646,
                      -30.293090104305403, -65.70763138004277,
                      107.56963047464488, -74.80047862586194,
                      35.16149464251383, -164.33062900331046,
                      14.076879201517212, -168.5980209576582,
                      -174.50504836818735, 176.21205451397168,
                      165.1653524930489, 155.34442206713777,
                      149.09213636953226, 147.28839000534035,
                      150.34300939314372, 159.02068659832375,
                      173.531292863676, -170.72835100400602,
                      -165.38743098189147, 180.0)
ref_all_coh_sq_23 <- c(0.016189562774272956, 0.1701916837265784,
                       0.23014999890401153, 0.18075695131871275,
                       0.23715610928506148, 0.26637420146826396,
                       0.17883316153161444, 0.35828428878683655,
                       0.16940368027687003, 0.2006422678351761,
                       0.2498587048150639, 0.19338379743064407,
                       0.2046547436875293, 0.2070129912075819,
                       0.17617757650156043, 0.13177900300116763,
                       0.09834302692935577, 0.08267479507574638,
                       0.08089307079214603, 0.08785450017112986,
                       0.10012921032248026, 0.11597732041115248,
                       0.1347827324982094, 0.15655893968544385,
                       0.18146354164490142, 0.20900838350564285,
                       0.23648146020841837, 0.25637926230497565,
                       0.2549446695454875, 0.21921486155832945,
                       0.1598773067067652, 0.12764966984918436)
ref_all_phase_23 <- c(-82.8338762685772, -106.02072033864647,
                      -159.61237085967733, -151.99681891100778,
                      -95.70497523243769, -89.17016210348575,
                      -59.39201544159633, 119.14943723760052,
                      -64.03185291812758, 112.79960831981276,
                      -69.39526608005204, 108.31644540888223,
                      -75.27737304779343, -81.48313764382863,
                      -90.5446938489884, -102.79315140128021,
                      -117.92815815223146, -134.0056424115883,
                      -148.1371817399346, -158.6488528148812,
                      -165.5307140156184, -169.4400961922106,
                      -171.02467312719284, -170.75681022434483,
                      -168.96651976296226, -165.92324794028193,
                      -161.94301706943236, -157.5545084959185,
                      -153.82062514744993, -153.05787479654302,
                      -160.18236814401112, 180.0)
ref_three_coh_sq_12 <- c(0.43639424410463445, 0.045423002440338436,
                         0.000517697831158186)
ref_three_phase_12 <- c(27.566461081246512, -132.08893995499238,
                        -18.58011503406949)
ref_three_coh_sq_13 <- c(0.03564873442243185, 6.858046072854671e-06,
                         9.011265185387694e-07)
ref_three_phase_13 <- c(-145.72966278786825, -23.050460807625736,
                        -47.12093252143552)
ref_three_coh_sq_23 <- c(0.1565621425686527, 0.017411683237407546,
                         0.09420617160620708)
ref_three_phase_23 <- c(-109.98081654152595, 119.31381377020823,
                        -76.14271125391917)
ref_plot_csd_1 <- c(7.582316059967434e-14, 5.944059920231058e-14,
                    2.1556588045146106e-14, 5.944059920231058e-14,
                    1.0677890434126858e-13, 5.36096695742549e-14,
                    2.1556588045146106e-14, 5.36096695742549e-14,
                    1.7191510806310386e-13)
ref_plot_csd_2 <- c(7.488954222027168e-15, 4.3225699749696567e-17,
                    2.779805980336165e-17, 4.3225699749696567e-17,
                    5.492714825267897e-18, 3.793303592963224e-17,
                    2.779805980336165e-17, 3.793303592963224e-17,
                    1.504552669341923e-14)
ref_plot_csd_3 <- c(2.7425850313909542e-15, 1.2136486196323597e-19,
                    5.570707322260494e-19, 1.2136486196323597e-19,
                    1.0374077441333531e-20, 3.503094283879397e-19,
                    5.570707322260494e-19, 3.503094283879397e-19,
                    1.2556679571703453e-16)
ref_plot_csd_vmax <- 1.7191510806310386e-13
ref_plot_coh_1 <- c(1.0, 0.4363942441046345, 0.03564873442243185,
                    0.43639424410463445, 1.0, 0.1565621425686527,
                    0.03564873442243185, 0.15656214256865272,
                    0.9999999999999999)
ref_plot_coh_2 <- c(1.0, 0.045423002440338436, 6.85804607285467e-06,
                    0.045423002440338436, 1.0, 0.01741168323740755,
                    6.858046072854671e-06, 0.01741168323740755, 1.0)
ref_plot_coh_3 <- c(1.0, 0.000517697831158186, 9.011265185387693e-07,
                    0.000517697831158186, 1.0, 0.09420617160620708,
                    9.011265185387693e-07, 0.09420617160620708, 1.0)
ref_plot_coh_vmax <- 1.0

# ----------------------------------------------------------------------------
# Helpers for the tests below
# ----------------------------------------------------------------------------

# One band of a mean, compared with one of the reference setups: how many
# frequencies went in, which ones, their mean, and three entries of the matrix.
# The tolerance is relative to the biggest value of the entry. The biggest
# measured difference is 6.1e-13 (a band with almost no power in it); nudging
# the trials by 1e-16 to 1e-14 moves the answer by at most 4.2e-11.
expect_ref_mean <- function(res, ref, tol = 1e-9) {
  expect_equal(as.integer(res$n_frequencies), as.integer(ref$n_freq))
  expect_equal(unname(res$bands[, "fmin"]), ref$lowest)
  expect_equal(unname(res$bands[, "fmax"]), ref$highest)
  expect_equal(res$frequencies, ref$centre, tolerance = 1e-12)
  expect_lt(rel_diff(res$csd[1, 1, ], ref$S11), tol)
  expect_lt(rel_diff(res$csd[1, 2, ], ref$S12), tol)
  expect_lt(rel_diff(res$csd[2, 3, ], ref$S23), tol)
}

mean_of <- function(...) eeg_cross_spectrum_mean(base_cs, ...)

# ============================================================================
# 1. The mean over bands: reference numbers
# ============================================================================

test_that("the mean of everything, and of 4 to 12 Hz, is the reference's", {
  expect_ref_mean(mean_of(), ref_mean_all)
  expect_ref_mean(mean_of(fmin = 4, fmax = 12), ref_mean_band)
})

test_that("three bands at once are the reference's", {
  expect_ref_mean(mean_of(fmin = c(4, 8, 13), fmax = c(7, 12, 30)),
                  ref_mean_three)
})

test_that("only a lower end, or only an upper end, is the reference's", {
  expect_ref_mean(mean_of(fmin = 20), ref_mean_fmin)
  expect_ref_mean(mean_of(fmax = 10), ref_mean_fmax)
  expect_ref_mean(mean_of(fmin = c(4, 20)), ref_mean_listmin)
  expect_ref_mean(mean_of(fmax = c(10, 20)), ref_mean_listmax)
})

test_that("an end between two frequencies goes to the nearest, a tie to the lower", {
  # 3.4 is nearest to 3 and 9.6 to 10
  expect_ref_mean(mean_of(fmin = 3.4, fmax = 9.6), ref_mean_nearest)
  # 3.5 is as near to 3 as to 4 and 9.5 as near to 9 as to 10: the lower wins
  expect_ref_mean(mean_of(fmin = 3.5, fmax = 9.5), ref_mean_tie)
})

test_that("an end up to 1 Hz beyond the frequencies is taken as the end", {
  # 0.2 is 0.8 Hz below the lowest frequency (1), and 33 is 1 Hz above the
  # highest (32)
  expect_ref_mean(mean_of(fmin = 0.2, fmax = 33), ref_mean_edge)
})

test_that("a band of one frequency is the reference's", {
  expect_ref_mean(mean_of(fmin = 10, fmax = 10), ref_mean_single)
})

test_that("the mean of a Morlet result is the reference's", {
  ml_cs <- cs(ep64(), method = "morlet", frequencies = c(12, 16, 24, 30))
  expect_ref_mean(eeg_cross_spectrum_mean(ml_cs, fmin = c(11.5, 23.5),
                                          fmax = c(16.4, 30)),
                  ref_mean_morlet)
})

# ============================================================================
# 2. The mean over bands: known answers
# ============================================================================

test_that("the mean of a band is the mean of its complex numbers, worked out by hand", {
  # Six frequencies, 1 to 6 Hz. S11 = 1..6, S22 = 6..1, S12 = (1..6)(1 + 0.5i)
  fk <- fake_cs(two_channels(s11 = (1:6) + 0i, s22 = (6:1) + 0i,
                             s12 = (1:6) * (1 + 0.5i)))
  r <- eeg_cross_spectrum_mean(fk, fmin = 2, fmax = 4)   # 2, 3 and 4 Hz
  expect_equal(dim(r$csd), c(2L, 2L, 1L))
  expect_equal(r$csd[1, 1, 1], 3 + 0i)
  expect_equal(r$csd[2, 2, 1], 4 + 0i)
  expect_equal(r$csd[1, 2, 1], 3 + 1.5i)
  expect_equal(r$csd[2, 1, 1], 3 - 1.5i)
  expect_equal(r$frequencies, 3)
  expect_equal(r$n_frequencies, 3L)
  expect_equal(unname(r$bands[1, ]), c(2, 4))
})

test_that("the same answer in another way: apply() over the frequencies of the band", {
  r <- mean_of(fmin = 4, fmax = 12)
  by_apply <- apply(base_cs$csd[, , 4:12], c(1, 2), mean)
  expect_lt(rel_diff(r$csd[, , 1], by_apply), 1e-14)
})

test_that("a band of one frequency is the matrix of that frequency, unchanged", {
  r <- mean_of(fmin = 10, fmax = 10)
  expect_identical(r$csd[, , 1], base_cs$csd[, , 10])
})

test_that("two bands next to each other, weighted by their sizes, make the band of both", {
  low  <- mean_of(fmin = 4, fmax = 7)      # 4 frequencies
  high <- mean_of(fmin = 8, fmax = 12)     # 5 frequencies
  both <- mean_of(fmin = 4, fmax = 12)     # 9 frequencies
  expect_lt(rel_diff((4 * low$csd[, , 1] + 5 * high$csd[, , 1]) / 9,
                     both$csd[, , 1]), 1e-14)
})

test_that("the matrices of a mean are still Hermitian, with a real diagonal", {
  r <- mean_of(fmin = c(4, 8, 13), fmax = c(7, 12, 30))
  for (b in 1:3) {
    expect_equal(r$csd[2, 1, b], Conj(r$csd[1, 2, b]))
    expect_equal(r$csd[3, 1, b], Conj(r$csd[1, 3, b]))
    expect_true(all(Im(diag(r$csd[, , b])) == 0))
  }
})

test_that("the mean over everything is the mean of all 32 matrices", {
  r <- mean_of()
  expect_lt(rel_diff(r$csd[, , 1], apply(base_cs$csd, c(1, 2), mean)), 1e-14)
})

test_that("everything but the numbers and the frequencies stays as it was", {
  r <- mean_of(fmin = c(4, 8), fmax = c(7, 12))
  expect_s3_class(r, "eeg_cross_spectrum")
  expect_identical(names(r), c(names(base_cs), "bands", "n_frequencies"))
  for (nm in setdiff(names(base_cs), c("csd", "frequencies"))) {
    expect_identical(r[[nm]], base_cs[[nm]])
  }
  expect_identical(r$units, "uV^2/Hz")
  expect_identical(dimnames(r$csd),
                   list(c("A", "B", "C"), c("A", "B", "C"), NULL))
  expect_identical(colnames(r$bands), c("fmin", "fmax"))
})

test_that("the result that was given is not changed", {
  before <- base_cs
  mean_of(fmin = 4, fmax = 12)
  expect_identical(base_cs, before)
})

test_that("the mean works for a multitaper result too", {
  mt_cs <- cs(ep64(), method = "multitaper")
  r <- eeg_cross_spectrum_mean(mt_cs, fmin = 4, fmax = 12)
  expect_identical(r$method, "multitaper")
  expect_equal(r$n_tapers, mt_cs$n_tapers)
  expect_lt(rel_diff(r$csd[, , 1], apply(mt_cs$csd[, , 4:12], c(1, 2), mean)),
            1e-14)
})

test_that("frequencies that are not 1 Hz apart are counted correctly", {
  fine <- cs(ep64(), n_fft = 128)             # every 0.5 Hz
  r <- eeg_cross_spectrum_mean(fine, fmin = 4, fmax = 7)
  expect_equal(r$n_frequencies, 7L)           # 4, 4.5, ..., 7
  expect_equal(r$frequencies, 5.5)
  expect_equal(unname(r$bands[1, ]), c(4, 7))
  idx <- which(fine$frequencies >= 4 & fine$frequencies <= 7)
  expect_lt(rel_diff(r$csd[, , 1], apply(fine$csd[, , idx], c(1, 2), mean)),
            1e-14)
})

# ============================================================================
# 3. The mean over bands: the ends of the bands, the defaults and the errors
# ============================================================================

test_that("leaving out an end is the same as giving the lowest or the highest frequency", {
  expect_identical(mean_of(), mean_of(fmin = 1, fmax = 32))
  expect_identical(mean_of(fmin = 20), mean_of(fmin = 20, fmax = 32))
  expect_identical(mean_of(fmax = 10), mean_of(fmin = 1, fmax = 10))
})

test_that("a tie between two frequencies goes to the lower one, on the grid 1, 2, 4", {
  fk <- fake_cs(two_channels(s11 = c(1, 2, 3) + 0i, s22 = c(1, 2, 3) + 0i,
                             s12 = c(1, 2, 3) + 0i),
                frequencies = c(1, 2, 4))
  r <- eeg_cross_spectrum_mean(fk, fmin = 3, fmax = 4)   # 3 is as near to 2 as to 4
  expect_equal(unname(r$bands[1, ]), c(2, 4))
  expect_equal(r$n_frequencies, 2L)
  expect_equal(r$frequencies, 3)
})

test_that("an end exactly 1 Hz away is accepted, one a little further is refused", {
  expect_no_error(mean_of(fmin = 0, fmax = 5))
  expect_no_error(mean_of(fmin = 5, fmax = 33))
  expect_error(mean_of(fmin = 5, fmax = 33.01),
               "33.01 Hz is not available.*nearest is 32 Hz, more than 1 Hz")
  expect_error(mean_of(fmin = -0.01, fmax = 5),
               "-0.01 Hz is not available.*nearest is 1 Hz")
  expect_error(mean_of(fmin = 5, fmax = 34), "34 Hz is not available")
})

test_that("a band whose two ends are the same frequency is allowed", {
  expect_equal(mean_of(fmin = 7.2, fmax = 7.2)$n_frequencies, 1L)
})

test_that("ends that are not numbers, or not as many, are refused", {
  expect_error(mean_of(fmin = "a"), "fmin must be one number for each band")
  expect_error(mean_of(fmin = NA_real_), "fmin must be one number")
  expect_error(mean_of(fmax = Inf),
               "fmax must be one number for each band.*highest frequency")
  expect_error(mean_of(fmin = numeric(0), fmax = 5), "fmin must be one number")
  expect_error(mean_of(fmin = 4, fmax = c(7, 12)),
               "same length: a lower and an upper end for each band")
  expect_error(mean_of(fmin = c(4, 8), fmax = 7), "same length")
  expect_error(mean_of(fmin = 10, fmax = 5),
               "some lower ends are higher than the upper ends")
  expect_error(mean_of(fmin = c(4, 12), fmax = c(7, 8)),
               "some lower ends are higher")
})

test_that("only the result of eeg_cross_spectrum() is accepted", {
  expect_error(eeg_cross_spectrum_mean(list(csd = 1)),
               "eeg_cross_spectrum_mean\\(\\): x must be the result of eeg_cross_spectrum\\(\\)")
  expect_error(eeg_cross_spectrum_mean(1:3), "x must be the result")
  expect_error(eeg_cross_spectrum_mean(ep64()), "x must be the result")
  expect_error(eeg_cross_spectrum_mean(structure(list(csd = 1),
                                                 class = "eeg_cross_spectrum")),
               "x must be the result")
  # a plain list that holds a good array is not enough, and neither is a class
  # that holds a matrix
  expect_error(eeg_cross_spectrum_mean(unclass(base_cs)), "x must be the result")
  expect_error(eeg_cross_spectrum_mean(
    structure(list(csd = base_cs$csd[, , 1]), class = "eeg_cross_spectrum")),
    "x must be the result")
})

test_that("a mean cannot be taken of a mean", {
  r <- mean_of(fmin = 4, fmax = 12)
  expect_error(eeg_cross_spectrum_mean(r),
               "already a mean over frequency bands")
  expect_error(eeg_cross_spectrum_mean(r, fmin = 5, fmax = 6),
               "already a mean over frequency bands")
})

test_that("frequencies that do not increase are refused, with a way out", {
  fk <- fake_cs(two_channels(s11 = c(1, 2, 3) + 0i, s22 = c(1, 2, 3) + 0i,
                             s12 = c(1, 2, 3) + 0i),
                frequencies = c(30, 10, 20))
  expect_error(eeg_cross_spectrum_mean(fk),
               "frequencies of x must increase.*in order")
})

# ============================================================================
# 4. Coherence and phase lag: reference numbers
# ============================================================================

# The coherence of one pair at every frequency or band, and its phase lag,
# against the reference's. The tolerances are an absolute 1e-9 for the
# coherence and 1e-6 degrees for the angle. For the 32 frequencies the
# biggest measured differences are 4.1e-12 and 1e-9 (where the cross-spectrum
# is almost nothing, the angle is the first thing that rounding moves); for the
# 3 bands they are 5.9e-15 and 4.4e-11. Nudging the trials by 1e-16 to 1e-14
# moves the coherence by at most 1.1e-15 and the angle by at most 1.6e-12 (32
# frequencies), and by at most 9.5e-13 and 4.7e-9 (3 bands).
expect_ref_coherence <- function(co, ref_coh, ref_phase) {
  expect_lt(max(abs(co$coherence[1, 2, ] - ref_coh$ab)), 1e-9)
  expect_lt(max(abs(co$coherence[1, 3, ] - ref_coh$ac)), 1e-9)
  expect_lt(max(abs(co$coherence[2, 3, ] - ref_coh$bc)), 1e-9)
  expect_lt(max(abs(co$phase_lag[1, 2, ] - ref_phase$ab)), 1e-6)
  expect_lt(max(abs(co$phase_lag[1, 3, ] - ref_phase$ac)), 1e-6)
  expect_lt(max(abs(co$phase_lag[2, 3, ] - ref_phase$bc)), 1e-6)
}

all_coh <- list(ab = ref_all_coh_sq_12, ac = ref_all_coh_sq_13,
                bc = ref_all_coh_sq_23)
all_phase <- list(ab = ref_all_phase_12, ac = ref_all_phase_13,
                  bc = ref_all_phase_23)
three_coh <- list(ab = ref_three_coh_sq_12, ac = ref_three_coh_sq_13,
                  bc = ref_three_coh_sq_23)
three_phase <- list(ab = ref_three_phase_12, ac = ref_three_phase_13,
                    bc = ref_three_phase_23)
three_bands <- function() mean_of(fmin = c(4, 8, 13), fmax = c(7, 12, 30))

test_that("the squared coherence and the phase lag at all 32 frequencies are the reference's", {
  expect_ref_coherence(eeg_coherence(base_cs, squared = TRUE),
                       all_coh, all_phase)
})

test_that("the squared coherence and the phase lag of three bands are the reference's", {
  expect_ref_coherence(eeg_coherence(three_bands(), squared = TRUE),
                       three_coh, three_phase)
})

test_that("the coherence that is not squared is the square root of the reference's", {
  co <- eeg_coherence(three_bands())
  expect_lt(max(abs(co$coherence[1, 2, ] - sqrt(three_coh$ab))), 1e-9)
  expect_lt(max(abs(co$coherence[1, 3, ] - sqrt(three_coh$ac))), 1e-9)
  expect_lt(max(abs(co$coherence[2, 3, ] - sqrt(three_coh$bc))), 1e-9)
  co_all <- eeg_coherence(base_cs)
  expect_lt(max(abs(co_all$coherence[1, 2, ] - sqrt(all_coh$ab))), 1e-9)
})

test_that("the pair (j, i) has the same coherence and the opposite angle", {
  co <- eeg_coherence(three_bands())
  expect_equal(co$coherence[2, 1, ], co$coherence[1, 2, ], tolerance = 1e-14)
  expect_equal(co$phase_lag[2, 1, ], -co$phase_lag[1, 2, ], tolerance = 1e-12)
  expect_lt(max(abs(co$phase_lag[3, 2, ] + three_phase$bc)), 1e-6)
})

# ============================================================================
# 5. Coherence and phase lag: known answers
# ============================================================================

# Power 4 in A and 1 in B, and five cross-spectra: 1 + 1i (the size is sqrt(2),
# so the squared coherence is 2 / 4 = 0.5, and the angle is 45 degrees), -2 (the
# size is 2, so the coherence is 1, and the angle is 180), 2i (90), -2i (-90)
# and 0 (no coherence, and no angle to speak of).
known <- function() {
  fake_cs(two_channels(s11 = rep(4, 5) + 0i, s22 = rep(1, 5) + 0i,
                       s12 = c(1 + 1i, -2 + 0i, 2i, -2i, 0 + 0i)))
}

test_that("the coherence of cross-spectra that are worked out by hand", {
  sq <- eeg_coherence(known(), squared = TRUE)
  expect_equal(sq$coherence[1, 2, ], c(0.5, 1, 1, 1, 0))
  pl <- eeg_coherence(known())
  expect_equal(pl$coherence[1, 2, ], c(sqrt(0.5), 1, 1, 1, 0))
  expect_equal(pl$coherence[2, 1, ], c(sqrt(0.5), 1, 1, 1, 0))
})

test_that("the phase lag of cross-spectra that are worked out by hand", {
  co <- eeg_coherence(known())
  expect_equal(co$phase_lag[1, 2, 1:4], c(45, 180, 90, -90))
  expect_equal(co$phase_lag[2, 1, c(1, 3, 4)], c(-45, -90, 90))
  expect_equal(abs(co$phase_lag[2, 1, 2]), 180)       # ahead or behind: the same
})

test_that("the diagonal has coherence 1 and phase lag 0", {
  co <- eeg_coherence(base_cs)
  for (i in 1:3) {
    expect_equal(co$coherence[i, i, ], rep(1, 32), tolerance = 1e-12)
    expect_true(all(co$phase_lag[i, i, ] == 0))
  }
  hand <- eeg_coherence(known())
  expect_equal(hand$coherence[1, 1, ], rep(1, 5))
  expect_equal(hand$coherence[2, 2, ], rep(1, 5))
})

test_that("the coherence is between 0 and 1 and the angle between -180 and 180", {
  co <- eeg_coherence(base_cs)
  expect_true(all(co$coherence >= 0 & co$coherence <= 1 + 1e-12))
  expect_true(all(co$phase_lag >= -180 & co$phase_lag <= 180))
})

test_that("a channel that is ahead has a positive angle, one that is behind a negative one", {
  # A and B: the same wave, B delayed by 45 degrees. A and C: the phase of C
  # is spread evenly around the circle from trial to trial. Not exact: a little
  # of the wave at minus 10 Hz leaks into the bin of plus 10 Hz (measured
  # differences: 1.4e-4 and 4.4e-4 degrees; coherence 1 - 1e-4 at the least,
  # and 3e-4 at the most for A and C)
  for (method in c("fourier", "multitaper")) {
    r  <- cs(cs_epochs(lead_data(), sr = 64), method = method)
    k  <- which(r$frequencies == 10)
    co <- eeg_coherence(r)
    expect_lt(abs(co$phase_lag["A", "B", k] - 45), 0.01)
    expect_lt(abs(co$phase_lag["B", "A", k] + 45), 0.01)
    expect_gt(co$coherence["A", "B", k], 1 - 1e-3)
    expect_lt(co$coherence["A", "C", k], 1e-3)
    expect_lt(co$coherence["B", "C", k], 1e-3)
  }
})

test_that("with the Fourier method and one trial, the coherence is always 1", {
  one <- cs(cs_epochs(ref_data(1L, 64L), sr = 64))
  co  <- eeg_coherence(one)
  expect_true(all(abs(co$coherence - 1) < 1e-12))
  expect_true(all(abs(eeg_coherence(one, squared = TRUE)$coherence - 1) < 1e-12))
})

test_that("giving a channel another size changes neither the coherence nor the angle", {
  d <- ref_data(5L, 64L)
  d[1, , ] <- 3 * d[1, , ]
  bigger <- eeg_cross_spectrum_mean(cs(cs_epochs(d, sr = 64)),
                                    fmin = c(4, 8, 13), fmax = c(7, 12, 30))
  a <- eeg_coherence(three_bands())
  b <- eeg_coherence(bigger)
  expect_lt(max(abs(a$coherence - b$coherence)), 1e-9)
  expect_lt(max(abs(a$phase_lag - b$phase_lag)), 1e-6)
})

test_that("the coherence of a mean over bands is not the mean of the coherences", {
  # a band of two frequencies, one with a cross-spectrum of 2 and one of -2
  # (the same size, opposite angles) in channels of power 2: each frequency has
  # coherence 1, but they cancel in the mean, so the band has coherence 0
  fk <- fake_cs(two_channels(s11 = c(2, 2) + 0i, s22 = c(2, 2) + 0i,
                             s12 = c(2, -2) + 0i))
  expect_equal(eeg_coherence(fk)$coherence[1, 2, ], c(1, 1))
  band <- eeg_cross_spectrum_mean(fk, fmin = 1, fmax = 2)
  expect_equal(eeg_coherence(band)$coherence[1, 2, 1], 0)
})


# ============================================================================
# 6. Coherence and phase lag: missing values, arguments and the result
# ============================================================================

# The trials of ep64() with some channels flat (all 0)
flat_cs <- function(flat = 3L) {
  d <- ref_data(5L, 64L)
  d[flat, , ] <- 0
  cs(cs_epochs(d, sr = 64))
}

test_that("a channel without power has no coherence, and a warning says which", {
  fl <- flat_cs(3L)
  expect_warning(
    co <- eeg_coherence(fl),
    "no power at some frequency in C\\. The coherence and the phase lag with it are NA there\\.")
  expect_true(all(is.na(co$coherence[1, 3, ])))
  expect_true(all(is.na(co$coherence[3, 1, ])))
  expect_true(all(is.na(co$coherence[3, 3, ])))      # not even with itself
  expect_true(all(is.na(co$phase_lag[1, 3, ])))
  expect_true(all(is.na(co$phase_lag[3, 1, ])))
  # the pair that does not have the flat channel is what it was without it
  expect_false(anyNA(co$coherence[1, 2, ]))
  expect_false(anyNA(co$phase_lag[1, 2, ]))
  expect_equal(co$coherence[1, 2, ], eeg_coherence(base_cs)$coherence[1, 2, ],
               tolerance = 1e-12)
})

test_that("two flat channels are named together", {
  expect_warning(eeg_coherence(flat_cs(2:3)),
                 "no power at some frequency in B, C\\. The coherence and the phase lag with them are NA there")
})

test_that("a cross-spectrum of exactly 0 has coherence 0 but no angle, and no warning", {
  expect_no_warning(eeg_coherence(known()))
  co <- eeg_coherence(known())
  expect_equal(co$coherence[1, 2, 5], 0)
  expect_true(is.na(co$phase_lag[1, 2, 5]))
  expect_true(is.na(co$phase_lag[2, 1, 5]))
  expect_false(anyNA(co$phase_lag[1, 2, 1:4]))
})

test_that("a cross-spectrum next to a channel without power has no coherence and no angle", {
  # Not possible in real data (a channel without power has no cross-spectrum),
  # but a result made by hand can say so: power 0 in A, 1 in B, and still a
  # cross-spectrum of 0.5
  odd <- fake_cs(two_channels(s11 = 0 + 0i, s22 = 1 + 0i, s12 = 0.5 + 0i))
  expect_warning(co <- eeg_coherence(odd), "no power at some frequency in A")
  expect_true(is.na(co$coherence[1, 2, 1]))
  expect_true(is.na(co$phase_lag[1, 2, 1]))
  expect_true(is.na(co$phase_lag[2, 1, 1]))
})

test_that("a single channel has coherence 1 with itself, and the arrays keep their shape", {
  one <- fake_cs(array(c(2 + 0i, 3 + 0i), dim = c(1L, 1L, 2L),
                       dimnames = list("A", "A", NULL)))
  co <- eeg_coherence(one)
  expect_identical(dim(co$coherence), c(1L, 1L, 2L))
  expect_equal(co$coherence[1, 1, ], c(1, 1))
  expect_equal(co$phase_lag[1, 1, ], c(0, 0))
})

test_that("the arguments are checked", {
  for (bad in list(NA, "yes", 1, c(TRUE, FALSE), NULL)) {
    expect_error(eeg_coherence(base_cs, squared = bad),
                 "eeg_coherence\\(\\): squared must be TRUE or FALSE")
  }
  expect_error(eeg_coherence(list(csd = 1)),
               "eeg_coherence\\(\\): x must be the result of eeg_cross_spectrum\\(\\)")
  expect_error(eeg_coherence(ep64()), "x must be the result")
  expect_error(eeg_coherence(unclass(base_cs)), "x must be the result")
  expect_error(eeg_coherence(
    structure(list(csd = base_cs$csd[, , 1]), class = "eeg_cross_spectrum")),
    "x must be the result")
})

test_that("the result has the arrays, the frequencies and what they come from", {
  co <- eeg_coherence(base_cs)
  expect_s3_class(co, "eeg_coherence")
  expect_identical(names(co), c("coherence", "phase_lag", "frequencies", "bands",
                                "channels", "squared", "method", "n_epochs"))
  expect_identical(dim(co$coherence), c(3L, 3L, 32L))
  expect_identical(dim(co$phase_lag), c(3L, 3L, 32L))
  expect_identical(dimnames(co$coherence),
                   list(c("A", "B", "C"), c("A", "B", "C"), NULL))
  expect_identical(dimnames(co$phase_lag), dimnames(co$coherence))
  expect_identical(co$frequencies, base_cs$frequencies)
  expect_identical(co$channels, c("A", "B", "C"))
  expect_null(co$bands)
  expect_false(co$squared)
  expect_true(eeg_coherence(base_cs, squared = TRUE)$squared)
  expect_identical(co$method, "fourier")
  expect_identical(co$n_epochs, base_cs$n_epochs)
})

test_that("for a mean over bands the result carries the bands", {
  r3 <- three_bands()
  co <- eeg_coherence(r3)
  expect_identical(dim(co$coherence), c(3L, 3L, 3L))
  expect_equal(co$frequencies, c(5.5, 10, 21.5))
  expect_identical(co$bands, r3$bands)
})

test_that("the result that was given is not changed", {
  before <- base_cs
  eeg_coherence(base_cs)
  expect_identical(base_cs, before)
})

# ============================================================================
# 7. What is printed
# ============================================================================

printed <- function(x) paste(capture.output(print(x)), collapse = "\n")

test_that("a mean over bands prints its bands where the frequencies were", {
  text <- printed(three_bands())
  expect_match(text, "EEG Cross-Spectral Density Object")
  expect_match(text, "Frequencies: +3 bands, the mean over 4-7, 8-12, 13-30 Hz")
  expect_match(text, "Method: +FOURIER")
  expect_match(text, "Channels: +3")
  expect_match(text, "Trials: +5")
  expect_match(text, "Complex array: +3 x 3 x 3 \\(channels x channels x frequencies\\)")
  expect_false(grepl("every", text))
})

test_that("one band, a band of one frequency, and many bands are printed", {
  expect_match(printed(mean_of(fmin = 8, fmax = 12)),
               "Frequencies: +1 band, the mean over 8-12 Hz")
  expect_match(printed(mean_of(fmin = 10, fmax = 10)),
               "Frequencies: +1 band, the mean over 10 Hz")
  fk <- fake_cs(two_channels(rep(1, 7) + 0i, rep(1, 7) + 0i, rep(0.5, 7) + 0i))
  seven <- eeg_cross_spectrum_mean(fk, fmin = 1:7, fmax = 1:7)
  expect_match(printed(seven),
               "Frequencies: +7 bands, the mean over 1, 2, 3, 4, 5, \\.\\.\\. Hz")
})

test_that("the ends of a band are printed as they are, up to 3 decimals", {
  fine <- cs(ep64(), n_fft = 128)             # every 0.5 Hz
  expect_match(printed(eeg_cross_spectrum_mean(fine, fmin = 4.5, fmax = 7.5)),
               "Frequencies: +1 band, the mean over 4.5-7.5 Hz")
})

test_that("a result that is not a mean prints its frequencies as before", {
  expect_match(printed(base_cs), "Frequencies: +32 \\(1 to 32 Hz, every 1 Hz\\)")
  ml_cs <- cs(ep64(), method = "morlet", frequencies = c(12, 16, 24, 30))
  expect_match(printed(ml_cs), "Frequencies: +4 \\(12 to 30 Hz\\)")
})

test_that("the coherence prints what it holds, and gives back the object", {
  co <- eeg_coherence(base_cs)
  text <- printed(co)
  expect_match(text, "EEG Coherence Object")
  expect_match(text, "Made from: +cross-spectral density, method FOURIER")
  expect_match(text, "Channels: +3")
  expect_match(text, "Frequencies: +32 \\(1 to 32 Hz, every 1 Hz\\)")
  expect_match(text, "Coherence: +not squared \\(0 to 1\\)")
  expect_match(text, "Phase lag: +degrees; positive: the channel of the row is ahead")
  expect_match(text, "Trials: +5")
  expect_match(text, "Arrays: +3 x 3 x 32 \\(channels x channels x frequencies\\)")
  expect_match(printed(eeg_coherence(base_cs, squared = TRUE)),
               "Coherence: +squared \\(0 to 1\\)")
  expect_match(printed(eeg_coherence(three_bands())),
               "Frequencies: +3 bands, the mean over 4-7, 8-12, 13-30 Hz")
  out <- capture.output(res <- print(co))
  expect_identical(res, co)
})

# ============================================================================
# 8. The picture: reference numbers and what is drawn
# ============================================================================

# Draws on a device that makes no file, and gives back what plot() returned
draw <- function(...) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  plot(...)
}

# The same, and R's record of every drawing step
record_xs <- function(...) {
  old <- options(preferRaster = FALSE)
  on.exit(options(old))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  grDevices::dev.control("enable")
  out <- plot(...)
  steps <- lapply(grDevices::recordPlot()[[1L]], function(s) s[[2L]])
  list(out = out, steps = steps,
       names = vapply(steps, function(s) s[[1L]]$name, ""))
}

# The arguments of every drawing step of one kind (without the first element,
# which names the step)
steps_of <- function(rec, name) {
  lapply(rec$steps[rec$names == name], function(s) s[-1L])
}

# What the picture is told, when it is told: the grid, the shape of the
# panels and the room around them, at the moment each panel gets its frame.
panels_seen <- function(...) {
  seen <- list()
  testthat::local_mocked_bindings(
    box = function(...) {
      seen[[length(seen) + 1L]] <<- list(
        mfrow = graphics::par("mfrow"), mfg = graphics::par("mfg")[1:2],
        pty = graphics::par("pty"), oma = graphics::par("oma"))
      graphics::box(...)
    },
    .package = "eeganalysis")
  draw(...)
  seen
}

test_that("the size of the cross-spectrum that is drawn is what the reference draws", {
  p <- draw(three_bands(), mode = "csd")
  expect_identical(names(p$values), c("4-7 Hz", "8-12 Hz", "13-30 Hz"))
  expect_identical(dimnames(p$values[[1]]), list(c("A", "B", "C"), c("A", "B", "C")))
  # the reference draws volts squared, the package microvolts squared
  for (k in 1:3) {
    ref <- matrix(get(paste0("ref_plot_csd_", k)), 3, 3) * 1e12
    expect_lt(max(abs(p$values[[k]] - ref)) / (ref_plot_csd_vmax * 1e12), 1e-12)
  }
  expect_equal(p$zlim, c(0, ref_plot_csd_vmax * 1e12), tolerance = 1e-12)
  expect_identical(p$mode, "csd")
})

test_that("the squared coherence that is drawn is what the reference draws", {
  p <- draw(three_bands(), mode = "coh", squared = TRUE)
  for (k in 1:3) {
    ref <- matrix(get(paste0("ref_plot_coh_", k)), 3, 3)
    expect_lt(max(abs(p$values[[k]] - ref)), 1e-9)
  }
  expect_identical(p$zlim, c(0, ref_plot_coh_vmax))
  expect_identical(p$mode, "coh")
})

test_that("the coherence that is not squared is its square root", {
  p <- draw(three_bands(), mode = "coh")
  for (k in 1:3) {
    ref <- sqrt(matrix(get(paste0("ref_plot_coh_", k)), 3, 3))
    expect_lt(max(abs(p$values[[k]] - ref)), 1e-9)
  }
})

test_that("the first channel is at the top and at the left", {
  S <- array(0.1 + 0i, dim = c(3L, 3L, 1L),
             dimnames = list(c("A", "B", "C"), c("A", "B", "C"), NULL))
  S[1, 1, 1] <- 9
  S[2, 2, 1] <- 4
  S[3, 3, 1] <- 1
  rec <- record_xs(fake_cs(S), mode = "csd")
  # the colour number of each cell, with the cell across first and the cell up
  # second: the top left (1, 3) holds A with A, the bottom right (3, 1) C with
  # C, and the bottom left (1, 1) the pair A with C
  colour_of <- steps_of(rec, "C_image")[[1]][[3]]
  expect_equal(colour_of[1, 3], max(colour_of))
  expect_gt(colour_of[1, 3], colour_of[2, 2])
  expect_gt(colour_of[2, 2], colour_of[3, 1])
  expect_gt(colour_of[3, 1], colour_of[1, 1])
})

test_that("there is one panel for each frequency or band, with its own title", {
  rec <- record_xs(three_bands(), mode = "coh")
  expect_length(steps_of(rec, "C_image"), 3)
  titles <- Filter(function(s) is.character(s[[1L]]), steps_of(rec, "C_title"))
  expect_identical(vapply(titles, function(s) s[[1L]], ""),
                   c("4-7 Hz", "8-12 Hz", "13-30 Hz"))
  # a result that is not a mean is titled by its frequencies
  fk <- fake_cs(two_channels(rep(1, 3) + 0i, rep(1, 3) + 0i, rep(0.5, 3) + 0i),
                frequencies = c(2.5, 5, 10.125))
  titles <- Filter(function(s) is.character(s[[1L]]),
                   steps_of(record_xs(fk), "C_title"))
  expect_identical(vapply(titles, function(s) s[[1L]], ""),
                   c("2.5 Hz", "5 Hz", "10.125 Hz"))
  expect_length(steps_of(record_xs(base_cs), "C_image"), 32)
})

test_that("what is given back says what was drawn", {
  r3 <- three_bands()
  out <- draw(r3, mode = "coh")
  expect_identical(names(out), c("values", "frequencies", "mode", "zlim",
                                 "n_cols", "n_rows", "channels"))
  expect_identical(out$frequencies, r3$frequencies)
  expect_identical(out$channels, c("A", "B", "C"))
  expect_length(out$values, 3)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_invisible(plot(r3))
})

test_that("the settings of the page are put back", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  before <- graphics::par("mfrow", "mar", "oma", "pty")
  plot(three_bands())
  expect_identical(graphics::par("mfrow", "mar", "oma", "pty"), before)
  # also when the drawing fails half way
  testthat::local_mocked_bindings(image = function(...) stop("boom"),
                                  .package = "eeganalysis")
  expect_error(plot(three_bands()), "boom")
  expect_identical(graphics::par("mfrow", "mar", "oma", "pty"), before)
})

# ============================================================================
# 9. The picture: layout, colours, arguments
# ============================================================================

# A result with n frequencies, for the layout
n_panels <- function(n) {
  fake_cs(two_channels(rep(1, n) + 0i, rep(1, n) + 0i, rep(0.5, n) + 0i))
}

test_that("the grid has as many columns as the square root of the panels, rounded up", {
  # the reference's grid, from its code: n panels -> columns, rows
  grid <- list(`1` = c(1, 1), `2` = c(2, 1), `3` = c(2, 2), `4` = c(2, 2),
               `5` = c(3, 2), `9` = c(3, 3), `10` = c(4, 3), `32` = c(6, 6))
  for (n in names(grid)) {
    out <- draw(n_panels(as.integer(n)))
    expect_identical(c(out$n_cols, out$n_rows), as.integer(grid[[n]]))
  }
})

test_that("n_cols sets the columns, and the rows follow", {
  expect_identical(c(draw(n_panels(3), n_cols = 3)$n_cols,
                     draw(n_panels(3), n_cols = 3)$n_rows), c(3L, 1L))
  expect_identical(c(draw(n_panels(3), n_cols = 1)$n_cols,
                     draw(n_panels(3), n_cols = 1)$n_rows), c(1L, 3L))
  expect_identical(c(draw(n_panels(3), n_cols = 5)$n_cols,
                     draw(n_panels(3), n_cols = 5)$n_rows), c(5L, 1L))
  expect_identical(c(draw(n_panels(7), n_cols = 3)$n_cols,
                     draw(n_panels(7), n_cols = 3)$n_rows), c(3L, 3L))
})

test_that("the panels are put on the page in that grid, row by row, and square", {
  seen <- panels_seen(three_bands())
  expect_length(seen, 3)
  expect_identical(seen[[1]]$mfrow, c(2L, 2L))
  expect_identical(lapply(seen, `[[`, "mfg"),
                   list(c(1L, 1L), c(1L, 2L), c(2L, 1L)))
  expect_identical(seen[[1]]$pty, "s")
  seen <- panels_seen(three_bands(), n_cols = 3)
  expect_identical(seen[[1]]$mfrow, c(1L, 3L))
  expect_identical(lapply(seen, `[[`, "mfg"),
                   list(c(1L, 1L), c(1L, 2L), c(1L, 3L)))
})

test_that("there is room for the title above and the colour bar at the right, if they are drawn", {
  expect_equal(panels_seen(three_bands())[[1]]$oma, c(0, 0, 2.5, 6))
  expect_equal(panels_seen(three_bands(), main = "")[[1]]$oma, c(0, 0, 0.5, 6))
  expect_equal(panels_seen(three_bands(), colorbar = FALSE)[[1]]$oma,
               c(0, 0, 2.5, 0.5))
  expect_equal(panels_seen(three_bands(), main = "", colorbar = FALSE)[[1]]$oma,
               c(0, 0, 0.5, 0.5))
})

test_that("the colours go from dark violet to yellow, or between the colours that are given", {
  rec <- record_xs(three_bands())
  colours <- steps_of(rec, "C_image")[[1]][[4]]
  expect_length(colours, 255)
  expect_identical(colours[1], "#440154")
  expect_identical(colours[255], "#FDE725")
  rec <- record_xs(three_bands(), col = c("red", "blue"))
  colours <- steps_of(rec, "C_image")[[1]][[4]]
  expect_length(colours, 255)
  expect_identical(colours[c(1, 255)], c("#FF0000", "#0000FF"))
  # the same colours in every panel
  rec <- record_xs(three_bands())
  expect_identical(steps_of(rec, "C_image")[[2]][[4]],
                   steps_of(rec, "C_image")[[1]][[4]])
})

test_that("all panels share the colour scale: the biggest value is the top colour", {
  # one panel with all values 1, and one with 4 (and 0 off the diagonal)
  fk <- fake_cs(two_channels(c(1, 4) + 0i, c(1, 4) + 0i, c(0, 0) + 0i))
  rec <- record_xs(fk, mode = "csd")
  first  <- steps_of(rec, "C_image")[[1]][[3]]
  second <- steps_of(rec, "C_image")[[2]][[3]]
  expect_equal(max(second), 254)          # 4 is the biggest value: the last colour
  expect_lt(max(first), 100)              # 1 is a quarter of it
  expect_equal(draw(fk)$zlim, c(0, 4))
})

test_that("the coherence always has the scale 0 to 1, and a picture of nothing 0 to 1 too", {
  expect_identical(draw(known(), mode = "coh")$zlim, c(0, 1))
  zero <- fake_cs(two_channels(c(0, 0) + 0i, c(0, 0) + 0i, c(0, 0) + 0i))
  expect_identical(draw(zero, mode = "csd")$zlim, c(0, 1))
})

test_that("a picture of a coherence with nothing to show still has the scale 0 to 1", {
  none <- fake_cs(array(0 + 0i, dim = c(1L, 1L, 1L), dimnames = list("A", "A", NULL)))
  expect_warning(out <- draw(none, mode = "coh"), "no power at some frequency in A")
  expect_identical(out$zlim, c(0, 1))
  expect_true(all(is.na(out$values[[1]])))
})

test_that("the colour bar is drawn with its name, unless it is turned off", {
  rec <- record_xs(three_bands(), mode = "coh")
  strips <- steps_of(rec, "C_rect")
  expect_length(strips, 2)                              # the colours, the frame
  expect_identical(strips[[1]][[5]], steps_of(rec, "C_image")[[1]][[4]])
  labels <- unlist(lapply(steps_of(rec, "C_text"), function(s) as.character(s[[2L]])))
  expect_true(all(c("0.0", "0.2", "0.4", "0.6", "0.8", "1.0", "Coherence") %in% labels))
  rec <- record_xs(three_bands(), mode = "csd")
  labels <- unlist(lapply(steps_of(rec, "C_text"), function(s) as.character(s[[2L]])))
  expect_true("CSD" %in% labels)
  rec <- record_xs(three_bands(), colorbar = FALSE)
  expect_length(steps_of(rec, "C_rect"), 0)
  expect_length(steps_of(rec, "C_text"), 0)
})

test_that("the title says what is shown, or is the one that is given, or is left out", {
  title_of <- function(...) {
    s <- steps_of(record_xs(...), "C_mtext")
    if (length(s) == 0L) NULL else s[[1]][[1]]
  }
  expect_identical(title_of(three_bands(), mode = "csd"),
                   "Cross-spectral density (uV^2/Hz)")
  expect_identical(title_of(three_bands(), mode = "coh"), "Coherence")
  expect_identical(title_of(three_bands(), mode = "coh", squared = TRUE),
                   "Coherence, squared")
  expect_identical(title_of(three_bands(), main = "My title"), "My title")
  expect_null(title_of(three_bands(), main = ""))
})

test_that("the channel names are written along the pictures, and left out above 20 channels", {
  # 3 panels in a grid of 2 x 2: names at the left of the panels in the first
  # column (the first and the third) and under those with nothing below them
  # (the second and the third): left, bottom, bottom, left
  rec <- record_xs(three_bands())
  axes <- steps_of(rec, "C_axis")
  expect_identical(vapply(axes, function(s) s[[1L]], numeric(1)), c(2, 1, 1, 2))
  expect_identical(axes[[1]][[3]], c("A", "B", "C"))
  expect_identical(axes[[1]][[2]], 3:1)       # the first channel is at the top
  expect_identical(axes[[2]][[3]], c("A", "B", "C"))
  expect_identical(axes[[2]][[2]], 1:3)
  # each name stands in the middle of its cell: the cells run from 0.5 to 3.5
  expect_equal(steps_of(rec, "C_image")[[1]][[1]], c(0.5, 1.5, 2.5, 3.5))
  expect_equal(steps_of(rec, "C_image")[[1]][[2]], c(0.5, 1.5, 2.5, 3.5))
  # one panel: one axis along each side
  one <- steps_of(record_xs(n_panels(1)), "C_axis")
  expect_identical(vapply(one, function(s) s[[1L]], numeric(1)), c(1, 2))
  # 20 channels: names; 21: none
  big <- function(n) {
    S <- array(0 + 0i, dim = c(n, n, 1L),
               dimnames = list(paste0("E", 1:n), paste0("E", 1:n), NULL))
    S[cbind(1:n, 1:n, 1L)] <- 1                 # power 1 in every channel
    fake_cs(S)
  }
  expect_length(steps_of(record_xs(big(20)), "C_axis"), 2)
  expect_length(steps_of(record_xs(big(21)), "C_axis"), 0)
})

test_that("missing values are left blank and do not stop the picture", {
  fl <- flat_cs(3L)
  out <- suppressWarnings(draw(fl, mode = "coh"))
  expect_true(anyNA(out$values[[1]]))
  expect_false(anyNA(out$values[[1]][1:2, 1:2]))
  expect_identical(out$zlim, c(0, 1))
  expect_warning(draw(fl, mode = "coh"), "no power at some frequency in C")
  # in the size of the cross-spectrum there is nothing missing
  expect_false(anyNA(draw(fl, mode = "csd")$values[[1]]))
})

test_that("a mean over bands and a plain result both work, with one channel too", {
  expect_no_error(draw(three_bands()))
  expect_no_error(draw(base_cs, mode = "coh"))
  one <- fake_cs(array(c(2 + 0i, 3 + 0i), dim = c(1L, 1L, 2L),
                       dimnames = list("A", "A", NULL)))
  expect_no_error(draw(one))
  expect_no_error(draw(one, mode = "coh"))
})

test_that("the arguments of the picture are checked", {
  r3 <- three_bands()
  expect_error(plot(r3, mode = "power"), "should be one of")
  for (bad in list(NA, "yes", 1, NULL)) {
    expect_error(plot(r3, squared = bad), "plot.eeg_cross_spectrum\\(\\): squared must be TRUE or FALSE")
    expect_error(plot(r3, colorbar = bad), "colorbar must be TRUE or FALSE")
  }
  for (bad in list(0, -1, 1.5, "a", c(1, 2), NA_real_, Inf)) {
    expect_error(plot(r3, n_cols = bad), "n_cols must be a whole number of 1 or more")
  }
  for (bad in list("red", 1:3, TRUE)) {
    expect_error(plot(r3, col = bad), "col must be two or more colours")
  }
  for (bad in list(1, c("a", "b"), NA_character_)) {
    expect_error(plot(r3, main = bad), "main must be one piece of text")
  }
  expect_error(plot.eeg_cross_spectrum(list(csd = 1)),
               "plot.eeg_cross_spectrum\\(\\): x must be the result of eeg_cross_spectrum\\(\\)")
})

test_that("an argument that is not used is an error that names it", {
  r3 <- three_bands()
  expect_error(plot(r3, nco = 2), "unused argument: nco")
  expect_error(plot(r3, a = 1, b = 2), "unused arguments: a, b")
})
