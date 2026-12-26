# ============================================================================
#                         Test File for stft.R
# ============================================================================
#
# stft.R cuts every channel of a continuous recording into short windows that
# overlap, fades each window with a sine shape and takes its Fourier transform.
# The user calls eeg_stft(). The result is one complex number for each channel,
# frequency and time step.
#
# The helpers .stft_samples() (seconds to samples and the rules for the window
# and the step) and .stft() (the transform) do the work. They are tested
# through eeg_stft(), except that the block size of .stft() is also tested
# directly.
#
# Functions tested:
#   1. eeg_stft()
#   2. print.eeg_stft()
#
# Test suites:
#   1. Reference numbers
#   2. Known answers
#   3. The same answer in another way
#   4. Frequencies and times
#   5. Window and step
#   6. Input checks
#   7. Which channels
#   8. Missing values
#   9. The result and what is printed
# ============================================================================

# ----------------------------------------------------------------------------
# Test data: 2 channels made with sin() and cos() only, so that the same
# numbers can be made in any language. The reference numbers below come from
# the same data.
# ----------------------------------------------------------------------------

stft_signal <- function(n_t) {
  n <- seq_len(n_t) - 1
  rbind(sin(0.3 * n) + 0.5 * cos(0.011 * n^2),
        cos(0.17 * n + 1) * (1 + n / 40))
}

stft_eeg <- function(data = stft_signal(40L), sr = 16,
                     channels = c("C3", "C4", "Cz", "Pz")[seq_len(nrow(data))]) {
  new_eeg(data, channels, sr)
}

st <- function(x = stft_eeg(), window_length = 1, ...) {
  eeg_stft(x, window_length, ..., verbose = FALSE)
}

# The biggest difference, relative to the biggest value
rel_diff <- function(a, b) max(Mod(a - b)) / max(Mod(b))

# The values without the channel names
bare <- function(r) unname(r$values)

# The same numbers in plain R: the window, the zeros at both ends and every
# Fourier sum written out by its formula
plain_stft <- function(data, wsize, hop) {
  n_ch <- nrow(data); n_t <- ncol(data)
  n_step <- ceiling(n_t / hop)
  n_f <- wsize / 2 + 1
  win <- sin(pi * (0:(wsize - 1) + 0.5) / wsize)
  lead <- (wsize - hop) / 2
  out <- array(0 + 0i, dim = c(n_ch, n_f, n_step))
  for (s in 0:(n_step - 1)) {
    for (m in 0:(wsize - 1)) {
      p <- s * hop + m                       # position with the zeros in front
      over <- 0                              # squared windows that lie there
      for (r in 0:(n_step - 1)) {
        q <- p - r * hop
        if (q >= 0 && q < wsize) over <- over + win[q + 1]^2
      }
      i <- p - lead                          # sample of the recording
      if (i >= 0 && i < n_t) {
        v <- data[, i + 1] * win[m + 1] / sqrt(wsize * over)
        for (k in 0:(n_f - 1)) {
          out[, k + 1, s + 1] <- out[, k + 1, s + 1] +
            v * exp(-2i * pi * k * m / wsize)
        }
      }
    }
  }
  out
}

# Sum of the squared sizes, every frequency but the first and last counted twice
energy <- function(v, ch) {
  p <- Mod(v[ch, , ])^2
  p <- matrix(p, nrow = dim(v)[2L])
  2 * sum(p) - sum(p[1L, ]) - sum(p[nrow(p), ])
}

# ----------------------------------------------------------------------------
# Reference numbers: what the reference implementation gives for stft_signal(),
# channel by frequency by time step, the channel running fastest. They are in
# the file as numbers, so the tests need nothing but R. In the four setups the
# sampling rate is 16 Hz here, so window / 16 is the window length in seconds.
# Setup b has a length that is not a multiple of the step and a step of a
# quarter of the window, setup c a recording shorter than one window, setup d a
# window of 20 samples (not a power of two).
# ----------------------------------------------------------------------------

# 40 samples, window 16, step 8: 2 x 9 x 5 values
ref_a <- list(n_t = 40L, window = 16, step = 8,
  values = complex(
  real = c(
    2.4651490396528359, -0.39985776758249381, -1.5091336279959442, -0.00019257261867513739,
    0.15866228765223778, 0.014073049102615042, 0.11404627441006693, 0.14284842604965831,
    0.037775057859476879, 0.10223129867190316, -0.036807786163410017, -0.038003323722341595,
    -0.035081675988769767, -0.073705696674699478, 0.014438550861110899, 0.014655616653957915,
    0.047052799077626384, 0.076044172657657394, -0.37790353199670468, -2.714862909140749,
    0.6442199567747372, 1.2554162433218485, -0.089158703248609014, 0.050647334023380425,
    -0.04193590898492297, 0.016879307603296936, -0.020686955944988164, 0.0070935952298117888,
    -0.011255448478546121, 0.0029780713732848602, -0.006650163158865699, 0.00098826873903754345,
    -0.0044618682104210494, 4.5046394545833479e-05, -0.0038091309502417126, -0.00023613129844113345,
    -0.82076048711273797, -1.1185629668034742, 0.34922867951739567, 0.34279135742161604,
    -0.085665588288125344, -0.020819597680444737, 0.024424254794355574, -0.0078200230925733194,
    0.012304441524751186, -0.0038135078757488561, 0.0079550738403762616, -0.0020963020745885241,
    0.0061527410772397387, -0.0012592102170451563, 0.0053668544224190484, -0.00086084577024111986,
    0.0051409224080932736, -0.0007418979227524769, 1.3887771803499236, 3.0145786810665332,
    -0.5921674163681232, -1.4801470406332324, -0.25968873623171063, -0.074103296031262464,
    0.034374328676594568, -0.025143255977982587, 0.022743453514168566, -0.010863606050883989,
    0.010050928511136925, -0.0048460095600993125, 0.0040003032577412279, -0.001934029998265932,
    0.0012070651701531765, -0.00055309106988576939, 0.00038515611215983458, -0.00014135669067627532,
    -1.4174544680060173, 2.9903569650309265, 1.1151003197795752, -1.0940392525572502,
    -0.38142507884985932, -0.01121917916563573, -0.049253882425868895, -0.018477468246329232,
    0.1501776154496674, -0.081158584883805895, 0.031007100172225716, -0.017584277277746918,
    -0.097732437598132077, 0.032555834826373899, -0.0069924168329565939, 0.0017609303537959864,
    0.094284437547795252, -0.036674960684878855),
  imaginary = c(
    0, 0, 0.23730369658074313, -0.81794350998089915,
    -0.022239252382292053, 0.21115744638580647, -0.010881736468127678, 0.11436085972144788,
    -0.07103114479651973, -0.053165631424246476, -0.03474680404730951, -0.069348738111958408,
    0.025127079798376827, 0.034876764502819152, 0.043143263440321045, 0.078994355140404704,
    0, 0, 0, 0,
    -1.7231365442686335, -0.074876653010198427, 0.16421907558715237, 0.03097228736509347,
    0.026423504931093356, 0.014268784604378082, 0.0043236903137571364, 0.008554789563723797,
    -0.00054145273235450819, 0.0054390930649874658, -0.0013192447604280233, 0.0032885157731929737,
    -0.0008525486777893887, 0.0015602253138622263, 0, 0,
    0, 0, 1.8930277303916214, 1.2752199736922314,
    -0.41228399484620915, 0.024608592024190301, -0.072016993304333449, 0.0043524939786288713,
    -0.023916964061068441, 0.00081741932938633743, -0.010773649227143772, -3.9025280878332569e-05,
    -0.0052713620926402027, -0.00019925607238629843, -0.0022252486197054111, -0.00013549898240095004,
    0, 0, 0, 0,
    -1.0468123796573872, 0.67316228217918006, 0.42577098221481385, -0.023755237241743062,
    -0.013054530787422164, -0.014914969576890008, 0.013287981112959035, -0.0099680020366639255,
    0.011459761376195171, -0.0066580313978325811, 0.0074855951303009483, -0.004126311978928052,
    0.0036485577390530377, -0.0019812331426998231, 0, 0,
    0, 0, -0.50329471253780478, -1.2273652241772828,
    0.6278078559858864, -0.013727618229701645, -0.33236900806203939, 0.059475369355001972,
    -0.065934873581674158, 0.0019324186724949399, 0.10790590930142085, -0.055325043491901149,
    0.012659613121497715, -0.012042841872868805, -0.095269678505796818, 0.032180124604293869,
    0, 0)))

# 37 samples, window 16, step 4: 2 x 9 x 10 values
ref_b <- list(n_t = 37L, window = 16, step = 4,
  values = complex(
  real = c(
    1.484272605058897, 0.028989263128404413, -0.80254402891722321, -0.26062798083177174,
    0.11932496687149326, 0.22910823307699701, -0.067653150435282056, 0.025673708686229257,
    -0.022821470429035318, -0.067090744789886983, 0.051478986321005865, 0.08593466734682087,
    -0.022276630273636869, -0.022541090968509869, -0.01916498150308571, -0.040098393596116222,
    0.043040011672631384, 0.070293939024070967, 1.7813654706763993, -0.70586209888161067,
    -1.0566299376734252, 0.35732817471345291, 0.082591492699940997, -0.010626410582363476,
    0.01992085443507273, -0.031398541588620488, 0.013344388870882573, -0.017676794555880698,
    0.010712030650287266, -0.00054968400293359254, 0.014434308088608502, 0.014938419779895473,
    0.016077008723119679, 0.026038629449490203, 0.017734237734627456, 0.029754512455530069,
    0.61631989549274191, -1.6513190824601001, -0.17521567066052568, 0.79595019457258664,
    0.038328741855351109, 0.041145931573750849, 0.0034858066366368623, 0.014477191934304551,
    -0.0018088533990026912, 0.00656756628663141, -0.0027587253322444438, 0.0030527076288151822,
    -0.0024089935028169633, 0.0012559765948064218, -0.001891753481661998, 0.00039297271898308672,
    -0.0016838408871461263, 0.00013998808836568344, -1.0056473987718051, -1.9772052836136953,
    0.98118680136200409, 0.87844611439207743, -0.17318322630806593, 0.02707988090635775,
    -0.059015519719227083, 0.0088253242456916223, -0.025271111256054829, 0.0035939480625669651,
    -0.012027773060547697, 0.001401733245168825, -0.0058616313934835435, 0.00034351020170482818,
    -0.0029939557777446391, -0.00015773327949664129, -0.0021459993268062583, -0.00030710781155052214,
    -1.1759070407341623, -1.3941981325634161, 0.93127116530427045, 0.54246584310612556,
    -0.24035897876717571, 0.00052883993421860126, -0.039310611305782367, -0.00035440883417359181,
    -0.012262446137137173, -0.00046189721919465132, -0.0036193822504558548, -0.00048709839989735659,
    0.00016304353552798467, -0.00049502916388783464, 0.0018794049289942993, -0.00049781929532444202,
    0.0023821724986037296, -0.00049853038772640357, 0.16580046518544161, -0.050844062560476633,
    -0.57127107674845634, -0.10763368479571436, 0.23224581964336835, -0.029175543157922902,
    0.058009855300605262, -0.010372607708653423, 0.020433836628830235, -0.0047535598201373271,
    0.0095181130059697749, -0.0023675353777065956, 0.004958746484843235, -0.0012090698733494571,
    0.0029329251036769866, -0.00065881933291486033, 0.0023445118611638144, -0.00049465027285742688,
    1.0556266305704651, 1.5041255050738691, -0.94064035573740523, -0.79487548215809034,
    0.22213996821135423, -0.049302883158498803, 0.0052062701978257964, -0.016920010401599878,
    0.0087808860916298026, -0.0074212533080864063, 0.0045291473256925674, -0.0034111361892550096,
    0.0017028797576688764, -0.0014690601274498331, 0.00023840341501962792, -0.00054772538574726637,
    -0.00021124857035625944, -0.0002729809010713069, 0.58064793779006696, 2.5330070789777128,
    0.018511048230537449, -1.2005858508557543, -0.25446345072587928, -0.064806032104926997,
    0.077347670612049557, -0.02881494223018069, 0.01543670121594834, -0.010631159658731848,
    -0.0055022586760808401, 0.0034244443365350208, -0.018394911633144467, 0.012946711744703104,
    -0.026011728989320918, 0.018068461092525467, -0.028531911863952764, 0.019652969141832122,
    -0.21092942918297375, 2.2575165944399247, 0.36589127449726083, -1.0344775708057887,
    -0.058384718969632293, 0.18808172596673761, -0.0707508449807175, -0.094082637302195959,
    0.11700490437279021, -0.093398811767560264, -0.12807845142074825, 0.10705696050737507,
    0.036431834749650255, -0.047577088996211339, 0.061144560781600521, -0.051381523117058903,
    -0.1024901645960913, 0.091384365207586526, -0.3188047003401509, 1.1487105080985562,
    0.15820185272322929, 0.041614308589663355, 0.092362506822369864, -0.43157841344576658,
    -0.21162002956015208, 0.15913101429507037, 0.16141102365542551, -0.12391749014810066,
    -0.048539308528796274, 0.013911765428143819, -0.037199898437306603, 0.045656549608266039,
    0.09970654415168273, -0.095396436750620595, -0.11884444616889922, 0.10948950299716009),
  imaginary = c(
    0, 0, 0.59574940485350913, -0.31226166047634624,
    -0.16245251153023238, 0.12544368120853078, -0.090920546071278377, -0.11920258967671329,
    0.045587371116764808, 0.069566182315693698, -0.0079911191576863411, 0.028971535325722636,
    -0.041385257547923993, -0.067677258460069348, 0.034892330428228813, 0.05992875034822609,
    0, 0, 0, 0,
    -0.45984773875176133, -0.64464057929832852, 0.023028940821830469, 0.0069021528014955105,
    0.040680488077042956, 0.034166278868890759, 0.027472299642923192, 0.046023217631864705,
    0.023701052560594724, 0.04400754175986657, 0.016678477990655173, 0.034876693673981059,
    0.0089571022870290617, 0.019038363542524028, 0, 0,
    0, 0, -1.2784088884494464, -0.30877134839187415,
    0.10657950537003691, 0.017283346260462851, 0.023787851024578713, 0.0092615309387754224,
    0.0082211482642693678, 0.0056715618602534157, 0.0041013525574581516, 0.0035291204597995701,
    0.002467399998438681, 0.00209367549922862, 0.0012274307469006818, 0.00099086207014889571,
    0, 0, 0, 0,
    -0.75161968253101952, 0.23022047424727748, 0.0800510789023509, 0.024607549682904243,
    -0.0050342454867776387, 0.0098252179719759136, -0.010490665674450839, 0.0055029330730752002,
    -0.0086150087231452177, 0.0033778553323749738, -0.0057766276321624815, 0.0020042726413945257,
    -0.0028687734776275953, 0.00094205841913341803, 0, 0,
    0, 0, 0.84681823956364022, 0.7413821036784316,
    -0.16357783033816353, 0.022403800666803121, -0.060734283900395147, 0.0061845294160207676,
    -0.028180299363916694, 0.0026467379116164591, -0.015707414290253519, 0.0013519556974722069,
    -0.0088580429112326969, 0.0007133965007941976, -0.0040597145073394403, 0.00031421564951877867,
    0, 0, 0, 0,
    1.2054471210969648, 0.96270979458010619, -0.2498407038980156, 0.01022001273814202,
    -0.0025443503710383952, -0.00053030388234649034, 0.0044494545735203339, -0.0016627295338159861,
    0.0041109285234928183, -0.0014764882547742622, 0.002876330276588665, -0.0010245373528232913,
    0.0014557937339887417, -0.00051683345258840552, 0, 0,
    0, 0, -0.31807207889815914, 0.74350477974077323,
    0.35251321385453216, -0.0078173267716052618, 0.029479744621852336, -0.0077440633641470413,
    0.012554414022369065, -0.0057090848412258421, 0.0082227129676775007, -0.0039624982592904867,
    0.0051032837034612755, -0.0025003871310624566, 0.0024540119778583003, -0.0012107034678559003,
    0, 0, 0, 0,
    -0.72387222184557953, 0.13338371254277345, -0.11830812899099155, -0.031153665465842344,
    0.048638721899381732, -0.027466122211907196, 0.04756266122461264, -0.028182157320142731,
    0.036894257212514159, -0.024830067126243194, 0.026036645839715183, -0.017715772145703117,
    0.013514120426740162, -0.0090429765194119105, 0, 0,
    0, 0, -0.20047627783025965, -0.85331174328375115,
    0.13282543874691938, 0.02309098380325595, -0.27522544397277193, 0.15312836551961909,
    0.077917437294090494, -0.11190399435593007, 0.026621420421576669, -0.015883262441679341,
    -0.11265914773599371, 0.087899067505030876, 0.083618578267328686, -0.081776340159380401,
    0, 0, 0, 0,
    0.25268348261979207, -0.9197748598385207, -0.24139005846046874, 0.044690503877391347,
    0.073493945249986731, 0.036392424524431061, 0.090708898754568029, -0.13194388670648871,
    -0.1390851447814726, 0.12330401246452646, 0.12493915004643191, -0.11569892662952022,
    -0.072471765395830071, 0.058241107338832698, 0, 0)))

# 10 samples, window 16, step 8: 2 x 9 x 2 values
ref_c <- list(n_t = 10L, window = 16, step = 8,
  values = complex(
  real = c(
    2.4394042981581645, -0.28774805358275357, -1.5271307822794993, 0.085605338113995663,
    0.15933793028018972, 0.035355371085640824, 0.13329185348413611, 0.096375118685852607,
    0.064475302321915784, 0.020219333059349049, -0.018293517400021081, -0.10751245040468579,
    -0.035757318616721712, -0.094988018657725271, -0.0053241426927919111, 0.044840139967437007,
    0.019397051647420449, 0.12795838988302533, 0.88402382466382989, -0.57818046291094971,
    0.26949355363101429, -0.022106454330258339, -0.3539682051043867, 0.37859704895110879,
    -0.08190251058916706, -0.074307499946245914, 0.069959495636932212, -0.1086886410948695,
    -0.087482108523883634, 0.1516616452359045, 0.015393216362288131, -0.055266222862518588,
    0.03949835411949193, -0.066998517726594653, -0.067578261178586174, 0.12539443938911946),
  imaginary = c(
    0, 0, 0.21878942781735417, -0.74843438329855494,
    -0.04826385421677902, 0.31445173398138632, -0.028878890751683012, 0.20015877045411867,
    -0.070075641828752699, -0.023067883037060352, -0.014984110493406672, -0.099533261425437503,
    0.052502966888767669, -0.025852879126709194, 0.062388842514390253, 0.032521047776598977,
    0, 0, 0, 0,
    -0.70528970718656314, 0.51905026968056134, -0.2743079619106803, -0.005122567982469621,
    0.12646707907346635, -0.22821404044657675, -0.065881300524191833, 0.13547375333107892,
    -0.042723290555581522, 0.017762640352354864, 0.063955324195009378, -0.12282693864851521,
    -0.057722810693958293, 0.10661447153511816, 0, 0)))

# 40 samples, window 20, step 10: 2 x 11 x 4 values
ref_d <- list(n_t = 40L, window = 20, step = 10,
  values = complex(
  real = c(
    2.3157252620152033, -0.91006012864704577, -1.8074043154101007, 0.20187538841852581,
    0.44968302310888825, 0.03519029031980777, 0.17637322204022504, 0.16982941052721739,
    0.0389712106330493, 0.10467453900305679, -0.04146675435760383, -0.050552146343992632,
    -0.019959603536762835, -0.065750626619255459, 0.032389190417426883, 0.033951103601300756,
    0.040322696870741692, 0.069328830110243184, -0.00804027896951931, -0.0095381428857671119,
    -0.037462043607892515, -0.067957163615227245, -1.2616843168189997, -2.7067937126310886,
    1.868824524580897, 1.4089284924051895, -0.6818190739322767, -0.065968782496912876,
    -0.17106439563706444, -0.022104901048262422, -0.065420217211196202, -0.010372941056963764,
    -0.03136134025406162, -0.0054723348667216065, -0.015995854759897926, -0.0029908522603789567,
    -0.007926735367991225, -0.0016119111597621971, -0.0034876551800087086, -0.00082991998653064031,
    -0.001221556149898273, -0.00042415742298429482, -0.00052253781247735276, -0.00029808593412217199,
    0.93051848001353155, 1.6786816526073651, -1.6265800970586519, -1.0315880836413254,
    0.87544347535920808, -0.020258561854841175, -0.033718775023686101, -0.0060508034891448214,
    0.027902387197130341, -0.0024971177366746033, 0.020973034359693776, -0.0010478776021801695,
    0.012954380405304389, -0.00032236691789411243, 0.0078580320742103332, 7.8310188562067708e-05,
    0.0048419525946051811, 0.00030473271248335557, 0.0032503025183729939, 0.00042198981962804361,
    0.0027526295688856117, 0.00045838979684187375, -1.0543915094596614, 3.4341296276495612,
    1.1053123542732424, -1.5534345694029716, -0.089342425503353196, 0.079945496754193601,
    -0.3525205699122933, -0.0013171064930784151, 0.1680532505440166, -0.089713519859226265,
    0.024195809398978363, -0.020640186550397455, -0.11651729875548417, 0.03408542060023767,
    -0.024179216439090129, 0.0038560559315295052, 0.084762709251952867, -0.035773220124504755,
    0.0057044722884795895, -0.0027433728116997846, -0.081818712385979819, 0.029321059817368322),
  imaginary = c(
    0, 0, -0.21766647982156501, -1.097334137662018,
    -0.0048428463307324914, 0.28550878536508245, -0.012868727250564822, 0.12281992026968501,
    -0.070827346899603391, -0.066006176761366067, -0.0100146899248722, -0.062948033320079866,
    0.047044013804776783, 0.053830207381121195, 0.040295279825160048, 0.075532053538596447,
    -0.014914820848673415, -0.015890700800630986, -0.036762125685648669, -0.066006316633826279,
    0, 0, 0, 0,
    -0.66423368137095573, 0.62429482979101347, 0.15385480021700032, 0.0069732277254875557,
    -0.055310539174617673, -0.003965178065040615, -0.039966443620324366, -0.0043350432319024801,
    -0.027702918908193819, -0.0036193915668965015, -0.019581740288594773, -0.0028021863115742507,
    -0.013522064350790258, -0.0020323623250467246, -0.0085480106014327734, -0.0013203034309183948,
    -0.0041480772755247419, -0.00064973223408648639, 0, 0,
    0, 0, 0.34731070165666744, 1.6298965802774252,
    0.43217679036331036, -0.049231733060361403, 0.0019601488588216753, -0.014210337580819797,
    -0.010950697099336659, -0.0067168074048428728, 0.0021597696351400852, -0.0038908473563334378,
    0.0049368937003302915, -0.0024623628116814955, 0.0046275624743866151, -0.0015846838124987123,
    0.0033424139415820509, -0.00095909714256006001, 0.0017242748899511939, -0.00045450390217471881,
    0, 0, 0, 0,
    -0.81647912446950011, -1.2374162670423279, 0.63475618597952832, 0.076222704621185577,
    -0.54067571555920935, 0.10523356573783049, -0.073625728217609931, 0.020368544777738695,
    0.12221038690859354, -0.054562596270482544, 0.018278902995304436, -0.011325071693201239,
    -0.10042081847093121, 0.033305116678237441, -0.017461976392605882, 0.0026084760634622131,
    0.08078291801280002, -0.032369080849055654, 0, 0)))

ref_stft <- list(ref_a, ref_b, ref_c, ref_d)

run_ref <- function(r) {
  st(stft_eeg(stft_signal(r$n_t)), r$window / 16, step = r$step / 16)
}

# ============================================================================
# 1. Reference numbers
# ============================================================================

test_that("the values are those of the reference implementation", {
  for (r in ref_stft) {
    out <- run_ref(r)
    expect_identical(dim(out$values),
                     as.integer(c(2, r$window / 2 + 1, ceiling(r$n_t / r$step))))
    expect_lt(rel_diff(c(out$values), r$values), 1e-12)
  }
})

test_that("leaving out the step means half the window", {
  expect_identical(st(), st(step = 0.5))
  expect_lt(rel_diff(c(st()$values), ref_a$values), 1e-12)
})

# ============================================================================
# 2. Known answers
# ============================================================================

test_that("the energy of the signal is kept, for several windows and steps", {
  set.seed(1)
  for (p in list(c(40, 16, 8), c(37, 16, 4), c(10, 16, 8), c(100, 20, 10),
                 c(65, 32, 2), c(50, 100, 50), c(48, 12, 2))) {
    x <- matrix(stats::rnorm(2 * p[1]), 2)
    v <- st(stft_eeg(x), p[2] / 16, step = p[3] / 16)$values
    for (ch in 1:2) {
      expect_equal(energy(v, ch), sum(x[ch, ]^2), tolerance = 1e-12,
                   info = paste(p, collapse = " "))
    }
  }
})

test_that("a wave that fits the window gives A * sqrt(window) / pi", {
  t <- (0:2047) / 256
  x <- stft_eeg(rbind(20 * sin(2 * pi * 10 * t)), sr = 256)
  for (w in c(1, 2)) {
    r <- st(x, w)
    k <- which(r$frequencies == 10)
    mid <- ceiling(dim(r$values)[3L] / 2)
    expect_equal(Mod(unname(r$values[1, k, mid])), 20 * sqrt(256 * w) / pi,
                 tolerance = 5e-3)
  }
  # a step of a quarter of the window: smaller by the square root of 2
  r <- st(x, 1, step = 0.25)
  expect_equal(Mod(unname(r$values[1, 11, 16])), 20 * sqrt(256) / pi / sqrt(2),
               tolerance = 5e-3)
})

test_that("a single spike is seen only by the windows that cover it", {
  x <- numeric(64); x[30] <- 1                    # sample 29, counted from 0
  r <- st(stft_eeg(rbind(x)), 1, step = 0.25)     # window 16, step 4 samples
  seen <- which(colSums(Mod(r$values[1, , ])) > 1e-12)
  # window s (from 0) covers samples s * 4 - 6 to s * 4 + 9
  s <- 0:15
  expect_identical(seen, which(s * 4 - 6 <= 29 & s * 4 + 9 >= 29))
  # the times are the middles of these windows, and the window whose middle is
  # nearest to the spike sees most of it
  strength <- colSums(Mod(r$values[1, , ]))
  expect_identical(which.max(strength), which.min(abs(r$times - 29 / 16)))
})

test_that("a signal of zeros gives zeros", {
  r <- st(stft_eeg(matrix(0, 2, 40)))
  expect_true(all(Mod(r$values) == 0))
})

test_that("the frequency 0 and half the sampling rate are real numbers", {
  r <- st()
  expect_lt(max(abs(Im(r$values[, 1, ]))), 1e-12)
  expect_lt(max(abs(Im(r$values[, 9, ]))), 1e-12)
})

# ============================================================================
# 3. The same answer in another way
# ============================================================================

test_that("the Fourier sums written out by hand give the same values", {
  for (p in list(c(29, 16, 4), c(33, 12, 6), c(21, 8, 2))) {
    x <- stft_signal(p[1])
    r <- st(stft_eeg(x), p[2] / 16, step = p[3] / 16)
    expect_lt(rel_diff(bare(r), plain_stft(x, p[2], p[3])), 1e-12)
  }
})

test_that("the block size does not change the values", {
  x <- stft_signal(101L)
  whole <- .stft(x, 16, 4)
  for (max_values in c(1, 32, 33, 96, 500)) {
    expect_identical(.stft(x, 16, 4, max_values = max_values), whole)
  }
  one <- .stft(x[1, , drop = FALSE], 16, 4, max_values = 40)
  expect_identical(one, whole[1, , , drop = FALSE])
})

test_that("every channel is transformed on its own", {
  x <- rbind(stft_signal(40L), stft_signal(40L)[2, ] - 3)
  all3 <- st(stft_eeg(x))
  for (ch in 1:3) {
    alone <- st(stft_eeg(x[ch, , drop = FALSE]))
    expect_identical(all3$values[ch, , ], alone$values[1, , ])
  }
})

test_that("the transform of a sum is the sum of the transforms", {
  a <- stft_signal(40L)
  b <- matrix(cos(seq_len(80)), 2)
  both <- bare(st(stft_eeg(2 * a - 3 * b)))
  expect_lt(rel_diff(both, 2 * bare(st(stft_eeg(a))) - 3 * bare(st(stft_eeg(b)))),
            1e-12)
})

# ============================================================================
# 4. Frequencies and times
# ============================================================================

test_that("the frequencies go from 0 to half the sampling rate", {
  expect_identical(st()$frequencies, as.numeric(0:8))
  r <- st(stft_eeg(matrix(1, 1, 600), sr = 500), 1)
  expect_equal(r$frequencies, seq(0, 250, by = 1))
})

test_that("the time of a step is the middle of its window", {
  # window 16, step 8: window s covers s * 8 - 4 to s * 8 + 11, middle s * 8 + 3.5
  expect_equal(st()$times, (0:4 * 8 + 3.5) / 16)
  expect_equal(st(step = 0.25)$times, (0:9 * 4 + 1.5) / 16)
})

test_that("the number of steps is the length divided by the step, rounded up", {
  for (n_t in c(1, 7, 8, 9, 39, 40, 41)) {
    r <- st(stft_eeg(stft_signal(max(n_t, 2L))[, seq_len(n_t), drop = FALSE]))
    expect_identical(dim(r$values)[3L], as.integer(ceiling(n_t / 8)), info = n_t)
    expect_identical(length(r$times), dim(r$values)[3L])
    expect_identical(r$n_times, as.integer(n_t))
  }
})

test_that("the times follow the time axis of the recording", {
  x <- stft_eeg()
  x$times <- x$times + 5
  expect_equal(st(x)$times, 5 + st()$times)
  expect_identical(st(x)$values, st()$values)
  x$times <- NULL
  expect_equal(st(x)$times, st()$times)
})

# ============================================================================
# 5. Window and step
# ============================================================================

test_that("the window and the step are stored in seconds and in samples", {
  r <- st(stft_eeg(matrix(1, 1, 2000), sr = 256), 0.5, step = 0.125)
  expect_identical(r$window_samples, 128)
  expect_identical(r$step_samples, 32)
  expect_identical(c(r$window_length, r$step), c(0.5, 0.125))
})

test_that("a length that rounding leaves a hair off a whole number fits", {
  # in floating point 0.28 s at 100 Hz is 28.000000000000004 samples and
  # 0.14 s is 14.000000000000002
  expect_false(0.28 * 100 == 28)
  expect_false(0.14 * 100 == 14)
  x <- stft_eeg(matrix(1, 1, 500), sr = 100)
  r <- st(x, 0.28)
  expect_identical(c(r$window_samples, r$step_samples), c(28, 14))
  r <- st(x, 0.28, step = 0.14)
  expect_identical(r$step_samples, 14)
  r <- st(x, 0.56, step = 0.28)
  expect_identical(c(r$window_samples, r$step_samples), c(56, 28))
})

test_that("a window that is not a multiple of 4 samples is refused, with the nearest ones", {
  x <- stft_eeg(matrix(1, 1, 500), sr = 256)
  expect_error(st(x, 0.3), "76.8 samples at 256 Hz")
  expect_error(st(x, 0.3), "0.296875 s \\(76 samples\\) or 0.3125 s \\(80 samples\\)")
  y <- stft_eeg(matrix(1, 1, 900), sr = 500)
  expect_error(st(y, 0.5), "0.496 s \\(248 samples\\) or 0.504 s \\(252 samples\\)")
  # a whole number that is only even
  expect_error(st(stft_eeg(), 10 / 16), "multiple of 4")
  # a multiple of 4 that is not a whole number of samples
  expect_error(st(stft_eeg(), 16.5 / 16), "multiple of 4")
  # too short: only the next one is offered
  expect_error(st(stft_eeg(), 2 / 16), "that fit: 0.25 s \\(4 samples\\)\\.")
})

test_that("the smallest window of 4 samples works", {
  r <- st(stft_eeg(), 4 / 16)
  expect_identical(dim(r$values), c(2L, 3L, 20L))
  expect_lt(rel_diff(bare(r), plain_stft(stft_signal(40L), 4, 2)), 1e-12)
})

test_that("a step that does not fit is refused, with the steps that do", {
  x <- stft_eeg()                                        # window 16 samples
  for (step in c(16, 12, 6, 3, 1, 4.5, 32) / 16) {
    expect_error(st(x, 1, step = step), "the step must be one of", info = step)
  }
  expect_error(st(x, 1, step = 3 / 16),
               "one of: 0.125 s, 0.25 s, 0.5 s\\.")
  for (step in c(2, 4, 8) / 16) {
    expect_identical(st(x, 1, step = step)$step_samples, step * 16)
  }
  # an odd step that divides the window: 20 samples, step 5
  expect_error(st(x, 20 / 16, step = 5 / 16), "the step must be one of")
})

# ============================================================================
# 6. Input checks
# ============================================================================

test_that("window_length must be given, as one number above 0", {
  x <- stft_eeg()
  expect_error(eeg_stft(x), "window_length is needed")
  for (v in list(0, -1, NA_real_, Inf, c(1, 2), "1", numeric(0), NULL)) {
    expect_error(eeg_stft(x, v), "window_length must be a single number")
  }
})

test_that("step must be NULL or one number above 0", {
  x <- stft_eeg()
  for (v in list(0, -0.5, NA_real_, Inf, c(0.25, 0.5), "0.5")) {
    expect_error(eeg_stft(x, 1, step = v), "step must be a single number")
  }
})

test_that("only a continuous recording is taken", {
  ep <- structure(list(data = array(1, c(1, 32, 2))), class = "eeg_epochs")
  ev <- structure(list(evoked = list()), class = "eeg_evoked")
  expect_error(eeg_stft(ep, 1), "cannot be used yet")
  expect_error(eeg_stft(ev, 1), "cannot be used yet")
  expect_error(eeg_stft(matrix(1, 2, 32), 1), "Got: 'matrix'")
  expect_error(eeg_stft(list(), 1), "continuous recording")
})

test_that("verbose must be TRUE or FALSE", {
  for (v in list(NA, 1, c(TRUE, FALSE), "yes")) {
    expect_error(eeg_stft(stft_eeg(), 1, verbose = v), "verbose must be")
  }
})

test_that("a recording without samples is refused", {
  x <- stft_eeg()
  x$data <- x$data[, 0, drop = FALSE]
  x$times <- numeric(0)
  expect_error(eeg_stft(x, 1), "holds no samples")
})

# ============================================================================
# 7. Which channels
# ============================================================================

mixed <- function() {
  x <- rbind(stft_signal(40L), stft_signal(40L) * 5)
  x <- stft_eeg(x, channels = c("C3", "VEOG", "C4", "Status"))
  x <- set_channel_types(x, c(VEOG = "eog"))
  x$bads <- "C4"
  x
}

test_that("by default only the channels of type eeg are used", {
  x <- mixed()
  expect_message(r <- eeg_stft(x, 1), "2 of 4 channels used. Left out: VEOG")
  expect_identical(r$channels, c("C3", "C4"))
  expect_identical(dimnames(r$values)[[1L]], c("C3", "C4"))
  expect_identical(r$channel_types, c("eeg", "eeg"))
  expect_silent(eeg_stft(x, 1, verbose = FALSE))
})

test_that("channels and exclude choose as they do for the spectrum functions", {
  x <- mixed()
  expect_identical(st(x, channels = "all")$channels, x$channels)
  expect_identical(st(x, channels = c("C4", "C3"))$channels, c("C4", "C3"))
  expect_identical(st(x, channels = "eog")$channels, "VEOG")
  expect_identical(st(x, channels = c(3, 2))$channels, c("C4", "VEOG"))
  expect_identical(st(x, exclude = "bads")$channels, "C3")
  expect_identical(st(x, channels = "all", exclude = c("Status", "C3"))$channels,
                   c("VEOG", "C4"))
  # the values of a channel do not depend on which others are used
  all4 <- st(x, channels = "all")
  swapped <- st(x, channels = c("C4", "C3"))
  expect_identical(swapped$values["C4", , ], all4$values["C4", , ])
  expect_identical(swapped$values["C3", , ], all4$values["C3", , ])
  expect_error(st(x, channels = "Fz"))
  expect_error(st(x, exclude = "Fz"), "not found")
})

# ============================================================================
# 8. Missing values
# ============================================================================

test_that("a missing value gives a warning and spoils only its own steps", {
  x <- stft_eeg()
  x$data[2, 20] <- NA                              # sample 19, counted from 0
  expect_warning(r <- eeg_stft(x, 1, verbose = FALSE),
                 "missing or infinite values in C4")
  # window s covers samples s * 8 - 4 to s * 8 + 11
  s <- 0:4
  hit <- s * 8 - 4 <= 19 & s * 8 + 11 >= 19
  expect_identical(unname(apply(is.na(r$values["C4", , ]), 2, all)), hit)
  expect_identical(unname(apply(is.na(r$values["C4", , ]), 2, any)), hit)
  expect_false(anyNA(r$values["C3", , ]))
  expect_identical(r$values["C3", , ], st()$values["C3", , ])
})

test_that("an infinite value gives the warning too", {
  x <- stft_eeg()
  x$data[1, 5] <- Inf
  expect_warning(eeg_stft(x, 1, verbose = FALSE), "values in C3\\.")
})

test_that("a missing value in a channel that is left out gives no warning", {
  x <- mixed()
  x$data[4, 3] <- NaN
  expect_silent(eeg_stft(x, 1, verbose = FALSE))
})

# ============================================================================
# 9. The result and what is printed
# ============================================================================

test_that("the result has its class and fields", {
  r <- st()
  expect_s3_class(r, "eeg_stft")
  expect_identical(names(r), c("values", "frequencies", "times", "channels",
                               "channel_types", "window_length", "step",
                               "window_samples", "step_samples", "n_times",
                               "sampling_rate"))
  expect_true(is.complex(r$values))
  expect_identical(dimnames(r$values), list(c("C3", "C4"), NULL, NULL))
  expect_identical(r$n_times, 40L)
  expect_identical(r$sampling_rate, 16)
})

test_that("the recording is not changed, and bad stretches are not left out", {
  x <- stft_eeg()
  before <- x
  invisible(st(x))
  expect_identical(x, before)
  x$annotations <- data.frame(onset = 0.5, duration = 1,
                              description = "BAD_movement")
  expect_identical(st(x)$values, st()$values)
})

test_that("the printout says what was done", {
  r <- st()
  out <- capture.output(res <- print(r))
  expect_identical(res, r)
  expect_match(out, "Short-Time Fourier Transform", all = FALSE)
  expect_match(out, "Channels: +2$|Channels: +2 $", all = FALSE)
  expect_match(out, "Frequencies: +9 \\(0 to 8 Hz, every 1 Hz\\)", all = FALSE)
  expect_match(out, "Time steps: +5 \\(0.21875 to 2.21875 s, the middle",
               all = FALSE)
  expect_match(out, "Window: +1 s \\(16 samples\\), sine shape", all = FALSE)
  expect_match(out, "Step: +0.5 s \\(8 samples\\)", all = FALSE)
  expect_match(out, "Sampling rate: +16 Hz", all = FALSE)
  expect_match(out, "2 x 9 x 5 \\(channels x frequencies x time steps\\)",
               all = FALSE)
  expect_match(out, "not in uV", all = FALSE)
})
