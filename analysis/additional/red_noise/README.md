# Exploratory · Spectral peaks above a smooth EUVI brightness background

Paper II, AAS80409. STEREO-A/SECCHI EUVI, January 11–14, 2008. This package tests for power near 45, 88 and 128 minutes, including excess from a disturbance with no fixed phase. This is separate code; it only reads the six archived inputs. No SDO observations or frozen analysis programs enter the calculation.

## Result in plain English

Neither the streamer nor the neighbouring northern strip shows a significant peak near 88 or 128 minutes above its fitted smooth background. The same holds for 45 minutes. For example, at 1.15 solar radii the 171 Å streamer has a 92.31-minute peak 3.56 times above the fitted mean spectrum. This looks unusual at one frequency (p = 0.023), but the global p-value is 0.922 when all 101 frequencies between 30 and 180 minutes are searched. A time-averaged wavelet test, sensitive to power spread across neighbouring frequencies, also finds no significant target feature. Weak or intermittent acoustic ringing remains possible. These observations provide no positive spectral detection of that mechanism or a shared period on the two paths. A damping time and quality factor cannot be inferred here.

## Reproduce the analysis

Unpack the ZIP. With Python 3.12 install the pinned packages and run the code from the unpacked directory:

```bash
python -m pip install -r requirements.txt
python exploratory_peak_test.py --inputs inputs --out exploratory_results --jobs 2
```

The Python module exploratory_task1.py is the unchanged extraction code from the previous test. Only its data access, aperture geometry, brightness extraction, and Holm correction are reused. The two datacubes, centre curves, and static outline images are included in inputs/. Their SHA-256 digests and original links are in the extraction module. Missing inputs can be downloaded by that module. The supplied results use 4,095 draws per treatment and a deterministic seed. Rounding and the final digit of floating-point results can vary with platform.

## Measurements

- Same input as the preceding exploratory study. Two 5° strips, one on the archived streamer path and one to its north. The northern centre is 5° north of the more northerly of the two historical streamer outlines at each height; the entire strip is outside in projection. Centre angles, in archive coordinates, are 159.18°, 160.51°, and 160.04° at 1.10, 1.15, and 1.20 solar radii. The streamer centre follows the separate archived path for each EUVI channel. Each strip averages 21 interpolated angular samples. Each radius is measured separately.
- Two channels, two paths, three heights, hence 12 brightness series. Each series has 358 measured frames in 360 ten-minute slots from January 11 12:00 to January 14 00:00 UT (end exclusive). Isolated gaps at slots 72 and 216 were filled by linear interpolation. Brightness is exposure-normalized DN/s. Absolute Level 1 photometric calibration is unavailable. The comparison is conditional on these sightlines, this observing interval and these archived extractions.
- Fit one straight line or one quadratic across the entire 60 hours, and subtract it. No running mean, target-frequency notch, or narrow-band filter is used. Compute each Fourier spectrum with either a periodic Hann or a periodic Tukey window (25% cosine taper). Power is a one-sided periodogram in (DN/s)²/mHz. No zero-padding is used to locate candidate peaks. The native frequency spacing is 0.00462963 mHz.

## Background and statistical calibration

The mean power is a power law plus white noise, with a free positive amplitude, slope and crossover frequency. The grid also includes pure white and pure power-law cases. No extra kappa component was included. Fit all 177 complex positive bins 3 through 179 (periods 20.11 to 1,200 minutes), including the target bands. The DC, first two bins, and real-valued Nyquist bin are omitted from the likelihood. Below one cycle per record the intrinsic power law is held flat because the observations do not constrain that part of the spectrum. This is one explicit assumption in the smooth-noise null.

Use the exponential (χ² with two degrees of freedom) periodogram likelihood, summing log B + I/B over fitted bins. For each shape, the optimal scale is the mean of I/B for that unscaled shape. The expected spectrum used in the fit incorporates the effect of segment length, the two interpolations, polynomial projection and taper. It is calculated from their linear response to Fourier components on a record four times as long. Thus spectral leakage is included before observed power is divided by background. Use the same likelihood grid for observations and all bootstrap draws: slopes 0.2–6.0 in steps of 0.1; log10 crossover frequency (in Fourier-bin units) −1.0 to 3.2 in steps of 0.1. All 48 observed continuum fits chose the mixed model, with slopes 1.5–4.2. A continuous optimizer on the observed spectra improved the negative log likelihood by at most 0.00154 per bin. Under windowing the likelihood is an approximation; the calibration below retains the correlations between bins.

Each of the 48 observed treatment fits generates 4,095 independent stationary Gaussian noise records from its fitted continuum, each 4 × 60 hours long. The Fourier amplitudes and phases can both vary. Crop to 60 hours, apply the exact gap mask and the same interpolation, detrend and window, then refit the continuum in every realization. Compute the simulated power divided by that realization's refitted mean. The full run uses 196,560 simulated records. This parametric bootstrap conditions on the fitted family and observing process.

The global Fourier search comprises all 101 native bins 20–120 inclusive (periods 30–180 minutes). The simulation statistic is the largest normalized power anywhere in that range. The 95% and 99% thresholds are empirical upper quantiles of that maximum. They automatically account for dependence between the tapered bins. The local p uses the same individual bin in each draw. The intermediate target-band p corrects for selection within ±10% of target frequency. All Monte Carlo p-values use (1 + number at least as large as observed)/(4,095 + 1). The global p in the table applies to one complete series and processing choice. The separate group columns give the most conservative p across the four treatments and a further Holm adjustment across 36 target/height/path/channel groups.

At each target, select the largest true two-sided local maximum of power/background inside its frequency band. If the band contains no local maximum, the peak-period and width cells are empty. The strongest sampled bin and its conservative target/global p remain available as descriptive values. Also give the bin closest to the exact target without selecting a peak. Its period is 45.000, 87.805, or 128.571 min. This 360-slot, fixed-height analysis differs from the earlier 359-slot, radius-averaged path analysis; 87.805 and 128.571 designate Fourier bins, not period fits.

The reported width is the observed full width at half of the excess above background. Interpolate the nearest crossings of the level 1 + (peak ratio − 1)/2 in frequency. The table gives that width in mHz, the corresponding pair of bounding periods, and their difference in minutes. This width requires a genuine local maximum, positive excess, and both crossings. It is descriptive, is not deconvolved, and is not an interval of uncertainty or a damping-width measurement. The width flag compares it to the FWHM of the squared spectral window. A 95% stable detection requires a genuine peak above the full-search threshold for all four treatments and selected frequencies within two native bins (0.00926 mHz). The 99% flag uses 99% for all four. Stability does not depend on assuming that overlapping spatial samples or processing choices are independent.

## Global wavelet spectrum and fit checks

Use a positive-frequency Morlet wavelet with dimensionless angular frequency 6; Fourier-equivalent periods follow the Torrence–Compo scale relation. The time series is detrended and zero-padded; a second time taper is unnecessary because the cone of influence excludes edge samples. At each scale, average squared wavelet amplitude over times at least √2 scale lengths from either edge. The wavelet calculations span 36 scales (12 per octave, plus target periods and endpoints). Their fitted mean power includes the finite record, gap filling, detrending, wavelet response, and cone mask. The pointwise starting noise family is the corresponding Fourier fit. Compare the maximum normalized wavelet power across all 36 scales with its refitted simulated distribution. For the same trend the two Fourier windows give the same measured wavelet spectrum; their fitted backgrounds and bootstrap thresholds may differ. The coefficient normalization gives units of (DN/s)². This tests a broader feature than an individual Fourier bin, using the same measurements.

The broad fit diagnostic compares measured and refitted-simulation spectra by the maximum absolute log of the mean normalized power over ten pre-set frequency groups. Of 48 fits, three had unadjusted diagnostic p < 0.05, all for Hann-window 195 Å streamer spectra (1.10 solar radii with both trends; 1.20 with a linear trend). The largest group departure in each was a deficit at periods of 300–514 minutes, beyond the target search. Treat those background fits with additional caution. Neither window yields a significant target feature. We did not fit a Lorentzian to undetected peaks; a physical Q is unconstrained.

Run `python verify_exploratory.py` for the numerical checks. Here 3,000 independent draws from a known steep continuum yielded mean observed/expected spectra within 0.959–1.047 per Fourier bin and 0.996–1.007 per global wavelet scale. An injected sinusoid at 87.805 min gave a Fourier maximum at 87.805 min and a Morlet maximum at 88.0 min.

## Output files

- exploratory_peak_table.csv — 144 rows: 36 channel/path/height/target groups × four treatments. Contains periods, normalized peak powers, empirical local/target/global p-values, 95% and 99% limits, widths, nominal-target results, wavelet check, background goodness of fit, and stability flags. 'p_all_four' is the largest per-treatment Fourier global p. Missing widths have the meaning defined above.
- exploratory_peak_spectra.pdf — four pages: Fourier and wavelet spectra for each channel, showing the two paths at 1.15 and 1.20 solar radii. Hann plus a whole-record linear trend is the displayed reference.
- exploratory_fourier_curves.csv, exploratory_wavelet_curves.csv — numeric curves, including 1.10 solar radii and all four treatments.
- exploratory_fit_diagnostics.csv — continuum parameters, goodness of fit, 95% and 99% global thresholds in normalized units, and the continuous-optimizer check.

## Sources

STEREO/SECCHI instrument team and Paper II data authors. [Registered cubes and released path tables](https://github.com/epodlad/pds-source-gate-transfer/releases/tag/euvi-20080111-14-east-limb-v1) · [Archived outlines](https://github.com/epodlad/pds-source-gate-transfer/tree/757dfb662520468e8c7c07ba57289363b7eaa8fe/recovery/euvi_east_20080111_14) · [Mission archive DOI](https://doi.org/10.48322/260z-fs61).

F. Auchère, C. Froment, K. Bocchialini, E. Buchlin & J. Solomon (2016), *On the Fourier and Wavelet Analysis of Coronal Time Series*, ApJ 825, 110. [DOI](https://doi.org/10.3847/0004-637X/825/2/110) · [Revised author manuscript](https://arxiv.org/abs/1606.05251). The present parametric bootstrap, two tapers, candidate bands, and fit diagnostic are specific to this exploratory comparison.
