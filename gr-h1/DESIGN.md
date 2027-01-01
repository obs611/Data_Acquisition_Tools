# gr-h1 – design notes and the way to the final solution

This document explains why the spectrometer works the way it does. It follows
the development steps, from the original GRC flowgraph to the final block, and
gives the measurements that led to each decision. All plots use the same
recording from the Starkenburg observatory (2024-06-26): a 13.5 s IQ file at
12 MS/s with the H1 line at 1 MHz IF, antenna pointed at the Milky Way. The
parameter reference is in [README.md](README.md).

## 1. Starting point

The original flowgraph used only stock GNU Radio blocks:

    IQ file 12 MS/s → freq_xlating FIR (IF 1 MHz, ÷4) → FFT 8192 → |X|²
        → integrate 10000 → rational resampler ÷4 → log display

This had three problems:

- **Narrow-band interference (RFI).** Carriers from local sources show up as
  spikes. Plain averaging (integration, resampling) spreads each spike over the
  neighbouring points instead of removing it.
- **Slow and jumpy display.** A block integration of 10000 frames gives one new
  spectrum every few seconds. The noise level depends on where the block
  boundary happens to be.
- **Log display.** The H1 line is a few percent above the noise floor. On a
  dB scale it's hard to see. On a linear scale with a zoomed y axis it's
  obvious.

## 2. Robust bin merging instead of plain averaging

The central idea: compute a **fine** spectrum and reduce it to the display
resolution with a **robust** estimator. For each group of `bins_per_output`
adjacent bins, the block computes the median and the MAD (median absolute
deviation). It drops every bin more than `outlier_threshold · 1.4826 · MAD`
away from the median and averages the rest. The H1 line is broad (tens to
hundreds of kHz), so inside a group of ~1 kHz it's flat, and only RFI
carriers are outliers.

### Outlier rejection needs the finest spectrum

The spikes are much narrower than an output point. Rejection works only if a
carrier occupies a **minority** of the bins in its group:

![FFT resolution vs. outlier rejection](docs/img/fft_resolution.png)

*Same output resolution (1465 Hz) in all three panels; blue plain mean, orange
with 3 σ outlier rejection.*

- **FFT 8192, 4 bins/output:** almost no effect. The Hann window spreads a
  carrier over 2–3 bins, so a group of 4 has no majority of clean bins.
- **FFT 32768, 16 bins/output:** nearly all spikes removed.
- **FFT 131072, 64 bins/output:** no further gain, but 4× the FFT cost.

For the same output resolution, the noise is unchanged (1.05 % with and
without rejection). The number of spike points above 4 σ drops from 24 to 0.
The rejection costs nothing in sensitivity.

## 3. Sliding-window integration

The integration is a **sliding mean** over the last `n_integrate` frames. A new
spectrum comes out every `n_step` frames, with `n_step` derived from the desired
`update_rate` (5 per second in the example).

- The block keeps a ring of *step sums*, each the sum of `n_step` frames. The
  window is a whole number of steps, so 310 requested frames become
  17 × 18 = 306.
- Each output needs one addition and one subtraction of a step sum. To avoid
  float drift, the running total is kept in double precision and recomputed
  from the ring once per wrap.
- After start or a change of `n_integrate`, the window grows until it's full,
  so the display shows something right away.
- `n_integrate` is exposed in the example as "Averaged spectra". A label shows
  the resulting averaging time.

## 4. Linear display with an absolute frequency axis

`h1.spectrum_display` is a linear vector plot whose x axis is
`(f + freq_offset) / unit`. With `freq_offset` = RF frequency of baseband DC,
the axis shows absolute frequencies (MHz). Y scaling can be switched between
Auto and Manual at runtime.

GNU Radio 3.10's `qtgui.vector_sink_f` has a bug: it always displays the
*second* unread vector (`input_items[n] + d_vlen`, fixed upstream as
`+ i * d_vlen`). With one spectrum every 200 ms it showed nothing or stale
data. The display block feeds each vector twice, which is correct with both
the buggy and the fixed sink.

## 5. Decimation 10 instead of 4

The IF filter passes ±450 kHz, so 3 MS/s after ÷4 was mostly empty band.
Decimating by 10 (1.2 MS/s) keeps the whole passband. With the same FFT
size, the bins are 2.5× narrower, and the flowgraph runs 3.1× faster than
real time instead of 1.5×.

![decimation 4 vs 10](docs/img/decimation.png)

The spectrum level drops from 0.0042 to 0.0017. This is expected: the output
is a power per FFT bin, and the bins are 2.5× narrower. The shape is the same.

The number of bins per output had to be re-chosen, because a carrier now
covers more fine bins:

| Decimation | bins/output | point width | noise | spikes > 4 σ (without → with rejection) |
|-----------:|------------:|------------:|------:|:----------------------------------------|
| ÷4  | 16 | 1465 Hz | 1.05 % | 24 → 0 |
| ÷10 | 16 |  586 Hz | 1.58 % | 33 → 5 |
| ÷10 | 32 | 1172 Hz | 1.15 % | 29 → 2 |
| ÷10 | 64 | 2344 Hz | 0.80 % | 14 → 0 |

The noise follows 1/√(point width). With 16 bins per output (586 Hz), groups
are too narrow for carriers a few hundred Hz wide. The example uses **FFT
32768 / 32 bins per output**: 1024 output points of 1172 Hz, about 720 of
them inside the passband.

## 6. Smoothing: spline instead of sliding mean or median

The H1 profile has no structure finer than a few kHz. What remains after
integration is noise. A sliding mean or median over the output points was
tried first:

![sliding mean and median](docs/img/sliding_mean_median.png)

Both leave a ragged curve: the median produces steps, and the mean still
follows every noise bump unless the window gets so wide that it flattens the
line. A **cubic smoothing spline** fits a smooth curve instead:

- With knots every 20–40 kHz, the residual (data − spline) is 1.03–1.07 %,
  the same as the raw noise of 1.05 % (÷4, 1465 Hz points, whole file). The spline takes out noise only and
  doesn't bend the line profile.
- The smoothing scale is a runtime slider ("Spline smoothing", kHz, 0 = off).
  40 kHz is the default.
- The normal equations are factorized once per parameter change. Per spectrum,
  the block computes only Aᵀy and two banded triangular solves.
- Output 1 (`raw`) carries the unsmoothed spectrum, e.g. for recording.

## 7. Band edges: dividing out the IF filter

A spline can't follow the steep edges of the IF filter. Fitting across them
gives strong overshoot (ringing) near the edges (top panel, blue: the first
version, with the spline limited to ±400 kHz and raw data outside).

![bandpass correction](docs/img/bandpass_correction.png)

Fix: the block takes the taps of the preceding xlating low-pass and computes
the filter's |H(f)|² for every output point. The spline is fitted to
`spectrum / |H|²`, which is flat up to the filter edges, over the −3 dB
region (±441 kHz for the 450 kHz / 50 kHz Hamming filter). The result is
multiplied by |H|² again (orange). The smoothed curve now runs into the
roll-off without overshoot (middle panel, upper edge).

The correction is switchable at runtime ("Band edges" in the example):

| Mode | Behaviour |
|------|-----------|
| 0 Off | Spline within ±`spline_range`, raw data outside |
| 1 Corrected (default) | Fit to spectrum / \|H\|², result × \|H\|², filter shape kept |
| 2 Flat | Fit to spectrum / \|H\|², flat baseline within −3 dB, 0 outside (bottom panel) |

## 8. Less ringing: P-spline

A least-squares spline with knots every 40 kHz still showed some wiggle
between the knots. The final smoother is a **P-spline** (Eilers & Marx):

- Knots are 8× denser (every scale/8).
- A penalty on the second differences of the spline coefficients keeps the
  curve smooth: λ · DᵀD, with D = [1, −2, 1].

The penalty weight has to be calibrated, or the smoothing scale changes
meaning. A first guess for λ was too weak: the curve got 3× *more* wiggly.
λ was then chosen so the P-spline has the same effective degrees of freedom
(trace of the hat matrix) as the least-squares spline with knots at the
scale:

    λ = (points per knot interval) · (scale / knot interval)⁴ / 90

This holds to within 15 % over the useful range and is checked by a QA test.
At equal smoothness, the P-spline is calmer:

![LSQ vs P-spline](docs/img/lsq_vs_pspline.png)

| Scale | Curvature wiggle (RMS 2nd difference), LSQ → P-spline | Residual |
|------:|:-------------------------------------------------------|:---------|
| 40 kHz | 32.2 → 17.5 ppm | 2.36 % → 2.36 % |
| 25 kHz | 93.8 → 51.5 ppm | 2.35 % → 2.33 % |

That's about 45 % less wiggle with an unchanged fit. The residual is larger
than in section 6 because this comparison uses a single display spectrum
(÷10, 1172 Hz points, a few seconds of integration, flat mode) rather than the
whole file integrated.

## 9. Final solution

    IQ file 12 MS/s → throttle → freq_xlating FIR (IF 1 MHz, ÷10, 450/50 kHz Hamming)
        → h1.spectrometer → h1.spectrum_display
                          └ raw output → file sink (optional)

`h1.spectrometer` in the example:

| Stage | Setting |
|-------|---------|
| FFT | 32768 points, Hann window, 36.6 Hz bins |
| Amplitude | power \|X\|², normalized by Σw² |
| Integration | sliding mean, 5 updates/s (`n_step` 7), default 119 frames = 3.25 s |
| Bin merge | 32 bins → 1 point (1172 Hz), median/MAD rejection at 3 σ |
| Smoothing | P-spline, scale 40 kHz |
| Band edges | corrected with the IF filter taps, −3 dB region |

![example GUI](docs/img/example_gui.png)

Everything except the FFT size and the bins per output can be changed while
the flowgraph runs: outlier threshold, number of averaged spectra, spline scale,
band-edge mode and y scaling.

## Verification

- `python/h1/qa_spectrometer.py` (9 tests) checks:
  - the white-noise level;
  - a NumPy reference implementation;
  - carrier removal;
  - the frequency axis;
  - the sliding window;
  - the spline against an independent P-spline reference, including the
    effective-degrees-of-freedom match;
  - the |H|² computation;
  - the three band-edge modes.
- The example was run against the recording above, in real time and
  offscreen with screenshots, including runtime switching of all controls.
