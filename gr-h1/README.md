# gr-h1 – integrating spectrometer for the 21 cm hydrogen line

GNU Radio 3.10 OOT module with two blocks (GRC category **[H1]**).
Why it works this way, with the measurements behind each step:
[DESIGN.md](DESIGN.md).

## H1 Spectrometer (`h1.spectrometer`, C++)

complex stream in → float vector out (length `fft_size / bins_per_output`),
`update_rate` vectors per second (GRC; C++/Python: one every `n_step` FFT frames).

1. **FFT** of consecutive frames (window selectable, default Hann; empty = rectangular),
   FFT shift (DC in the middle).
2. **Amplitude extraction**: power |X|² (default) or magnitude |X|, normalized by
   Σw² resp. √Σw² (white noise of variance σ² gives σ² per bin, independent of
   FFT size and window).
3. **Integration**: sliding mean over the last `n_integrate` frames, a new spectrum
   every `n_step = round(samp_rate / fft_size / update_rate)` frames (ring of
   step sums, running total recomputed once per window). The window is a whole number of
   steps (e.g. 310 requested → 17 × 18 = 306 frames). After start or a change of
   `n_integrate` the window grows until full. `update_rate <= 0` (`n_step <= 0`):
   non-overlapping blocks as before.
4. **Downsampling + filtering** on the full-resolution integrated spectrum: each group of
   `bins_per_output` adjacent bins becomes one output value. Median and MAD of the
   group are computed, samples more than `outlier_threshold · 1.4826 · MAD`
   away from the median are discarded (narrow-band RFI), the rest is averaged.
   `outlier_threshold <= 0` or fewer than 3 bins per output: plain mean.

5. **Smoothing** (optional): penalized cubic B-spline (P-spline, Eilers & Marx): knots
   every `spline_knot_spacing`/8 plus a second-difference penalty
   λ = (points per interval)·(scale/interval)⁴/90, which has the same effective degrees
   of freedom as a least-squares spline with knots every `spline_knot_spacing`, but
   ~45 % less curvature wiggle and no overshoot at the fit ends. Fitted to the output points within ±`spline_range` Hz
   around DC; points outside stay unsmoothed. Keep the range inside the IF filter
   passband (the spline cannot follow the steep filter edges and rings), e.g. ±400 kHz
   for the ±450 kHz filter. The normal equations are factorized once per parameter
   change; per spectrum only A^T y and two banded triangular solves. Output 0 is
   smoothed, the optional output 1 (`raw`) carries the unsmoothed spectrum.
   Scale 40 kHz on the Starkenburg data: residual equals the noise (unbiased).
   **Bandpass correction**: with `bandpass_taps` (the taps of the preceding xlating
   low-pass) and `bandpass_rate` (their sample rate) the block computes |H(f)|² per
   output point, fits the spline to spectrum / |H|² over the −3 dB region (limited by
   `spline_range` if > 0) and multiplies by |H|² again. The steep filter edges are
   divided out, so the smooth curve runs into the roll-off without overshoot
   (±441 kHz for the 450 kHz / 50 kHz Hamming filter of the example).
   `bandpass_mode` (runtime: `set_bandpass_mode`): 0 off (spline within ±`spline_range`),
   1 corrected (default, filter shape kept), 2 flat (filter divided out: flat baseline
   within −3 dB, 0 outside). `spline_range` is only used in mode 0.

`n_integrate` (restarts the window), `outlier_threshold`, `spline_knot_spacing` and
`spline_range` can be changed at runtime.

Narrow-band RFI is removed best with a fine FFT and large groups: on the
Starkenburg recording, FFT 32768 / 16 bins per output (92 Hz → 1465 Hz) removes
nearly all spikes, FFT 8192 / 4 bins only a few (Hann spreads a carrier over
2–3 bins, so a group of 4 has no majority). Defaults: 32768 / 16.

## H1 Spectrum Display (`h1.spectrum_display`, Python/Qt)

Linear display of the spectrometer output with a frequency axis:

    x_j = (f_j + freq_offset) / unit
    f_j = -fs/2 + fs/fft_size · (j · K + (K − 1)/2)      K = bins_per_output

`freq_offset` = RF frequency of baseband DC gives an absolute axis (e.g. 1420405751),
0 a relative one. Unit Hz / kHz / MHz / GHz.

Y scaling Auto / Manual can be switched at runtime (`set_autoscale`, `set_y_axis`);
the example uses a QT GUI Chooser (radio buttons) and two QT GUI Entry fields.

Note: `qtgui.vector_sink_f` in GNU Radio 3.10 always displays the *second* unread
input vector (`input_items[n] + d_vlen`, fixed on upstream main as `+ i * d_vlen`).
With spectra arriving one at a time it shows nothing or stale data. The display
block feeds every vector twice, which is correct with both the buggy and the fixed sink.

## Build / install

    mkdir build && cd build
    cmake .. && make -j8 && ctest
    sudo make install && sudo ldconfig

Example: `examples/h1_spectrometer.grc` (IQ recording 12 MS/s, IF 1 MHz →
freq_xlating ÷10 → spectrometer → display + file sink).

The IQ file (raw complex float32, 12 MS/s, H1 line at 1 MHz IF) is a
parameter; its default `recording_12M.iq` is a placeholder. Set it in GRC
or on the command line of the generated script:

    python3 h1_spectrometer_example.py --iq-file /path/to/recording.iq
