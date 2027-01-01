/* -*- c++ -*- */
/*
 * Copyright 2027 Klaus Schaefer.
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef INCLUDED_H1_SPECTROMETER_H
#define INCLUDED_H1_SPECTROMETER_H

#include <gnuradio/block.h>
#include <gnuradio/h1/api.h>
#include <vector>

namespace gr {
namespace h1 {

/*!
 * \brief Integrating spectrometer with robust spectral decimation.
 * \ingroup h1
 *
 * \details
 * Input: complex baseband stream. Output: float vectors of length
 * fft_size / bins_per_output, one every n_step FFT frames (sliding window).
 *
 * Processing chain:
 *  1. cut the stream into consecutive frames of fft_size samples,
 *     apply the window, FFT, optional fft-shift (DC in the middle)
 *  2. amplitude extraction: |X|^2 (power) or |X| (magnitude),
 *     normalized by sum(w^2) resp. sqrt(sum(w^2)), so white noise of
 *     variance s^2 gives s^2 (power) per bin independent of fft_size
 *  3. integration: sliding mean over the last n_integrate frames, updated
 *     every n_step frames. The window consists of whole steps:
 *     round(n_integrate / n_step) * n_step frames (see n_integrate()).
 *     After start / reset the window grows until it is full (the output is
 *     the mean of all frames so far). n_step <= 0 or >= n_integrate:
 *     non-overlapping blocks of n_integrate frames.
 *  4. downsampling + filtering along the frequency axis: every group of
 *     bins_per_output adjacent bins is reduced to one value: median and
 *     MAD of the group are computed, samples deviating more than
 *     outlier_threshold * 1.4826 * MAD from the median are discarded
 *     (narrow-band RFI), the rest is averaged.
 *     outlier_threshold <= 0 or bins_per_output < 3: plain average.
 *  5. optional smoothing: penalized cubic B-spline (P-spline) with knots
 *     every spline_knot_spacing / 8 Hz and a second-difference penalty,
 *     calibrated to the smoothness of a least-squares spline with knots
 *     every spline_knot_spacing Hz (no knot ringing), fitted to the output points within
 *     +-spline_range Hz around DC (keep it inside the filter passband, the
 *     spline cannot follow steep filter edges). Points outside are not
 *     changed. Needs samp_rate > 0 and shift; spacing <= 0: off.
 *     Bandpass correction (needs the taps of the preceding xlating low-pass
 *     filter and their sample rate), bandpass_mode:
 *       0 off:       spline within +-spline_range (<= 0: whole band)
 *       1 corrected: spline fitted to spectrum / |H(f)|^2 over the -3 dB
 *                    region (|H|^2 > 0.5) and multiplied by |H|^2 again:
 *                    no ringing at the steep filter edges
 *       2 flat:      spectrum / |H|^2 (smoothed if the spline is on) within
 *                    the -3 dB region, 0 outside: flat baseline
 *     In modes 1 and 2 spline_range is not used.
 *     Output 0 is smoothed, the optional output 1 carries the unsmoothed
 *     spectrum.
 *
 * Output bin j covers the input bins j*K ... j*K+K-1 (K = bins_per_output).
 * With shift enabled its center frequency is
 *   f_j = -fs/2 + fs/fft_size * (j*K + (K-1)/2).
 */
class H1_API spectrometer : virtual public gr::block
{
public:
    typedef std::shared_ptr<spectrometer> sptr;

    /*!
     * \param fft_size          FFT length, must be a multiple of bins_per_output
     * \param window            window taps (length fft_size), empty = rectangular
     * \param n_integrate       number of FFT frames averaged per output vector
     * \param n_step            FFT frames between two outputs (sliding window),
     *                          <= 0: n_integrate (no overlap)
     * \param bins_per_output   spectral samples merged into one output bin
     * \param outlier_threshold rejection limit in robust sigmas, <= 0: off
     * \param magnitude         false: power |X|^2, true: magnitude |X|
     * \param shift             true: DC in the middle of the output vector
     * \param samp_rate         input sample rate (Hz), needed for the spline
     * \param spline_knot_spacing knot distance (Hz), <= 0: no smoothing
     * \param spline_range      spline fit range +- Hz around DC, <= 0: no limit
     * \param bandpass_taps     taps of the preceding low-pass filter, empty: none
     * \param bandpass_rate     sample rate of these taps (Hz)
     * \param bandpass_mode     0 off, 1 corrected (filter shape kept), 2 flat
     */
    static sptr make(int fft_size = 32768,
                     const std::vector<float>& window = std::vector<float>(),
                     int n_integrate = 1000,
                     int n_step = 0,
                     int bins_per_output = 16,
                     float outlier_threshold = 3.0f,
                     bool magnitude = false,
                     bool shift = true,
                     double samp_rate = 0.0,
                     double spline_knot_spacing = 0.0,
                     double spline_range = 0.0,
                     const std::vector<float>& bandpass_taps = std::vector<float>(),
                     double bandpass_rate = 0.0,
                     int bandpass_mode = 1);

    //! length of the output vectors
    virtual int output_bins() const = 0;

    //! change the integration length (restarts the running integration)
    virtual void set_n_integrate(int n_integrate) = 0;
    //! effective window length in FFT frames (a multiple of n_step)
    virtual int n_integrate() const = 0;
    //! FFT frames between two output vectors
    virtual int n_step() const = 0;

    virtual void set_outlier_threshold(float threshold) = 0;
    virtual float outlier_threshold() const = 0;

    virtual void set_spline_knot_spacing(double hz) = 0;
    virtual double spline_knot_spacing() const = 0;
    virtual void set_spline_range(double hz) = 0;
    virtual double spline_range() const = 0;
    virtual void set_bandpass(const std::vector<float>& taps, double rate) = 0;
    virtual void set_bandpass_mode(int mode) = 0;
    virtual int bandpass_mode() const = 0;
    //! |H|^2 per output point (empty without bandpass taps)
    virtual std::vector<float> bandpass_response() = 0;
    //! number of knot intervals in use, 0 = smoothing inactive
    virtual int spline_intervals() = 0;

    //! discard the running integration
    virtual void reset() = 0;
};

} // namespace h1
} // namespace gr

#endif /* INCLUDED_H1_SPECTROMETER_H */
