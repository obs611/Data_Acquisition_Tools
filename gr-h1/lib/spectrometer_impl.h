/* -*- c++ -*- */
/*
 * Copyright 2027 Klaus Schaefer.
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef INCLUDED_H1_SPECTROMETER_IMPL_H
#define INCLUDED_H1_SPECTROMETER_IMPL_H

#include "bspline_smoother.h"
#include <gnuradio/fft/fft.h>
#include <gnuradio/h1/spectrometer.h>
#include <volk/volk_alloc.hh>
#include <mutex>

namespace gr {
namespace h1 {

class spectrometer_impl : public spectrometer
{
private:
    const int d_fft_size;
    const int d_bins_per_output;
    const bool d_magnitude;
    const bool d_shift;
    int d_n_integrate_req; // requested window length in frames
    int d_n_step_req;      // requested step, <= 0: no overlap
    int d_n_step;          // frames per output
    int d_n_chunks;        // window = d_n_chunks * d_n_step frames
    float d_outlier_threshold;

    std::vector<float> d_window; // empty = rectangular
    float d_norm;                // 1/sum(w^2) resp. 1/sqrt(sum(w^2))
    gr::fft::fft_complex_fwd d_fft;
    volk::vector<float> d_amplitude; // |X| or |X|^2 of one frame
    // sliding window, all in fft order (unshifted)
    std::vector<double> d_chunk;  // sum of the frames of the current step
    int d_chunk_frames;           // frames in d_chunk
    std::vector<float> d_ring;    // d_n_chunks step sums, flat
    int d_ring_pos;               // next slot to overwrite
    int d_ring_fill;              // valid slots
    std::vector<double> d_total;  // sum over the valid ring slots
    std::vector<float> d_spectrum;   // integrated, shifted, full resolution
    std::vector<float> d_group;      // work buffer for the robust mean
    std::mutex d_mutex;

    double d_samp_rate;
    double d_spline_spacing;
    double d_spline_range;
    bool d_spline_dirty;
    bspline_smoother d_spline;
    std::vector<float> d_bp_taps;
    double d_bp_rate;
    std::vector<float> d_bp_h2; // |H|^2 per output point, empty: none
    int d_bp_mode;
    int d_bp_a, d_bp_b;         // -3 dB region (output points), a > b: none
    void compute_bandpass();
    void update_spline();

    void configure_window(int n_integrate, int n_step);
    void clear_integration();
    void process_frame(const gr_complex* in);
    bool push_chunk();
    void emit_spectrum(float* out, float* raw);
    float robust_mean(const float* x);

public:
    spectrometer_impl(int fft_size,
                      const std::vector<float>& window,
                      int n_integrate,
                      int n_step,
                      int bins_per_output,
                      float outlier_threshold,
                      bool magnitude,
                      bool shift,
                      double samp_rate,
                      double spline_knot_spacing,
                      double spline_range,
                      const std::vector<float>& bandpass_taps,
                      double bandpass_rate,
                      int bandpass_mode);
    ~spectrometer_impl() override;

    int output_bins() const override { return d_fft_size / d_bins_per_output; }
    void set_n_integrate(int n_integrate) override;
    int n_integrate() const override { return d_n_chunks * d_n_step; }
    int n_step() const override { return d_n_step; }
    void set_outlier_threshold(float threshold) override;
    float outlier_threshold() const override { return d_outlier_threshold; }
    void reset() override;

    void set_spline_knot_spacing(double hz) override;
    double spline_knot_spacing() const override { return d_spline_spacing; }
    void set_spline_range(double hz) override;
    double spline_range() const override { return d_spline_range; }
    int spline_intervals() override;
    void set_bandpass(const std::vector<float>& taps, double rate) override;
    std::vector<float> bandpass_response() override;
    void set_bandpass_mode(int mode) override;
    int bandpass_mode() const override { return d_bp_mode; }

    void forecast(int noutput_items, gr_vector_int& ninput_items_required) override;
    int general_work(int noutput_items,
                     gr_vector_int& ninput_items,
                     gr_vector_const_void_star& input_items,
                     gr_vector_void_star& output_items) override;
};

} // namespace h1
} // namespace gr

#endif /* INCLUDED_H1_SPECTROMETER_IMPL_H */
