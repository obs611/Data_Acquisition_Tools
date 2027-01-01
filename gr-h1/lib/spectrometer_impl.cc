/* -*- c++ -*- */
/*
 * Copyright 2027 Klaus Schaefer.
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "spectrometer_impl.h"
#include <gnuradio/io_signature.h>
#include <volk/volk.h>
#include <algorithm>
#include <cmath>
#include <complex>
#include <numeric>
#include <stdexcept>

namespace gr {
namespace h1 {

spectrometer::sptr spectrometer::make(int fft_size,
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
                                      int bandpass_mode)
{
    return gnuradio::make_block_sptr<spectrometer_impl>(fft_size,
                                                        window,
                                                        n_integrate,
                                                        n_step,
                                                        bins_per_output,
                                                        outlier_threshold,
                                                        magnitude,
                                                        shift,
                                                        samp_rate,
                                                        spline_knot_spacing,
                                                        spline_range,
                                                        bandpass_taps,
                                                        bandpass_rate,
                                                        bandpass_mode);
}

static int check_bins_per_output(int fft_size, int bins_per_output)
{
    if (fft_size < 1)
        throw std::invalid_argument("h1::spectrometer: fft_size must be >= 1");
    if (bins_per_output < 1 || fft_size % bins_per_output != 0)
        throw std::invalid_argument(
            "h1::spectrometer: fft_size must be a multiple of bins_per_output");
    return bins_per_output;
}

spectrometer_impl::spectrometer_impl(int fft_size,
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
                                     int bandpass_mode)
    : gr::block("spectrometer",
                gr::io_signature::make(1, 1, sizeof(gr_complex)),
                gr::io_signature::make(
                    1,
                    2,
                    sizeof(float) *
                        (fft_size / check_bins_per_output(fft_size, bins_per_output)))),
      d_fft_size(fft_size),
      d_bins_per_output(bins_per_output),
      d_magnitude(magnitude),
      d_shift(shift),
      d_outlier_threshold(outlier_threshold),
      d_window(window),
      d_fft(fft_size),
      d_amplitude(fft_size),
      d_chunk(fft_size, 0.0),
      d_chunk_frames(0),
      d_ring_pos(0),
      d_ring_fill(0),
      d_total(fft_size, 0.0),
      d_spectrum(fft_size),
      d_group(bins_per_output),
      d_samp_rate(samp_rate),
      d_spline_spacing(spline_knot_spacing),
      d_spline_range(spline_range),
      d_spline_dirty(true),
      d_bp_taps(bandpass_taps),
      d_bp_rate(bandpass_rate),
      d_bp_mode(bandpass_mode),
      d_bp_a(0),
      d_bp_b(-1)
{
    if (!d_window.empty() && (int)d_window.size() != fft_size)
        throw std::invalid_argument(
            "h1::spectrometer: window length must be 0 or fft_size");

    double sum_w2 = fft_size; // rectangular
    if (!d_window.empty()) {
        sum_w2 = 0.0;
        for (float w : d_window)
            sum_w2 += (double)w * w;
        if (!(sum_w2 > 0.0))
            throw std::invalid_argument("h1::spectrometer: window is all zero");
    }
    d_norm = magnitude ? (float)(1.0 / std::sqrt(sum_w2)) : (float)(1.0 / sum_w2);

    configure_window(n_integrate, n_step);
}

spectrometer_impl::~spectrometer_impl() {}

// window = d_n_chunks steps of d_n_step frames, closest to n_integrate
void spectrometer_impl::configure_window(int n_integrate, int n_step)
{
    d_n_integrate_req = std::max(1, n_integrate);
    d_n_step_req = n_step;
    d_n_step = (n_step <= 0 || n_step >= d_n_integrate_req) ? d_n_integrate_req : n_step;
    d_n_chunks = std::max(
        1, (int)std::lround((double)d_n_integrate_req / (double)d_n_step));
    d_ring.assign((size_t)d_n_chunks * d_fft_size, 0.0f);
    clear_integration();
    set_relative_rate(1, (uint64_t)d_fft_size * (uint64_t)d_n_step);
}

void spectrometer_impl::clear_integration()
{
    std::fill(d_chunk.begin(), d_chunk.end(), 0.0);
    std::fill(d_total.begin(), d_total.end(), 0.0);
    d_chunk_frames = 0;
    d_ring_pos = 0;
    d_ring_fill = 0;
}

void spectrometer_impl::reset()
{
    std::lock_guard<std::mutex> lock(d_mutex);
    clear_integration();
}

void spectrometer_impl::set_n_integrate(int n_integrate)
{
    std::lock_guard<std::mutex> lock(d_mutex);
    configure_window(n_integrate, d_n_step_req);
}

void spectrometer_impl::set_spline_knot_spacing(double hz)
{
    std::lock_guard<std::mutex> lock(d_mutex);
    d_spline_spacing = hz;
    d_spline_dirty = true;
}

void spectrometer_impl::set_spline_range(double hz)
{
    std::lock_guard<std::mutex> lock(d_mutex);
    d_spline_range = hz;
    d_spline_dirty = true;
}

int spectrometer_impl::spline_intervals()
{
    std::lock_guard<std::mutex> lock(d_mutex);
    update_spline();
    return d_spline.active() ? d_spline.intervals() : 0;
}

void spectrometer_impl::set_bandpass(const std::vector<float>& taps, double rate)
{
    std::lock_guard<std::mutex> lock(d_mutex);
    d_bp_taps = taps;
    d_bp_rate = rate;
    d_spline_dirty = true;
}

void spectrometer_impl::set_bandpass_mode(int mode)
{
    std::lock_guard<std::mutex> lock(d_mutex);
    d_bp_mode = std::min(std::max(mode, 0), 2);
    d_spline_dirty = true;
}

std::vector<float> spectrometer_impl::bandpass_response()
{
    std::lock_guard<std::mutex> lock(d_mutex);
    update_spline();
    return d_bp_h2;
}

// |H(f)|^2 of the low-pass taps, averaged over the fft bins of each output point
void spectrometer_impl::compute_bandpass()
{
    d_bp_h2.clear();
    if (d_bp_taps.empty() || !(d_bp_rate > 0.0) || !(d_samp_rate > 0.0) || !d_shift)
        return;
    const int nout = output_bins();
    const int ntaps = (int)d_bp_taps.size();
    const double df = d_samp_rate / d_fft_size;
    d_bp_h2.assign(nout, 0.0f);
    for (int j = 0; j < nout; ++j) {
        double acc = 0.0;
        for (int b = 0; b < d_bins_per_output; ++b) {
            const double f = -0.5 * d_samp_rate + df * (j * d_bins_per_output + b);
            const double w = -2.0 * M_PI * f / d_bp_rate;
            const std::complex<double> step(std::cos(w), std::sin(w));
            std::complex<double> z(1.0, 0.0), h(0.0, 0.0);
            for (int n = 0; n < ntaps; ++n) {
                h += (double)d_bp_taps[n] * z;
                z *= step;
            }
            acc += std::norm(h);
        }
        d_bp_h2[j] = (float)(acc / d_bins_per_output);
    }
    // -3 dB region around DC (contiguous for a low-pass)
    const int c = nout / 2;
    d_bp_a = c;
    d_bp_b = c - 1;
    if (d_bp_h2[c] > 0.5f) {
        d_bp_b = c;
        while (d_bp_a > 0 && d_bp_h2[d_bp_a - 1] > 0.5f)
            --d_bp_a;
        while (d_bp_b < nout - 1 && d_bp_h2[d_bp_b + 1] > 0.5f)
            ++d_bp_b;
    }
}

// output bin centre frequencies (baseband Hz), then factorize the spline
void spectrometer_impl::update_spline()
{
    if (!d_spline_dirty)
        return;
    d_spline_dirty = false;
    d_bp_mode = std::min(std::max(d_bp_mode, 0), 2);
    compute_bandpass();
    if (!d_shift || !(d_samp_rate > 0.0) || !(d_spline_spacing > 0.0)) {
        d_spline.configure({}, 0.0, 0.0, 0.0); // inactive
        return;
    }
    const int nout = output_bins();
    const double df = d_samp_rate / d_fft_size;
    std::vector<double> f(nout);
    for (int j = 0; j < nout; ++j)
        f[j] = -0.5 * d_samp_rate +
               df * (j * d_bins_per_output + 0.5 * (d_bins_per_output - 1));
    double lo = -0.5 * d_samp_rate, hi = 0.5 * d_samp_rate;
    if (d_bp_mode > 0 && !d_bp_h2.empty()) { // fit the -3 dB region
        if (d_bp_a <= d_bp_b) {
            lo = f[d_bp_a];
            hi = f[d_bp_b];
        } else
            hi = lo - 1.0; // DC not in the passband: no fit
    } else if (d_spline_range > 0.0) {
        lo = -d_spline_range;
        hi = d_spline_range;
    }
    d_spline.configure(f, lo, hi, d_spline_spacing);
}

void spectrometer_impl::set_outlier_threshold(float threshold)
{
    std::lock_guard<std::mutex> lock(d_mutex);
    d_outlier_threshold = threshold;
}

void spectrometer_impl::forecast(int noutput_items, gr_vector_int& ninput_items_required)
{
    // one frame per call is enough; an output vector is produced only
    // every n_step frames, the integration state lives in the block
    ninput_items_required[0] = d_fft_size;
}

void spectrometer_impl::process_frame(const gr_complex* in)
{
    gr_complex* buf = d_fft.get_inbuf();
    if (d_window.empty())
        std::copy(in, in + d_fft_size, buf);
    else
        volk_32fc_32f_multiply_32fc(buf, in, d_window.data(), d_fft_size);

    d_fft.execute();

    if (d_magnitude)
        volk_32fc_magnitude_32f(d_amplitude.data(), d_fft.get_outbuf(), d_fft_size);
    else
        volk_32fc_magnitude_squared_32f(
            d_amplitude.data(), d_fft.get_outbuf(), d_fft_size);

    for (int k = 0; k < d_fft_size; ++k)
        d_chunk[k] += d_amplitude[k];
    ++d_chunk_frames;
}

// move the completed step into the ring; true if an output is due
bool spectrometer_impl::push_chunk()
{
    if (d_chunk_frames < d_n_step)
        return false;

    float* slot = &d_ring[(size_t)d_ring_pos * d_fft_size];
    const bool full = d_ring_fill == d_n_chunks;
    for (int k = 0; k < d_fft_size; ++k) {
        const float c = (float)d_chunk[k];
        d_total[k] += full ? (double)c - (double)slot[k] : (double)c;
        slot[k] = c;
    }
    if (!full)
        ++d_ring_fill;
    if (++d_ring_pos == d_n_chunks) {
        d_ring_pos = 0;
        // once per window: recompute the running sum from the ring,
        // so add/subtract rounding cannot accumulate
        std::fill(d_total.begin(), d_total.end(), 0.0);
        for (int c = 0; c < d_ring_fill; ++c) {
            const float* r = &d_ring[(size_t)c * d_fft_size];
            for (int k = 0; k < d_fft_size; ++k)
                d_total[k] += r[k];
        }
    }
    std::fill(d_chunk.begin(), d_chunk.end(), 0.0);
    d_chunk_frames = 0;
    return true;
}

// median / MAD outlier rejection, then mean of the remaining samples
float spectrometer_impl::robust_mean(const float* x)
{
    const int n = d_bins_per_output;
    if (n < 3 || !(d_outlier_threshold > 0.0f))
        return std::accumulate(x, x + n, 0.0f) / n;

    auto median = [](std::vector<float>& v) {
        const size_t n = v.size();
        const size_t h = n / 2;
        std::nth_element(v.begin(), v.begin() + h, v.end());
        float m = v[h];
        if (n % 2 == 0)
            m = 0.5f * (m + *std::max_element(v.begin(), v.begin() + h));
        return m;
    };

    std::copy(x, x + n, d_group.begin());
    const float med = median(d_group);
    for (int i = 0; i < n; ++i)
        d_group[i] = std::fabs(x[i] - med);
    const float mad = median(d_group);

    const float limit = d_outlier_threshold * 1.4826f * mad;
    double sum = 0.0;
    int used = 0;
    for (int i = 0; i < n; ++i)
        if (std::fabs(x[i] - med) <= limit) {
            sum += x[i];
            ++used;
        }
    // used == 0 only for very small thresholds (e.g. 0.1) on spread data
    return used ? (float)(sum / used) : med;
}

void spectrometer_impl::emit_spectrum(float* out, float* raw)
{
    const double scale = (double)d_norm / ((double)d_ring_fill * d_n_step);
    const int half = d_fft_size / 2;
    for (int k = 0; k < d_fft_size; ++k) {
        const int src = d_shift ? (k + half) % d_fft_size : k;
        d_spectrum[k] = (float)(d_total[src] * scale);
    }

    const int nout = output_bins();
    for (int j = 0; j < nout; ++j)
        out[j] = robust_mean(&d_spectrum[j * d_bins_per_output]);

    if (raw)
        std::copy(out, out + nout, raw);
    update_spline();
    const bool bp = d_bp_mode > 0 && !d_bp_h2.empty();
    if (bp && d_bp_mode == 2) { // flat: filter divided out, 0 outside -3 dB
        for (int j = 0; j < nout; ++j)
            out[j] = (j >= d_bp_a && j <= d_bp_b) ? out[j] / d_bp_h2[j] : 0.0f;
        d_spline.apply(out);
    } else if (d_spline.active()) {
        if (bp) // divide the filter response out: flat band for the spline
            for (int j = d_spline.first(); j <= d_spline.last(); ++j)
                out[j] /= d_bp_h2[j];
        d_spline.apply(out);
        if (bp)
            for (int j = d_spline.first(); j <= d_spline.last(); ++j)
                out[j] *= d_bp_h2[j];
    }
}

int spectrometer_impl::general_work(int noutput_items,
                                    gr_vector_int& ninput_items,
                                    gr_vector_const_void_star& input_items,
                                    gr_vector_void_star& output_items)
{
    std::lock_guard<std::mutex> lock(d_mutex);

    auto in = static_cast<const gr_complex*>(input_items[0]);
    auto out = static_cast<float*>(output_items[0]);
    auto raw = output_items.size() > 1 ? static_cast<float*>(output_items[1]) : nullptr;
    const int nout = output_bins();

    int consumed = 0;
    int produced = 0;
    while (consumed + d_fft_size <= ninput_items[0] && produced < noutput_items) {
        process_frame(in + consumed);
        consumed += d_fft_size;
        if (push_chunk()) {
            emit_spectrum(out + produced * nout, raw ? raw + produced * nout : nullptr);
            ++produced;
        }
    }

    consume_each(consumed);
    return produced;
}

} /* namespace h1 */
} /* namespace gr */
