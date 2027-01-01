#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
# Copyright 2027 Klaus Schaefer.
#
# SPDX-License-Identifier: GPL-3.0-or-later
#

import numpy as np
from gnuradio import gr, gr_unittest, blocks
from gnuradio.fft import window

try:
    from gnuradio.h1 import spectrometer
    from gnuradio.h1.spectrum_display import frequency_axis
except ImportError:
    import os
    import sys
    dirname, filename = os.path.split(os.path.abspath(__file__))
    sys.path.append(os.path.join(dirname, "bindings"))
    from gnuradio.h1 import spectrometer
    from gnuradio.h1.spectrum_display import frequency_axis


def reference(x, fft_size, win, n_integrate, k, thr, magnitude=False, shift=True):
    """numpy model of the block"""
    w = np.ones(fft_size) if len(win) == 0 else np.asarray(win)
    frames = len(x) // fft_size
    X = np.fft.fft(x[:frames * fft_size].reshape(frames, fft_size) * w, axis=1)
    a = np.abs(X) / np.sqrt(np.sum(w**2)) if magnitude else np.abs(X)**2 / np.sum(w**2)
    n_out = frames // n_integrate
    out = []
    for i in range(n_out):
        s = a[i * n_integrate:(i + 1) * n_integrate].mean(axis=0)
        if shift:
            s = np.fft.fftshift(s)
        groups = s.reshape(-1, k)
        row = []
        for g in groups:
            if k >= 3 and thr > 0:
                med = np.median(g)
                mad = np.median(np.abs(g - med))
                keep = np.abs(g - med) <= thr * 1.4826 * mad
                row.append(g[keep].mean() if keep.any() else med)
            else:
                row.append(g.mean())
        out.append(row)
    return np.array(out)


def _basis(x, a, b, nint):
    h = (b - a) / nint
    u = (x - a) / h
    i = np.clip(np.floor(u).astype(int), 0, nint - 1)
    v = u - i
    B = np.zeros((x.size, nint + 3))
    for r, w in enumerate([(1 - v)**3 / 6, (3 * v**3 - 6 * v**2 + 4) / 6,
                           (-3 * v**3 + 3 * v**2 + 3 * v + 1) / 6, v**3 / 6]):
        B[np.arange(x.size), i + r] = w
    return B


def pspline_ref(x, y, scale):
    """numpy model of bspline_smoother (P-spline), returns fit and eff. dof"""
    a, b, n = x[0], x[-1], x.size
    nint = min(max(1, int(np.floor((b - a) / (scale / 8) + 0.5))), n // 2)
    h = (b - a) / nint
    B = _basis(x, a, b, nint)
    D = np.diff(np.eye(nint + 3), 2, axis=0)
    M = B.T @ B + (n / nint) * (scale / h)**4 / 90 * D.T @ D
    M += 1e-9 * M.diagonal().max() * np.eye(nint + 3)
    edf = np.trace(np.linalg.solve(M, B.T @ B))
    return B @ np.linalg.solve(M, B.T @ y), edf


class qa_spectrometer(gr_unittest.TestCase):

    def setUp(self):
        self.tb = gr.top_block()

    def tearDown(self):
        self.tb = None

    def run_block(self, x, *args):
        src = blocks.vector_source_c(x.astype(np.complex64).tolist(), False)
        blk = spectrometer(*args)
        snk = blocks.vector_sink_f(blk.output_bins())
        self.tb.connect(src, blk, snk)
        self.tb.run()
        return np.array(snk.data()).reshape(-1, blk.output_bins()), blk

    def test_001_instance(self):
        blk = spectrometer(1024, [], 10, 0, 4, 3.0, False, True)
        self.assertEqual(blk.output_bins(), 256)
        self.assertEqual(blk.n_integrate(), 10)
        self.assertEqual(blk.n_step(), 10)
        blk = spectrometer(1024, [], 310, 18, 4, 3.0, False, True)
        self.assertEqual(blk.n_step(), 18)
        self.assertEqual(blk.n_integrate(), 306)  # round(310/18) = 17 steps
        with self.assertRaises(Exception):
            spectrometer(1000, [], 10, 0, 3, 3.0, False, True)
        with self.assertRaises(Exception):
            spectrometer(1024, [1.0] * 10, 10, 0, 4, 3.0, False, True)

    def test_002_white_noise_level(self):
        # white noise of variance 2 -> every bin ~ 2, independent of window
        rng = np.random.default_rng(1)
        n, m = 256, 400
        x = rng.normal(size=n * m) + 1j * rng.normal(size=n * m)
        for win in ([], window.hann(n), window.blackman_harris(n)):
            out, _ = self.run_block(x, n, win, m, 0, 8, 3.0, False, True)
            self.assertEqual(out.shape, (1, 32))
            self.assertAlmostEqual(out.mean(), 2.0, delta=0.05)

    def test_003_matches_reference(self):
        rng = np.random.default_rng(2)
        n, m, k = 512, 20, 8
        t = np.arange(n * m * 3 + 100)  # 3 outputs + incomplete rest
        x = (rng.normal(size=t.size) + 1j * rng.normal(size=t.size)
             + 20 * np.exp(2j * np.pi * 0.1234 * t))  # narrow-band "RFI"
        win = window.hann(n)
        for thr in (3.0, 0.0):
            for mag in (False, True):
                for shift in (True, False):
                    self.tb = gr.top_block()
                    out, _ = self.run_block(x, n, win, m, 0, k, thr, mag, shift)
                    ref = reference(x, n, win, m, k, thr, mag, shift)
                    self.assertEqual(out.shape, ref.shape)
                    np.testing.assert_allclose(out, ref, rtol=2e-4, atol=1e-6)

    def test_004_outlier_rejection(self):
        # a strong carrier in one bin must not leak into the output group
        n, m, k = 256, 50, 16
        rng = np.random.default_rng(3)
        t = np.arange(n * m)
        noise = rng.normal(size=t.size) + 1j * rng.normal(size=t.size)
        carrier = 100 * np.exp(2j * np.pi * (10.0 / n) * t)  # exactly bin 10
        clean, _ = self.run_block(noise, n, [], m, 0, k, 3.0, False, False)
        self.tb = gr.top_block()
        robust, _ = self.run_block(noise + carrier, n, [], m, 0, k, 3.0, False, False)
        self.tb = gr.top_block()
        plain, _ = self.run_block(noise + carrier, n, [], m, 0, k, 0.0, False, False)
        # bin 10 lies in output group 0
        self.assertAlmostEqual(robust[0, 0], clean[0, 0], delta=0.1 * clean[0, 0])
        self.assertGreater(plain[0, 0], 50 * clean[0, 0])
        np.testing.assert_allclose(robust[0, 1:], clean[0, 1:], rtol=1e-5)

    def test_006_sliding_window(self):
        # window 4 steps of 5 frames, one output every 5 frames;
        # warm-up outputs average all frames so far
        rng = np.random.default_rng(4)
        n, step, steps, k = 128, 5, 4, 4
        frames = 43  # 8 complete steps + 3 frames
        x = (rng.normal(size=n * frames) + 1j * rng.normal(size=n * frames)) \
            * (1 + np.repeat(np.arange(frames), n) / 10)  # level changes per frame
        out, blk = self.run_block(x, n, [], step * steps, step, k, 0.0, False, True)
        self.assertEqual(blk.n_integrate(), 20)
        self.assertEqual(out.shape, (8, n // k))
        X = np.fft.fft(x[:frames * n].reshape(frames, n), axis=1)
        p = np.abs(X)**2 / n
        for i in range(8):
            end = (i + 1) * step
            start = max(0, end - step * steps)
            s = np.fft.fftshift(p[start:end].mean(axis=0)).reshape(-1, k).mean(axis=1)
            np.testing.assert_allclose(out[i], s, rtol=2e-4)
        # runtime change restarts the window
        blk.set_n_integrate(10)
        self.assertEqual(blk.n_integrate(), 10)

    def test_007_spline(self):
        # smoothed output 0 == P-spline model inside +-range, untouched
        # outside; output 1 == unsmoothed; same eff. dof as LSQ knots 50 kHz
        rng = np.random.default_rng(5)
        n, m, k, fs = 1024, 20, 4, 1e6
        x = rng.normal(size=n * m) + 1j * rng.normal(size=n * m)
        src = blocks.vector_source_c(x.astype(np.complex64).tolist(), False)
        blk = spectrometer(n, window.hann(n), m, 0, k, 3.0, False, True, fs, 50e3, 300e3)
        smooth = blocks.vector_sink_f(blk.output_bins())
        raw = blocks.vector_sink_f(blk.output_bins())
        self.tb.connect(src, blk, smooth)
        self.tb.connect((blk, 1), raw)
        self.tb.run()
        y = np.array(smooth.data()); r = np.array(raw.data())
        x0, dx = frequency_axis(n, k, fs, 0.0, 1.0, True)
        f = x0 + dx * np.arange(y.size)
        sel = np.abs(f) <= 300e3
        a, b = f[sel][0], f[sel][-1]
        ref, edf = pspline_ref(f[sel], r[sel], 50e3)
        self.assertEqual(blk.spline_intervals(), min(int(np.floor((b - a) / 6250 + 0.5)), sel.sum() // 2))
        self.assertAlmostEqual(edf, round((b - a) / 50e3) + 3, delta=0.15 * (round((b - a) / 50e3) + 3))
        np.testing.assert_allclose(y[sel], ref, rtol=1e-4)
        np.testing.assert_array_equal(y[~sel], r[~sel])
        self.assertGreater(np.std(r[sel] - y[sel]), 0)
        # switched off at runtime
        blk.set_spline_knot_spacing(0)
        self.assertEqual(blk.spline_intervals(), 0)

    def test_008_bandpass_spline(self):
        # spline fitted to raw/|H|^2 over the -3 dB region, times |H|^2
        from gnuradio import filter as grfilter
        from gnuradio.filter import firdes
        rng = np.random.default_rng(6)
        fs_in, dec, n, m, k = 12e6, 10, 2048, 30, 8
        fs = fs_in / dec
        taps = firdes.low_pass(1.0, fs_in, 450000, 50000, window.WIN_HAMMING, 6.76)
        x = rng.normal(size=n * m * dec) + 1j * rng.normal(size=n * m * dec)
        src = blocks.vector_source_c(x.astype(np.complex64).tolist(), False)
        xl = grfilter.freq_xlating_fir_filter_ccc(dec, taps, 0.0, fs_in)
        blk = spectrometer(n, window.hann(n), m, 0, k, 3.0, False, True, fs, 40e3, 0.0,
                           taps, fs_in)
        smooth = blocks.vector_sink_f(blk.output_bins())
        raw = blocks.vector_sink_f(blk.output_bins())
        self.tb.connect(src, xl, blk, smooth)
        self.tb.connect((blk, 1), raw)
        self.tb.run()
        y = np.array(smooth.data())[-blk.output_bins():]
        r = np.array(raw.data())[-blk.output_bins():]
        x0, dx = frequency_axis(n, k, fs, 0.0, 1.0, True)
        f = x0 + dx * np.arange(y.size)
        ff = f[:, None] + (np.arange(k) - (k - 1) / 2) * fs / n
        h2 = (np.abs(np.exp(-2j * np.pi * ff[..., None] / fs_in * np.arange(len(taps))) @ np.array(taps)) ** 2).mean(axis=1)
        np.testing.assert_allclose(blk.bandpass_response(), h2, rtol=1e-4, atol=1e-7)
        sel = h2 > 0.5
        a, b = f[sel][0], f[sel][-1]
        self.assertLess(a, -430e3); self.assertGreater(b, 430e3)
        ref = pspline_ref(f[sel], r[sel] / h2[sel], 40e3)[0] * h2[sel]
        np.testing.assert_allclose(y[sel], ref, rtol=1e-4)
        np.testing.assert_array_equal(y[~sel], r[~sel])

    def test_009_bandpass_modes(self):
        # mode 0: spline within +-spline_range, mode 2: flat (raw/|H|^2 smoothed,
        # 0 outside -3 dB); mode switched by the setter
        from gnuradio import filter as grfilter
        from gnuradio.filter import firdes
        rng = np.random.default_rng(7)
        fs_in, dec, n, m, k = 12e6, 10, 2048, 30, 8
        fs = fs_in / dec
        taps = firdes.low_pass(1.0, fs_in, 450000, 50000, window.WIN_HAMMING, 6.76)
        x = rng.normal(size=n * m * dec) + 1j * rng.normal(size=n * m * dec)
        src = blocks.vector_source_c(x.astype(np.complex64).tolist(), False)
        xl = grfilter.freq_xlating_fir_filter_ccc(dec, taps, 0.0, fs_in)
        b0 = spectrometer(n, window.hann(n), m, 0, k, 3.0, False, True, fs, 40e3, 400e3, taps, fs_in, 0)
        b2 = spectrometer(n, window.hann(n), m, 0, k, 3.0, False, True, fs, 40e3, 400e3, taps, fs_in, 1)
        b2.set_bandpass_mode(2)
        self.assertEqual(b2.bandpass_mode(), 2)
        sinks = [blocks.vector_sink_f(b0.output_bins()) for _ in range(3)]
        self.tb.connect(src, xl)
        self.tb.connect(xl, b0, sinks[0]); self.tb.connect((b0, 1), sinks[1])
        self.tb.connect(xl, b2, sinks[2])
        self.tb.run()
        nb = b0.output_bins()
        y0, r, y2 = (np.array(sk.data())[-nb:] for sk in sinks)
        x0, dx = frequency_axis(n, k, fs, 0.0, 1.0, True)
        f = x0 + dx * np.arange(nb)
        sel0 = np.abs(f) <= 400e3
        np.testing.assert_allclose(y0[sel0], pspline_ref(f[sel0], r[sel0], 40e3)[0], rtol=1e-4)
        h2 = np.array(b2.bandpass_response()); sel2 = h2 > 0.5
        np.testing.assert_allclose(y2[sel2], pspline_ref(f[sel2], r[sel2] / h2[sel2], 40e3)[0], rtol=1e-4)
        self.assertTrue(np.all(y2[~sel2] == 0))

    def test_005_frequency_axis(self):
        # fs = 8, N = 8, K = 2: fft bins -4..3, output centers -3.5, -1.5, 0.5, 2.5
        x0, dx = frequency_axis(8, 2, 8.0, 0.0, 1.0, True)
        self.assertAlmostEqual(x0, -3.5)
        self.assertAlmostEqual(dx, 2.0)
        x0, dx = frequency_axis(8192, 4, 3e6, 1420405751.0, 1e6, True)
        self.assertAlmostEqual(x0, (1420405751.0 - 1.5e6 + 1.5 * 3e6 / 8192) / 1e6)
        self.assertAlmostEqual(dx, 4 * 3e6 / 8192 / 1e6)


if __name__ == '__main__':
    gr_unittest.run(qa_spectrometer)
