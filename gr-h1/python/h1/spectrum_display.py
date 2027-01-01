#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
# Copyright 2027 Klaus Schaefer.
#
# SPDX-License-Identifier: GPL-3.0-or-later
#

from gnuradio import blocks, gr, qtgui


def frequency_axis(fft_size, bins_per_output, samp_rate, freq_offset=0.0,
                   unit=1e6, shift=True):
    """x_start, x_step of the spectrometer output vector.

    Output bin j is the robust mean of the FFT bins j*K ... j*K+K-1, its
    center frequency is  -fs/2 + fs/N * (j*K + (K-1)/2)  (shift=True),
    resp.  fs/N * (j*K + (K-1)/2)  (shift=False).  The axis shows
    (f + freq_offset) / unit.
    """
    bin_width = samp_rate / fft_size
    first = bin_width * (bins_per_output - 1) / 2.0
    if shift:
        first -= samp_rate / 2.0
    return ((first + freq_offset) / unit,
            bin_width * bins_per_output / unit)


class spectrum_display(gr.hier_block2):
    """
    Linear display of the h1.spectrometer output.

    The frequency axis is computed from fft_size, bins_per_output and
    samp_rate; freq_offset is added (e.g. the RF frequency of baseband DC,
    or 0 for a relative axis) and the result is divided by unit
    (1 = Hz, 1e3 = kHz, 1e6 = MHz).
    """

    def __init__(self, fft_size=32768, bins_per_output=16, samp_rate=3e6,
                 freq_offset=0.0, unit=1e6, shift=True,
                 name="", x_label="Frequency", y_label="Power",
                 autoscale=True, ymin=0.0, ymax=1.0, average=1.0,
                 update_time=0.1, grid=True, parent=None):
        gr.hier_block2.__init__(
            self, "spectrum_display",
            gr.io_signature(1, 1, gr.sizeof_float * (fft_size // bins_per_output)),
            gr.io_signature(0, 0, 0))

        self._fft_size = fft_size
        self._bins_per_output = bins_per_output
        self._samp_rate = samp_rate
        self._freq_offset = freq_offset
        self._unit = unit
        self._shift = shift
        self._x_label = x_label
        vlen = fft_size // bins_per_output

        x_start, x_step = frequency_axis(fft_size, bins_per_output, samp_rate,
                                         freq_offset, unit, shift)
        self.sink = qtgui.vector_sink_f(vlen, x_start, x_step,
                                        self._axis_label(), y_label, name, 1, parent)
        self.set_update_time(update_time)
        self._ymin, self._ymax = ymin, ymax
        self.enable_autoscale(autoscale)
        self.sink.enable_grid(grid)
        self.sink.set_line_label(0, name if name else "Spectrum")
        self.sink.disable_legend()
        self.sink.set_vec_average(average)

        # qtgui.vector_sink_f in GNU Radio 3.10 always displays the *second*
        # unread input vector (input_items[n] + d_vlen, fixed on main as
        # + i * d_vlen). Spectra arrive one by one, so it would show a stale
        # buffer slot. Sending every vector twice makes the displayed slot
        # the current spectrum with both the buggy and the fixed sink; the
        # second copy is skipped by the update_time check (update_time > 0).
        self.twice = blocks.repeat(gr.sizeof_float * vlen, 2)
        self.connect(self, self.twice, self.sink)

    @staticmethod
    def unit_name(unit):
        return {1.0: "Hz", 1e3: "kHz", 1e6: "MHz", 1e9: "GHz"}.get(float(unit), "")

    def _axis_label(self):
        unit = self.unit_name(self._unit)
        return f"{self._x_label} [{unit}]" if unit else self._x_label

    def qwidget(self):
        return self.sink.qwidget()

    def _update_axis(self):
        self.sink.set_x_axis(*frequency_axis(
            self._fft_size, self._bins_per_output, self._samp_rate,
            self._freq_offset, self._unit, self._shift))
        self.sink.set_x_axis_label(self._axis_label())

    def set_freq_offset(self, freq_offset):
        self._freq_offset = freq_offset
        self._update_axis()

    def set_samp_rate(self, samp_rate):
        self._samp_rate = samp_rate
        self._update_axis()

    def set_unit(self, unit):
        self._unit = unit
        self._update_axis()

    def set_y_axis(self, ymin, ymax):
        """manual y range; takes effect immediately unless autoscale is on"""
        self._ymin, self._ymax = float(ymin), float(ymax)
        if not self._autoscale:
            self.sink.set_y_axis(self._ymin, self._ymax)

    def set_ymin(self, ymin):
        self.set_y_axis(ymin, self._ymax)

    def set_ymax(self, ymax):
        self.set_y_axis(self._ymin, ymax)

    def enable_autoscale(self, enable=True):
        """True: y axis follows every spectrum, False: manual range ymin..ymax"""
        self._autoscale = bool(enable)
        self.sink.enable_autoscale(self._autoscale)
        if not self._autoscale:
            self.sink.set_y_axis(self._ymin, self._ymax)

    def set_autoscale(self, enable=True):
        self.enable_autoscale(enable)

    def set_update_time(self, t):
        # must stay > 0, see the repeat workaround in __init__
        self.sink.set_update_time(max(float(t), 0.01))

    def set_average(self, average):
        self.sink.set_vec_average(average)
