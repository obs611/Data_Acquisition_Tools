/* -*- c++ -*- */
/*
 * Copyright 2027 Klaus Schaefer.
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "bspline_smoother.h"
#include <algorithm>
#include <cmath>

namespace gr {
namespace h1 {

bool bspline_smoother::configure(const std::vector<double>& x,
                                 double lo,
                                 double hi,
                                 double scale,
                                 bool pspline)
{
    d_active = false;
    if (!(scale > 0.0) || !(hi > lo))
        return false;

    const int n = (int)x.size();
    d_i0 = 0;
    while (d_i0 < n && x[d_i0] < lo)
        ++d_i0;
    d_i1 = n - 1;
    while (d_i1 >= 0 && x[d_i1] > hi)
        --d_i1;
    const int np = d_i1 - d_i0 + 1;
    if (np < 8)
        return false;

    const double a = x[d_i0];
    const double b = x[d_i1];
    const double spacing = pspline ? scale / 8.0 : scale;
    d_nint = std::max(1, (int)std::lround((b - a) / spacing));
    d_nint = std::min(d_nint, np / 2); // at least ~2 points per interval
    d_nb = d_nint + 3;
    const double h = (b - a) / d_nint;

    // uniform cubic B-spline: on interval i with local v in [0,1) the
    // basis functions i .. i+3 are nonzero
    d_seg.resize(np);
    d_basis.resize(np);
    for (int p = 0; p < np; ++p) {
        const double u = (x[d_i0 + p] - a) / h;
        const int i = std::min(std::max((int)std::floor(u), 0), d_nint - 1);
        const double v = u - i;
        const double v2 = v * v, v3 = v2 * v;
        d_seg[p] = i;
        d_basis[p] = { (1.0 - v) * (1.0 - v) * (1.0 - v) / 6.0,
                       (3.0 * v3 - 6.0 * v2 + 4.0) / 6.0,
                       (-3.0 * v3 + 3.0 * v2 + 3.0 * v + 1.0) / 6.0,
                       v3 / 6.0 };
    }

    // normal matrix A^T A (banded, stored dense; d_nb is small)
    std::vector<double> m((size_t)d_nb * d_nb, 0.0);
    for (int p = 0; p < np; ++p)
        for (int r = 0; r < 4; ++r)
            for (int c = 0; c < 4; ++c)
                m[(size_t)(d_seg[p] + r) * d_nb + d_seg[p] + c] +=
                    d_basis[p][r] * d_basis[p][c];

    if (pspline) { // lambda * D^T D, D = second differences of the coefficients
        const double ppi = (double)np / d_nint;
        const double r = scale / h;
        const double lambda = ppi * r * r * r * r / 90.0;
        static const double d[3] = { 1.0, -2.0, 1.0 };
        for (int row = 0; row + 2 < d_nb; ++row)
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j)
                    m[(size_t)(row + i) * d_nb + row + j] += lambda * d[i] * d[j];
    }

    double dmax = 0.0;
    for (int i = 0; i < d_nb; ++i)
        dmax = std::max(dmax, m[(size_t)i * d_nb + i]);
    for (int i = 0; i < d_nb; ++i) // tiny ridge: robust against empty intervals
        m[(size_t)i * d_nb + i] += 1e-9 * dmax;

    // Cholesky m = L L^T
    d_chol.assign((size_t)d_nb * d_nb, 0.0);
    for (int i = 0; i < d_nb; ++i)
        for (int j = std::max(0, i - 3); j <= i; ++j) {
            double s = m[(size_t)i * d_nb + j];
            for (int k = std::max(0, i - 3); k < j; ++k)
                s -= d_chol[(size_t)i * d_nb + k] * d_chol[(size_t)j * d_nb + k];
            if (i == j) {
                if (!(s > 0.0))
                    return false;
                d_chol[(size_t)i * d_nb + i] = std::sqrt(s);
            } else
                d_chol[(size_t)i * d_nb + j] = s / d_chol[(size_t)j * d_nb + j];
        }
    d_c.resize(d_nb);
    d_active = true;
    return true;
}

void bspline_smoother::apply(float* y) const
{
    if (!d_active)
        return;
    const int np = d_i1 - d_i0 + 1;

    std::fill(d_c.begin(), d_c.end(), 0.0); // right hand side A^T y
    for (int p = 0; p < np; ++p)
        for (int r = 0; r < 4; ++r)
            d_c[d_seg[p] + r] += d_basis[p][r] * y[d_i0 + p];

    for (int i = 0; i < d_nb; ++i) { // L z = rhs
        double s = d_c[i];
        for (int k = std::max(0, i - 3); k < i; ++k)
            s -= d_chol[(size_t)i * d_nb + k] * d_c[k];
        d_c[i] = s / d_chol[(size_t)i * d_nb + i];
    }
    for (int i = d_nb - 1; i >= 0; --i) { // L^T c = z
        double s = d_c[i];
        for (int k = i + 1; k <= std::min(d_nb - 1, i + 3); ++k)
            s -= d_chol[(size_t)k * d_nb + i] * d_c[k];
        d_c[i] = s / d_chol[(size_t)i * d_nb + i];
    }

    for (int p = 0; p < np; ++p) {
        double s = 0.0;
        for (int r = 0; r < 4; ++r)
            s += d_basis[p][r] * d_c[d_seg[p] + r];
        y[d_i0 + p] = (float)s;
    }
}

} // namespace h1
} // namespace gr
