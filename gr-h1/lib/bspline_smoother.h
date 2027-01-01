/* -*- c++ -*- */
/*
 * Copyright 2027 Klaus Schaefer.
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef INCLUDED_H1_BSPLINE_SMOOTHER_H
#define INCLUDED_H1_BSPLINE_SMOOTHER_H

#include <array>
#include <vector>

namespace gr {
namespace h1 {

/*!
 * Penalized cubic B-spline (P-spline, Eilers & Marx) on a fixed abscissa.
 *
 * configure() selects the points with lo <= x <= hi (x ascending), places
 * uniform knots every scale / 8 (at most one interval per 2 points) and adds
 * the second-difference penalty lambda * D^T D to the normal equations,
 *   lambda = (points per interval) * (scale / interval)^4 / 90,
 * which gives the same effective degrees of freedom as a least-squares
 * spline with knots every `scale`, but less curvature wiggle (no knot
 * ringing) and calmer ends. The banded system is factorized once; apply()
 * then replaces the points by the fit: one right-hand side, two triangular
 * solves. pspline = false: plain least-squares spline, knots every scale.
 */
class bspline_smoother
{
public:
    //! returns false (smoother inactive) if spacing <= 0 or too few points
    bool configure(const std::vector<double>& x,
                   double lo,
                   double hi,
                   double scale,
                   bool pspline = true);
    void apply(float* y) const;
    bool active() const { return d_active; }
    int first() const { return d_i0; }
    int last() const { return d_i1; }
    int intervals() const { return d_nint; }

private:
    bool d_active = false;
    int d_i0 = 0, d_i1 = -1; // fitted points
    int d_nint = 0;          // knot intervals
    int d_nb = 0;            // basis functions = d_nint + 3
    std::vector<int> d_seg;  // first basis index per fitted point
    std::vector<std::array<double, 4>> d_basis;
    std::vector<double> d_chol; // lower Cholesky factor, d_nb x d_nb
    mutable std::vector<double> d_c;
};

} // namespace h1
} // namespace gr

#endif /* INCLUDED_H1_BSPLINE_SMOOTHER_H */
