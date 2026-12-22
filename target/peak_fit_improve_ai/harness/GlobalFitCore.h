/* InterSpec: an application to analyze spectral gamma radiation data.

 Copyright 2018 National Technology & Engineering Solutions of Sandia, LLC
 (NTESS). Under the terms of Contract DE-NA0003525 with NTESS, the U.S.
 Government retains certain rights in this software.
 For questions contact William Johnson via email at wcjohns@sandia.gov, or
 alternative emails of interspec@sandia.gov.

 This library is free software; you can redistribute it and/or
 modify it under the terms of the GNU Lesser General Public
 License as published by the Free Software Foundation; either
 version 2.1 of the License, or (at your option) any later version.

 This library is distributed in the hope that it will be useful,
 but WITHOUT ANY WARRANTY; without even the implied warranty of
 MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 Lesser General Public License for more details.

 You should have received a copy of the GNU Lesser General Public
 License along with this library; if not, write to the Free Software
 Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA
 */

#ifndef GlobalFitCore_h
#define GlobalFitCore_h

/** The linear core of the global-continuum spike: one penalized Poisson fit over a wide energy range,
 with every model term a non-negative (or free) multiple of a fixed per-channel shape.

 The continuum is a cubic B-spline in the WARPED coordinate u(E) = integral dE / FWHM_eff(E), so a
 peak is one unit wide at every energy, and a second-difference penalty sets how sharply the continuum
 may bend.  Penalty rows are weighted by the local data weight, which makes the stiffness a property of
 u alone: `smoothing_length` L (in FWHM) passes continuum features broader than L and suppresses those
 narrower, at any energy and count rate.  Peaks, Compton edges, backscatter bumps and a background
 template are extra columns; their amplitudes are solved jointly with the spline by IRLS (weights
 1/mu, whose fixed point is the Poisson maximum likelihood) with a non-negativity constraint.

 Harness-only research code; see ~/.claude/plans/i-would-like-to-eventual-kite.md. */

#include <string>
#include <vector>
#include <functional>

namespace SpecUtils
{
  class Measurement;
}

namespace GlobalFit
{

/** Full width at half maximum (keV) as a function of energy (keV). */
typedef std::function<double(double)> FwhmFcn;


/** The channels of a fit range, with their warped coordinate. */
struct Channels
{
  size_t first = 0;             // first spectrum channel of the range
  size_t n = 0;                 // number of channels
  std::vector<double> edges;    // n + 1 lower channel edges (keV)
  std::vector<double> center;   // n channel centers (keV)
  std::vector<double> u;        // n warped coordinates of the centers
  FwhmFcn fwhm;                 // the resolution the warp used
  double channel_floor = 1.5;   // FWHM_eff = sqrt( FWHM^2 + (channel_floor * channel width)^2 )

  double fwhm_eff( const double energy ) const;
  /** Warped coordinate of an arbitrary energy (linear interpolation between channel centers,
   extrapolated with the end FWHMs). */
  double u_of( const double energy ) const;
  /** Index (0-based in the range) of the channel holding `energy`, clamped to the range. */
  size_t index_of( const double energy ) const;
};//struct Channels

/** Builds the channel geometry of spectrum channels [first, last]. */
Channels make_channels( const SpecUtils::Measurement &spectrum, const size_t first, const size_t last,
                        const FwhmFcn &fwhm, const double channel_floor = 1.5 );


/** One model term: a fixed shape over channels [offset, offset + values.size()) of the range, times a
 coefficient that is non-negative unless `nonneg` is false. */
struct Column
{
  std::string label;
  size_t offset = 0;
  std::vector<double> values;
  bool nonneg = true;
};

/** A Gaussian line: energy (keV), sigma (keV), and its weight within its column. */
struct Line
{
  double energy = 0.0;
  double sigma = 0.0;
  double weight = 1.0;
};

/** Channel-integrated sum of Gaussians, each truncated at +-6 sigma; a column whose coefficient is
 the summed area of the lines when the weights sum to 1. */
Column gaussian_column( const Channels &ch, const std::vector<Line> &lines, const std::string &label );

/** A Compton edge: 0.5 erfc( (E - E_c) / (sqrt(2) sigma) ), constant below the edge to the bottom of
 the range, with E_c = E - E/(1 + 2E/511) for a line at `line_energy` and sigma the resolution at E_c. */
Column compton_edge_column( const Channels &ch, const double line_energy, const std::string &label );

/** The backscatter bump of a line: a Gaussian near 1.05 E/(1 + 2E/511), broadened by the spread of
 scattering angles (sigma^2 = sigma_res^2 + (0.1 E_bs)^2); unit area. */
Column backscatter_column( const Channels &ch, const double line_energy, const std::string &label );

/** A cubic B-spline basis on uniform knots in u, `knot_spacing` apart (in FWHM), covering the range.
 Returns the columns (non-negative coefficients keep the continuum non-negative); `first_index`
 is where they start once appended to a problem's column list. */
std::vector<Column> spline_columns( const Channels &ch, const double knot_spacing );


/** A penalized Poisson problem over one channel range. */
struct Problem
{
  Channels ch;
  std::vector<double> data;            // n measured counts
  std::vector<Column> columns;
  std::vector<double> offset;          // n fixed model counts (may be empty = zero)
  std::vector<double> extra_variance;  // n variance added to mu in the weights (may be empty)
  size_t spline_first = 0;             // spline block: columns [spline_first, spline_first + spline_count)
  size_t spline_count = 0;
  double knot_spacing = 0.5;           // FWHM per knot, as spline_columns() was given
  double smoothing_length = 1.0;       // L, in FWHM; <= 0 disables the penalty
  /** Order of the difference penalty: 2 (response ~1/(1+(wL)^4)) or 3 (~1/(1+(wL)^6), a sharper cut
   between features broader and narrower than L). */
  int penalty_order = 2;
  std::vector<double> mask;            // n channel weights multiplying the data term (empty = all 1)
  /** IRLS steps that raise the deviance are halved toward the best iterate, and the best iterate is the
   answer (off: the last iterate, which a large column near the turn-on can leave oscillating). */
  bool step_halving = true;
};//struct Problem

struct Solution
{
  bool ok = false;
  std::string error;
  std::vector<double> coef;            // one per column
  std::vector<double> coef_sigma;      // 1-sigma from the penalized normal matrix (0 for active-bound coefficients)
  std::vector<double> model;           // n fitted counts (offset included)
  double deviance = 0.0;               // Poisson deviance of the data term
  /** What the IRLS minimizes: the quasi-deviance for its variance function, max(mu, 0.5) + extra variance,
   plus the spline penalty.  Presence tests compare this (step_halving only; else it equals `deviance`). */
  double objective = 0.0;
  double chi2 = 0.0;                   // sum (y - mu)^2 / max(mu, 0.5)
  int irls_iterations = 0;
  std::vector<bool> at_bound;          // coefficients held at zero by the constraint
};//struct Solution

/** Solves `problem`; `warm` (a previous solution of a problem with the same columns) seeds the weights
 and the active set.  `exclude` columns are held at zero (the null hypothesis of a presence test).
 Without `uncertainties`, coef_sigma is left zero (a trial solve that only needs the deviance skips the
 matrix inverse, the most expensive step for a few hundred columns). */
Solution solve( const Problem &problem, const int max_irls = 8, const Solution *warm = nullptr,
                const std::vector<size_t> &exclude = std::vector<size_t>(), const bool uncertainties = true );

/** The model counts per channel of the columns in [first_col, last_col) of `solution`. */
std::vector<double> component( const Problem &problem, const Solution &solution,
                               const size_t first_col, const size_t last_col );

/** Poisson deviance of `model` against `data` (channels with mask 0 skipped). */
double poisson_deviance( const std::vector<double> &data, const std::vector<double> &model,
                         const std::vector<double> &mask = std::vector<double>() );

/** Solves the non-negative quadratic program min 1/2 x'Ax - b'x, x_i >= 0 where `nonneg[i]`, by block
 principal pivoting (Kim & Park 2011).  `A` is n x n row-major and positive definite; `passive` seeds
 the free set and returns the final one. */
std::vector<double> nnls_bpp( const std::vector<double> &A, const std::vector<double> &b,
                              const std::vector<bool> &nonneg, std::vector<bool> &passive );

}//namespace GlobalFit

#endif //GlobalFitCore_h
