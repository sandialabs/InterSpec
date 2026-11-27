#ifndef GpsSpeed_h
#define GpsSpeed_h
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

#include "InterSpec_config.h"

#include <map>
#include <vector>

namespace SpecUtils
{
  class SpecFile;
}

/** Estimates the speed of a moving detector from the GPS coordinates of its samples.

 Spectrum files almost never record when a GPS fix was taken, fixes are commonly repeated over
 several samples (the instrument copies its last fix), and coordinates are often quantized; so
 speeds between consecutive samples are noisy or meaningless.  These functions de-duplicate stale
 fixes, then fit a locally weighted straight line to position versus time.  When the data cannot
 support an estimate (no motion, no per-sample times, dwell-style records, ...), no speed is given.
 */
namespace GpsSpeed
{
  struct Fix
  {
    double time;       ///< Seconds, relative to any epoch.
    double latitude;   ///< Degrees.
    double longitude;  ///< Degrees.
  };//struct Fix

  /** Returns the smoothed speed, in m/s, for each input fix (same order as input).

   An entry is NaN when there is no trustworthy estimate for it; all entries are NaN if the input as
   a whole is unsuitable (e.g., fewer than three distinct positions, times that do not advance, or a
   median spacing over 10 seconds).  Speeds indistinguishable from GPS jitter are reported as zero.
   */
  std::vector<double> smoothed_speeds( const std::vector<Fix> &fixes );

  /** Returns speed, in m/s, keyed by sample number, for the samples of a file that have one.

   A speed recorded in the file (#SpecUtils::LocationState::speed_) is preferred; otherwise the
   estimate from #smoothed_speeds using the GPS coordinates of all samples (any detector) is used.
   Samples that have neither are absent from the returned map.
   */
  std::map<int,float> sample_speeds( const SpecUtils::SpecFile &spec );
}//namespace GpsSpeed

#endif //GpsSpeed_h
