#ifndef MakeDrfPeakEditWindow_h
#define MakeDrfPeakEditWindow_h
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

#include <set>
#include <memory>
#include <string>
#include <vector>
#include <functional>

#include <Wt/WSignal.h>

#include "InterSpec/AuxWindow.h"

class PeakDef;
class SpecMeas;
class InterSpec;
class PeakModel;
class D3SpectrumDisplayDiv;

namespace Wt
{
  class WPopupMenu;
  class WPushButton;
}

namespace SpecUtils
{
  class Measurement;
}


/** A modal dialog, opened from the Make Detector Response tool, to adjust the peaks of one of the
 spectra it uses - which need not be displayed.  The user can drag ROI edges, and right-click a peak
 to refit it, or change its continuum or skew type.

 The peaks are edited where they are kept - in the SpecMeas - so they are what is seen wherever the
 spectrum is shown afterwards.  When the spectrum is the displayed foreground, its peaks are edited
 through the main PeakModel, so the main chart and peak list follow along.
 */
class MakeDrfPeakEditWindow : public AuxWindow
{
  friend class AuxWindow;

public:
  /** Emitted after each edit that changed the peaks. */
  Wt::Signal<> &peaksEdited();

protected:
  // Constructor is protected; use AuxWindow::make<MakeDrfPeakEditWindow>() to create.
  MakeDrfPeakEditWindow( InterSpec *viewer,
                         std::shared_ptr<SpecMeas> meas,
                         const std::set<int> &samples,
                         std::shared_ptr<const SpecUtils::Measurement> summedData,
                         const Wt::WString &sampleTitle );

  void handleRoiDrag( double new_lower_energy, double new_upper_energy, double new_roi_px,
                      double original_lower_energy, std::string spectrum_type, bool is_final );

  void handleRightClick( double clickEnergy, double counts, int pageX, int pageY, std::string ref_line );

  /** Runs `edit`, and emits #peaksEdited if it changed the peaks. */
  void editPeaks( const std::function<void()> &edit );

  /** Puts the peaks back to how they were when the dialog was opened, and closes it. */
  void cancelEdits();

  /** The peaks, as they are now. */
  std::vector<std::shared_ptr<const PeakDef>> currentPeaks() const;

  /** Where the detector response and peak-fit preferences for refits come from: the displayed
   foreground (what Make Detector Response uses), if it has preferences, else this spectrum. */
  std::shared_ptr<const SpecMeas> prefsMeas() const;

  InterSpec *m_viewer;
  std::shared_ptr<SpecMeas> m_meas;
  const std::set<int> m_samples;

  /** The spectrum the peaks are of, as charted. */
  std::shared_ptr<const SpecUtils::Measurement> m_data;

  /** The main PeakModel when the spectrum is the displayed foreground, else this dialogs own (that
   works on the SpecMeas's peaks directly, see PeakModel::setPeakFromSpecMeas). */
  std::shared_ptr<PeakModel> m_peakModel;

  /** The peaks when the dialog was opened - what Cancel restores. */
  std::vector<std::shared_ptr<const PeakDef>> m_originalPeaks;

  D3SpectrumDisplayDiv *m_chart;
  Wt::WPopupMenu *m_rightClickMenu;
  Wt::WPushButton *m_cancelBtn;
  Wt::Signal<> m_peaksEdited;
};//class MakeDrfPeakEditWindow

#endif //MakeDrfPeakEditWindow_h
