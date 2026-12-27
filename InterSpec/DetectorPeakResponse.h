#ifndef DetectorPeakResponse_h
#define DetectorPeakResponse_h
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

#include <deque>
#include <cmath>
#include <cstdint>
#include <tuple>
#include <limits>
#include <thread>
#include <memory>
#include <cctype>
#include <string>
#include <vector>
#include <cstring>
#include <istream>
#include <sstream>
#include <utility>
#include <sstream>
#include <optional>
#include <stdexcept>
#include <functional>
#include <type_traits>

#include <Wt/Dbo/Dbo.h>
#include <Wt/WDateTime.h>
#include <Wt/Dbo/SqlTraits.h>
#include <Wt/Dbo/WtSqlTraits.h>

#include "InterSpec/PeakModel.h"
#include "SpecUtils/StringAlgo.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/WarningWidget.h"
#include "InterSpec/AngleOutxImport.h"


struct GadrasDetectorDat;
class PeakDef;
class PeakModel;
class InterSpecUser;
struct DrfAppearance;
struct PeakFitDetPrefs;
namespace SpecUtils{ class Measurement; }

namespace rapidxml
{
  template<class Ch> class xml_node;
  template<class Ch> class xml_document;
}//namespace rapidxml

/** TODO:
 - Add a "setback" option
    - There are a couple commented-out functions where this is started, but will need to
      - Add `m_setback` member variable
      - Modify the "DetectorPeakResponse" DB class - need to use DB upgrade mechanism
      - Make sure that everywhere that gets a fractional solid angle, accounts for the setback.
      - At the same time, add a "fixed geometry" option, where distances then disappear everywhere
 - Add ability to store original intrinsic efficiencies, and their uncertainties, and similarly for FWHM.
 - Add angular response (relative-to-on-axis correction over energy and polar angle), composable
   between DRFs of similar detector models.
 - Add detector geometry/material description (crystal shape/dimensions, materials, surrounding
   layers, collimator), for MC-based efficiency computation and cascade summing corrections.
 */


//Forward declarations
class MeasuredDrfPoints;
class DetectorEfficiencyCurve;
class DetectorEfficiencyUncert;

namespace ceelo{ class DetectorResponse; struct GeometryDescriptor; enum class ResponseFlag : uint8_t; }


class DetectorPeakResponse
{
  /*
   //An example of defining a detectors efficiency via functional form:
   DetectorPeakResponse det( "DetectorName", "Detector Description" );
   
   const std::string fcn = "exp(-343.6330974237 + 269.1023287277*log(x)"
                           "+ -83.8077567526*log(x)^2  + 12.9980559362*log(x)^3"
                           "+ -1.0068649823*log(x)^4 + 0.0311640084*log(x)^5)";
   try
   {
     float detector_diameter = PhysicalUnits::stringToDistance( "2.2 cm" );
     det.setIntrinsicEfficiencyFormula( fcn, detector_diameter, 1.0f, 0.0f, 0.0f );
   }catch( std::exception &e )
   {
     std::cerr << "Caught: " << e.what() << std::endl;
     return;
   }//try / catch
   
   std::cout << det.farFieldIntrinsicEfficiency(121.78f) << std::endl; //0.625191
   std::cout << det.farFieldIntrinsicEfficiency(411.02f) << std::endl; //0.333307
   std::cout << det.farFieldIntrinsicEfficiency(500.0f) << std::endl;    //0.285503
   std::cout << det.farFieldIntrinsicEfficiency(700.0f) << std::endl;    //0.219004
   std::cout << det.farFieldIntrinsicEfficiency(800.0f) << std::endl;    //0.197117
  */
  
public:
  enum ResolutionFnctForm
  {
    kGadrasResolutionFcn, //See peakResolutionFWHM() implementation
    
    /**  
     FWHM = sqrt( Sum_i{A_i*pow(x/1000,i)} );
     */
    kSqrtPolynomial,  //
    
    /**
     FWHM = `sqrt(A0 + A1*E + A2/E)`
     */
    kSqrtEnergyPlusInverse,
    
    /**
     FWHM = `A0 + A1*sqrt(E)`
     
     For use with other applications - do not recommend actually using.
     */
    kConstantPlusSqrtEnergy,
    
    kNumResolutionFnctForm
  };//enum ResolutionFnctForm

  
  enum EfficiencyFnctForm
  {
    kEnergyEfficiencyPairs,
    kFunctialEfficienyForm,
    kExpOfLogPowerSeries,
    kNumEfficiencyFnctForms
  };//enum EfficiencyFnctForm
  
  
  /** How the efficiency should be interpreted.
   */
  enum class EffGeometryType
  {
    /** Intrinsic efficiency for far-field geometry (varies with ~1/r2).

     This is the standard far-field DRF type where efficiency values are already intrinsic.
     */
    FarFieldIntrinsic   = 0x00,

    /** Absolute efficiency for far-field geometry.

     Efficiency values are absolute for a specific measurement distance and need geometric
     and optionally air attenuation corrections applied at runtime to get intrinsic efficiency.
     */
    FarFieldAbsolute    = 0x10,

    /** This describes where the transport from the source to the detector has already been performed,
     and the full-energy efficiency, per source decay, is known.  I.e. allows you to fit for the total activity of
     the source.
     */
    FixedGeomTotalAct   = 0x01,
    
    /** Similar to #FixedGeomTotalAct, but instead the efficiency describes full-energy efficiency,
     per cm2 surface area of source.  I.e., allows you to fit for contamination per cm2.
     */
    FixedGeomActPerCm2  = 0x02,
    
    /** Similar to #FixedGeomTotalAct, but instead the efficiency describes full-energy efficiency,
     per m2 surface area of source.  I.e., allows you to fit for contamination per m2.
     */
    FixedGeomActPerM2   = 0x04,
    
    /** Similar to #FixedGeomTotalAct, but instead the efficiency describes full-energy efficiency,
     per gram of source.  I.e., allows you to fit for contamination per gram.
     */
    FixedGeomActPerGram = 0x08
  };//enum class EffGeometryType

  /** Returns the postfix to add to an activity value, for the type of geometry the DRF is for.
   
   For far-field and fixed-total-act, returns empty string.
   Otherwise, returns "/cm2", "/m2", or "/g", as appropriate.
   */
  static const std::string &det_eff_geom_type_postfix( const EffGeometryType type );
  
  
  /** Enum used to indicate where the DRF came from.  This is used primarily to
      help decide what DRFs to show when user browses database.
   */
  enum DrfSource
  {
    UnknownDrfSource = 4,
    
    /** One of the GADRAS based DRFs that come with InterSpec. */
    DefaultGadrasDrf = 0,
    
    /** A GADRAS DRF from the filesystem (like C:\Gadras\Detectors, or
     InterSpecs user data directory.
     */
    UserAddedGadrasDrf = 5,
    
    /** Relative (or intrinsic) efficiency DRF from a CSV or TSV from a user
     specified directory, like InterSpecs user data directory.
     */
    UserAddedRelativeEfficiencyDrf = 1,
    
    /** User used the "Import" of Detector Select tool to upload Efficiency.csv
     file, and specified the detector diameter.
    */
    UserImportedIntrisicEfficiencyDrf = 2,
    
    /** User used the "Import" of DetectorSelect tool to upload an
        Efficiency.csv and Detector.dat file.
     */
    UserImportedGadrasDrf = 6,
    
    /** User specified a formula in the Detector Select Tool. */
    UserSpecifiedFormulaDrf = 3,
    
    /** User used the MakeDrf tool to create the DRF. */
    UserCreatedDrf = 7,
    
    /** The DRF was included in a spectrum (N42) file. */
    FromSpectrumFileDrf = 8,
    
    /** Relative (or intrinsic) efficiency DRF from a CSV or TSV from InterSpecs static "data"
     directory.
     */
    DefaultRelativeEfficiencyDrf = 9,
    
    /** From ISOCS .ECC file. */
    IsocsEcc = 10,

    /** From ANGLE .outx file. */
    AngleOutx = 11,

    /** From a drag-and-dropped efficiency CSV file (gamEff, Run_effoutput, or standalone
     GADRAS Efficiency.csv).
     */
    UserImportedEfficiencyCsvDrf = 12,

    /** From a GADRAS Detector.dat with no Efficiency.csv beside it: the crystal
     geometry, FWHM and peak shape come from the file, and the efficiency from a
     Monte-Carlo characterization of that geometry.
     */
    GadrasDetectorDatOnly = 13,

    /** From a binary detector-characterization parameter file (a spatial
     full-energy-peak efficiency grid) plus its ASCII geometry record.  The
     grid's angular + radial efficiency is reparameterized into a CeeLo
     response; only full-energy-peak (not total) efficiency is available.
     See DetectorEffG2kPar.h.
     */
    CharacterizationParFile = 14,
  };//enum DrfSource
  
public:
  //DetectorPeakResponse(): constructs with no defined resolution, efficiency,
  //  or description; detector name is "DetectorPeakResponse".
  DetectorPeakResponse();
  
  
  //DetectorPeakResponse(...): constructs with no defined resolution or
  //  efficiency, but with given name and description.
  DetectorPeakResponse( const std::string &name,
                        const std::string &descrip = "" );
  
  
  
  //Destructor
  virtual ~DetectorPeakResponse();
  
  //The hash value gives a fast/unique way to compare detectors.
  uint64_t hashValue() const;
  uint64_t parentHashValue() const;
  void setParentHashValue( const uint64_t val );

  /** The #hashValue this DRF would have if its #drfSource were `source`; computed on demand.

   The source is part of #hashValue, so the same detector reached two ways (e.g., a shipped GADRAS
   detector picked from a folder listing vs. chosen automatically for a spectrum, which have
   historically been tagged `UserAddedGadrasDrf` and `DefaultGadrasDrf` respectively) gets two
   hashes; this gives the other one.

   Only meaningful for a DRF parsed from its original files: one read back from XML or the
   database keeps the hash it was saved with, which recomputing from the round-tripped values (a
   CeeLo response's text tables, in particular) need not reproduce.
   */
  uint64_t hashValueWithSource( const DrfSource source ) const;

  //isValid(): Tells wether or not this DetectorPeakResponse has been properly
  //  defined and can be used.  Right now this is solely based on whether or
  //  not 'm_energyEfficiencies' has been populated.
  bool isValid() const;
  
  
  //hasResolutionInfo(): Tells whether or not this DetectorPeakResponse has
  //  (valid) detector resolution information
  bool hasResolutionInfo() const;
  

  //reset(): clears all data, and causes isValid() to return false
  void reset();


  //operator==: compares all member varialbles.  Currently doesnt account for
  //  small precision errors on floating point variables.
  bool operator==( const DetectorPeakResponse &rhs ) const;


  //fromEnergyEfficiencyCsv(...): first field of each line should be centroid,
  //  and second the absolute efficiency (so efficiency of gammas hitting
  //  detector face) in percents, of the detector.
  //  All lines with non-digit first non-whitespace characters, will be ignored,
  //  as will lines with only one number on them.
  //  Input can be space, comma, or tab separated.
  //  Will throw std::runtime_error() on input error.
  //  Detector diameter is in units of PhysicalUnits
  //  Recomputes hash value.
  void fromEnergyEfficiencyCsv( std::istream &input,
                               const float detectorDiameter,
                               const double characterizationDist,
                               const float energyUnits,
                               const EffGeometryType geometry_type );

  struct EnergyEffPoint
  {
    float energy, efficiency;

    /** Optional 1-sigma efficiency uncertainty, in the same units as `efficiency`.

     When at least two points have this set, #setEfficiencyPoints will create a
     #DetectorEfficiencyUncert node covariance from them, using the default
     log-energy correlation length (see
     DetectorEfficiencyUncert::sm_defaultLogEnergyCorrLength).
     */
    std::optional<float> efficiencyUncert;
  };//struct EnergyEffPoint

  /** Sets the detector efficiencies by pairs of energy (in keV) and efficiencies.

   @param efficiencies The eneryg/efficiency information - must have at least two entries, and its range defines `m_lowerEnergy` and `m_upperEnergy`.
   @param detectorDiameter The detector diameter - set to zero or negative if geometry type is not EffGeometryType::FarField; must be positive if far field
   @param absoluteEffDistance Only applicable for absolute efficiency - gives deistance the efficiency is good at.
   @param geometry_type The efficiency type these points are for.

   If two or more entries have `EnergyEffPoint::efficiencyUncert` set, then
   #efficiencyUncert is populated from them (see #EnergyEffPoint); otherwise it
   is cleared.

   Throws exception on error.
   */
  void setEfficiencyPoints( const std::vector<EnergyEffPoint> &efficiencies,
                           const float detectorDiameter,
                           const double absoluteEffDistance,
                           const EffGeometryType geometry_type );

  /** Replaces the efficiency curve (and the uncertainty it carries), leaving *how* the efficiency
   is interpreted alone.

   Unlike #setEfficiencyPoints, #fromExpOfLogPowerSeries and #setIntrinsicEfficiencyFormula - which
   (re)characterize a detector, and so rewrite the geometry type, diameter, setback, absolute
   efficiency distance and flags, and drop any attached uncertainty - this only swaps out the
   representation.  It is what editing an already-characterized detector needs, in particular a
   fixed-geometry one (an ISOCS .ecc import, whose diameter is 0 and whose geometry type carries
   the meaning of the efficiency values).

   Preserved: #geometryType, #detectorDiameter, detector setback, #absoluteEfficiencyDistance and
   its air-attenuation flag, #drfSource, flags, FWHM, #measuredPoints, #ceeloResponse, the fixed
   geometry source setup, name/description, and the creation/last-used times.
   Updated: the efficiency curve, and - for a `kEnergyEfficiencyPairs` curve only - #lowerEnergy /
   #upperEnergy, which the other two forms do not define.  The hash is recomputed.

   Build `curve` with `DetectorEfficiencyCurve::setFromPairs`, `setFromFormula` or
   `setFromExpOfLogPowerSeries` (each of which validates its input), plus `setUncertainty`.

   Throws std::runtime_error if `curve` is null or not valid, leaving this object unchanged.
   */
  void replaceEfficiencyCurve( std::shared_ptr<const DetectorEfficiencyCurve> curve );

  //setIntrinsicEfficiencyFormula(): sets m_efficiencyForm, m_efficiencyFormula,
  //  and m_efficiencyFcn to correspond to the fucntional form passed in.
  //  Formula should be in the a general functional form, where energy is
  //  represented by the letter 'x' and is in keV.  The formula is for the
  //  intrinsic efficiency of the detector, and should range from 0.0 to 1.0,
  //  in the valid energy range.
  //  Recomputes hash value.
  //e.x.
  //  fcn = "exp(-343.6330974237 + 269.1023287277*log(x)"
  //        "+ -83.8077567526*log(x)^2  + 12.9980559362*log(x)^3"
  //        "+ -1.0068649823*log(x)^4 + 0.0311640084*log(x)^5)";
  //Should give:
  //  farFieldIntrinsicEfficiency(121.78)==0.625191;
  //  farFieldIntrinsicEfficiency(411.02)==0.333307;
  //  farFieldIntrinsicEfficiency(500)   ==0.285503;
  //  farFieldIntrinsicEfficiency(700)   ==0.219004;
  //  farFieldIntrinsicEfficiency(800)   ==0.197117
  //
  //The 'detector_diameter' is in units of PhysicalUnits (e.g. mm), and
  //  will not be used if 'fixedGeometry' is true..
  //
  //The lower and upper energy parameters specify the energy range the function
  //  is valid over; if unknown specify 0.0f for both.
  //
  // The 'fixedGeometry' is If this efficiency is for a fixed geometry
  //  (e.g. Marinelli beaker, soil contamination, etc).
  //
  //Throws std::runtime_error if invalid expression, with a message that is
  //  valid HTML.
  //See #makeEfficiencyFunctionFromFormula for the syntax.
  void setIntrinsicEfficiencyFormula( const std::string &fcn,
                                      const float detector_diameter,
                                      const float eqnEnergyUnits,
                                      const float lowerEnergy,
                                      const float upperEnergy,
                                      const EffGeometryType geometry_type );
  
  /** Makes a callable function from the provided mathematical formula
   
   @param formula The formula to evaluate.  Example: "exp( 1.2 + 3.2*ln(x) + -2.1*ln(x)^2 )"
   @returns The efficiency, as a function of energy in whichever units the formula is written for.
            At energies the formula is undefined at (e.g., the log of a negative number), the
            efficiency is zero.
   
   Energy is normally `x`, but may have any name that isnt otherwise used (`energy`, `keV`, ...); see
   #MathFormula::of_one_variable, including for `E`.  Upper and lower case are the same.
   
   What can be used: `+ - * / ^` (or `**`), parentheses, `== != < <= > >= && ||`, `a ? b : c`, and
   the functions abs, min, max, sum, sqrt, pow, sin, cos, tan, asin, acos, atan, atan2, sinh, cosh,
   tanh, exp, log and ln (both the natural log), and log10; #MathFormula documents it completely.
   
   Throws std::runtime_error if the formula is invalid, with a message that is valid HTML.
   */
  static std::function<float(float)> makeEfficiencyFunctionFromFormula( const std::string &formula );
  
  //fromGadrasDefinition(...): accepts the Efficiency.csv and Detector.dat
  //  files from GADRAS to define the detector.
  //Note that just the Detector.dat file contains enough info to define the
  //  detector, so I could try to only accept this one file, but this isnt
  //  too important right now, since Efficiency.csv is also provided.
  //  Recomputes hash value.
  //  If `notes` is not null, messages for the user about values of the
  //  Detector.dat that could not be used are appended to it.
  void fromGadrasDefinition( std::istream &efficiencyCsvFile,
                             std::istream &detDatFile,
                             std::vector<std::string> *notes = nullptr );

  /** Everything a GADRAS `Detector.dat` defines on its own: crystal diameter and
   setback, the FWHM curve, the valid energy range, and the GADRAS peak-shape
   (skew) coefficients - but NOT an efficiency, which the file does not contain.

   The result is deliberately *not* `isValid()`.  It is the seed for a
   Monte-Carlo characterization of the parsed geometry, which supplies the
   efficiency curve (see `CeeLoUtils::buildGadrasGeometry` and
   `CeeLoUtils::setLegacyEfficiencyFromResponse`); until then the detector has a
   shape but no sensitivity, and callers must not hand it to a user as finished.

   Recomputes the hash value.

   @param notes If not null, messages for the user about values of the file that could not be used are appended to it.
   */
  void fromGadrasDatOnly( std::istream &detDatFile, std::vector<std::string> *notes = nullptr );

  /** Convience function that calls #fromGadrasDefinition with the
      Efficiency.csv and Detector.dat files in the specified directory.

      @param allow_missing_efficiency_csv When true and the directory holds only
             a `Detector.dat`, falls back to #fromGadrasDatOnly and returns a DRF
             that is NOT `isValid()` - see there.  The default keeps every
             existing caller's contract: both files or an exception.
      @param notes If not null, messages for the user about values of the
             Detector.dat that could not be used are appended to it.

      Throws exception on issue.
   */
  void fromGadrasDirectory( const std::string &dir,
                            const bool allow_missing_efficiency_csv = false,
                            std::vector<std::string> *notes = nullptr );
  
  
  /** Sets the detectors as a kExpOfLogPowerSeries effiency detector, using the
      fit absolute efficiency coefficients.
   
   \param coefs The coefficients for the exp(A0 + A1*log(x) + A2*log(x)^2...)
          equation.  If coefficients are not for intrinsic efficiency (e.g.,
          characterizationDist is not 0.0), they coefficients will be converted
          to intrinsic for internal use
   \param uncerts The uncertainties of the coefficients; must either be empty,
          or the same size as \p coefs.
   \param characterizationDist Distance used when fitting coefficients.  If
          coefficients are for intrinsic efficiency, or for fixed geometry, then this
          value will be 0.0f or negative (i.e. ignored).  If for absolute eff, must be greater than zero, or will throw exception.
   \param equationEnergyUnits The energy units equation should be evaluated
          in. If eqn is in MeV, this will be 1000.  If in keV, will be 1.0.
   \param lowerEnergy Lower energy, in keV, the equation is good for; if
          unknown pass a value of 0.0f for this parameter and upperEnergy.
   \param upperEnergy Upper energy, in keV, the equation is good for; if
          unknown pass a value of 0.0f for this parameter and lowerEnergy.
   \param geometry_type The geometry type the efficiency is for.
   
   Recomputes hash value.
  */
  void fromExpOfLogPowerSeries( const std::vector<float> &coefs,
                                      const std::vector<float> &uncerts,
                                      const double characterizationDist,
                                      const float detector_diameter,
                                      const float equationEnergyUnits,
                                      const float lowerEnergy,
                                      const float upperEnergy,
                                      const EffGeometryType geometry_type );

  
  /** Parses one line of the format described for #parseMultipleRelEffDrfCsv.

   Returns nullptr if the line is not a valid DRF.  If it looks like one, but has invalid values, or ends too early, and
   `notes` is not null, a message for the user is appended to it.
   */
  static std::shared_ptr<DetectorPeakResponse> parseSingleCsvLineRelEffDrf( std::string &line,
                                                            std::vector<std::string> *notes = nullptr );
  
  /** Parses CSV/TSV files that contain one or more Relative Efficiency DRFs, where each each line specifies a DRF via equation
   coefficients, or a DRF can be specified using its "app-url" encoded representation when
   there are four fields to the line and the third field equals "UrlEncoded", and the fourth field
   contains the data portion of URL (i.e., the part of the URL that comes after the '?' character in
   a deep-link).
   
   Detector Name, Relative Eff, Detector Description,  c0,  c1,  c2,  c3,  c4,  c5,  c6,  c7,  p0,  p1,  p2,  Calib Distance, Radius (cm),  G factor
   Detector Name: is usually the detector model, ex., "IdentiFINDER".
   Relative Eff:. is the efficiency relative to a 3x3 NaI detector at 1332 keV, by the IEEE 325
              definition (see #relativeEfficiencyIeee325; MakeDrf writes this, and leaves it empty for
              a fixed geometry); this is only used for reference, and may be empty, ex., "11%"
   Detector Description: Description of the detector crystal, ex., "2.5x1.5 Planar HPGe"
   c0 through c7: the coefficients that will be fed into #fromExpOfLogPowerSeries and are in MeV (not keV); it is not uncommon for
              only the first 4 or five coefficients to be non-zero, and the others may be blank.  These coefficients are teh relative
              efficiency at a given distance.
   p0 through p2: unused. interaction depth coefficients
   Calib Distance: the distance, in cm, the relative efficiency coefficients (c0 through c7) are defined for; a value of zero means the
              coefficients are for the intrinsic efficiency (i.e., efficiency of gamma on detector face to be recorded at full-energy)
   Radius (cm): Radius of the detector face.
   G factor: unused. The geometric factor (i.e., fraction solid angle of the detector) at the calibration distance.
   
   An example input line might be:
   <pre>
   My Det, 100%, 3x3 NaI, -9.20, -0.66, -0.096, 0.0009, 0, 0, 0, 0, 0, 0, 0, 100, 3.81, 5.6E-05
   </pre>
   
   Lines starting with a '#' character are be ignored, unless it is a '#credit' line.

   Files for #parseInterSpecRelEffCsv and #parseGammaQuantRelEffDrfCsv are not read, although they can have similar rows;
   a table that only has a comment line copied from such a file is.
   
   @param input The input CSV or TSV file stream
   @param credits Lines in the file starting with '#credit:' will be added into this vector
   @param drfs The DRFs parsed from the file.  If empty after return, not DRFs could be parsed.
   @param notes If not null, a message for the user is appended for each DRF that was left out because of invalid values, or
          whose URL has a geometry that can not be used.
   @param num_left_out If not null, set to how many DRFs were left out, each of which has a message in `notes`.
   */
  static void parseMultipleRelEffDrfCsv( std::istream &input,
                                        std::vector<std::string> &credits,
                                        std::vector<std::shared_ptr<DetectorPeakResponse>> &drfs,
                                        std::vector<std::string> *notes = nullptr,
                                        size_t *num_left_out = nullptr );
  
  /** Parses detector efficiency function originating from GammaQuant.
   These detector efficiency functions are defined in a column format.
   A major limitation is that no CSV cell may have a new-line in it.
   
   Throws std::exception on format error, or if no detector can be read, in which case `what()` is the reason for the first one;
   it is a std::invalid_argument if the file does not start with "Detector ID", so is not from GammaQuant.
   */
  static void parseGammaQuantRelEffDrfCsv( std::istream &input,
                                          std::vector<std::shared_ptr<DetectorPeakResponse>> &drfs,
                                          std::vector<std::string> &credits,
                                          std::vector<std::string> &warnings );

  /** Parses the CSV the "Make Detector Response" tool exports: the "c0,c1,...,Radius (cm)"
   coefficient line, its "# 1 sigma Uncertainties" line, the geometry type, FWHM, and valid
   energy range.

   Returns nullptr if the stream is not in this format, or the efficiency can not be read; for the latter, and for an FWHM,
   uncertainty, covariance, setback, or geometry that can not be used and is left out, a message for the user is appended to
   `notes`, if not null.
   */
  static std::shared_ptr<DetectorPeakResponse> parseInterSpecRelEffCsv( std::istream &input,
                                                            std::vector<std::string> *notes = nullptr );

  
  /** Creates a DetectorPeakResponse from "App URL" data.
   Takes in just the "query" portion of the URL (i.e., the data after the '?' character), that
   comes from, say, a QR code.
   
   String passed ins is assumed to have already been url-decoded.
   
   Throws exception on failure, otherwise returns a valid DRF; see #fromAppUrl for `notes`.
   */
  static std::shared_ptr<DetectorPeakResponse> parseFromAppUrl( const std::string &url_query,
                                                               std::vector<std::string> *notes = nullptr );
  
  /** Converts this DRF to a string that can be used as the "query" portion of a URL.
   
   This function will try to fit the entire DRF within the limits imposed by a QR code, but
   if that isnt possible, it will then try the following until things fit:
   - Remove: last used, DrfSource, parents hash, created data, energy range, hash, description,
             uncertainties, FWHM info, and finally name
   - Admit failure and throw an exception.
   
   The setback, like the diameter, is never removed: efficiencies would be wrong without it.

   An over-long description is trimmed to a quarter of the budget before any of the above, so
   that prose cannot cost the DRF its covariances.
   
   Individual *values* are url-encoded - unlike the `toAppUrl()` function of other classes - but
   the "&" and "=" separators are not, so the result is the canonical query string that
   #fromAppUrl accepts.  Use #toAppUrlQr to get the form that actually goes into a QR code.
   
   If this DRF is not valid, will throw an exception.
   */
  std::string toAppUrl() const;
  
  /** Returns the complete app-URI for this DRF, escaped so that every character is in the QR
   "Alphanumeric" set - i.e. "INTERSPEC://DRF/SPECIFY%3F" followed by an escaped #toAppUrl.
   
   Encoding a QR code from this rather than from a lower-case "interspec://..." string is worth
   about a third of the code's bits, because the encoder picks one segment mode for the whole
   text and a single non-alphanumeric character forces all of it into byte mode.
   
   This is the *only* thing that should be handed to `QrCode::displayTxtAsQrCode` or
   `QrCode::utf8_string_to_svg_qr` for a DRF; in particular do not url-encode the result again,
   since `InterSpec::handleAppUrl` removes exactly one layer of escaping.
   
   If this DRF is not valid, will throw an exception.
   */
  std::string toAppUrlQr() const;
  
  /** Decodes the "query" portion of a URL to form the DRF.
   
   String passed in is assumed to have already been url decoded.
   
   If URL is not a valid DRF, throws exception.  A geometry that can not be used is left out, and if
   `notes` is not null, a message for the user is appended to it.
   */
  void fromAppUrl( std::string url_query, std::vector<std::string> *notes = nullptr );

  std::shared_ptr<const PeakFitDetPrefs> peakFitDetPrefs() const;
  void setPeakFitDetPrefs( std::shared_ptr<const PeakFitDetPrefs> prefs );

  /** The optional icon and exterior 3D model of the instrument (see DrfAppearance); may be nullptr.
   Cosmetic only: not part of the hash, and not carried by #toAppUrl.
   */
  std::shared_ptr<const DrfAppearance> appearance() const;

  /** Sets, or with nullptr (or an empty appearance) clears, the appearance; does not change the hash. */
  void setAppearance( std::shared_ptr<const DrfAppearance> appearance );

  /** The pile-up (random summing) resolving time of the detector's electronics - a property of the
   detector system as much as its efficiency is.  Make Detector Response records the one it corrected
   its points with; it can be entered in the detector editor; and the Activity/Shielding fit's
   random-summing correction uses it when no time is entered there (see
   ShieldingSourceFitCalc::RandomSumSpec).  Not part of the hash, and not carried by #toAppUrl.
   */
  struct PileupResolvingTime
  {
    /** PhysicalUnits; always positive. */
    double value = 0.0;

    /** Its 1-sigma uncertainty, PhysicalUnits; zero if not known. */
    double uncert = 0.0;

    /** True if it was fit to sum peaks (of the calibration spectra), false if it was entered. */
    bool fromSumPeaks = false;

    /** The value fit to the calibration spectra's sum peaks, and its 1-sigma uncertainty, PhysicalUnits;
     both zero if it never was.  Kept when #value is later edited (it then no longer is the fit), as
     the record of what the calibration showed. */
    double fitValue = 0.0;
    double fitUncert = 0.0;

    bool operator==( const PileupResolvingTime &rhs ) const;
    bool operator!=( const PileupResolvingTime &rhs ) const { return !(*this == rhs); }
  };//struct PileupResolvingTime

  /** See #PileupResolvingTime; empty if not known. */
  const std::optional<PileupResolvingTime> &pileupResolvingTime() const;

  /** Sets, or with nullopt clears, the resolving time; does not change the hash.
   Throws std::runtime_error if the value is not positive and finite, or an uncertainty or the fit
   value negative.
   */
  void setPileupResolvingTime( const std::optional<PileupResolvingTime> &tau );

  /** The result of parsing an ISOCS .ECC file. */
  struct EccParseResult
  {
    /** A valid DRF with (efficiencyFcnType() == kEnergyEfficiencyPairs).  A
     default (fully-correlated) efficiency uncertainty is already attached when
     the file carried per-point uncertainties.
     */
    std::shared_ptr<DetectorPeakResponse> drf;

    /** Source surface area, in units of PhysicalUnits; zero if invalid. */
    double sourceArea = 0.0;

    /** Source mass, in units of PhysicalUnits; zero if invalid. */
    double sourceMass = 0.0;

    /** Node energies (keV) for the per-point uncertainties below, in file
     order (typically already ascending).
     */
    std::vector<float> uncertEnergies;

    /** Correlated baseline fractional 1-sigma uncertainties (from the %err
     column), one per #uncertEnergies entry.
     */
    std::vector<float> baselineFrac;

    /** Uncorrelated Monte-Carlo convergence fractional 1-sigma uncertainties
     (from the %cnvrg(i) column), one per #uncertEnergies entry.
     */
    std::vector<float> convergenceFrac;
  };//struct EccParseResult

  /** Parses a .ECC file from ISOCS into a fixed-geometry DRF.

   On failure, will throw exception.

   The returned DRF has a default fully-correlated efficiency uncertainty
   attached (built from the parsed per-point baseline + convergence
   uncertainties); the raw per-point uncertainties are also returned so callers
   can rebuild the uncertainty with a different correlation model.
   */
  static EccParseResult parseEccFile( std::istream &input );

  /** Parses an ANGLE .outx XML file into a fixed-geometry DRF.

   The .outx file has root element `<angle generator="ANGLE" ...>`, with energy/efficiency
   pairs in `<results>/<result energy="..." efficiency="..." efficiencyPrecision="..." />`.

   On failure, will throw exception.

   @returns a valid DRF with (efficiencyFcnType() == kEnergyEfficiencyPairs)
   */
  static std::shared_ptr<DetectorPeakResponse> parseAngleOutxFile( std::istream &input );

  /** Parses an ANGLE .outx XML file into a rich `AngleOutxContents`.

   Extends #parseAngleOutxFile: in addition to the fixed-geometry DRF (in
   `AngleOutxContents::fixedGeomDrf`, built exactly as #parseAngleOutxFile does),
   it extracts the full `<detector>` physical model and the measured
   `<referenceEfficiencyCurve>` so callers can drive InterSpec's own MC /
   efficiency-transfer stack (see AngleOutxImport.h).

   Geometry and reference parsing are best-effort: a malformed/absent
   `<detector>` or `<referenceEfficiencyCurve>` leaves `hasGeometry` /
   `hasReference` false but never prevents the `<results>` import.  Throws only
   when the `<results>` import itself fails (same conditions as
   #parseAngleOutxFile).
   */
  static AngleOutxContents parseAngleOutxFileFull( std::istream &input );

  /** Result struct from parsing an efficiency CSV file. */
  struct EffCsvParseResult
  {
    std::shared_ptr<DetectorPeakResponse> drf;

    /** Whether the file is laid out like a GADRAS Efficiency.csv: energies in keV, then efficiencies in percent.
     If true, the dialog should offer optional Detector.dat upload for diameter/setback.
     */
    bool is_gadras_format;

    /** Messages for the user about parts of the file that were not used. */
    std::vector<std::string> notes;
  };//struct EffCsvParseResult

  /** Parses a CSV file containing energy-efficiency pairs.

   One of the first three lines (not counting comments and empty lines) must have the column titles, from which the
   energy, efficiency, and efficiency uncertainty columns, and their units, are found; the other columns are ignored.
   If these titles are not known, but the second one has a "(%", the first two columns are used.
   The units may also be on their own line, right after the titles.  For example:
   - GADRAS Efficiency.csv: "Energy,Peak,PCOM,...", and then "(keV),(%),(%),...".
   - gamEff CSV: "energy_keV,efficiency_used".
   - Run_effoutput CSV: "Energy[keV],Emitted,Peak,Eff,Eff. Unc".
   Efficiencies are fractions, unless their column has a "%" in its title.  Uncertainties are in the units of the
   efficiency, unless their title says they are relative, or in percent of an efficiency that is a fraction.

   Returns the DRF with FixedGeomTotalAct geometry and kEnergyEfficiencyPairs form
   (caller should reinterpret geometry via dialog, and check the values with #checkEfficiencyValues).

   Throws std::runtime_error if the columns are not found, the energy or efficiency of a row can not be read, or if
   numbers may have decimal commas.
   */
  static EffCsvParseResult parseEfficiencyCsvFile( std::istream &input );

  /** Parses a GADRAS Detector.dat file to extract detector diameter and setback.

   Handles both legacy text and newer XML Detector.dat formats.

   @param detDatFile Input stream for the Detector.dat file.
   @param[out] diameter Detector diameter in PhysicalUnits.
   @param[out] setback Detector setback in PhysicalUnits, or 0 if not found.

   Throws std::runtime_error if the file cannot be parsed.
   */
  static void parseDetectorDatGeometry( std::istream &detDatFile,
                                        float &diameter, float &setback );

  /** Converts between the fixed geometry types of EffGeometryType.

   A per-area (or per-mass) efficiency is the total-activity efficiency times the sources area (or mass),
   expressed in that types units, so:
   - From `FixedGeomTotalAct`, `quantity` is the area or mass of the source, as `to_type` needs.
   - To `FixedGeomTotalAct`, `quantity` is the area or mass this DRF is per.
   - Between `FixedGeomActPerCm2` and `FixedGeomActPerM2`, `quantity` is not used (but must still be valid).
   - Between a per-area and the per-mass type an exception is thrown, as that needs both the area and
     the mass; convert through `FixedGeomTotalAct` instead.

   @param quantity The surface area or mass (in units of PhysicalUnits), as described above.
          Will throw exception if value is less than or equal to zero.
   @param to_type The fixed geometry type to convert to.

   Throws exception if `this->m_geomType` or `to_type` is a far-field type.
   */
  std::shared_ptr<DetectorPeakResponse> convertFixedGeometryType( const double quantity,
                                                             const EffGeometryType to_type ) const;
  
  
  /** Converts how the efficiencies are interpreted from the current geometry type, to a far field detector.
   Efficiency coefficients, energy pair, or functional form will be translated to the intrinsic efficiency equivalent values, that will give the same
   
   This is useful if you read in a efficiency function using `fromEnergyEfficiencyCsv(...)` or `parseEccFile(...)`, but the efficiency in
   the file was actually an absolute efficiency at a given distance.
   
   @param detector_diameter The diameter of the detector
   @param distance The distance from the source to the detector face that the original coefficients give the efficiency is for.
   @param correct_for_air_atten When creating the intrinsic efficiency from the current efficiency, divide original efficiency by `(1-air_atten)`
   @returns A valid detector that can be used as a far-field detector.
   
   Throws exception if:
   - `*this` is not valid
   - Detector diameter or distance less than or equal to zero
   - Another error condition is encountered
   */
  std::shared_ptr<DetectorPeakResponse> reinterpretAsFarFieldAbsEfficiency( const double detector_diameter,
                                                                        const double distance,
                                                                        const bool correct_for_air_atten ) const;
  
  std::shared_ptr<DetectorPeakResponse> reinterpretAsFarFieldIntrinsicEfficiency( const double detector_diameter ) const;
  
  /** Discards diameter and distance information and sets efficiency type to `FixedGeomTotalAct` so the efficiencncies will be interpreted as this type.
   
   Throws exception if not valid, or type is not a fixed geometry.
   */
  std::shared_ptr<DetectorPeakResponse> reinterpretAsFixedGeom( const EffGeometryType to_type ) const;
  
  /**
   if form==kGadrasResolutionFcn then coefs must have 3 entries
   if form==kSqrtPolynomial then coefs must not be empty,
      and coefficients must have been fit for energy in MeV
   if form==kNumResolutionFnctForm then coefs must be empty
   */
  void setFwhmCoefficients( const std::vector<float> &coefs,
                            const ResolutionFnctForm form );

  /** As above, but also records the 1-sigma uncertainties of the coefficients.
   `uncerts` must be empty, or the same size as `coefs` (throws otherwise).
   */
  void setFwhmCoefficients( const std::vector<float> &coefs,
                            const ResolutionFnctForm form,
                            const std::vector<float> &uncerts );

  /** 1-sigma uncertainties of the FWHM coefficients; empty if unknown, otherwise the same size
   as #resolutionFcnCoefficients(). */
  const std::vector<float> &resolutionFcnUncertainties() const;
  
  /** Efficiency of a full energy detection event, per decay, for an on-axis point source at
   `distance` - the DRF's best answer.

   Identical to `efficiencyEval( energy, distance ).value`, so it honours any response
   attached to this DRF: a Monte-Carlo characterization (#ceeloResponse), or the EFFTRAN
   curve-transfer response CeeLoUtils::attachCurveTransferResponse gives a geometry-bearing DRF
   when it is imported (a GADRAS Detector.dat, an ANGLE file, ...) - not when a saved one is read
   back.  With no response attached this is the legacy flat-disk
   value - #flatDiskEfficiency - bit for bit.

   Note this is therefore NOT in general
   `fractionalSolidAngle(...) * farFieldIntrinsicEfficiency(energy)`: the intrinsic accessor
   stays on the frozen curve, so the two only coincide when no response is attached.  A
   caller that wants the flat-disk MODEL, rather than this DRF's best answer, must say so -
   see #flatDiskEfficiency.

   For a fixed-geometry DRF, `distance` is ignored and this returns
   `intrinsicEfficiencyEval( energy ).value` - i.e. #farFieldIntrinsicEfficiency, unless a response
   is attached, in which case it is that response's far-field view (as is its uncertainty).

   Energy and distance should be in units of SandiaDecay (e.g. keV=1.0).

   Will throw `std::runtime_exception` if this object has not been initialized.
   Above or below maximum energies of the efficiency will return upper or lower efficiencies, respectively.
   */
  double efficiency( const float energy, const double distance ) const;


  /** The flat-disk absolute efficiency: the geometric solid-angle fraction of a disk of
   #detectorDiameter at `distance` + #detectorSetback, times #farFieldIntrinsicEfficiency.

   This is what #efficiency computes, and it is deliberately blind to any attached
   #ceeloResponse.  Use it only where the flat-disk MODEL is what is wanted - not merely
   where a number is wanted: the Act/Shield fit's `PointEffModel::FlatDisk` branch, whose
   volumetric integrand is on the same model, and the results assembly that recovers a solid
   angle by dividing this by the intrinsic efficiency.  Everything else should call
   #efficiency.

   Will throw `std::runtime_exception` if this object has not been initialized.
   */
  double flatDiskEfficiency( const float energy, const double distance ) const;


  /** The crystal placement #efficiency actually models: with a #ceeloResponse attached, the
   response's active crystal face - CeeLoUtils::activeFaceRadius, recessed by
   CeeLoUtils::activeFaceSetback (the endcap layers plus the front dead layer); otherwise the stated
   #detectorDiameter and #detectorSetback.  Zero for a fixed-geometry DRF.

   A detector that has a response attached by InterSpec states these same values (see
   CeeLoUtils::restateOnActiveFace), but one saved before that, or edited since, need not - and the
   stated diameter and setback are what the legacy curve (#flatDiskEfficiency) was quoted against -
   so anything that splits an efficiency into "intrinsic x solid angle", or places a flat-disk
   approximation beside a response-modeled efficiency, must use these rather than the stated values.
   */
  double modeledCrystalDiameter() const;
  double modeledCrystalSetback() const;

  /** The fraction of gammas from an on-axis point source `distance` (PhysicalUnits) from the
   detector FACE that strike the modeled (active) crystal face: `fractionalSolidAngle( modeledCrystalDiameter(),
   distance + modeledCrystalSetback() )`.  1.0 for a fixed-geometry DRF.

   Pairs with #intrinsicEfficiencyEval, which quotes a response's intrinsic efficiency against the
   same active-face disk: the product is #efficiency exactly for a legacy DRF, and in the far field for
   a response-backed one.
   */
  double geometricEfficiency( const double distance ) const;

  /** The relative efficiency, in percent, by the IEEE 325 definition: the full-energy-peak
   efficiency for 1332.49 keV gammas from an on-axis Co-60 point source 25 cm from the detector
   face (#efficiency, so an attached #ceeloResponse is used), divided by 1.2E-3 - the value for a
   3x3 inch NaI(Tl) crystal - times 100.  This is the number vendor data sheets quote.

   Returns a negative value when it has no meaning: an invalid DRF, a fixed-geometry DRF, or one
   whose efficiency energy range (when stated) does not reach 1332 keV.
   */
  double relativeEfficiencyIeee325() const;


  /** The source distance a #CeeLoUtils::flatDiskSnapshotAt snapshot was built for, or a
   negative value for an ordinary DRF.

   A snapshot's curve reproduces its response's absolute efficiency at ONE distance; asking
   it for another silently re-extrapolates by the flat-disk solid-angle ratio, which is the
   approximation the snapshot exists to avoid.  #efficiency asserts on that misuse under
   PERFORM_DEVELOPER_CHECKS.  Not part of the DRF's value: not hashed and not serialized,
   since a snapshot is a transient that must never be stored.
   */
  double flatDiskSnapshotDistance() const;

  /** Sets (or clears, with a negative value) the snapshot distance above.  Intended for
   #CeeLoUtils::flatDiskSnapshotAt; nothing else should mark a DRF as a snapshot.
   */
  void setFlatDiskSnapshotDistance( const double distance );


  /** Returns the fraction of gamma rays, at the specified energy, striking the face of the detector,
   will result in a full-energy detection event.  Or for fixed-geometry efficiencies, returns the efficiency
   of a gamma to be detected, per bq of the source (or similar per unit area, if for a surface distribution).

   ALWAYS the legacy far-field efficiency curve, even when a #ceeloResponse is attached: this is the
   per-photon-crossing-the-face number the DRF was characterized with, and the quantity every
   serialization, export and DRF-editing path round-trips.  It is deliberately NOT kept in step with
   #efficiency, which dispatches through #efficiencyEval.  For the response's own view of the
   intrinsic efficiency, use #intrinsicEfficiencyEval.

   Will throw `std::runtime_exception` if this object has not been initialized.
   Above or below maximum energies of the efficiency will return upper or lower efficiencies, respectively.
   */
  float farFieldIntrinsicEfficiency( const float energy ) const;

  /** Returns a std::function that gives the far-field intrinsic efficiency as a
  function of energy.  Useful primarily for places when you don't want to have
  this class as a dependancy.
  Returns null function if not available.

  Note: unlike #farFieldIntrinsicEfficiency, this deliberately does NOT apply the
  #EffGeometryType::FarFieldAbsolute correction, matching historical behavior - so for a
  FarFieldAbsolute DRF the two disagree.  Kept as-is here; see the header note on
  #absoluteToIntrinsicMultiple.
  */
  std::function<float( float )> farFieldIntrinsicEfficiencyFcn() const;

  /** The (optional) uncertainty of the full-energy efficiency; may be nullptr.

   Note: the uncertainties are fractional (relative), so they are invariant
   under the energy-independent rescalings done by #convertFixedGeometryType
   and #reinterpretAsFarFieldIntrinsicEfficiency etc., and so are carried
   across those conversions unchanged.

   CAUTION - this is a STORE, not the answer.  A DRF can describe its efficiency in three places and
   its uncertainty in three, and which one is authoritative is decided per representation, once,
   here:

   | Quantity | Authoritative | The others are |
   |---|---|---|
   | efficiency value | an attached #ceeloResponse, else #efficiencyCurve | #measuredPoints are re-fit input and provenance, never a value source |
   | efficiency uncertainty | an attached #ceeloResponse, else - for a `kExpOfLogPowerSeries` curve - the coefficient covariance, else the node covariance (`DetectorEfficiencyCurve::fracCovariance` applies exactly this order) | the node covariance kept beside an equation is provenance / the fallback for the other representations |
   | geometry | an attached #ceeloResponse's descriptor, else #setGeometry's - none while #geometryDisabled | - |

   So **ask #efficiencyFracCovariance or the #EffEval queries for an uncertainty**; they honor the
   order above.  Reading this object directly gives you the node covariance only, which for an
   equation DRF is not what any fit uses, and for a response-bearing DRF is not what any query uses.
   (That mistake is what left the efficiency chart drawing a zero-width band while the activity fit
   was propagating several percent.)
   */
  std::shared_ptr<const DetectorEfficiencyUncert> efficiencyUncert() const;

  /** Sets the full-energy efficiency uncertainty; pass nullptr to clear.
   Recomputes hash value.
   */
  void setEfficiencyUncert( std::shared_ptr<const DetectorEfficiencyUncert> uncert );

  /** Fractional-efficiency-error covariance among `energies` (keV), row-major
   N*N; empty vector if no uncertainty information is available.

   When a CeeLo response is attached (see #ceeloResponse) the covariance is the
   response's, at the SAME far-field on-axis query #intrinsicEfficiencyEval
   uses (CeeLoUtils::farFieldSourcePosition), so its diagonal equals that
   evaluation's (sigma/value)^2.  It carries the anchor/grounding-fit
   covariance and per-node MC variance (data-derived) plus the response's
   model envelopes (regime floor, transfer envelope, ...) as fully correlated
   common modes; `model_part`, when given, receives the envelope-only matrix so
   the two kinds can be told apart (EffEval::sigmaModel is its per-query
   counterpart).  Use the (theta, distance) overload when the actual
   measurement geometry is known.

   Otherwise this is the curve's own `DetectorEfficiencyCurve::fracCovariance`,
   which picks - mutually exclusively, never summed - the stored fit-coefficient
   covariance for an equation, else the node-covariance path.  Either way it is
   all data-derived, so `model_part` comes back all zero.
   */
  std::vector<double> efficiencyFracCovariance( const std::vector<double> &energies,
                                                std::vector<double> *model_part = nullptr ) const;

  /** Same as above, but at the query geometry #fepEfficiencyEval takes (theta
   and phi in radians, distance from the detector face in PhysicalUnits): the
   response's uncertainty grows off-axis and close-in, and the diagonal equals
   that evaluation's (sigma/value)^2.  The legacy curve path ignores the
   geometry.
   */
  std::vector<double> efficiencyFracCovariance( const std::vector<double> &energies,
                                                const double theta,
                                                const double phi,
                                                const double distance,
                                                std::vector<double> *model_part = nullptr ) const;

  /** Whether an (optional) total-efficiency curve has been set - i.e., the
   probability an incident gamma deposits *any* energy in the detector, not
   just its full energy.  Useful for cascade-summing corrections.
   */
  bool hasTotalEfficiency() const;

  /** Whether cascade-summing corrections can be computed with this DRF: an
   explicit total-efficiency curve, OR an attached CeeLo response whose
   total-efficiency payload is actually characterized (#totalEfficiencyEval
   dispatches to it).

   A response is NOT enough on its own - an FEP-only characterization, or a
   curve transfer from a DRF that had no total curve, carries
   `ceelo::TotEffTier::NotCharacterized`, where eps_total refuses instead of
   returning a number.  Those DRFs answer false here.
   */
  bool hasAnyTotalEfficiencyInfo() const;

  /** Intrinsic total efficiency at `energy` (keV), dispatching to whichever
   total-efficiency source the DRF has: an explicit total-efficiency curve, or
   (backed out of) an attached CeeLo MC response evaluated far-field.  Returns
   0 when the DRF has no total-efficiency info - i.e. exactly when
   #hasAnyTotalEfficiencyInfo is false, which includes an FEP-only CeeLo
   response - rather than throwing like #totalIntrinsicEfficiency.  Used by the
   per-element cascade-summing correction, which needs an intrinsic
   (solid-angle-free) total efficiency for arbitrary source geometries.
   */
  float totalIntrinsicEfficiencyAny( const float energy ) const;

  /** For a fixed-geometry DRF computed for one specific source/shielding
   setup (see MakeFixedGeomResponse): the setup description, as an opaque XML
   blob owned by ShieldingSourceFitCalc (geometry type, distance, serialized
   ShieldingInfo list).  Empty when this DRF has no embedded setup.  The
   Act/Shield tool displays the setup read-only and refuses edits.
   */
  const std::string &fixedGeometrySetupXml() const;

  /** Sets (or clears, with an empty string) the embedded source-setup blob;
   recomputes the hash, like the other setters.
   */
  void setFixedGeometrySetupXml( const std::string &xml );

  /** The (optional) total-efficiency curve; may be nullptr. */
  std::shared_ptr<const DetectorEfficiencyCurve> totalEfficiencyCurve() const;

  /** Sets the total-efficiency curve; pass nullptr to clear.
   Recomputes hash value.
   */
  void setTotalEfficiencyCurve( std::shared_ptr<const DetectorEfficiencyCurve> curve );

  /** Returns the fraction of gammas, at the specified energy, striking the
   detector face, that deposit *any* energy in the detector (or for
   fixed-geometry DRFs, the probability per decay or similar - mirrors
   #farFieldIntrinsicEfficiency).

   Throws std::runtime_error if !hasTotalEfficiency().
   */
  float totalIntrinsicEfficiency( const float energy ) const;

  /** Probability of an emitted gamma, from a point source at `distance`, depositing any
   energy in the detector - the total-efficiency mirror of #efficiency, and like it equal to
   `totalEfficiencyEval( energy, 0, 0, distance ).value`, so it honours an attached
   #ceeloResponse's total-efficiency payload.

   Throws std::runtime_error when the DRF has neither a total-efficiency curve nor a CeeLo
   response (i.e. !#hasAnyTotalEfficiencyInfo).  Prefer #totalEfficiencyEval, which returns
   {0, 0, NeedsMc} instead of throwing, or #totalIntrinsicEfficiencyAny.
   */
  double totalEfficiency( const float energy, const double distance ) const;

  /** Provenance flag returned with every #EffEval query.

   Mirrors ceelo::ResponseFlag (same order, which is also severity order); for legacy
   (curve-only) DRFs only Ok, OutOfRangeClamped and NeedsMc (off-axis or
   missing-total-efficiency queries) can occur.
   */
  enum class EffFlag : int
  {
    Ok = 0,               //inside validated ranges
    GroundingExtrapolated,//inside the modeled (e.g., MC) energy range, but past the energies the
                          //  measured points correct the model over; that correction is held at
                          //  its value at the nearest measured energy
    OutOfRangeClamped,    //energy or angle outside the validated range; value clamped
    NearFieldUnmodeled,   //closer than the validated distance, no near-field model
    Shadowed,             //collimated detector, scatter/leak dominated; sigma inflated
    NeedsMc               //refuse-grade query; value is a guess - offer a bespoke MC run
  };//enum class EffFlag

  /** Short human-readable name of an #EffFlag value (e.g. "near-field
   unmodeled") - for calc logs, fit warnings, and error messages.
   */
  static const char *effFlagName( const EffFlag flag );

  /** The #EffFlag for a CeeLo response flag (the two enumerations mirror each other). */
  static EffFlag effFlagFromCeelo( const ceelo::ResponseFlag flag );

  /** A phrase for an #EffFlag aimed at a user reading a chart or a message, rather than the stable
   identifier #effFlagName gives (which batch JSON output and calc logs key on).
   */
  static const char *effFlagDescription( const EffFlag flag );

  /** An efficiency evaluation: {value, absolute 1-sigma uncertainty, flag}.

   `sigma` is the total.  `sigmaModel` is the part of it that comes from a CeeLo response's ad hoc
   model envelopes alone (ceelo::model_sigma - the regime floor, transfer envelope, near-field
   penalty, ...), as opposed to what the DRF's own data supports (fit covariance, MC statistics);
   always <= sigma, and 0 for a legacy curve, whose uncertainty is all data-derived.
   */
  struct EffEval
  {
    double value = 0.0;
    double sigma = 0.0;
    EffFlag flag = EffFlag::Ok;
    double sigmaModel = 0.0;
  };//struct EffEval

  /** The (optional) Monte-Carlo-parameterized detector response; may be
   nullptr.  When set, the #EffEval query functions and
   #efficiencyFracCovariance dispatch to it, and so do #efficiency and
   #totalEfficiency (through #efficiencyEval / #totalEfficiencyEval).

   The legacy efficiency curve is kept as the back-compat fallback/export, and
   #farFieldIntrinsicEfficiency / #totalIntrinsicEfficiency keep evaluating it
   bit-identically - they are the frozen half of the pair.  #flatDiskEfficiency
   is the explicit opt-out for a caller that needs the flat-disk model itself.
   */
  std::shared_ptr<const ceelo::DetectorResponse> ceeloResponse() const;

  /** Sets (or clears, with nullptr) the Monte-Carlo-parameterized response.
   Recomputes hash value.

   Clearing one adopts its descriptor as #geometry when no geometry was stated separately, so
   putting a detector back on the flat-disk model does not make it forget what it physically is.
   Neither clearing nor attaching one changes #geometryDisabled.

   The #efficiencyMultiple goes with the response: attaching one adopts its scale (a response is
   created already carrying the multiple of the detector it describes - see #efficiencyMultiple),
   and clearing one keeps the scale it had.
   */
  void setCeeloResponse( std::shared_ptr<const ceelo::DetectorResponse> response );

  /** The efficiency scalar multiple: every efficiency this DRF reports - FEP and total, intrinsic
   and absolute, at any position - is this times that of the ONE detector element its efficiency
   curves, geometry and response describe.  Either the number of identical elements whose events go
   into one spectrum, with one live time (4 for an H3D M400's 2x2 CZT array characterized as one
   crystal; GADRAS's Detector.dat parameter 18), or an empirical scale.  1.0 for nearly every DRF -
   including detectors recorded as separate spectra (e.g. a portal's eight panels under their own
   detector names): summing those adds their live times too, so the sum's counts per live second,
   and so its efficiency, are already one detector's.

   Stored in exactly one place: an attached #ceeloResponse's `efficiency_scale`, else
   #m_efficiencyMultiple - never both.  So the stored curves are per element, while measured points
   (#measuredPoints) and everything this class evaluates are the whole detector; a producer making
   a response from this DRF is given the multiple (CeeLoUtils::makeTransferResponse,
   ceelo::GenerationOptions::efficiency_scale) and fits against whole-detector efficiencies.
   */
  double efficiencyMultiple() const;

  /** Sets #efficiencyMultiple; must be finite and > 0 (throws std::invalid_argument otherwise).
   With a response attached, replaces it with a copy carrying the new scale - which rescales a
   response grounded to measured points away from them, so set this before characterizing.
   Recomputes the hash.
   */
  void setEfficiencyMultiple( const double multiple );

  /** This detectors physical geometry - shape, crystal dimensions and material,
   dead layer, endcap layers, collimator - or nullptr when it is not known.

   A DRF can know its geometry without having been characterized: a GADRAS
   `Detector.dat` or an ANGLE model states the shape, and the efficiency may
   arrive separately (or never).  Before this existed the descriptor had to be
   threaded alongside the DRF as a separate argument through every import path,
   and was silently dropped whenever a flow did not walk straight into the
   Monte-Carlo tool - which is how a LaBr detector came back as NaI.

   When a #ceeloResponse is attached, ITS descriptor is authoritative and is
   what this returns: a generated response cannot be re-pointed at a different
   geometry than the one it was ray-traced for.

   nullptr while switched off (#geometryDisabled), so nothing models the efficiency through a
   geometry the user turned off - without having to know the flag exists.  #storedGeometry has it
   regardless.
   */
  std::shared_ptr<const ceelo::GeometryDescriptor> geometry() const;

  /** The geometry whether or not it is switched off - what #geometry returns when it is not.  Only
   for code that shows or edits the shape itself (the Modify editor's geometry form); anything that
   uses it for an efficiency asks #geometry.
   */
  std::shared_ptr<const ceelo::GeometryDescriptor> storedGeometry() const;

  /** Whether the stated geometry is switched off - what choosing "Flat Disk" in "Modify Detector
   Response" records.  The geometry is kept (and serialized), so the detector can be switched back
   without re-entering it, but #geometry returns nullptr: the detector is a flat disk everywhere.
   Only in effect while a geometry is stored and no #ceeloResponse is attached (a response IS the
   geometry being modeled).
   */
  bool geometryDisabled() const;

  /** Switches the stated geometry off (true) or back on; see #geometryDisabled.

   Serialized and hashed only while it is in effect, so every existing DRF keeps both its bytes and
   its hash.  Recomputes hash value.
   */
  void setGeometryDisabled( const bool disabled );

  /** Sets (or clears, with nullptr) the physical geometry.  Always stored (and serialized), but
   shadowed by an attached #ceeloResponse's own descriptor for as long as one is attached - so this
   is what the detector falls back to when the response is detached.

   Folded into the hash only when no response is attached (the response's content hash covers its
   descriptor), so attaching a response does not change the identity a stored DRF already has.
   It does have to be in the hash otherwise: the "Previous" detectors in the user database are
   keyed on it, and only a new hash gets a new row, so a detector that gains a geometry must not
   collapse onto its geometry-less ancestor's row and silently keep the old contents.  Legacy DRFs
   with no geometry keep their historical hash values.

   The one exception to the shadowing is an imported efficiency grid (#hasImportedGrid): its response
   stays on the geometry it was imported with, while this may be the user's fuller description of
   the detector (e.g., with the bore a DETECTOR.txt cannot state) - see #monteCarloGeometry.  It is
   then hashed whenever it differs from the imported geometry.
   */
  void setGeometry( std::shared_ptr<const ceelo::GeometryDescriptor> geometry );

  /** Whether the attached response is an imported efficiency grid (DetEffG2kPar::isGridResponse): a
   detector-characterization file's tabulated full-energy-peak efficiency, tied to the geometry it
   was imported with.  It may additionally carry a Monte-Carlo total efficiency.
   */
  bool hasImportedGrid() const;

  /** The geometry Monte-Carlo runs (total efficiency, fixed-geometry scenes) use, and that the
   geometry editor shows: #storedGeometry, except for an #hasImportedGrid DRF with a geometry set
   through #setGeometry, which may have been edited away from the imported one.
   */
  std::shared_ptr<const ceelo::GeometryDescriptor> monteCarloGeometry() const;

  /** Whether an #hasImportedGrid DRF's #monteCarloGeometry differs from the geometry it was imported
   with (the grid response's own descriptor, which never changes).
   */
  bool geometryModifiedFromImport() const;

  /** The (optional) raw measured efficiency points this DRF was
   characterized from; may be nullptr.  Kept for provenance and for grounding
   a Monte-Carlo-parameterized response (which must use the raw points, not a
   fitted curve).
   */
  std::shared_ptr<const MeasuredDrfPoints> measuredPoints() const;

  /** Sets (or clears, with nullptr) the raw measured efficiency points.
   Recomputes hash value.
   */
  void setMeasuredPoints( std::shared_ptr<const MeasuredDrfPoints> points );

  /** #farFieldIntrinsicEfficiency with 1-sigma uncertainty and provenance flag.

   Legacy path: value is bit-identical to #farFieldIntrinsicEfficiency, sigma from
   #efficiencyUncert (0 if none).  With a ceelo response: derived from the
   parameterized far-field on-axis response.
   */
  EffEval intrinsicEfficiencyEval( const float energy ) const;

  /** #efficiency (on-axis point source at `distance`, PhysicalUnits) with
   uncertainty and flag.  For fixed-geometry DRFs distance is ignored.
   */
  EffEval efficiencyEval( const float energy, const double distance ) const;

  /** Absolute full-energy-peak efficiency of a point source at polar angle
   `theta` (radians, from the detector axis), azimuth `phi` (radians; only
   meaningful for non-axially-symmetric detectors), and `distance`
   (PhysicalUnits, from the detector FACE - InterSpec's one distance convention; the CeeLo
   response's own reference-point setting is never consulted, see
   CeeLoUtils::sourcePositionFromFace).

   With a ceelo response this is the full off-axis/near-field evaluation.
   Legacy path: the theta-blind on-axis value, flagged NeedsMc when theta is
   meaningfully off-axis (the legacy curve cannot model it).
   */
  EffEval fepEfficiencyEval( const float energy, const double theta,
                             const double phi, const double distance ) const;

  /** An opaque, reusable ray set for one source position - see #apertureQuadrature. */
  struct PositionedQuadrature;

  /** The traced ray set (CeeLo's "aperture quadrature") for a point source at (`theta`, `phi`,
   `distance` from the face).  Tracing it is most of the cost of a Monte-Carlo-backed efficiency
   query (~0.2-0.7 ms for a 2048-ray response, against ~10-30 us per energy once traced), and it
   depends only on the source position, never on energy.

   Every query already reuses the ray sets this DRF traced at its most recent few positions (see
   #m_ceeloCache), so this is only needed to hold on to one for longer: a caller sweeping many
   energies over several positions, more than that cache keeps, hands the one it got here to the
   #fepEfficiencyEval overload below.  Bit-identical either way.

   Returns nullptr when there is nothing to reuse (no ceelo response, or fixed geometry); the
   overload then simply evaluates as usual, so callers need no special case.
   */
  std::shared_ptr<const PositionedQuadrature> apertureQuadrature( const double theta,
                                    const double phi, const double distance ) const;

  /** #fepEfficiencyEval reusing a quadrature from #apertureQuadrature.

   `quadrature` must have been built for the SAME (theta, phi, distance) - a mismatch silently
   answers for the position the quadrature was traced at (checked under
   PERFORM_DEVELOPER_CHECKS).  A null `quadrature` is exactly the plain overload.
   */
  EffEval fepEfficiencyEval( const float energy, const double theta,
                             const double phi, const double distance,
                             const std::shared_ptr<const PositionedQuadrature> &quadrature ) const;

  /** Like #fepEfficiencyEval, but the probability of depositing *any* energy
   (for cascade-summing corrections).

   An attached #ceeloResponse that characterizes a total gives it.  One that does not (an FEP-only
   characterization, e.g. an imported grid) gives its own full-energy efficiency at the query
   position times #curveTotalToPeak, when the DRF has a total-efficiency curve and is not
   fixed-geometry (whose curves are the answer) - so the total
   follows the same near-field and off-axis geometry as the full-energy efficiency.  With no
   response, the legacy flat disk: #m_totalEfficiency times the solid angle.  Otherwise
   {0, 0, NeedsMc}.
   */
  EffEval totalEfficiencyEval( const float energy, const double theta,
                               const double phi, const double distance ) const;

  /** The far-field total-to-peak ratio of this DRF's own curves: #totalIntrinsicEfficiency over
   #farFieldIntrinsicEfficiency (both quoted on the same disk, so the ratio does not depend on
   which), at least one.  What a response that characterizes no total of its own has its
   full-energy efficiency scaled by (see #totalEfficiencyEval).  Zero without a total-efficiency
   curve, or where either curve is not positive.
   */
  double curveTotalToPeak( const float energy ) const;

  /** Gives the fraction of gammas or x-rays from a point source that would strike the detector crystal.
   
   @param detector_diameter The diameter of the detector, in units of PhysicalUnits.
   @param observation_distance The distance from the face of the detector, to the point source.
          if the detector has a setback, you should add this to the distance of the detector face to
          the point source
   
   Note: For a detector diameter of 5cm, you might start running into numerical accuracy
   issues for distances around 100 km.
   */
  static double fractionalSolidAngle( const double detector_diameter,
                                     const double observation_distance ) noexcept;

  /** Returns approximate fraction of gammas or x-rays from a extended disk-source, that would strike
   the detector crystal.
 
   @param detector_diameter The diameter of the detector, in units of PhysicalUnits.
   @param observation_distance The distance from the face of the detector, to the point source.
          if the detector has a setback, you should add this to the distance of the detector face to
          the point source
   @param source_radius The radius of the flat, round plane, source, in units of PhysicalUnits.
   
   Note: Source is assumed to be flat round plane.
   Note: see pg 119 in Knoll for details on approximation used.
   */
  static double fractionalSolidAngle( const double detector_diameter,
                                     const double observation_distance,
                                     const double source_radius );


  //peakResolutionFWHM(...): returns the full width at half max of the detector.
  //  If the m_resolutionCoeffs are not defined, an exception is thrown.
  float peakResolutionFWHM( const float energy ) const;
  static float peakResolutionFWHM( float energy,
                                   ResolutionFnctForm fcnFrm,
                                   const std::vector<float> &pars );

  /** The FWHM functional forms, evaluated for a generic scalar type `T` (double, or a
   `ceres::Jet<>` for automatic differentiation) with parameters of type `ParT` (float, double,
   or `T`).  The single implementation behind the float overload above and the fitters.

   Energy is clamped to >= 10 keV.  Where the raw form would take the square root of a negative
   number (an optimizer trial outside the physical region) a smooth, strictly positive C1
   continuation is used instead of returning NaN, so a gradient-based fit is never stranded.

   Throws std::runtime_error if `num_pars` doesnt match the form.
   */
  template<typename T, typename ParT>
  static T peakResolutionFWHM( T energy, const ResolutionFnctForm fcnFrm,
                               const ParT * const pars, const size_t num_pars );

  /** Smooth stand-in for `max(value, floor)`: equals `value` (value and derivative) at and above
   `floor`, stays strictly positive below it, and tends to zero as `value` -> -infinity. */
  template<typename T>
  static T positive_c1_continuation( const T &value, const double floor );

  /** Smooth stand-in for `min(value, upper)`: exact below `upper/2`, C1 at the join, and
   monotonically approaches (never reaches) `upper` above it. */
  template<typename T>
  static T upper_c1_continuation( const T &value, const T &upper );

  
  //peakResolutionSigma(...): returns the resolution sigma of the detector,
  //  that is FWHM/2.35482.
  //  If the m_resolutionCoeffs are not defined, an exception is thrown.
  float peakResolutionSigma( const float energy ) const;
  static float peakResolutionSigma( const float energy,
                                    ResolutionFnctForm fcnFrm,
                                    const std::vector<float> &pars );

  
  //javaScriptFwhmFunction(): returns a JavaScript function string that computes
  //  the FWHM for this detector as a function of energy.
  //  Throws std::runtime_error if the detector does not have resolution info.
  std::string javaScriptFwhmFunction() const;
  
  //javaScriptFwhmFunction(...): static function that returns a JavaScript function
  //  string that computes the FWHM given coefficients and resolution function form.
  //  Throws std::runtime_error if coefficients are invalid for the given form.
  static std::string javaScriptFwhmFunction( const std::vector<float> &coeffs,
                                             const ResolutionFnctForm form );

  
  //Simple accessors
  float detectorDiameter() const;
  double absoluteEfficiencyDistance() const;

  /** Whether this DRF states any efficiency uncertainty of its own - a non-zero entry in any of the
   three stores (the coefficient covariance, the node covariance, or the measured points' sigmas).

   The distinction that needs it: a DRF can REPORT an uncertainty while stating none, because
   `CeeLoUtils::sm_default_anchor_frac_sigma` supplies a flat 5% to the curve-transfer response
   attached to any geometry-bearing DRF at load.  That number arrives in the data-derived slot of the
   response's budget, so it is indistinguishable there from a measurement - and every surface that
   splits "from its own data" from "model envelope" has to say which it is looking at.  An all-zero
   covariance counts as stating nothing: it is a claim of perfect knowledge that nothing propagates.

   TODO: two misclassifications.  A curve sampled from a response (CeeLoUtils::flatDiskSnapshotAt,
   setLegacyEfficiencyFromResponse) carries the response's total sigma, so it "states" even an
   assumed 5% - ask the original DRF instead.  And a Monte-Carlo response generated from a DRF that
   states none leaves this false, so its real MC statistics (~0.3%) are treated as assumed.
   */
  bool statesOwnEfficiencyUncert() const;

  /** Whether the air attenuation between the source and the detector is divided back out when a
   `FarFieldAbsolute` efficiency is used at a distance other than the one it was measured at; only
   meaningful for that geometry type.  See #efficiency.
   */
  bool absEffCorrectForAirAtten() const;

  /** Sets #absEffCorrectForAirAtten; recomputes the hash. */
  void setAbsEffCorrectForAirAtten( const bool correct );

  const std::string &efficiencyFormula() const;
  const std::string &name() const;
  const std::string &description() const;
  DrfSource drfSource() const;
  
  /** Prints detector parameterization to stdout for hardcoding purposes.
   Prints out all the key parameters needed to recreate this detector response function
   programmatically, including efficiency coefficients, FWHM coefficients, detector size, etc.
   */
  void printDetectorParameterizationToStdout() const;
  
  /** Static factory methods for common detector types with lazy initialization and caching.
   These methods return const shared_ptrs to pre-configured detector response functions
   for commonly used detector types. Thread-safe with single initialization.
   */
  static std::shared_ptr<const DetectorPeakResponse> getGenericHPGeDetector();
  static std::shared_ptr<const DetectorPeakResponse> getGenericNaIDetector();
  static std::shared_ptr<const DetectorPeakResponse> getGenericLaBrDetector();
  static std::shared_ptr<const DetectorPeakResponse> getGenericCZTGeneralDetector();
  static std::shared_ptr<const DetectorPeakResponse> getGenericCZTGoodDetector();
  
  float efficiencyEnergyUnits() const;
  
  //Simple setters (all recompute hash value)
  void setName( const std::string &name );
  void setDescription( const std::string &descrip );
  
  /** Throws exception if this is a fixed geometry detector, or if diameter is negative or zero. Recomputes hash. */
  void setDetectorDiameter( const float diameter );

  /** Re-quotes the stored curves against another reference disk without changing any far-field
   efficiency: the full-energy intrinsic curve (and any total-efficiency curve) is multiplied by
   (current diameter / @p diameter)^2, and the stated diameter and setback become @p diameter and
   @p setback (both PhysicalUnits).  Since the curves are per photon crossing the disk, and the
   flat-disk model multiplies them back by that disk's solid angle, the far-field absolute
   efficiency - and anything an attached response answers - is unchanged; only the near-field
   flat-disk shape follows the new disk.  A FarFieldAbsolute curve is left as it is (it is the
   measurement); only the disk changes, so the efficiency at its measured distance stays exact - and
   the total-efficiency curve (intrinsic, for either) is re-quoted so it does too, which keeps the
   peak-to-total at every distance.

   A formula curve is rewritten as "factor*(formula)", so the factor survives serialization.  The
   (fractional) uncertainties and the measured points are unaffected.  Use
   CeeLoUtils::restateOnActiveFace to put a geometry-modeled detector on its active crystal face.

   Throws std::runtime_error unless this is a valid far-field (intrinsic or absolute) DRF with a
   positive diameter, or for a non-positive @p diameter or negative @p setback.  Recomputes the hash.
   */
  void restateReferenceDisk( const double diameter, const double setback );

  /** Throws exception if this is not a FarFieldAbsolute detector, or if diameter is negative or zero. Recomputes hash. */
  void setAbsoluteEfficiencyDistance( const double distance );

  //Search for: setFwhmCoefficients, fromGadrasDirectory, fromGadrasDefinition, setIntrinsicEfficiencyFormula, fromEnergyEfficiencyCsv, fromExpOfLogPowerSeries
  //  And maybe consider making them take a DrfSource argument
  void setDrfSource( const DrfSource source );
  
  /** Sets the energy range the DRF is valid over; currently not enforced or
      indicated anywhere in InterSpec, but may be in the future.
   */
  void setEnergyRange( const double lower, const double upper );
  
  /** The upper energy (in keV) the DRF is valid to.
   
   By default, if not known, this and upperEnergy will be 0.0.
   
   Note: this limit is not currently enforced/used anywhere in InterSpec.
   */
  double lowerEnergy() const;
  
  /** The upper energy (in keV) the DRF is good to.
   
   By default, if not known, this and lowerEnergy will be 0.0.
   
   Note: this limit is not currently enforced/used anywhere in InterSpec.
   */
  double upperEnergy() const;
  
  /** Returns if this DRF is for a fixed geometry; i.e., not #EffGeometryType::FarField.
    */
  bool isFixedGeometry() const;
  
  /** Returns geometry type that the efficiency curve represents. */
  EffGeometryType geometryType() const;
  
  /** The distance the detector crystal is setback from the face of the detector.
   
   Must be zero, or a positive number.
   */
  void setDetectorSetback( const double distance );

  /** The setback distance of the detector.
   Distances are usually given from the face of the detector, to the item of interest,
   however, there is typically a small distance between the face of the detector, and
   the detection element surface - this is the setback distance.
   */
  double detectorSetback() const;
  
  /** Updated the #m_lastUsedUtc member variable to current time.  Does not
      save to database.
   */
  void updateLastUsedTimeToNow();

  /** Seconds since the epoch (UTC) the DRF was created / last used; zero if unknown.  Parsers stamp
   both with the time they ran, so only values read back from the database (or a DRF XML) say
   anything about the user's history.
   */
  int64_t createdUtc() const;
  int64_t lastUsedUtc() const;

  //Some temporary accessors for debugging 2019050
  ResolutionFnctForm resolutionFcnType() const { return m_resolutionForm; }
  const std::vector<float> &resolutionFcnCoefficients() const { return m_resolutionCoeffs; }
  EfficiencyFnctForm efficiencyFcnType() const;
  const std::vector<float> &efficiencyExpOfLogsCoeffs() const;

  /** The full-energy efficiency curve (energy units, representation, and any
   uncertainty); always non-null.  See #m_efficiency.
   */
  std::shared_ptr<const DetectorEfficiencyCurve> efficiencyCurve() const;

  /** Generate JSON data for JavaScript detector response */
  std::string toJSON() const;

  /** Generate JSON data for JavaScript detector response with custom energy range */
  std::string toJSON(float minEnergy, float maxEnergy) const;

  /** Samples the (Monte-Carlo / transfer parameterized) angular response for
   the DrfChart visualization: absolute full-energy-peak efficiency vs energy
   at a set of source angles, for a source at `distance` (in PhysicalUnits).

   Returns "null" when the DRF has no #ceeloResponse (a legacy curve has no
   angular information to show).  Otherwise a JSON object:
   \code
     { "distanceCm": d, "detectorDiameter": diam_cm,
       "onAxisSolidAngleFraction": f,  // absolute = intrinsic * f (on-axis)
       "minDistanceCm": floor,         // validity floor; below it, flagged
       "angles": [ { "thetaDeg": t,
                     "worstFlag": "ok|near-field unmodeled|...",
                     "pairs": [ {"energy":E,"eff":a,"sigma":s,"flagged":b}, ... ] },
                   ... ] }
   \endcode
   `eff` is absolute (per emitted gamma); the client divides by
   `onAxisSolidAngleFraction` for the intrinsic view.  Uses the reference-point
   / units conventions of #fepEfficiencyEval.
   */
  std::string responseAngleSeriesJSON( const double distance ) const;
  
  
  //Some methods to fit detector resolution from data.
  //    Only kinda tested as of 20130428
  typedef std::shared_ptr<const std::deque< std::shared_ptr<const PeakDef> > > PeakInput_t;
  
  
  //fitResolution(...): performs a fit to the passed in peaks, and assigns the
  //  found coeffficients to this DetectorPeakResponse.  Note that this funtion
  //  may iterately discard outlier peaks, who contribute more than 2.5 times
  //  the mean per-peak contribution, down to a minum of 80% of previous peaks,
  //  or a minum of 5 peaks; currently a max of one iteration will be performed,
  //  but this may be changed in the future.
  //  The provided Measurement should be same one used to fit the peaks for.
  //Re-computes hash as well.
  //Throws exception on error or failure.
  void fitResolution( PeakInput_t peaks,
                      const std::shared_ptr<const SpecUtils::Measurement> meas,
                      const ResolutionFnctForm fnctnlForm );
  
  //expOfLogPowerSeriesEfficiency(...): evalutaes absolute efficiency for
  // coefficients of the form:
  //  x=log(energy);  //natural log of energy in keV
  //  abs_eff = exp(coefs[0]+coefs[1]*x+coefs[2]*x^2+coefs[3]*x^3+coefs[4]*x^4+...)
  //It is expected energy is in the same units (e.g. keV, MeV, etc) as the coefs
  static float expOfLogPowerSeriesEfficiency( const float energy,
                                              const std::vector<float> &coefs );

  /** 1-sigma uncertainty of #expOfLogPowerSeriesEfficiency at `energy` (same units as the
   coefficients), linearly propagated from the coefficients' row-major covariance:
   d(eff)/d(c_i) = eff*log(energy)^i.  Negative when it can't be computed (no or mis-sized
   covariance, a non-positive energy, or a non-finite or negative variance).

   The covariance may be of the same curve with its energies divided by `covEnergy`; see
   #MakeDrfFit::EffFitResult::covRowMajor. */
  static double expOfLogPowerSeriesEfficiencyUncert( const float energy,
                                                     const std::vector<float> &coefs,
                                                     const std::vector<double> &covariance,
                                                     const double covEnergy );

  /** The exp-of-log-power-series efficiency for a generic scalar type `T` (double, or a
   `ceres::Jet<>`) with coefficients of type `ParT`; evaluated by Horner's rule in log(energy).
   The exponent is smoothly capped (see #upper_c1_continuation) so an optimizer trial cannot
   overflow.  Returns 0 for no coefficients. */
  template<typename T, typename ParT>
  static T expOfLogPowerSeriesEfficiency( const T &energy, const ParT * const coefs,
                                          const size_t num_coefs );
  
  
  void toXml( ::rapidxml::xml_node<char> *parent,
              ::rapidxml::xml_document<char> *doc ) const;
  void fromXml( const ::rapidxml::xml_node<char> *parent );

  /** Serializes the full-energy efficiency uncertainty, #m_totalEfficiency, geometry, and
   #m_peakFitDetPrefs (among others) into a compact `<DrfExtra>` XML string, for database
   persistence (the `m_drfExtra` column); returns an empty string when none are set.
   Future optional additions (detector geometry, angular response) should go
   into this same column, avoiding further schema changes.
   */
  std::string drfExtraToXmlString() const;

  /** Inverse of #drfExtraToXmlString; tolerant of an empty or unparsable
   string (clears the relevant fields, does not throw).

   A part that this version of InterSpec can not read is left out, but #drfExtraToXmlString will still write it, as long as
   the detector isnt changed.  If the #efficiencyMultiple can not be read, #isValid will be false.
   */
  void setDrfExtraFromXmlString( const std::string &xml );

#if( PERFORM_DEVELOPER_CHECKS )
  //equalEnough(...): tests whether the passed in Measurement objects are
  //  equal, for most intents and purposes.  Allows some small numerical
  //  rounding to occur.
  //Throws an std::exception with a brief explanaition when an issue is found.
  static void equalEnough( const DetectorPeakResponse &lhs,
                           const DetectorPeakResponse &rhs );
#endif

public:
  struct EnergyEfficiencyPair
  {
    float energy;
    float efficiency;
    bool operator<( const EnergyEfficiencyPair &rhs ) const
    { return energy < rhs.energy; }
    bool operator<( const float rhs ) const
    { return energy < rhs; }
    bool operator==( const EnergyEfficiencyPair &rhs ) const
    { return energy==rhs.energy && efficiency==rhs.efficiency; }
  };//struct EnergyEfficiencyPair

  /** Whether two efficiency-curve energies are close enough to be the same point
   (~1e-5 relative).  Duplicate energies must be collapsed before an efficiency curve
   is built, since #akimaInterpolate and its slope helper divide by the gaps between
   neighboring points - a zero gap gives a NaN efficiency.
   */
  static bool nearlySameEnergy( const float lhs, const float rhs );

  /** Throws std::runtime_error, with a message for the user, if any efficiency is too high to be the fraction of the gammas
   that is detected.  Efficiencies per area or mass of the source can have any value.
   */
  static void checkEfficiencyValues( const std::vector<EnergyEfficiencyPair> &pairs,
                                     const EffGeometryType geometry_type );

  /** Out-of-line helpers used by the (templated) #persist to marshal the
   #m_efficiency representation to/from the frozen database columns - kept
   out of the template so it only needs the forward-declared curve type.
   (Declared after #EnergyEfficiencyPair since they use it.)
   */
  void efficiencyToDbFields( EfficiencyFnctForm &form, float &energyUnits,
                             std::vector<EnergyEfficiencyPair> &pairs,
                             std::string &formula,
                             std::vector<float> &coefs,
                             std::vector<float> &coefUncerts ) const;

  /** The numbers in a text column of the database, exactly as they were written (see #saveFloatVectorToDB); for text
   that has something else in it, the ones before that. */
  static std::vector<float> floatsFromDbText( const std::string &text );

  /** The same numbers, for ones that are used as doubles: the double that #doubleToDbText wrote, or if there are only digits
   for a float, as in rows of released versions, that float. */
  static std::vector<double> doublesFromDbText( const std::string &text );

  /** The text for a number that is used as a double, but which other versions of InterSpec read as a float; it has more digits
   than a float needs only if the number is not a float. */
  static std::string doubleToDbText( const double value );

  /** Builds #m_efficiency (representation only; preserves any current rich
   uncertainty) from the marshalled database fields; tolerant of a bad
   formula (yields an invalid efficiency, matching legacy behavior).
   */
  void setEfficiencyFromDbFields( const EfficiencyFnctForm form, const float energyUnits,
                                  const std::vector<EnergyEfficiencyPair> &pairs,
                                  const std::string &formula,
                                  const std::vector<float> &coefs,
                                  const std::vector<float> &coefUncerts );

  //Returns the energy efficiency pairs
  const std::vector<EnergyEfficiencyPair> &getEnergyEfficiencyPair() const;

  static float akimaInterpolate( const float energy,
                                const std::vector<EnergyEfficiencyPair> &xy );

  //20190525: Why is m_user a raw index, and not a Wt::Dbo::ptr<InterSpecUser>?
  //          Maybe for database upgrade so Wt::Dbo doesnt need a reference to
  //          InterSpecUser?
  int m_user;
  
protected:
  /** The shared body of #fromGadrasDefinition and #fromGadrasDatOnly.

   @param efficiencyCsv The Efficiency.csv to take the efficiency curve from, or
          null for a Detector.dat on its own - in which case the crystal diameter
          is still recorded but no efficiency is set.
   */
  void applyGadrasDat( const GadrasDetectorDat &dat, std::istream *efficiencyCsv );

  void computeHash();

  /** The value #computeHash stores, as if #m_efficiencySource were `source`: #legacyHashValue for a
   detector InterSpec v1.0.14 could have stored, #stableHashValue for one with anything newer. */
  uint64_t computeHashValue( const DrfSource source ) const;

  /** True if the detector has content the v1.0.14 hash did not cover (FWHM uncertainties, an efficiency
   uncertainty or total efficiency, measured points, a CeeLo response or geometry, a fixed-geometry
   setup, an efficiency multiple). */
  bool hasContentNewerThanV1014() const;

  /** The v1.0.14 hash, through boost::hash_combine - frozen, as users' databases hold it. */
  uint64_t legacyHashValue( const DrfSource source ) const;

  /** A hash of all the content through ceelo::ContentHasher, so the same on every platform. */
  uint64_t stableHashValue( const DrfSource source ) const;
  
protected:
  /** Returns the multiplication factor to convert from absolute to intrinsic efficiency.

   This function computes the factor to multiply absolute efficiency by to get intrinsic efficiency.
   The factor includes:
   - Geometric correction: 1 / fractionalSolidAngle(m_detectorDiameter, m_absoluteEfficiencyDistance
     + m_detectorSetback) - the distance is to the detector face, the crystal a setback behind it
   - Air attenuation correction (if m_absEffCorrectForAirAtten is true): 1 / exp(-μ·distance)

   @param energy Energy in keV (with PhysicalUnits)
   @returns Multiplication factor. Returns 1.0 if m_geomType != EffGeometryType::FarFieldAbsolute
   */
  float absoluteToIntrinsicMultiple( const float energy ) const;

  std::string m_name;
  std::string m_description;

  //m_detectorDiameter: assumes a round detector face, if other shape you will
  //  need to find the equivalent diameter for the face surface area of
  //  detector
  float m_detectorDiameter;

  /** Distance from the external face of the detector to the surface of the
   active detector element, in PhysicalUnits.  Must be >= 0.0.
   Default is 0.0 (no setback).
   */
  double m_detectorSetback;

  ResolutionFnctForm m_resolutionForm;
  std::vector<float> m_resolutionCoeffs;
  /** Valid only if same size as m_resolutionCoeffs. */
  std::vector<float> m_resolutionUncerts;

  DrfSource m_efficiencySource;

  /** The full-energy (intrinsic) efficiency curve - the energy units, the
   functional representation (energy/efficiency pairs, formula, or
   exp-of-log-power-series with optional per-coefficient uncertainties), and
   the optional rich uncertainty all live here.

   Held as shared_ptr<const ...> with copy-on-write semantics (like
   #m_peakFitDetPrefs / #m_totalEfficiency): always non-null; mutating
   accessors build a fresh curve and reassign, so copies of a
   DetectorPeakResponse safely share the immutable curve.

   The FarFieldAbsolute absolute-to-intrinsic and solid-angle corrections are
   NOT baked into the curve; they are applied by #farFieldIntrinsicEfficiency /
   #efficiency.
   */
  std::shared_ptr<const DetectorEfficiencyCurve> m_efficiency;
  
  //In order to keep track of lineage and uniqueness of detectors, we will use
  //  hash values.  All non-serialization related non-const member functions
  //  should recompute the m_hash value when/if it makes any changes to the
  //  detector.
  uint64_t m_hash;
  
  //The m_parentHash is supposed to help track lineage of the detector.  If
  //  retrieve a detector from a database or spectrum file, and then alter and
  //  use it, you should set m_parentHash to the original value of m_hash you
  //  loaded the detector from.  This is not managed in this class; you must
  //  do this.
  //  (we may work out a better system once we actually implement modifying
  //   detectors in InterSpec)
  uint64_t m_parentHash;
  
  /** Bit flags for various DRF properties.

   20230917: now used when serializing to DB, to denote if `m_fixedGeometry` is true.
   20231011: updated from boolean `m_fixedGeometry`, to cover `m_geomType`
   20251130: bit 60 now used for m_absEffCorrectForAirAtten (FarFieldAbsolute geometry type)

   Bit 60 (0x1000000000000000): m_absEffCorrectForAirAtten - whether to correct for air
                                 attenuation when converting from absolute to intrinsic
                                 efficiency (FarFieldAbsolute only)
   */
  uint64_t m_flags;
  
  /** The lower energy (in keV) the DRF is good to; not (currently) enforced
   anywhere in InterSpec, but is good to know.
   */
  double m_lowerEnergy;
  
  /** The upper energy (in keV) the DRF is good to; not (currently) enforced
   anywhere in InterSpec, but is good to know.
   */
  double m_upperEnergy;
  
  /** Time when DRF was created. */
  int64_t m_createdUtc;
  
  /** Last time the DRF was used. */
  int64_t m_lastUsedUtc;
  
  /** Sets the geometry type this DRF describes.

   Default is far-field, but may also be one of the fixed-geometry types.
   */
  EffGeometryType m_geomType;

  /** Distance (in cm) at which absolute efficiency was measured.

   Only valid when m_geomType == EffGeometryType::FarFieldAbsolute.
   When >= 0, intrinsic efficiency evaluation functions will divide out
   the solid angle effect for this distance.

   Stored as the last element of m_expOfLogPowerSeriesUncerts for database persistence.
   */
  double m_absoluteEfficiencyDistance;

  /** Whether to correct for air attenuation when evaluating intrinsic efficiency from absolute efficiency.

   Only applies when m_geomType == EffGeometryType::FarFieldAbsolute && m_absoluteEfficiencyDistance >= 0.

   Defaults to true. When true, intrinsic efficiency calculations will divide out air attenuation
   over the distance m_absoluteEfficiencyDistance.

   Stored in bit 60 of m_flags for database persistence.
   */
  bool m_absEffCorrectForAirAtten;

  /** Optional peak fitting preferences associated with this DRF. */
  std::shared_ptr<const PeakFitDetPrefs> m_peakFitDetPrefs;

  /** Optional total-efficiency curve - probability an incident gamma deposits
   *any* energy (not just full-energy), for future cascade-summing
   corrections.  Any uncertainty of the total efficiency is held within the
   curve object itself.
   */
  std::shared_ptr<const DetectorEfficiencyCurve> m_totalEfficiency;

  /** Optional Monte-Carlo-parameterized detector response (CeeLo): geometry
   descriptor, eta(E,theta[,phi]) residual tables with per-node MC sigma,
   near-field model, tiered total-efficiency payload, grounding k(E) +
   covariance, per-regime uncertainty floors, and provenance.  See
   external_libs/CeeLo/src/io/DetectorResponse.h.

   The legacy efficiency curve remains the fallback (and back-compat export);
   #farFieldIntrinsicEfficiency / #efficiency never dispatch here - only the #EffEval
   query functions and #efficiencyFracCovariance do.

   Only ever assigned through #assignCeeloResponse, which keeps #m_ceeloCache in step.
   */
  std::shared_ptr<const ceelo::DetectorResponse> m_ceeloResponse;

  /** The ray sets traced for #m_ceeloResponse, kept so repeated queries at a position do not each
   re-trace one (tracing is most of a query's cost).  Per response INSTANCE, not per content: a ray
   set holds pointers to that instance's own materials.  So it is replaced, never cleared, whenever
   the response is (#assignCeeloResponse), and a copy of this DRF shares it along with the response.
   Thread safe; nullptr when there is no response.
   */
  struct CeeloQueryCache;
  std::shared_ptr<CeeloQueryCache> m_ceeloCache;

  /** #m_ceeloCache, checked to belong to the current #m_ceeloResponse (throws std::logic_error if
   not, which would mean the response was assigned without #assignCeeloResponse).  Only call with a
   response attached.
   */
  CeeloQueryCache &ceeloCache() const;

  /** Sets #m_ceeloResponse and gives it a fresh #m_ceeloCache - the only way either is assigned.
   Also moves the #efficiencyMultiple to its one owner: an attached response's scale (clearing
   #m_efficiencyMultiple), or on detaching, #m_efficiencyMultiple.  Does not recompute the hash.
   */
  void assignCeeloResponse( std::shared_ptr<const ceelo::DetectorResponse> response );

  /** The #efficiencyMultiple when no #m_ceeloResponse is attached, and nullopt whenever one is (its
   `efficiency_scale` is the multiple then).  nullopt also means 1.0; 1.0 itself is never stored, so
   DRFs without a multiple keep their XML and hash.
   */
  std::optional<double> m_efficiencyMultiple;

  /** See #flatDiskSnapshotDistance - negative for every DRF that is not a snapshot.
   Deliberately absent from #computeHash, #operator== and #equalEnough: it says how this
   object was made, not what it answers.
   */
  double m_flatDiskSnapshotDistance = -1.0;

  /** The physical geometry when no #m_ceeloResponse carries one; see #geometry.  For an imported
   grid, the user's (possibly edited) geometry; see #monteCarloGeometry. */
  std::shared_ptr<const ceelo::GeometryDescriptor> m_geometry;

  /** See #setGeometryDisabled. */
  bool m_geometryDisabled = false;

  /** Opaque source/shielding-setup XML for fixed-geometry DRFs computed for a
   specific scene; see #fixedGeometrySetupXml.  Serialized as the optional
   <FixedGeomSourceSetup> node (XML + DrfExtra/DB), absent when empty.
   */
  std::string m_fixedGeomSetupXml;

  /** Optional icon and exterior model; see #appearance.  Serialized as the optional <Appearance>
   node (XML + DrfExtra/DB); never null-but-empty.
   */
  std::shared_ptr<const DrfAppearance> m_appearance;

  /** See #pileupResolvingTime.  Serialized as the optional <PileupResolvingTime> node (XML +
   DrfExtra/DB). */
  std::optional<PileupResolvingTime> m_pileupResolvingTime;

  /** Optional raw measured efficiency points the DRF was characterized from
   (see #MeasuredDrfPoints) - provenance + grounding input.
   */
  std::shared_ptr<const MeasuredDrfPoints> m_measuredPoints;

  /** What #setDrfExtraFromXmlString could not read of a database row, so that writing the row again, for example only to
   update its last-used time, does not lose it.  Null if all was read, which is nearly always.
   */
  struct UnreadDrfExtra;
  std::shared_ptr<const UnreadDrfExtra> m_unreadDrfExtra;

  /** #m_unreadDrfExtra, or nullptr if there is none, or it does not go with the detector any more. */
  const UnreadDrfExtra *unreadDrfExtra() const;

  /** The efficiency the database row has: #m_efficiency, or if that is only empty because the #efficiencyMultiple could not
   be read, the one of the row that was read. */
  const DetectorEfficiencyCurve &efficiencyForDb() const;

  /** On 20230916 updated from version 0 to 1, to account for `m_fixedGeometry` - will still write version 0 if
   `m_geomType == EffGeometryType::FarFieldIntrinsic`.

   On 20240410 updated from 1 to 2, to account for `ResolutionFnctForm::kConstantPlusSqrtEnergy` type of FWHM
   being added.  However, will only write 2 if `m_resolutionForm == ResolutionFnctForm::kConstantPlusSqrtEnergy`.

   Later versions (see the history in #toXml) follow the same rule: the lowest version able to
   express the object is written, so a DRF without the newer fields stays readable by older code.
   Version 7 (20260912) added FWHM coefficient uncertainties, a stand-alone CeeLo geometry, and
   measured-point provenance (per-peak details plus a Sources table).
   */
  static const int sm_xmlSerializationVersion;
  
public:
  
  /** `vDouble` are written after `vFloat`, see #doubleToDbText. */
  template<class Action>
  void saveFloatVectorToDB( std::vector<float> &vFloat,
                            const std::string &dbname, Action &a, const std::vector<double> &vDouble = {} )
  {
    try
    {
      // Enough digits that each float is read back as the one it is: the default six leave a
      //  curve whose terms cancel a few hundredths of a percent from the one that was stored.
      std::stringstream ssv;
      ssv.precision( std::numeric_limits<float>::max_digits10 );
      for( size_t i = 0; i < vFloat.size(); ++i )
        ssv << (i?" ":"") << vFloat[i];
      for( size_t i = 0; i < vDouble.size(); ++i )
        ssv << ((i || !vFloat.empty()) ? " " : "") << doubleToDbText( vDouble[i] );
      std::string result = ssv.str();
      Wt::Dbo::field( a, result, dbname );
    }catch( std::exception & )
    {
      throw std::runtime_error( "Error saving field " + dbname
                                + " of DetectorPeakResponse to database." );
    } //catch
  }//saveFloatVectorToDB(...)
  
  /** If `vDouble` is not null, it is set to all the numbers too, see #doublesFromDbText. */
  template<class Action>
  void loadDBToFloatVector( std::vector<float> &vFloat,
                            const std::string &dbname, Action &a, std::vector<double> *vDouble = nullptr )
  {
    vFloat.clear();
    
    std::string result;
    Wt::Dbo::field( a, result, dbname );
    
    vFloat = floatsFromDbText( result );
    if( vDouble )
      *vDouble = doublesFromDbText( result );
  } //loadDBToFloatVector(std::vector<float> vFloat, std::string dbname, Action a)
  
  template<class Action>
  void saveEnergyEfficiencyPairVectorToDB(
                                  std::vector<EnergyEfficiencyPair> &effPair,
                                  const std::string &dbname, Action &a )
  {
    try
    {
      std::stringstream ssv;
      ssv.precision( std::numeric_limits<float>::max_digits10 );
      for( size_t i = 0; i < effPair.size(); ++i )
        ssv << (i?" ":"") << effPair[i].energy << " " << effPair[i].efficiency;
      std::string result = ssv.str();
      Wt::Dbo::field( a, result, dbname );
    }catch( std::exception & )
    {
      throw std::runtime_error( "Error saving field " + dbname + " to database" );
    } //catch
  }//saveEnergyEfficiencyPairVectorToDB(...)
  
  
  template<class Action>
  void loadDBToEnergyEfficiencyPairVector(
                                    std::vector<EnergyEfficiencyPair> &effPair,
                                    const std::string &dbname, Action &a )
  {
    effPair.clear();
    
    std::string result;
    Wt::Dbo::field( a, result, dbname );
    
    const std::vector<float> vals = floatsFromDbText( result );
    
    if( (vals.size()%2) != 0 )
      throw std::runtime_error( dbname + " field of DetectorPeakResponse "
                                "database entry had invalid number of fields" );
    
    for( size_t i = 0; i < vals.size(); i += 2 )
	{
	  EnergyEfficiencyPair val;
	  val.energy = vals[i];
	  val.efficiency = vals[i+1];
	  effPair.push_back( val );
      //effPair.push_back( EnergyEfficiencyPair{vals[i],vals[i+1]} );
	}
  }// void loadDBToEnergyEfficiencyPairVector(...)
  
  template<class Action>
  void persist( Action &a )
  {
    // The full-energy efficiency representation lives in #m_efficiency (a
    //  shared_ptr<const DetectorEfficiencyCurve>); the database columns are
    //  frozen, so we marshal it through these locals - sourced from the curve
    //  on write (#efficiencyToDbFields), and assembled back into a fresh curve
    //  on read (#setEfficiencyFromDbFields, called below).  The curve type is
    //  only forward-declared here, so the marshalling goes through those
    //  out-of-line helpers rather than touching the curve in this template.
    EfficiencyFnctForm efficiencyForm = kNumEfficiencyFnctForms;
    float efficiencyEnergyUnits = static_cast<float>(PhysicalUnits::keV);
    std::vector<EnergyEfficiencyPair> energyEfficiencies;
    std::string efficiencyFormula;
    std::vector<float> expOfLogCoeffs, expOfLogCoeffUncerts;

    if( a.getsValue() )
      efficiencyToDbFields( efficiencyForm, efficiencyEnergyUnits, energyEfficiencies,
                            efficiencyFormula, expOfLogCoeffs, expOfLogCoeffUncerts );

    Wt::Dbo::field( a, m_name, "m_name", 255 );
    Wt::Dbo::field( a, m_description, "m_description", 255 );
    if( a.setsValue() )
    {
      m_name = SpecUtils::cp1252_to_utf8( m_name );  //see fromAppUrl(...)
      m_description = SpecUtils::cp1252_to_utf8( m_description );
    }
    Wt::Dbo::field( a, m_detectorDiameter, "m_detectorDiameter" );
    Wt::Dbo::field( a, efficiencyEnergyUnits, "m_efficiencyEnergyUnits" );
    Wt::Dbo::field( a, m_resolutionForm, "m_resolutionForm" );

    if( a.getsValue() )
      saveFloatVectorToDB(m_resolutionCoeffs, "m_resolutionCoeffs", a);
    if( a.setsValue() || a.isSchema() )
      loadDBToFloatVector(m_resolutionCoeffs, "m_resolutionCoeffs", a);

    Wt::Dbo::field( a, m_efficiencySource, "m_efficiencySource" );
    Wt::Dbo::field( a, efficiencyForm, "m_efficiencyForm" );

    if( a.getsValue() )
      saveEnergyEfficiencyPairVectorToDB(energyEfficiencies, "m_energyEfficiencies", a);
    if( a.setsValue() || a.isSchema() )
      loadDBToEnergyEfficiencyPairVector(energyEfficiencies, "m_energyEfficiencies", a);

    Wt::Dbo::field( a, efficiencyFormula, "m_efficiencyFormula" );

    if( a.getsValue() )
      saveFloatVectorToDB(expOfLogCoeffs, "m_expOfLogPowerSeriesCoeffs", a);
    if( a.setsValue() || a.isSchema() )
      loadDBToFloatVector(expOfLogCoeffs, "m_expOfLogPowerSeriesCoeffs", a);

    Wt::Dbo::field( a, m_user, "InterSpecUser_id" );
    
    //Wt::Dbo doesnt support unsigned integers, so we got a little workaround
    //
    //  20230916: We'll store `m_fixedGeometry` as a bit in `m_flags`, to avoid
    //            bothering to change the schema
    //  20231010: Updating fixed geometry from a bool to an enum, `m_geomType`
    //  20251130: Bit 60 now stores m_absEffCorrectForAirAtten for FarFieldAbsolute
    //const uint64_t fixed_geom_bit = 0x80000000;
    const uint64_t fixed_geom_bits =  0xF80000000;
    const uint64_t abs_eff_air_atten_bit = 0x1000000000000000;  // Bit 60
    const uint64_t det_setback_packed_bit = 0x0800000000000000;  // Bit 59

    int64_t hash = 0, parentHash = 0, flags = 0;
    if( a.getsValue() )
    {
      hash = reinterpret_cast<int64_t&>(m_hash);
      parentHash = reinterpret_cast<int64_t&>(m_parentHash);

      //uint64_t flags_tmp = (m_flags | (m_fixedGeometry ? fixed_geom_bit : uint64_t(0)));

      // A sanity check to check development consistency
      static_assert( (static_cast<uint64_t>(EffGeometryType::FixedGeomTotalAct) << 31) == 0x80000000, "" );

      uint64_t geom_flags = static_cast<uint64_t>( m_geomType );
      geom_flags = (geom_flags << 31);  //31 bits, because the equivalent of EffGeometryType::FixedGeomTotalAct was set to this during development
      assert( geom_flags == (geom_flags & fixed_geom_bits) );
      assert( (m_geomType == EffGeometryType::FarFieldIntrinsic) || (m_geomType == EffGeometryType::FarFieldAbsolute) || (geom_flags != 0) );

      const uint64_t air_atten_flag = m_absEffCorrectForAirAtten ? abs_eff_air_atten_bit : uint64_t(0);
      const uint64_t setback_flag = (m_detectorSetback > 0.0) ? det_setback_packed_bit : uint64_t(0);
      uint64_t flags_tmp = (m_flags | geom_flags | air_atten_flag | setback_flag);
      flags = reinterpret_cast<int64_t&>(flags_tmp);
    }//if( a.getsValue() )
    
    
    Wt::Dbo::field( a, hash, "Hash" );
    Wt::Dbo::field( a, parentHash, "ParentHash" );
    Wt::Dbo::field( a, flags, "m_flags" );
    
    if( a.setsValue() || a.isSchema() )
    {
      m_hash = reinterpret_cast<uint64_t&>(hash);
      m_parentHash = reinterpret_cast<uint64_t&>(parentHash);
      m_flags = reinterpret_cast<uint64_t&>(flags);

      //m_fixedGeometry = (m_flags & fixed_geom_bit);
      //m_flags &= ~fixed_geom_bit; //clear fixed

      const uint64_t geom_flags = ((reinterpret_cast<uint64_t&>(flags) & fixed_geom_bits) >> 31);
      const EffGeometryType geom_type = static_cast<EffGeometryType>( geom_flags );

      // Read air attenuation correction flag (bit 60)
      m_absEffCorrectForAirAtten = (m_flags & abs_eff_air_atten_bit) != 0;

      m_flags &= ~fixed_geom_bits; //clear fixed geometry flags
      m_flags &= ~abs_eff_air_atten_bit; //clear air atten flag
      // Note: det_setback_packed_bit is cleared later when extracting setback from uncerts
      
      if( !a.isSchema() )
      {
        assert( (geom_type == EffGeometryType::FarFieldIntrinsic)
               || (geom_type == EffGeometryType::FarFieldAbsolute)
               || (geom_type == EffGeometryType::FixedGeomTotalAct)
               || (geom_type == EffGeometryType::FixedGeomActPerCm2)
               || (geom_type == EffGeometryType::FixedGeomActPerM2)
               || (geom_type == EffGeometryType::FixedGeomActPerGram) );

        if( (geom_type != EffGeometryType::FarFieldIntrinsic)
           && (geom_type != EffGeometryType::FarFieldAbsolute)
           && (geom_type != EffGeometryType::FixedGeomTotalAct)
           && (geom_type != EffGeometryType::FixedGeomActPerCm2)
           && (geom_type != EffGeometryType::FixedGeomActPerM2)
           && (geom_type != EffGeometryType::FixedGeomActPerGram) )
        {
          throw std::runtime_error( "Invalid geometry flags read in DetectorPeakResponse::persist ("
                                   + std::to_string(static_cast<uint64_t>(geom_type)) + ")" );
        }
      }//if( !a.isSchema() )
      
      switch( geom_type )
      {
        case EffGeometryType::FarFieldIntrinsic:
        case EffGeometryType::FarFieldAbsolute:
        case EffGeometryType::FixedGeomTotalAct:
        case EffGeometryType::FixedGeomActPerCm2:
        case EffGeometryType::FixedGeomActPerM2:
        case EffGeometryType::FixedGeomActPerGram:
          m_geomType = geom_type;
          break;
      }//switch( geom_type )
      
    }//if( a.setsValue() || a.isSchema() )

    // For FarFieldAbsolute, we append m_absoluteEfficiencyDistance to the uncerts vector
    //  to avoid changing the DB schema (added 20251130).
    // Similarly, m_detectorSetback is appended after abs distance if > 0 (added 20260313).
    // The det_setback_packed_bit flag in m_flags indicates setback is present.
    // Save order: [uncerts..., abs_dist (if FarFieldAbsolute), setback (if > 0)]
    // Load order: pop setback (if flag set), then pop abs_dist (if FarFieldAbsolute)
    if( a.getsValue() )
    {
      std::vector<double> distances;
      if( m_geomType == EffGeometryType::FarFieldAbsolute )
        distances.push_back( m_absoluteEfficiencyDistance );
      if( m_detectorSetback > 0.0 )
        distances.push_back( m_detectorSetback );
      saveFloatVectorToDB(expOfLogCoeffUncerts, "m_expOfLogPowerSeriesUncerts", a, distances);
    }
    if( a.setsValue() || a.isSchema() )
    {
      std::vector<double> distances;  //the last one or two of them are
      loadDBToFloatVector(expOfLogCoeffUncerts, "m_expOfLogPowerSeriesUncerts", a, &distances);

      if( !a.isSchema() )
      {
        // Extract m_detectorSetback if flag bit is set (must pop before abs_dist)
        const bool has_packed_setback = (m_flags & det_setback_packed_bit) != 0;
        m_flags &= ~det_setback_packed_bit;

        if( has_packed_setback && !expOfLogCoeffUncerts.empty() )
        {
          m_detectorSetback = distances.back();
          distances.pop_back();
          expOfLogCoeffUncerts.pop_back();
        }else
        {
          m_detectorSetback = 0.0;
        }

        // Extract m_absoluteEfficiencyDistance from last element if FarFieldAbsolute
        if( m_geomType == EffGeometryType::FarFieldAbsolute )
        {
          assert( !expOfLogCoeffUncerts.empty() );
          if( expOfLogCoeffUncerts.empty() )
            throw std::runtime_error( "DetectorPeakResponse: FarFieldAbsolute must have m_expOfLogPowerSeriesUncerts" );
          m_absoluteEfficiencyDistance = distances.back();
          expOfLogCoeffUncerts.pop_back();
        }
      }//if( !a.isSchema() )

      // Assemble the (representation portion of the) efficiency curve from the
      //  marshalled locals; the rich uncertainty is attached later, from the
      //  m_drfExtra column.
      setEfficiencyFromDbFields( efficiencyForm, efficiencyEnergyUnits, energyEfficiencies,
                                 efficiencyFormula, expOfLogCoeffs, expOfLogCoeffUncerts );
    }

    if( a.getsValue() )
      saveFloatVectorToDB(m_resolutionUncerts, "m_resolutionUncerts", a);
    if( a.setsValue() || a.isSchema() )
      loadDBToFloatVector(m_resolutionUncerts, "m_resolutionUncerts", a);
    
    Wt::Dbo::field( a, m_lowerEnergy, "m_lowerEnergy" );
    Wt::Dbo::field( a, m_upperEnergy, "m_upperEnergy" );
    Wt::Dbo::field( a, m_createdUtc, "m_createdUtc" );
    Wt::Dbo::field( a, m_lastUsedUtc, "m_lastUsedUtc" );

    // Optional extra DRF info (efficiency uncertainty, total efficiency, and
    //  future additions), serialized as a `<DrfExtra>` XML fragment in a
    //  single TEXT column added in DB schema version 13 (20260610).
    {
      std::string drfExtraXml;
      if( a.getsValue() )
        drfExtraXml = drfExtraToXmlString();

      Wt::Dbo::field( a, drfExtraXml, "m_drfExtra" );

      if( a.setsValue() || a.isSchema() )
        setDrfExtraFromXmlString( drfExtraXml );
    }
  } //void persist( Action &a )
};//class DetectorPeakResponse



// ---- Templated evaluators (shared by the float overloads and the Ceres fitters) ----------------
namespace DetectorPeakResponseImp
{
  /** The value part of a double or a ceres::Jet<>. */
  template<typename T>
  inline double scalar_value( const T &v )
  {
    if constexpr( std::is_arithmetic_v<T> )
      return static_cast<double>( v );
    else
      return static_cast<double>( v.a );
  }
}//namespace DetectorPeakResponseImp


template<typename T>
T DetectorPeakResponse::positive_c1_continuation( const T &value, const double floor )
{
  if( DetectorPeakResponseImp::scalar_value(value) >= floor )
    return value;

  // Equals `value` in both value and derivative at `floor`, stays strictly positive for every
  //  finite trial, and approaches zero monotonically as the raw argument tends to -infinity.
  return T(floor*floor) / (T(2.0*floor) - value);
}//positive_c1_continuation(...)


template<typename T>
T DetectorPeakResponse::upper_c1_continuation( const T &value, const T &upper )
{
  const T join = T(0.5) * upper;
  if( DetectorPeakResponseImp::scalar_value(value) <= 0.5*DetectorPeakResponseImp::scalar_value(upper) )
    return value;

  // Exact below half of `upper`, C1 at the join, and monotonically approaches (but never
  //  reaches) `upper`.  Physical values are far below the join; this only regularizes
  //  otherwise-invalid optimizer trials.
  const T distance = upper - join;
  return upper - distance*distance / (value - join + distance);
}//upper_c1_continuation(...)


template<typename T, typename ParT>
T DetectorPeakResponse::peakResolutionFWHM( T energy, const ResolutionFnctForm fcnFrm,
                                            const ParT * const pars, const size_t num_pars )
{
  using std::log;
  using std::pow;
  using std::sqrt;

  // Below ~10 keV the forms are physically ill-defined (e.g. kSqrtEnergyPlusInverse divides by
  //  energy) and carry no useful information for our use cases; treat as 10 keV.
  if( DetectorPeakResponseImp::scalar_value(energy) < 10.0*PhysicalUnits::keV )
    energy = T( 10.0*PhysicalUnits::keV );

  switch( fcnFrm )
  {
    case kGadrasResolutionFcn:
    {
      if( num_pars != 3 )
        throw std::runtime_error( "DetectorPeakResponse::peakResolutionFWHM(): pars not defined" );

      // Straight-forward translation of the GADRAS Fortran GetFWHM ("form C", shared with
      //  PeakDists::gadras_fwhm).  The sign of `a` selects the low-energy branch: a >= 0 adds
      //  a linear "FWHM at zero energy" offset in quadrature; a < 0 instead bends the power law.
      const T a = T( pars[0] );   // resolution offset ("FWHM @ 0")
      const T b = T( pars[1] );   // resolution @ 661 (percent)
      const T c = T( pars[2] );   // resolution power

      if( DetectorPeakResponseImp::scalar_value(energy) > 661.0 )
        return 6.61 * b * pow( energy/661.0, c );

      if( DetectorPeakResponseImp::scalar_value(a) >= 0.0 )
      {
        // a >= 0 here, so fabs(a) == a; (661 - energy) >= 0 since energy <= 661 in this branch.
        T zero_limit = a * (661.0 - energy) / 661.0;
        if( DetectorPeakResponseImp::scalar_value(zero_limit) < 0.0 )
          zero_limit = T( 0.0 );
        const T fwhm = 6.61 * b * pow( energy/661.0, c );
        return sqrt( zero_limit*zero_limit + fwhm*fwhm );
      }//if( a >= 0.0 )

      T e_clamped = energy;
      if( DetectorPeakResponseImp::scalar_value(e_clamped) < 30.0 )
        e_clamped = T( 30.0 );
      const T p = pow( c, T(1.0)/log(1.0 - a) );
      return 6.61 * b * pow( e_clamped/661.0, p );
    }//case kGadrasResolutionFcn:

    case kSqrtEnergyPlusInverse:
    {
      if( num_pars != 3 )
        throw std::runtime_error( "DetectorPeakResponse::peakResolutionFWHM(): pars not defined" );
      energy /= PhysicalUnits::keV;

      const T width_squared = T(pars[0]) + T(pars[1])*energy + T(pars[2])/energy;
      return sqrt( positive_c1_continuation(width_squared, 1.0e-12) );
    }//case kSqrtEnergyPlusInverse:

    case kConstantPlusSqrtEnergy:
    {
      if( num_pars != 2 )
        throw std::runtime_error( "DetectorPeakResponse::peakResolutionFWHM(): pars not defined" );
      energy /= PhysicalUnits::keV;

      return T(pars[0]) + T(pars[1])*sqrt(energy);
    }//case kConstantPlusSqrtEnergy:

    case kSqrtPolynomial:
    {
      if( num_pars < 1 )
        throw std::runtime_error( "DetectorPeakResponse::peakResolutionFWHM(): pars not defined" );

      energy /= PhysicalUnits::MeV;

      // Horner's rule - more stable than summing powers
      T val = T( pars[num_pars - 1] );
      for( int i = static_cast<int>(num_pars) - 2; i >= 0; i -= 1 )
        val = val * energy + T( pars[i] );

      return sqrt( positive_c1_continuation(val, 1.0e-12) );
    }//case kSqrtPolynomial:

    case kNumResolutionFnctForm:
      throw std::runtime_error( "DetectorPeakResponse::peakResolutionFWHM(): Resolution not defined" );
      break;
  }//switch( fcnFrm )

  assert( 0 );
  return T( 0.0 );
}//peakResolutionFWHM(...)


template<typename T, typename ParT>
T DetectorPeakResponse::expOfLogPowerSeriesEfficiency( const T &energy, const ParT * const coefs,
                                                       const size_t num_coefs )
{
  using std::exp;
  using std::log;

  if( !num_coefs )
    return T( 0.0 );

  const T x = log( energy );
  T exparg = T( coefs[num_coefs - 1] );
  for( int i = static_cast<int>(num_coefs) - 2; i >= 0; i -= 1 )
    exparg = exparg * x + T( coefs[i] );

  // Efficiencies are < 1 (exparg < 0); the cap (exact below 25, i.e. eff < 7e10) only keeps a
  //  wild optimizer trial from overflowing to infinity.
  exparg = upper_c1_continuation( exparg, T(50.0) );

  return exp( exparg );
}//expOfLogPowerSeriesEfficiency(...)

#endif  //DetectorPeakResponse_h
