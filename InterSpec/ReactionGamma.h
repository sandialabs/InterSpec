#ifndef ReactionGamma_h
#define ReactionGamma_h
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

#include <mutex>
#include <string>
#include <vector>
#include <memory>

enum ReactionType
{
  AlphaNeutron,    //gammas produced by alpha,n sources; X(a,n).  nucleus + alpha -> (nucleus+2p+1n) + n + gammas
  NeutronAlpha,    //gammas produced by n,alpha sources; X(n,a).  ex. B10 + neutron -> Li7 + alpha + gammas
  AlphaProton,     //gammas produced by alpha,p sources; X(a,p).  ex. N14 + alpha -> O17 + proton + gammas
  NeutronCapture,  //neutron capture reactions; X(a,n).           nucleus + neutron -> (nucleus+1n) + gammas
  NeutronInelasticScatter, //inelastic scatters; X(a,n).          nucleus + neutron -> nucleus + neutron + gammas
  AlphaInelasticScatter,   //inelastic scatters; X(a,a).          nucleus + alpha -> nucleus + alpha + gammas
  AnnihilationReaction,
  NeutronProton,   //gammas produced by fast-neutron n,p reactions; X(n,p).  ex. Ca40 + neutron -> K40 + proton + gammas
                   //  (after AnnihilationReaction, so the values of the earlier types did not change)
  NumReactionType
};//enum ReactionType


class ReactionGamma;
namespace SandiaDecay
{
  struct Nuclide;
  struct Element;
  class SandiaDecayDataBase;
}//namespace SandiaDecay

namespace rapidxml
{
  template<class Ch> class xml_node;
}//namespace rapidxml


//Since all operations on the database are const, with the exception of
//  initialization, there is no reason to not share a single copy between all
//  sessions/threads/users, so we'll do this through the following class.
//Note
class InterSpec_API ReactionGammaServer
{
public:
  /** Returns the initialized `ReactionGamma` database - performing the initialization if needed, or nullptr if couldnt be initialized. */
  static const ReactionGamma *database();

  /** If there was an error initializing the database, returns that - otherwise nullptr. */
  static const char *init_error();
  
  /** Sets the XML file name to use; intended to be called near start of program
      execution.  Must be called before ReactionGammaServer::database() is ever
      called, or else an exception will be thrown.
      Default is "data/sandia.reactiongamma.xml"
   */
  static void set_xml_file_location( const std::string &filename );
  
private:
  ReactionGammaServer();

  static std::string sm_xmlFileLocation; //defaults to data/sandia.reactiongamma.xml
  static std::mutex sm_dataBaseMutex;
  static std::unique_ptr<ReactionGamma> sm_dataBase;
  static std::unique_ptr<std::string> sm_init_error;
};


class ReactionGamma
{
public:

  enum ReactionParticle
  {
    NeutronParticle,
    ProtonParticle,
    GammaParticle,
    AlphaParticle
  };//enum ReactionParticle

  //to_particle(...): accepts p, n, a, g, proton, neutron, alpha, gamma, n'
  //  throws on invalid input; case dependant.
  static ReactionParticle to_particle( const std::string &label );
  static ReactionParticle ingoing_particle( ReactionType type );
  static ReactionParticle outgoing_particle( ReactionType type );

  struct EnergyAbundance
  {
    EnergyAbundance();

    float energy;
    float abundance;

    //less_than(...): sort by energy
    static bool less_than( const EnergyAbundance &lhs,
                           const EnergyAbundance &rhs );
  };//struct EnergyAbundance


  /** An entry of the data file's bibliography (its `<sources>` element); targets and lines
   refer to these by `id`.
   */
  struct DataSource
  {
    std::string id;
    std::string citation;
    std::string url;      //may be empty
  };//struct DataSource


  struct Reaction
  {
    // TODO: make constructor private so only ReactionGamma can create it
    Reaction();

    /** Name of the reaction, like "Fe(n,g)", "Al(a,p)", or "Annihilation"; this is what peaks
     store, and what #ReactionGamma::gammas accepts.

     The target is named by its element, unless #isotopic is true, when it is named by the
     nuclide (ex. "W182(n,n)").
     */
    std::string name() const;

    ReactionType type;
    
    std::string remark;
    
    /** What the yields assume: the neutron spectrum or alpha energy, thick or thin target, the
     detection angle, etc.  Empty if the data file does not say.
     */
    std::string conditions;
    
    /** The sources the yields are from, unless a line names its own.  Pointers are owned by the
     #ReactionGamma object.
     */
    std::vector<const DataSource *> sources;
    
    /** If true, the yields are for the isotopically pure (or highly enriched) #targetNuclide,
     normalized on their own.
     
     If false, yields are for the natural-abundance element - also when #targetNuclide is set,
     which then only says which isotope the lines are attributed to - so all such targets of an
     element, for a reaction type, share one yield scale.  They are made into one reaction (ex.
     "Fe(n,n)") when the data file is read, with #targetNuclide set only if it is the same for all.
     */
    bool isotopic;
    
    /** The cross section, in barns, that a yield of 100 (an #EnergyYield::abundance of 1.0) stands
     for, so `abundance * yield_100_cross_section` is the partial gamma-ray production cross
     section of a line, which can be compared between targets.
     
     Zero if the data file does not give it; the slow-neutron capture data of the elements does
     (barns per atom of the natural element, for thermal neutrons).
     */
    float yield_100_cross_section;
    
    /** How the yield of a line is known. */
    enum class YieldType : unsigned char
    {
      /** A measured value, or an evaluation of measurements. */
      Measured,
      
      /** Computed; ex. level populations from an evaluated or model cross section, put through
       the ENSDF level scheme, and scaled to the measured lines of the target.
       */
      Calculated,
      
      /** A coarse estimate by whoever compiled the data. */
      Estimated,
      
      /** The data gives no yield; the line is known to be emitted, but not how strongly. */
      Unknown
    };//enum class YieldType
    
    
    struct EnergyYield
    {
      float energy = 0.0f;
      
      /** Yield, relative to the other lines of the target (the data file value, divided by 100).
       
       Zero if the yield is not known - check #yield_known before taking a zero to mean the line
       is not emitted.
       */
      float abundance = 0.0f;
      
      /** Uncertainty of #abundance (same units), as the source gives it; negative if not given.
       
       Usually one sigma, but see the reactions `conditions`: the inelastic-scatter values of the
       Baghdad Atlas combine a 95% statistical part with efficiency and self-absorption parts.
       */
      float abundance_uncert = -1.0f;
      
      YieldType yield_type = YieldType::Measured;
      
      /** The line is Doppler broadened (emitted by a recoiling nucleus), so wider than the
       detector resolution.
       */
      bool doppler_broadened = false;
      
      /** The line is not prompt: it is from an isomer, or from the decay of the activation
       product, so its strength relative to the prompt lines depends on the irradiation and
       counting times.
       */
      bool delayed = false;
      
      /** The line is an x-ray, following internal conversion. */
      bool xray = false;
      
      /** The isotope of the target element this line is from; nullptr if not given, or if
       the same as the reactions `targetNuclide`.
       */
      const SandiaDecay::Nuclide *isotope = nullptr;
      
      /** Sources for this line; if empty, the reactions `sources` apply. */
      std::vector<const DataSource *> sources;
      
      std::string remark; //will be empty if not given
      
      bool yield_known() const { return (yield_type != YieldType::Unknown); }
    };//struct EnergyYield
    
    /** The lines, in the order of the data file (which keeps them sorted by energy). */
    std::vector<EnergyYield> gammas;
    const SandiaDecay::Nuclide *targetNuclide;  //may be null if rates given for natural abundance
    const SandiaDecay::Element *targetElement;  //may be null if rate is given for individual nuclide
    const SandiaDecay::Nuclide *productNuclide; //may be null if targetNuclide is null
    
    /** If the yield of `line` is only known to about a factor of two, so isotopics should not tie the line to the others of
     the reaction.
     
     This is so for estimated yields of alpha reactions.  Those of the other reactions are of weak decay lines following
     neutron capture, whose strength was measured, but whose isotope is not known; they are used.
     */
    bool yield_is_rough( const EnergyYield &line ) const;
    
    /** If isotopics uses the line: its yield is known, and not only a rough estimate. */
    bool used_by_isotopics( const EnergyYield &line ) const { return line.yield_known() && !yield_is_rough( line ); }
    
    /** The sources that apply to `line` - its own if it has any, else the reactions. */
    const std::vector<const DataSource *> &line_sources( const EnergyYield &line ) const;

    /** The line nearest to `energy` (keV); nullptr only if there are no lines. */
    const EnergyYield *nearest_line( const float energy ) const;

    //less_than(...): sorts by atomic number, then by mass number (if available)
    //  or else
    static bool less_than( const Reaction &lhs, const Reaction &rhs );
  };//struct Reaction


  struct ReactionPhotopeak
  {
    float energy = 0.0f;    //in units of PhysicalUnits (e.g. keV)
    
    /** Relative yield; zero if the yield is not known (see #yield_known). */
    float abundance = 0.0f;
    const Reaction *reaction = nullptr;  //only valid as long as the ReactionGamma object
                               //  used to create this is; not owned by this
                               //  ReactionPhotopeak
    std::string remark;
    
    /** The full information for this line; owned by `reaction`, and nullptr only if `reaction` is. */
    const Reaction::EnergyYield *line = nullptr;
    
    /** False if the data has no yield for this line, in which case #abundance is zero. */
    bool yield_known() const { return (!line || line->yield_known()); }
  };//struct ReactionPhotopeak

  /** A text note for the user describing the yield of a line, if it is anything other than a plain
   measured value: "yield not known", "calculated yield", "estimated yield", then "Doppler broadened",
   "delayed", "x-ray", joined by ", ".  Empty for an ordinary line.  English only (it is data-like
   text, used where remarks from the data file are also shown).
   */
  static std::string line_note( const Reaction::EnergyYield &line );

  //ReactionGamma(...): will throw exception on mis-formed XML or invalid
  //  xml file name or database pointer
  ReactionGamma( const std::string &sandia_reaction_xml,
                 const SandiaDecay::SandiaDecayDataBase *database );
  ~ReactionGamma();

  //gammas(...): fills 'answer' out w/ reactions described by names similar to
  //  Fe(n,g), Al(a,p), Al(n,g), Ge(n,n'), O(a,n), W182(n,n), Annihilation (also Ann, Ann.)
  //Returns a comma separated list of the reaction names.
  //If you specify only the element, you get the lines of every target of that element whose
  //  yields are for the natural-abundance element (i.e., not `Reaction::isotopic`); these share one
  //  yield scale, so are just appended.
  //If you specify a nuclide, you get its isotopically-pure target(s) if the data has any, and
  //  otherwise the natural-element lines attributed to that nuclide.
  //An exception will be thrown if the input is ill-formed (eg invalid element
  //  or isotope, non enclosing parenthesis, or invalid reaction types), or the data has no such
  //  reaction.
  //(a,n) is alphaneutron
  //(n,a) is neutronalpha
  //(n,p) is neutronproton
  //(a,p) is alphaproton
  //(n,g) is neutroncapture
  //(n,n') is neutroninelasticscatter
  //(a,a') is alphainelasticscatter
  std::string gammas( const std::string &name,
                      std::vector<ReactionPhotopeak> &answer ) const;

  /** The reaction with the given name, which can be anything #gammas accepts; ex. "O18(a,n)" gives
   the "O(a,n)" reaction, with the lines of all isotopes.
   
   Throws exception if there is no such reaction, or more than one.
   */
  const Reaction *reaction( const std::string &name ) const;
  
  //reactions(...): gives all reactions which initial element is
  //  specified by first argument; note reaction may be defined for specific
  //  isotopes as well.
  //Note that 'answer' is not cleared, but appended to.
  void reactions( const SandiaDecay::Element *el,
                  std::vector<const Reaction *> &answer ) const;

  //reactions(...): gives all reactions which initial nuclide is
  //  specified by first argument
  //Note that 'answer' is not cleared, but appended to.
  void reactions( const SandiaDecay::Nuclide *nuc,
                  std::vector<const Reaction *> &answer ) const;

  //Access reactions of a given type
  const std::vector<const Reaction *> &reactions( ReactionType type ) const;

  //reactions(...): looks through all reactions and returns results in 'answer'
  //  for every reaction with a gamma in the energy range specified.
  //  Note that 'answer' is appended to (not replaced).
  //  There is no garuntee of sort order of 'answer'.
  //  Also note that energy range is inclusive.
  void reactions( float lower_energy,
                  float upper_energy,
                  std::vector<ReactionPhotopeak> &answer ) const;

  //reactions(...): looks through all reactions and returns results in 'answer'
  //  for every reaction with a gamma in the energy range specified.
  //  Note that 'answer' is appended to (not replaced).
  //  There is no garuntee of sort order of 'answer'.
  //  Also note that energy range is inclusive.
  void reactions( float lower_energy,
                  float upper_energy,
                  std::vector<const Reaction *> &answer ) const;

  //reactions(...): filters the 'input' and places results into 'answer'.
  //  Note that 'answer' is appended to (not replaced).
  //  There is no garuntee of sort order of 'answer'.
  //  Also note that energy range is inclusive.
  static void reactions( float lower_energy,
                         float upper_energy,
                         const std::vector<const Reaction *> &input,
                         std::vector<ReactionPhotopeak> &answer );





  /** The bibliography of the data file. */
  const std::vector<std::unique_ptr<const DataSource>> &data_sources() const;

  /** The data source with the given id, or nullptr. */
  const DataSource *data_source( const std::string &id ) const;

protected:
  void init( const std::string &sandia_reaction_xml );
  void populate_reaction( const rapidxml::xml_node<char> *node,
                          ReactionType type,
                          std::vector<const Reaction *>  &results );
  
  /** Turns a comma or space separated list of data source ids into the sources; throws if an id
   is not in the bibliography.
   */
  std::vector<const DataSource *> parse_source_ids( const std::string &ids ) const;

protected:
  const SandiaDecay::SandiaDecayDataBase *m_decayDatabase;
  std::vector<const Reaction *> m_reactions[NumReactionType];
  std::vector<std::unique_ptr<const DataSource>> m_data_sources;
};//class ReactionGamma

#endif   //ReactionGamma
