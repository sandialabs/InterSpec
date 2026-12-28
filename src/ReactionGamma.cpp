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

#include <cmath>
#include <locale>
#include <string>
#include <vector>
#include <cassert>
#include <cstring>
#include <fstream>
#include <sstream>
#include <iostream>
#include <iterator>
#include <algorithm>
#include <stdexcept>

#include "rapidxml/rapidxml.hpp"

#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"
#include "InterSpec/ReactionGamma.h"
#include "InterSpec/PhysicalUnits.h"
#include "SandiaDecay/SandiaDecay.h"
#include "InterSpec/DecayDataBaseServer.h"

using namespace std;

namespace
{
  /** Value of the named attribute, or of the named child element if there is no such attribute
   (the pre-2026 format of the data file used child elements); empty if neither.
   */
  string attrib_or_child_value( const rapidxml::xml_node<char> * const node, const char * const name )
  {
    const size_t name_len = strlen( name );
    const rapidxml::xml_attribute<char> * const att = node->first_attribute( name, name_len );
    if( att )
      return string( att->value(), att->value_size() );
    
    const rapidxml::xml_node<char> * const child = node->first_node( name, name_len );
    string answer = child ? string( child->value(), child->value_size() ) : string();
    SpecUtils::trim( answer );
    return answer;
  }//attrib_or_child_value(...)
  
  
  string attrib_value( const rapidxml::xml_node<char> * const node, const char * const name )
  {
    const rapidxml::xml_attribute<char> * const att = node->first_attribute( name, strlen(name) );
    return att ? string( att->value(), att->value_size() ) : string();
  }
  
  
  bool attrib_is_true( const rapidxml::xml_node<char> * const node, const char * const name )
  {
    const string val = attrib_value( node, name );
    return (SpecUtils::iequals_ascii( val, "true" ) || (val == "1"));
  }
  
  
  /** Parses text to a float, independent of the global locale, throwing if the (whitespace trimmed)
   text is not entirely a number.
   */
  float parse_data_float( const string &str, const char * const what )
  {
    istringstream strm( str );
    strm.imbue( std::locale::classic() );
    
    float val = 0.0f;
    if( !(strm >> val) )
      throw runtime_error( "ReactionGamma: couldnt convert '" + str + "' to a number, for " + what );
    
    string remaining;
    if( strm >> remaining )
      throw runtime_error( "ReactionGamma: unexpected text after number in '" + str + "', for " + what );
    
    return val;
  }//parse_data_float(...)
  
  
  /** Adds `text` to `result`, unless it is empty or is already there. */
  void append_text( string &result, const string &text )
  {
    if( !text.empty() && (result.find( text ) == string::npos) )
      result += (result.empty() ? "" : "; ") + text;
  }//append_text(...)
  
  
  /** Makes one reaction of all the targets of an element whose yields are for the natural element.
   
   They share a yield scale, and a name, so whoever looks a reaction up by its name would otherwise
   get only some of its lines.  The shipped data already has a single target per element, but a
   user's own data file may be from before it did.
   What a target said about its lines - the isotope and the sources - is moved to the lines.
   */
  void merge_element_targets( vector<const ReactionGamma::Reaction *> &reactions )
  {
    typedef ReactionGamma::Reaction Reaction;
    
    for( size_t index = 0; index < reactions.size(); ++index )
    {
      const Reaction * const first = reactions[index];
      const auto same_element = [first]( const Reaction * const rctn ) -> bool {
        return !rctn->isotopic && (rctn->targetElement == first->targetElement);
      };
      
      vector<const Reaction *> parts;
      if( !first->isotopic && first->targetElement )
        std::copy_if( begin(reactions) + index, end(reactions), back_inserter(parts), same_element );
      
      if( parts.size() < 2 )
        continue;
      
      unique_ptr<Reaction> merged = make_unique<Reaction>( *first );
      merged->gammas.clear();
      
      bool same_sources = true, all_have_sources = true;
      for( const Reaction * const part : parts )
      {
        if( part->targetNuclide != merged->targetNuclide )
          merged->targetNuclide = nullptr;
        if( part->productNuclide != merged->productNuclide )
          merged->productNuclide = nullptr;
        if( part->yield_100_cross_section != merged->yield_100_cross_section )
          merged->yield_100_cross_section = 0.0f;
        
        append_text( merged->remark, part->remark );
        append_text( merged->conditions, part->conditions );
        
        same_sources = (same_sources && (part->sources == first->sources));
        all_have_sources = (all_have_sources && !part->sources.empty());
        for( const ReactionGamma::DataSource * const src : part->sources )
        {
          if( std::find( begin(merged->sources), end(merged->sources), src ) == end(merged->sources) )
            merged->sources.push_back( src );
        }
      }//for( const Reaction * const part : parts )
      
      if( !all_have_sources )  //so lines without a source dont get that of the other targets
        merged->sources.clear();
      
      for( const Reaction * const part : parts )
      {
        for( const Reaction::EnergyYield &line : part->gammas )
        {
          merged->gammas.push_back( line );
          Reaction::EnergyYield &merged_line = merged->gammas.back();
          if( !merged_line.isotope && (part->targetNuclide != merged->targetNuclide) )
            merged_line.isotope = part->targetNuclide;
          if( !same_sources && merged_line.sources.empty() )
            merged_line.sources = part->sources;
        }//for( const Reaction::EnergyYield &line : part->gammas )
      }//for( const Reaction * const part : parts )
      
      std::stable_sort( begin(merged->gammas), end(merged->gammas),
        []( const Reaction::EnergyYield &lhs, const Reaction::EnergyYield &rhs ) -> bool {
          return lhs.energy < rhs.energy;
      } );
      
      reactions.erase( std::remove_if( begin(reactions) + index, end(reactions), same_element ), end(reactions) );
      reactions.insert( begin(reactions) + index, merged.release() );
      for( const Reaction * const part : parts )
        delete part;
    }//for( size_t index = 0; index < reactions.size(); ++index )
  }//merge_element_targets(...)
}//namespace


string ReactionGammaServer::sm_xmlFileLocation = "data/sandia.reactiongamma.xml";
std::mutex ReactionGammaServer::sm_dataBaseMutex;
std::unique_ptr<ReactionGamma> ReactionGammaServer::sm_dataBase;
std::unique_ptr<std::string> ReactionGammaServer::sm_init_error;

/*
void print_reaction( std::string name )
{
  try
  {
    const ReactionGamma *db = ReactionGammaServer::database();
    std::vector<ReactionGamma::EnergyAbundance> g = db->gammas( name );
    cerr << "Reaction " << name << " has " << g.size() << " gammas:" << endl;
    for( size_t i = 0; i < g.size(); ++i )
      cerr << "\t" << g[i].energy << "keV, I=" << g[i].abundance << endl;
  }catch( std::exception &e )
  {
    cerr << e.what() << endl;
  }
}//void print_reaction( std::string name )
*/

void ReactionGammaServer::set_xml_file_location( const std::string &filename )
{
  std::unique_lock<std::mutex> lock( sm_dataBaseMutex );
  if( sm_dataBase )
    throw std::runtime_error( "ReactionGammaServer::set_xml_file_location(...)"
                              " can not be called after ReactionGammaServer::database()"
                              " has been called" );
  sm_xmlFileLocation = filename;
}//void set_xml_file_location()

const ReactionGamma *ReactionGammaServer::database()
{
  //is it thread safe to test if a scoped_ptr is valid?
  //  -if so we could avoid getting the thread lock here, and only get it if
  //   we have to create the ReactionGamma object
  std::unique_lock<std::mutex> lock( sm_dataBaseMutex );

  if( sm_dataBase )
    return sm_dataBase.get();

  try
  {
    const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
    
    sm_dataBase.reset( new ReactionGamma( sm_xmlFileLocation, db ) );
  }catch( std::exception &e )
  {
    if( !ReactionGammaServer::sm_init_error.get() )
    {
      string msg = "ReactionGamma DB couldnt be instantiated: " + string(e.what());
      sm_init_error = make_unique<std::string>( std::move(msg) );
    }
  }//try / catch

  return sm_dataBase.get();
}//database()


const char *ReactionGammaServer::init_error()
{
  std::unique_lock<std::mutex> lock( sm_dataBaseMutex );
  return sm_init_error.get() ? sm_init_error->c_str() : nullptr;
}


ReactionGammaServer::ReactionGammaServer()
{
  throw runtime_error( "A ReactionGammaServer object "
                            "shouldnt ever be created" );
}


ReactionGamma::EnergyAbundance::EnergyAbundance()
  : energy( 0.0 ),
    abundance( 0.0 )
{
}

bool ReactionGamma::EnergyAbundance::less_than( const EnergyAbundance &lhs,
                                                const EnergyAbundance &rhs )
{
  return lhs.energy < rhs.energy;
}

ReactionGamma::Reaction::Reaction()
  : type( NumReactionType ),
    isotopic( false ),
    yield_100_cross_section( 0.0f ),
    targetNuclide( NULL ),
    targetElement( NULL ),
    productNuclide( NULL )
{
}


string ReactionGamma::Reaction::name() const
{
  string answer;

  if( isotopic && targetNuclide )
    answer = targetNuclide->symbol;
  else if( targetElement )
    answer = targetElement->symbol;
  else if( targetNuclide )
    answer = targetNuclide->symbol;

  switch( type )
  {
    case AlphaNeutron:            answer += "(a,n)";        break;
    case NeutronAlpha:            answer += "(n,a)";        break;
    case AlphaProton:             answer += "(a,p)";        break;
    case NeutronCapture:          answer += "(n,g)";        break;
    case NeutronInelasticScatter: answer += "(n,n)";        break; // TODO: Add a prime to the second n, the nuclide suggestion code will then need to be updated - the character to add is probably: "\xE2\x80\xB2", "&prime;", "&#8242;" 
    case AlphaInelasticScatter:   answer += "(a,a)";        break; // TODO: Add a prime to the second a...
    case AnnihilationReaction:    answer =  "Annihilation"; break;
    case NeutronProton:           answer += "(n,p)";        break;
    case NumReactionType:         break;
  }//switch( type )

  return answer;
}//string ReactionGamma::Reaction::name() const

//less_than(...): sorts by atomic number, then by mass number (if available)
//  or else
bool ReactionGamma::Reaction::less_than( const Reaction &lhs,
                                         const Reaction &rhs )
{
  int rhs_an = 0, lhs_an = 0, lhs_mn = 0, rhs_mn = 0;
  if( lhs.targetNuclide )
  {
    lhs_an = lhs.targetNuclide->atomicNumber;
    lhs_mn = lhs.targetNuclide->massNumber;
  }else if( lhs.targetElement )
    lhs_an = lhs.targetElement->atomicNumber;

  if( rhs.targetNuclide )
  {
    rhs_an = rhs.targetNuclide->atomicNumber;
    rhs_mn = rhs.targetNuclide->massNumber;
  }else if( rhs.targetElement )
    rhs_an = rhs.targetElement->atomicNumber;

  if( lhs_an == rhs_an )
    return lhs_mn < rhs_mn;
  return lhs_an < rhs_an;
}//less_than(...)


const vector<const ReactionGamma::DataSource *> &ReactionGamma::Reaction::line_sources(
                                                            const EnergyYield &line ) const
{
  return line.sources.empty() ? sources : line.sources;
}


bool ReactionGamma::Reaction::yield_is_rough( const EnergyYield &line ) const
{
  return (line.yield_type == YieldType::Estimated)
         && (ReactionGamma::ingoing_particle(type) == ReactionGamma::AlphaParticle);
}//yield_is_rough(...)


const ReactionGamma::Reaction::EnergyYield *ReactionGamma::Reaction::nearest_line( const float energy ) const
{
  const EnergyYield *answer = nullptr;
  for( const EnergyYield &line : gammas )
  {
    if( !answer || (fabs(line.energy - energy) < fabs(answer->energy - energy)) )
      answer = &line;
  }
  
  return answer;
}//nearest_line(...)


string ReactionGamma::line_note( const Reaction::EnergyYield &line )
{
  string answer;
  const auto add = [&answer]( const char * const txt ){
    answer += (answer.empty() ? "" : ", ");
    answer += txt;
  };
  
  switch( line.yield_type )
  {
    case Reaction::YieldType::Measured:   break;
    case Reaction::YieldType::Calculated: add( "calculated yield" ); break;
    case Reaction::YieldType::Estimated:  add( "estimated yield" );  break;
    case Reaction::YieldType::Unknown:    add( "yield not known" );  break;
  }//switch( line.yield_type )
  
  if( line.doppler_broadened )
    add( "Doppler broadened" );
  if( line.delayed )
    add( "delayed" );
  if( line.xray )
    add( "x-ray" );
  
  return answer;
}//string line_note( const Reaction::EnergyYield &line )



ReactionGamma::ReactionGamma( const string &sandia_reaction_xml,
                              const SandiaDecay::SandiaDecayDataBase *database )
  : m_decayDatabase( database )
{
  init( sandia_reaction_xml );
}//ReactionGamma constructor


ReactionGamma::~ReactionGamma()
{
  for( ReactionType rt = ReactionType(0);
       rt < NumReactionType;
       rt = ReactionType(rt+1) )
  {
    vector<const Reaction *> &rctns = m_reactions[rt];
    for( size_t i = 0; i < rctns.size(); ++i )
      delete rctns[i];
    rctns.clear();
  }//for( loop over reactions )
}//~ReactionGamma()


ReactionGamma::ReactionParticle ReactionGamma::to_particle( const std::string &label )
{
  if( label=="n" || label=="neutron" || label=="n'" )
    return NeutronParticle;
  else if( label=="p" || label=="proton" )
    return ProtonParticle;
  else if( label=="g" || label=="gamma" )
    return GammaParticle;
  else if( label=="a" || label=="alpha" || label=="a'" )
    return AlphaParticle;
  throw runtime_error( "Particle, " + label + ", is an invalid particle type"
                       " (valid types: a,g,p,n,alpha,gamma,proton,neutron)" );
}//ReactionParticle to_particle( const std::string &label )


ReactionGamma::ReactionParticle ReactionGamma::ingoing_particle( ReactionType type )
{
  switch( type )
  {
    case AlphaNeutron:            return AlphaParticle;
    case NeutronAlpha:            return NeutronParticle;
    case AlphaProton:             return AlphaParticle;
    case NeutronCapture:          return NeutronParticle;
    case NeutronInelasticScatter: return NeutronParticle;
    case AlphaInelasticScatter:   return AlphaParticle;
    case AnnihilationReaction:    return GammaParticle;
    case NeutronProton:           return NeutronParticle;
    case NumReactionType: break;
  }//switch( type )

  throw runtime_error( "ReactionGamma::ingoing_particle(...): invalid input" );
}//ReactionParticle ingoing_particle( ReactionType type )


ReactionGamma::ReactionParticle ReactionGamma::outgoing_particle( ReactionType type )
{
  switch( type )
  {
    case AlphaNeutron:            return NeutronParticle;
    case NeutronAlpha:            return AlphaParticle;
    case AlphaProton:             return ProtonParticle;
    case NeutronCapture:          return GammaParticle;
    case NeutronInelasticScatter: return NeutronParticle;
    case AlphaInelasticScatter:   return AlphaParticle;
    case AnnihilationReaction:    return GammaParticle;
    case NeutronProton:           return ProtonParticle;
    case NumReactionType: break;
  }//switch( type )

  throw runtime_error( "ReactionGamma::outgoing_particle(...): invalid input" );
}//ReactionParticle outgoing_particle( ReactionType type )

std::string ReactionGamma::gammas( const string &name,
                         vector<ReactionGamma::ReactionPhotopeak> &answer ) const
{
  string reactionNames;
  vector<string> names_added;
  answer.clear();
  
  // If `only_isotope` is non-null, only the lines attributed to that isotope are added
  const auto add_reaction = [&answer,&reactionNames,&names_added]( const Reaction * const rctn,
                                          const SandiaDecay::Nuclide * const only_isotope = nullptr ){
    bool added_line = false;
    for( const Reaction::EnergyYield &ea : rctn->gammas )
    {
      if( only_isotope && (ea.isotope != only_isotope) )
        continue;
      
      added_line = true;
      ReactionPhotopeak rp;
      rp.energy = ea.energy;
      rp.abundance = ea.abundance;
      rp.remark = ea.remark;
      rp.reaction = rctn;
      rp.line = &ea;
      answer.push_back( rp );
    }//for( const EnergyAbundance &ea : rctn->gammas )
    
    if( !added_line )
      return;
    
    // Targets of an element that share a yield scale also share a name; list it once
    const string rctn_name = rctn->name();
    if( std::find( begin(names_added), end(names_added), rctn_name ) == end(names_added) )
    {
      names_added.push_back( rctn_name );
      reactionNames += (reactionNames.empty() ? "" : ",") + rctn_name;
    }
  };//add_reaction lambda

  if( SpecUtils::icontains(name,"ann") )
  {
    assert( m_reactions[AnnihilationReaction].size() > 0 );
    const Reaction *rcnt = m_reactions[AnnihilationReaction][0];
    assert( rcnt->gammas.size() > 0 );
    
    add_reaction( rcnt );
    
    return "Annihilation";
  }//if( SpecUtils::icontains(name,"ann") )
  
  const string::size_type open_paren = name.find( '(' );
  const string::size_type close_paren = name.find( ')', open_paren );
  const string::size_type comma_pos = name.find( ',', open_paren );

  if( open_paren==string::npos || close_paren==string::npos )
    throw runtime_error( "ReactionGamma::gammas(...): must have a opening "
                         "and closing parenthisis" );

  if( comma_pos==string::npos || comma_pos>close_paren )
    throw runtime_error( "ReactionGamma::gammas(...): expected a comma in the"
                         " paranthesis" );

  string label = name.substr( 0, open_paren );
  string first_rctn = name.substr( open_paren+1, comma_pos-open_paren-1 );
  string second_rctn = name.substr( comma_pos+1, close_paren-comma_pos-1 );

  SpecUtils::trim( label );
  SpecUtils::trim( first_rctn );
  SpecUtils::trim( second_rctn );
  SpecUtils::to_lower_ascii( first_rctn );
  SpecUtils::to_lower_ascii( second_rctn );

  const bool is_isotope = (label.find_first_of("0123456789")!=string::npos);

  const SandiaDecay::Element *el = NULL;
  const SandiaDecay::Nuclide *nuc = NULL;

  if( !is_isotope )
  {
    el = m_decayDatabase->element( label );
    if( !el )
      throw runtime_error( "Invalid element: " + label );
  }else
  {
    nuc = m_decayDatabase->nuclide( label );
    if( !nuc )
      throw runtime_error( "Invalid nuclide: " + label );
  }//if( is_isotope )


  const ReactionParticle first_prtcl = to_particle( first_rctn );
  const ReactionParticle second_prtcl = to_particle( second_rctn );

  ReactionType reaction_type;
  if( first_prtcl==AlphaParticle && second_prtcl==NeutronParticle )
    reaction_type = AlphaNeutron;
  else if( first_prtcl==NeutronParticle && second_prtcl==AlphaParticle )
    reaction_type = NeutronAlpha;
  else if( first_prtcl==AlphaParticle && second_prtcl==ProtonParticle )
    reaction_type = AlphaProton;
  else if( first_prtcl==NeutronParticle && second_prtcl==ProtonParticle )
    reaction_type = NeutronProton;
  else if( first_prtcl==NeutronParticle && second_prtcl==GammaParticle )
    reaction_type = NeutronCapture;
  else if( first_prtcl==NeutronParticle && second_prtcl==NeutronParticle )
    reaction_type = NeutronInelasticScatter;
  else if( first_prtcl==AlphaParticle && second_prtcl==AlphaParticle )
    reaction_type = AlphaInelasticScatter;
  else
    throw runtime_error( "Invalid reaction: " + first_rctn + "->"+second_rctn );

  const vector<const Reaction *> &reactions = m_reactions[reaction_type];
  
  if( el )
  {
    // The element's natural-abundance targets: given for the element itself, or attributed to one
    //  of its isotopes; these share one yield scale.  Isotopically-pure targets are not part of it.
    for( const Reaction *rctn : reactions )
    {
      if( !rctn->isotopic && (rctn->targetElement == el) )
        add_reaction( rctn );
    }
  }else
  {
    // Isotopically-pure data for the nuclide, if there is any; otherwise the natural-element lines
    //  attributed to the nuclide.
    for( const bool want_isotopic : {true, false} )
    {
      for( const Reaction *rctn : reactions )
      {
        if( (rctn->targetNuclide == nuc) && (rctn->isotopic == want_isotopic) )
          add_reaction( rctn );
      }
      
      if( !answer.empty() )
        break;
    }//for( const bool want_isotopic : {true, false} )
    
    // Or, the lines of the natural element's data that are attributed to this isotope
    if( answer.empty() )
    {
      for( const Reaction *rctn : reactions )
      {
        if( !rctn->isotopic && !rctn->targetNuclide && rctn->targetElement
           && (rctn->targetElement->atomicNumber == nuc->atomicNumber) )
          add_reaction( rctn, nuc );
      }
    }//if( answer.empty() )
  }//if( el ) / else

  if( answer.empty() )
    throw runtime_error( "Reaction data doesnt contain: " + name );

  return reactionNames;
}//std::vector<ReactionPhotopeak> gammas( const std::string &name ) const


const ReactionGamma::Reaction *ReactionGamma::reaction( const std::string &name ) const
{
  vector<ReactionPhotopeak> lines;
  gammas( name, lines );
  
  const Reaction * const answer = lines.empty() ? nullptr : lines.front().reaction;
  for( const ReactionPhotopeak &line : lines )
  {
    if( line.reaction != answer )
      throw runtime_error( "The reaction data has more than one '" + name + "'" );
  }
  
  if( !answer )
    throw runtime_error( "Reaction data doesnt contain: " + name );
  
  return answer;
}//reaction( name )


void ReactionGamma::reactions( const SandiaDecay::Element *el,
                std::vector<const ReactionGamma::Reaction *> &answer ) const
{
  if( !el )
    return;

  for( ReactionType type = ReactionType(0);
       type < NumReactionType;
       type = ReactionType(type+1) )
  {
    for( const Reaction *rctn : m_reactions[type] )
    {
      const SandiaDecay::Nuclide *nuc = rctn->targetNuclide;
      if( (rctn->targetElement==el)
          || (nuc && (nuc->atomicNumber==el->atomicNumber)) )
        answer.push_back( rctn );
    }//for( const Reaction *rctn : rctns )
  }//for( loop over ReactionType )
}//reactions(...)


void ReactionGamma::reactions( const SandiaDecay::Nuclide *nuc,
                std::vector<const ReactionGamma::Reaction *> &answer ) const
{
  if( !nuc )
    return;

  for( ReactionType type = ReactionType(0);
       type < NumReactionType;
       type = ReactionType(type+1) )
  {
    for( const Reaction *rctn : m_reactions[type] )
    {
      if( rctn->targetNuclide == nuc )
        answer.push_back( rctn );
    }//for( const Reaction *rctn : rctns )
  }//for( loop over ReactionType )
}//reactions(...)


const vector<const ReactionGamma::Reaction *> &ReactionGamma::reactions(
                                                       ReactionType type ) const
{
  if( type >= NumReactionType )
    throw runtime_error( "ReactionGamma::reactions(): invalid reaction type" );

  return m_reactions[type];
}//reactions( ReactionType type )


//reactions(...): looks through all reactions and returns results in 'answer'
//  for every reaction with a gamma in the energy range specified.
//  Note that 'answer' is appended to (not replaced).
//  There is no garuntee of sort order of 'answer'.
void ReactionGamma::reactions( float lower_energy,
                               float upper_energy,
                       vector<ReactionGamma::ReactionPhotopeak> &answer ) const
{
  for( ReactionType type = ReactionType(0);
       type < NumReactionType;
       type = ReactionType(type+1) )
    reactions( lower_energy, upper_energy, reactions(type), answer );
}//reactions(...)


void ReactionGamma::reactions( float lower_energy,
                               float upper_energy,
                        vector<const ReactionGamma::Reaction *> &answer ) const
{
  for( ReactionType type = ReactionType(0);
       type < NumReactionType;
       type = ReactionType(type+1) )
  {
    const vector<const Reaction *> &rctns = m_reactions[type];

    for( size_t i = 0; i < rctns.size(); ++i )
    {
      const Reaction *reaction = rctns[i];
      const vector<Reaction::EnergyYield> &gammas = reaction->gammas;
      for( size_t j = 0; j < gammas.size(); ++j )
      {
        const Reaction::EnergyYield &ea = gammas[j];
        if( ea.energy >= lower_energy && ea.energy <= upper_energy )
        {
          answer.push_back( reaction );
          break;
        }//if( ea.energy >= lower_energy && ea.energy <= upper_energy )
      }//for( size_t j = 0; j < gammas.size(); ++j )
    }//for( size_t i = 0; i < answer.size(); ++i )
  }//for( loop over ReactionType )
}//reactions(...)


//reactions(...): filters the 'input' and places results into 'answer'.
//  Note that 'answer' is appended to (not replaced).
//  There is no garuntee of sort order of 'answer'.
void ReactionGamma::reactions( float lower_energy,
                       float upper_energy,
                       const vector<const Reaction *> &input,
                       vector<ReactionGamma::ReactionPhotopeak> &answer )
{
  for( size_t i = 0; i < input.size(); ++i )
  {
    const Reaction *reaction = input[i];

    const vector<Reaction::EnergyYield> &gammas = reaction->gammas;
    for( size_t j = 0; j < gammas.size(); ++j )
    {
      const Reaction::EnergyYield &ea = gammas[j];
      if( ea.energy >= lower_energy && ea.energy <= upper_energy )
      {
        ReactionPhotopeak photopeak;
        photopeak.abundance = ea.abundance;
        photopeak.energy = ea.energy;
        photopeak.remark = ea.remark;
        photopeak.reaction = reaction;
        photopeak.line = &ea;
        answer.push_back( photopeak );
      }//if( ea.energy >= lower_energy && ea.energy <= upper_energy )
    }//for( size_t j = 0; j < gammas.size(); ++j )
  }//for( size_t i = 0; i < answer.size(); ++i )
}//void ReactionGamma::reactions(...)


const vector<unique_ptr<const ReactionGamma::DataSource>> &ReactionGamma::data_sources() const
{
  return m_data_sources;
}


const ReactionGamma::DataSource *ReactionGamma::data_source( const std::string &id ) const
{
  for( const unique_ptr<const DataSource> &src : m_data_sources )
  {
    if( src->id == id )
      return src.get();
  }
  
  return nullptr;
}//data_source( id )


vector<const ReactionGamma::DataSource *> ReactionGamma::parse_source_ids( const string &ids ) const
{
  vector<const DataSource *> answer;
  
  vector<string> fields;
  SpecUtils::split( fields, ids, ", \t\n\r" );
  for( const string &id : fields )
  {
    if( id.empty() )
      continue;
    
    const DataSource * const src = data_source( id );
    if( !src )
      throw runtime_error( "ReactionGamma: data source '" + id + "' is not in the <sources> list" );
    
    if( std::find( begin(answer), end(answer), src ) == end(answer) )
      answer.push_back( src );
  }//for( const string &id : fields )
  
  return answer;
}//parse_source_ids(...)


void ReactionGamma::populate_reaction( const rapidxml::xml_node<char> *parent,
                        ReactionType type,
                        vector<const ReactionGamma::Reaction *>  &results )
{
  if( !results.empty() )
    throw runtime_error( "ReactionGamma::populate_reaction(...) expects empty "
                         "results passed in" );

  if( !m_decayDatabase )
    throw runtime_error( "ReactionGamma::populate_reaction(...) invalid nuclide"
                         " database ptr" );

  if( !parent )
  {
    cerr << "populate_reaction(...): Warning, null node passed in for reaction="
         << type << endl;
    return;
  }//if( !parent )
  
  const SandiaDecay::SandiaDecayDataBase * const db = m_decayDatabase;
  
  // A section may give the source and conditions of all its targets; a target may override them
  const string section_conditions = attrib_value( parent, "conditions" );
  const vector<const DataSource *> section_sources = parse_source_ids( attrib_value( parent, "src" ) );

  try
  {
    for( const rapidxml::xml_node<char> *node = parent->first_node( "target", 6 );
        node;
        node = node->next_sibling( "target", 6 ) )
    {
      // A target gives its nuclide (or element), and product, as attributes, and its lines as
      //  <line> elements.  Before 2026 these were all child elements, with the energies and the
      //  yields in two separate lists; that form is still read.
      const rapidxml::xml_node<char> * const remark_node = node->first_node( "remark", 6 );
      const rapidxml::xml_node<char> * const first_line_node = node->first_node( "line", 4 );
      
      unique_ptr<Reaction> rctn = make_unique<Reaction>();
      rctn->type = type;
      
      const string nuclide_name = attrib_or_child_value( node, "nuclide" );
      if( nuclide_name.empty() )
        throw runtime_error( "ReactionGamma::populate_reaction(...) No nuclide given for a target" );
      
      if( remark_node && remark_node->value_size() )
        rctn->remark.append( remark_node->value(), remark_node->value_size() );
      
      rctn->conditions = attrib_value( node, "conditions" );
      if( rctn->conditions.empty() )
        rctn->conditions = section_conditions;
      
      rctn->sources = parse_source_ids( attrib_value( node, "src" ) );
      if( rctn->sources.empty() )
        rctn->sources = section_sources;
      
      const bool nucNameHasNumbers = (nuclide_name.find_first_of("0123456789") != string::npos);
      
      rctn->targetNuclide = nucNameHasNumbers ? db->nuclide(nuclide_name) : nullptr;
      if( rctn->targetNuclide )
        rctn->targetElement = db->element( rctn->targetNuclide->atomicNumber );
      else
        rctn->targetElement = db->element(nuclide_name);

      // (`db->element(...)` ignores the numbers, so would take an unknown isotope as the natural element)
      if( !rctn->targetElement || (nucNameHasNumbers && !rctn->targetNuclide) )
        throw runtime_error( "ReactionGamma::populate_reaction(...) Couldn't "
                             "find a isotope or element by the name '" + nuclide_name
                              + "', for a target." );
      
      rctn->isotopic = attrib_is_true( node, "isotopic" );
      if( rctn->isotopic && !rctn->targetNuclide )
        throw runtime_error( "ReactionGamma::populate_reaction(...) target '" + nuclide_name
                             + "' is marked isotopic, but is not a nuclide." );
      
      const string xs100_str = attrib_value( node, "xs100" );
      if( !xs100_str.empty() )
      {
        rctn->yield_100_cross_section
                = static_cast<float>( parse_data_float( xs100_str, (nuclide_name + " xs100").c_str() ) );
        if( rctn->yield_100_cross_section <= 0.0f )
          throw runtime_error( "ReactionGamma::populate_reaction(...) target '" + nuclide_name
                               + "' has an invalid xs100." );
      }

      // The product is optional, and for natural-element data may be the element
      const string product_name = attrib_or_child_value( node, "product" );
      if( product_name.find_first_of("0123456789") != string::npos )
        rctn->productNuclide = db->nuclide( product_name );
      
      if( first_line_node )
      {
        for( const rapidxml::xml_node<char> *line = first_line_node;
             line;
             line = line->next_sibling( "line", 4 ) )
        {
          const string where = nuclide_name + " target";
          
          Reaction::EnergyYield val;
          const string energy_str = attrib_value( line, "energy" );
          if( energy_str.empty() )
            throw runtime_error( "ReactionGamma::populate_reaction(...) a line of the " + where
                                 + " has no energy" );
          
          val.energy = parse_data_float( energy_str, where.c_str() );
          if( !(val.energy > 0.0f) )
            throw runtime_error( "ReactionGamma::populate_reaction(...) a line of the " + where
                                 + " has an energy that is not positive" );
          val.energy *= static_cast<float>(PhysicalUnits::keV);
          
          // No "yield" attribute means the yield is not known
          const rapidxml::xml_attribute<char> * const yield_att = line->first_attribute( "yield", 5 );
          const string yield_type = attrib_value( line, "yield_type" );
          
          if( yield_att )
          {
            const string yield_str( yield_att->value(), yield_att->value_size() );
            // (double division, then narrowed, as the pre-2026 format reading has always done)
            val.abundance = static_cast<float>( parse_data_float( yield_str, where.c_str() ) / 100.0 );
            
            // (a line whose yield is not known has no yield attribute, rather than a zero)
            if( !(val.abundance > 0.0f) )
              throw runtime_error( "ReactionGamma::populate_reaction(...) a line of the " + where
                                   + " has a yield that is not positive" );
            
            if( yield_type.empty() || (yield_type == "measured") )
              val.yield_type = Reaction::YieldType::Measured;
            else if( yield_type == "calculated" )
              val.yield_type = Reaction::YieldType::Calculated;
            else if( yield_type == "estimated" )
              val.yield_type = Reaction::YieldType::Estimated;
            else
              throw runtime_error( "ReactionGamma::populate_reaction(...) invalid yield_type '"
                                   + yield_type + "' for a line of the " + where );
            
            const string uncert_str = attrib_value( line, "yield_uncert" );
            if( !uncert_str.empty() )
            {
              val.abundance_uncert = static_cast<float>( parse_data_float( uncert_str, where.c_str() ) / 100.0 );
              if( val.abundance_uncert < 0.0f )
                throw runtime_error( "ReactionGamma::populate_reaction(...) a line of the " + where
                                     + " has a negative yield uncertainty" );
            }//if( !uncert_str.empty() )
          }else
          {
            if( !yield_type.empty() && (yield_type != "unknown") )
              throw runtime_error( "ReactionGamma::populate_reaction(...) a line of the " + where
                                   + " has a yield_type, but no yield" );
            
            val.abundance = 0.0f;
            val.yield_type = Reaction::YieldType::Unknown;
          }//if( yield_att ) / else
          
          val.remark = attrib_value( line, "remark" );
          val.doppler_broadened = attrib_is_true( line, "doppler" );
          val.delayed = attrib_is_true( line, "delayed" );
          val.xray = attrib_is_true( line, "xray" );
          val.sources = parse_source_ids( attrib_value( line, "src" ) );
          
          const string iso_str = attrib_value( line, "iso" );
          if( !iso_str.empty() )
          {
            val.isotope = db->nuclide( iso_str );
            if( !val.isotope )
              throw runtime_error( "ReactionGamma::populate_reaction(...) invalid isotope '" + iso_str
                                   + "' for a line of the " + where );
            
            if( rctn->targetElement && (val.isotope->atomicNumber != rctn->targetElement->atomicNumber) )
              throw runtime_error( "ReactionGamma::populate_reaction(...) isotope '" + iso_str
                                   + "' is not of the element of the " + where );
            
            if( val.isotope == rctn->targetNuclide )  //nothing to add to the target
              val.isotope = nullptr;
          }//if( !iso_str.empty() )
          
          rctn->gammas.push_back( std::move(val) );
        }//for( loop over <line> nodes )
      }else
      {
        // Pre-2026 format: <energies><energy>..</energy>...</energies> and
        //  <yields><yield>...</yield>...</yields>, where every line has a yield.
        const rapidxml::xml_node<char> *energies_node = node->first_node( "energies", 8 );
        const rapidxml::xml_node<char> *yeilds_node   = node->first_node( "yields", 6 );
        
        if( !energies_node )
          throw runtime_error( "ReactionGamma::populate_reaction(...) Could not "
                              "find lines or energies node for a target" );
        if( !yeilds_node )
          throw runtime_error( "ReactionGamma::populate_reaction(...) Could not "
                              "find yields node for a target" );
        
        for( const rapidxml::xml_node<char> *enode = energies_node->first_node( "energy", 6 );
            enode;
            enode = enode->next_sibling( "energy", 6 ) )
        {
          if( enode->value() )
          {
            const string str( enode->value(), enode->value_size() );
            Reaction::EnergyYield val;
            val.energy = parse_data_float( str, "energy" );
            val.energy *= static_cast<float>(PhysicalUnits::keV);
            
            const rapidxml::xml_attribute<char> *remark = enode->first_attribute( "remark", 6 );
            if( remark && remark->value_size() )
              val.remark.append( remark->value(), remark->value_size() );
            
            rctn->gammas.push_back( val );
          }//if( enode->value() )
        }//for( loop over energy nodes )
        
        size_t yeild_num = 0;
        for( const rapidxml::xml_node<char> *ynode = yeilds_node->first_node( "yield", 5 );
            ynode;
            ynode = ynode->next_sibling( "yield", 5 ) )
        {
          if( ynode->value() )
          {
            if( yeild_num >= rctn->gammas.size() )
              throw runtime_error( "ReactionGamma::populate_reaction(...) Less "
                                  "energies than yields" );
            
            const string str( ynode->value(), ynode->value_size() );
            rctn->gammas[yeild_num].abundance = parse_data_float( str, "yield" );
            rctn->gammas[yeild_num].abundance /= 100.0;
            
            const rapidxml::xml_attribute<char> *remark = ynode->first_attribute( "remark", 6 );
            if( remark && remark->value_size() )
            {
              if( !rctn->gammas[yeild_num].remark.empty() )
                rctn->gammas[yeild_num].remark += ". ";
              rctn->gammas[yeild_num].remark.append( remark->value(), remark->value_size() );
            }//if( remark && remark->value_size() )
            
            ++yeild_num;
          }//if( ynode->value() )
        }//for( loop over yeild nodes )
        
        if( yeild_num != rctn->gammas.size() )
          throw runtime_error( "ReactionGamma::populate_reaction(...) Less yields"
                              " than energies" );
      }//if( first_line_node ) / else

      results.push_back( rctn.release() );
    }//for( loop over targets )
    
    merge_element_targets( results );
  }catch( exception &e )
  {
    cerr << e.what() << endl;
    for( size_t i = 0; i < results.size(); ++i )
      delete results[i];
    results.clear();
    throw;
  }//try / catch
}//void populate_reaction(...)




void ReactionGamma::init( const string &input )
{
  using namespace rapidxml;

  vector<char> inputdata;
  SpecUtils::load_file_data( input.c_str(), inputdata );

  xml_document<char> document;
  document.parse<parse_normalize_whitespace | parse_trim_whitespace>( &inputdata.front() );
  const rapidxml::xml_node<char> *doc_node = document.first_node();

  if( !doc_node )
    throw runtime_error( "No document node in " + input );
  
  // The bibliography; targets and lines refer to its entries by id
  const rapidxml::xml_node<char> * const sources_node = doc_node->first_node( "sources", 7 );
  for( const rapidxml::xml_node<char> *src_node = sources_node ? sources_node->first_node( "source", 6 ) : nullptr;
      src_node;
      src_node = src_node->next_sibling( "source", 6 ) )
  {
    unique_ptr<DataSource> src = make_unique<DataSource>();
    src->id = attrib_value( src_node, "id" );
    src->citation = attrib_value( src_node, "citation" );
    src->url = attrib_value( src_node, "url" );
    
    if( src->id.empty() || (src->id.find_first_of(", \t\n\r") != string::npos) )
      throw runtime_error( "ReactionGamma: a <source> has a missing or invalid id ('" + src->id + "')" );
    if( data_source( src->id ) )
      throw runtime_error( "ReactionGamma: <source> id '" + src->id + "' is used more than once" );
    
    m_data_sources.push_back( std::move(src) );
  }//for( loop over <source> nodes )

  const rapidxml::xml_node<char> *alphaneutron_node = doc_node->first_node( "alphaneutron", 12 );
  const rapidxml::xml_node<char> *neutronalpha_node = doc_node->first_node( "neutronalpha", 12 );
  const rapidxml::xml_node<char> *neutronproton_node = doc_node->first_node( "neutronproton", 13 );
  const rapidxml::xml_node<char> *alphaproton_node = doc_node->first_node( "alphaproton", 11 );
  const rapidxml::xml_node<char> *capture_node = doc_node->first_node( "neutroncapture", 14 );
  const rapidxml::xml_node<char> *scatter_node = doc_node->first_node( "neutroninelasticscatter", 23 );
  const rapidxml::xml_node<char> *alpha_scatter_node = doc_node->first_node( "alphainelasticscatter", 21 );

  populate_reaction( alphaneutron_node, AlphaNeutron, m_reactions[AlphaNeutron] );
  populate_reaction( neutronalpha_node, NeutronAlpha, m_reactions[NeutronAlpha] );
  populate_reaction( alphaproton_node, AlphaProton, m_reactions[AlphaProton] );
  populate_reaction( capture_node, NeutronCapture, m_reactions[NeutronCapture] );
  populate_reaction( scatter_node, NeutronInelasticScatter, m_reactions[NeutronInelasticScatter] );
  populate_reaction( alpha_scatter_node, AlphaInelasticScatter, m_reactions[AlphaInelasticScatter] );
  
  // Files from before 2026 do not have this section
  if( neutronproton_node )
    populate_reaction( neutronproton_node, NeutronProton, m_reactions[NeutronProton] );
  
  Reaction *annrctn = new Reaction();
  annrctn->type = AnnihilationReaction;
  annrctn->gammas.resize( 1 );
  annrctn->gammas.back().energy = 510.99891f;
  annrctn->gammas.back().abundance = 1.0f;
  m_reactions[AnnihilationReaction].push_back( annrctn );
}//void ReactionGamma::init(...)
