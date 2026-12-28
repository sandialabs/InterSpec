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
#include <cstdio>
#include <limits>
#include <string>
#include <vector>
#include <cstddef>
#include <iomanip>
#include <sstream>
#include <iostream>
#include <algorithm>
#include <stdexcept>

#include <Eigen/Dense>  // eigenvalues for the positive-semi-definite check, Cholesky for the URL form

#include "rapidxml/rapidxml.hpp"

#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/RapidXmlUtils.hpp"

#include "io/ContentHasher.h"

#include "InterSpec/XmlUtils.hpp"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/DetectorEfficiency.h"
#include "InterSpec/DetectorPeakResponse.h"

using namespace std;

const double DetectorEfficiencyUncert::sm_defaultLogEnergyCorrLength = 0.5;
const double DetectorEfficiencyUncert::sm_defaultEccCorrLength = 0.35;
const double DetectorEfficiencyUncert::sm_fullyCorrelatedLength = 1.0e6;
const size_t DetectorEfficiencyUncert::sm_maxCovarianceNodes = 100;

namespace
{
  // Mirrors of file-local helpers in DetectorPeakResponse.cpp, for encoding
  //  float arrays into app-url query values.
  template<typename T>
  string to_url_flt_array( const std::vector<T> &vals, const size_t num_sig_fig )
  {
    string answer;
    for( size_t i = 0; i < vals.size(); ++i )
      answer += (i ? "*" : "") + SpecUtils::printCompact( vals[i], num_sig_fig );
    return answer;
  }//string to_url_flt_array

  vector<float> from_url_flt_array( const string &val )
  {
    vector<float> answer;
    vector<string> parts;
    SpecUtils::split( parts, val, "*" );
    for( const string &v : parts )
    {
      float vf;
      if( !(stringstream(v) >> vf) )
        throw runtime_error( "Invalid float array entry '" + v + "'" );
      answer.push_back( vf );
    }//for( const string &v : parts )

    return answer;
  }//from_url_flt_array(...)


  /** To make a coefficient covariance that only just is not positive definite factor, earlier versions
   added the first of these that is enough, times its largest element, to its diagonal.  URLs they made
   are checked for these exact values.
   */
  const double ns_factor_jitters[] = { 0.0, 1.0E-12, 1.0E-9, 1.0E-6, 1.0E-4 };


  /** Whether the Cholesky factor of a coefficient covariance still has the uncertainty of the
   efficiency in it when its values are rounded to `num_digits` digits, as in a URL.

   For an equation in keV, or at low energies, the terms of the uncertainty nearly cancel each other,
   and what was rounded off them can be more than their sum.  Up to four digits means that an earlier
   version made the URL.  It kept the covariance as floats, and had to add much more than the
   uncertainty to the diagonal (see #ns_factor_jitters) if those did not factor.

   @param L The n by n lower triangular factor, row-major.
   @param energyUnits The energy units the covariance is for.
   @param max_rounding The largest acceptable ratio of the rounding to the variance of the efficiency.
   @param negligible_rounding A rounding of the variance that is acceptable whatever the variance is.
   @param energy_step The ratio of the energies to check at; with as many terms as there are different
          energies, the variance can be a hundred times less at a line than a few percent away from it.
   */
  bool cov_factor_is_precise( const vector<double> &L, const size_t n, const double energyUnits,
                              const size_t num_digits, const double max_rounding,
                              const double negligible_rounding, const double energy_step )
  {
    const bool earlier_version = (num_digits <= 4);

    double max_diag = 0.0;
    vector<double> cov( n*n, 0.0 ), rounding_var( n*n, 0.0 ), powers( n, 0.0 );
    for( size_t i = 0; i < n; ++i )
    {
      for( size_t j = 0; j < n; ++j )
      {
        for( size_t k = 0; k <= std::min(i,j); ++k )
          cov[i*n + j] += L[i*n + k] * L[j*n + k];

        if( L[i*n + j] != 0.0 )
        {
          const double exponent = std::floor( std::log10( fabs(L[i*n + j]) ) );
          const double last_digit = std::pow( 10.0, exponent + 1.0 - static_cast<double>(num_digits) );
          rounding_var[i*n + j] = last_digit * last_digit / 12.0;
        }
      }//for( size_t j = 0; j < n; ++j )
      max_diag = std::max( max_diag, cov[i*n + i] );
    }//for( size_t i = 0; i < n; ++i )

    for( const double jitter : ns_factor_jitters )
    {
      if( (jitter > 0.0) && !earlier_version )
        break;

      // `possible`: this could have been added to the diagonal, i.e. what is left without it is not
      //  negative.  `lost`: if so, what is left can not be told from rounding.
      bool possible = true, lost = false;
      for( double energy = 5.0*PhysicalUnits::keV; energy < 3.0*PhysicalUnits::MeV; energy *= energy_step )
      {
        const double lnx = std::log( energy / energyUnits );
        for( size_t i = 0; i < n; ++i )
          powers[i] = std::pow( lnx, static_cast<double>(i) );

        double variance = 0.0, factor_rounding = 0.0, sum_sq_terms = 0.0, added = 0.0;
        for( size_t i = 0; i < n; ++i )
        {
          double component = 0.0;
          for( size_t j = 0; j < n; ++j )
          {
            component += L[j*n + i] * powers[j];
            factor_rounding += rounding_var[j*n + i] * powers[j] * powers[j];

            const double term = cov[i*n + j] * powers[i] * powers[j];
            sum_sq_terms += term * term;
          }//for( size_t j = 0; j < n; ++j )

          variance += component * component;
          added += jitter * max_diag * powers[i] * powers[i];
        }//for( size_t i = 0; i < n; ++i )

        double rounding_sq = 4.0*variance*factor_rounding/n;
        if( earlier_version )  //twice the expected size, since it factoring selects for larger ones
          rounding_sq += std::pow( 0.5*std::numeric_limits<float>::epsilon(), 2.0 ) * sum_sq_terms;

        double rounding = factor_rounding + std::sqrt( rounding_sq );
        if( earlier_version )  //the largest element, and so what was added, is only known to four digits
          rounding += 1.0E-3*added;

        const double left = variance - added;
        possible = possible && (left > -2.0*rounding);

        // That it is the same as what could have been added may be a coincidence, so an uncertainty of
        //  less than 5% is not worth losing the covariance for
        lost = lost || ((rounding > max_rounding*fabs(left))
                        && ((jitter > 0.0) ? (added > 0.05*0.05) : (rounding > negligible_rounding)));
      }//for( loop over energies )

      if( possible && lost )
        return false;
    }//for( const double jitter : ns_factor_jitters )

    return true;
  }//cov_factor_is_precise(...)


  /** Same, for the factor of an equation's covariance in a URL that is read, so a rounding that matters less is accepted. */
  bool url_factor_is_precise( const vector<double> &L, const size_t n, const double energyUnits, const size_t num_digits )
  {
    return cov_factor_is_precise( L, n, energyUnits, num_digits, 0.5, 0.02*0.02, 1.05 );
  }//url_factor_is_precise(...)


  /** Whether a coefficient covariance that was saved as floats was made from a factor with four digits, i.e., an earlier
   version read the detector from a URL, before it was saved.  The first column of the factor, C_i0/sqrt(C_00), can always
   be told from the matrix, even if the others were lost to rounding. */
  bool is_from_url_factor( const vector<double> &cov, const size_t n )
  {
    if( !n || !(cov[0] > 0.0) )
      return false;

    for( size_t i = 0; i < n; ++i )
    {
      const double value = cov[i*n] / std::sqrt( cov[0] );
      const double exponent = std::floor( std::log10( std::max( fabs(value), 1.0E-300 ) ) );
      const double last_digit = std::pow( 10.0, std::min( exponent - 3.0, 0.0 ) );  //all digits before the point were written
      if( fabs( value - last_digit*std::round( value/last_digit ) ) > 3.0E-7*fabs(value) )
        return false;
    }
    return true;
  }//is_from_url_factor(...)


  /** Appends a node containing the floats, printed with enough digits to
   round-trip exactly, as a space separated list.
   */
  void append_float_list_node( ::rapidxml::xml_node<char> *parent,
                               ::rapidxml::xml_document<char> *doc,
                               const char *name,
                               const vector<float> &values )
  {
    char buffer[64];
    stringstream valstrm;
    for( size_t i = 0; i < values.size(); ++i )
    {
      // A covariance is mostly exact zeros (uncorrelated nodes): "0" reads back the same
      if( values[i] == 0.0f )
        snprintf( buffer, sizeof(buffer), "0" );
      else
        snprintf( buffer, sizeof(buffer), "%1.8E", values[i] );
      valstrm << (i ? " " : "") << buffer;
    }

    const char *val = doc->allocate_string( valstrm.str().c_str() );
    ::rapidxml::xml_node<char> *node = doc->allocate_node( ::rapidxml::node_element,
                                                           doc->allocate_string(name), val );
    parent->append_node( node );
  }//append_float_list_node(...)


  vector<float> parse_float_list_node( const ::rapidxml::xml_node<char> *parent,
                                       const char *name )
  {
    vector<float> answer;
    const ::rapidxml::xml_node<char> *node = parent->first_node( name );
    if( node && node->value_size() )
    {
      if( !XmlUtils::parse_exact_floats( node->value(), node->value_size(), answer ) )
        throw runtime_error( string("Invalid float list in <") + name + ">" );
    }
    return answer;
  }//parse_float_list_node(...)


  /** Same as #append_float_list_node, but for doubles. */
  void append_double_list_node( ::rapidxml::xml_node<char> *parent,
                                ::rapidxml::xml_document<char> *doc,
                                const char *name,
                                const vector<double> &values )
  {
    stringstream valstrm;
    valstrm << std::setprecision( std::numeric_limits<double>::max_digits10 );
    for( size_t i = 0; i < values.size(); ++i )
      valstrm << (i ? " " : "") << values[i];

    const char *val = doc->allocate_string( valstrm.str().c_str() );
    parent->append_node( doc->allocate_node( ::rapidxml::node_element, doc->allocate_string(name), val ) );
  }//append_double_list_node(...)


  vector<double> parse_double_list_node( const ::rapidxml::xml_node<char> *parent,
                                         const char *name )
  {
    vector<double> answer;
    const ::rapidxml::xml_node<char> *node = parent->first_node( name );
    if( !node )
      return answer;

    string text( node->value(), node->value_size() );
    std::replace( begin(text), end(text), ',', ' ' );
    stringstream valstrm( text );
    for( double val; valstrm >> val; )
      answer.push_back( val );
    if( !valstrm.eof() )
      throw runtime_error( string("Invalid number list in <") + name + ">" );

    return answer;
  }//parse_double_list_node(...)


  bool same_energy_units( const double lhs, const double rhs )
  {
    return (fabs(lhs - rhs) <= 1.0E-6*fabs(rhs));
  }


  /** Build the (n_req x n_node) interpolation operator L: linear in
   log-energy between bracketing nodes, constant extrapolation beyond the
   ends.  Rows are convex combinations of node values, so L*C*L^T is PSD
   whenever C is.
   */
  vector<double> interpolation_weights( const vector<double> &energies,
                                        const vector<float> &nodes )
  {
    const size_t nreq = energies.size();
    const size_t nnode = nodes.size();
    vector<double> L( nreq * nnode, 0.0 );

    for( size_t i = 0; i < nreq; ++i )
    {
      const double energy = energies[i];

      if( (nnode == 1) || (energy <= nodes.front()) )
      {
        L[i*nnode + 0] = 1.0;
        continue;
      }

      if( energy >= nodes.back() )
      {
        L[i*nnode + (nnode - 1)] = 1.0;
        continue;
      }

      // Find first node strictly greater than energy
      size_t j = 1;
      while( (j < nnode) && (nodes[j] <= energy) )
        ++j;

      assert( (j >= 1) && (j < nnode) );

      const double lnE = std::log( energy );
      const double lnLow = std::log( static_cast<double>(nodes[j-1]) );
      const double lnUp = std::log( static_cast<double>(nodes[j]) );
      const double w = (lnUp > lnLow) ? ((lnE - lnLow) / (lnUp - lnLow)) : 0.0;

      L[i*nnode + (j-1)] = 1.0 - w;
      L[i*nnode + j] = w;
    }//for( size_t i = 0; i < nreq; ++i )

    return L;
  }//interpolation_weights(...)
}//namespace


DetectorEfficiencyUncert::DetectorEfficiencyUncert()
  : m_covEnergies{},
    m_covMatrix{},
    m_coefCovMatrix{},
    m_coefCovUnits( PhysicalUnits::MeV ),
    m_corrLength( -1.0 )
{
}//DetectorEfficiencyUncert()


bool DetectorEfficiencyUncert::hasNodeCovariance() const
{
  return !m_covEnergies.empty();
}


bool DetectorEfficiencyUncert::isEmpty() const
{
  return m_covEnergies.empty() && m_coefCovMatrix.empty();
}


vector<double> DetectorEfficiencyUncert::nodeFracCovariance( const vector<double> &energies ) const
{
  const size_t nreq = energies.size();
  vector<double> answer( nreq * nreq, 0.0 );

  const size_t nnode = m_covEnergies.size();
  if( !nnode )
    return answer;

  assert( m_covMatrix.size() == (nnode * nnode) );

  const vector<double> L = interpolation_weights( energies, m_covEnergies );

  // tmp = L * C, size (nreq x nnode)
  vector<double> tmp( nreq * nnode, 0.0 );
  for( size_t i = 0; i < nreq; ++i )
  {
    for( size_t k = 0; k < nnode; ++k )
    {
      const double l_ik = L[i*nnode + k];
      if( l_ik == 0.0 )
        continue;
      for( size_t j = 0; j < nnode; ++j )
        tmp[i*nnode + j] += l_ik * static_cast<double>( m_covMatrix[k*nnode + j] );
    }
  }//for( size_t i = 0; i < nreq; ++i )

  // answer = tmp * L^T, size (nreq x nreq)
  for( size_t i = 0; i < nreq; ++i )
  {
    for( size_t j = 0; j < nreq; ++j )
    {
      double sum = 0.0;
      for( size_t k = 0; k < nnode; ++k )
        sum += tmp[i*nnode + k] * L[j*nnode + k];
      answer[i*nreq + j] = sum;
    }
  }//for( size_t i = 0; i < nreq; ++i )

  return answer;
}//nodeFracCovariance(...)


vector<double> DetectorEfficiencyUncert::efficiencyFracCovariance( const vector<double> &energies ) const
{
  return nodeFracCovariance( energies );
}//efficiencyFracCovariance(...)


vector<double> DetectorEfficiencyUncert::fracUncertainties( const vector<double> &energies ) const
{
  const size_t nreq = energies.size();
  const vector<double> cov = efficiencyFracCovariance( energies );

  vector<double> answer( nreq, 0.0 );
  for( size_t i = 0; i < nreq; ++i )
    answer[i] = std::sqrt( std::max( 0.0, cov[i*nreq + i] ) );

  return answer;
}//fracUncertainties(...)


shared_ptr<DetectorEfficiencyUncert> DetectorEfficiencyUncert::fromPointUncerts(
                                            const vector<float> &energies,
                                            const vector<float> &fracUncerts,
                                            const double corrLength )
{
  return fromCorrelatedPlusDiagonal( energies, fracUncerts, {}, corrLength );
}//fromPointUncerts(...)


shared_ptr<DetectorEfficiencyUncert> DetectorEfficiencyUncert::fromCorrelatedPlusDiagonal(
                                            const vector<float> &energies,
                                            const vector<float> &correlatedFrac,
                                            const vector<float> &uncorrelatedFrac,
                                            const double corrLength )
{
  const bool have_diag = !uncorrelatedFrac.empty();

  if( energies.size() != correlatedFrac.size() )
    throw runtime_error( "DetectorEfficiencyUncert::fromCorrelatedPlusDiagonal: number of"
                         " energies and correlated uncertainties must match" );

  if( have_diag && (uncorrelatedFrac.size() != energies.size()) )
    throw runtime_error( "DetectorEfficiencyUncert::fromCorrelatedPlusDiagonal: uncorrelated"
                         " uncertainties must be empty or match the number of energies" );

  if( energies.empty() )
    throw runtime_error( "DetectorEfficiencyUncert::fromCorrelatedPlusDiagonal: no input points" );

  // Sort by energy (carrying both uncertainty components), removing exact-duplicate
  //  energies (keeping the first).
  struct Node{ float energy; float corr; float uncorr; };
  vector<Node> pts;
  pts.reserve( energies.size() );
  for( size_t i = 0; i < energies.size(); ++i )
  {
    const float uncorr = have_diag ? uncorrelatedFrac[i] : 0.0f;

    if( (energies[i] <= 0.0f) || IsNan(energies[i]) || IsInf(energies[i]) )
      throw runtime_error( "DetectorEfficiencyUncert::fromCorrelatedPlusDiagonal: energies must be > 0" );
    if( (correlatedFrac[i] < 0.0f) || IsNan(correlatedFrac[i]) || IsInf(correlatedFrac[i]) )
      throw runtime_error( "DetectorEfficiencyUncert::fromCorrelatedPlusDiagonal: correlated uncertainties must be >= 0" );
    if( (uncorr < 0.0f) || IsNan(uncorr) || IsInf(uncorr) )
      throw runtime_error( "DetectorEfficiencyUncert::fromCorrelatedPlusDiagonal: uncorrelated uncertainties must be >= 0" );

    pts.push_back( Node{ energies[i], correlatedFrac[i], uncorr } );
  }//for( size_t i = 0; i < energies.size(); ++i )

  std::stable_sort( begin(pts), end(pts),
    []( const Node &lhs, const Node &rhs ) -> bool {
      return lhs.energy < rhs.energy;
  } );

  pts.erase( std::unique( begin(pts), end(pts),
    []( const Node &lhs, const Node &rhs ) -> bool {
      return lhs.energy == rhs.energy;
  } ), end(pts) );

  // With more points than the covariance may have nodes, neighboring ones are merged: besides the first and last, there is
  //  then one node for each of a number of energy ranges that are equally wide in log-energy.  These are much narrower than
  //  the distance the uncertainties are correlated over, so practically nothing is lost.
  if( pts.size() > sm_maxCovarianceNodes )
  {
    const size_t num_ranges = sm_maxCovarianceNodes - 2;
    const double log_lower = std::log( static_cast<double>(pts.front().energy) );
    const double log_width = std::log( static_cast<double>(pts.back().energy) ) - log_lower;

    vector<Node> merged( 1, pts.front() );
    size_t current_range = num_ranges, num_in_range = 0;
    for( size_t i = 1; (i + 1) < pts.size(); ++i )
    {
      const Node &pt = pts[i];
      const double frac = (std::log( static_cast<double>(pt.energy) ) - log_lower) / log_width;
      const size_t range = std::min( static_cast<size_t>( frac*num_ranges ), num_ranges - 1 );
      if( range != current_range )
      {
        merged.push_back( pt );
        current_range = range;
        num_in_range = 1;
        continue;
      }

      // The average energy, and the root-mean-square of the uncertainties
      const float weight = 1.0f / (++num_in_range);
      Node &node = merged.back();
      node.energy += weight * (pt.energy - node.energy);
      node.corr = std::sqrt( (1.0f - weight)*node.corr*node.corr + weight*pt.corr*pt.corr );
      node.uncorr = std::sqrt( (1.0f - weight)*node.uncorr*node.uncorr + weight*pt.uncorr*pt.uncorr );
    }//for( loop over points between the first and last )

    merged.push_back( pts.back() );
    pts = std::move( merged );
  }//if( pts.size() > sm_maxCovarianceNodes )

  const size_t nnode = pts.size();
  vector<float> node_energies( nnode ), cov( nnode * nnode, 0.0f );
  for( size_t i = 0; i < nnode; ++i )
    node_energies[i] = pts[i].energy;

  for( size_t j = 0; j < nnode; ++j )
  {
    for( size_t k = j; k < nnode; ++k )
    {
      double rho = (j == k) ? 1.0 : 0.0;
      if( (j != k) && (corrLength > 0.0) )
      {
        const double dlne = std::log( static_cast<double>(pts[j].energy) )
                            - std::log( static_cast<double>(pts[k].energy) );
        rho = std::exp( -0.5 * std::pow( dlne / corrLength, 2.0 ) );
      }

      double c_jk = rho * pts[j].corr * pts[k].corr;
      if( j == k )
        c_jk += static_cast<double>(pts[j].uncorr) * pts[j].uncorr;  //add the diagonal term

      cov[j*nnode + k] = static_cast<float>( c_jk );
      cov[k*nnode + j] = static_cast<float>( c_jk );
    }//for( size_t k = j; k < nnode; ++k )
  }//for( size_t j = 0; j < nnode; ++j )

  auto answer = make_shared<DetectorEfficiencyUncert>();
  answer->setNodeCovariance( node_energies, cov );
  answer->m_corrLength = (corrLength > 0.0) ? corrLength : -1.0;

  // Provenance, taken from the sorted/de-duplicated nodes so it stays index-aligned with them.
  vector<float> corr_frac( nnode ), uncorr_frac;
  for( size_t i = 0; i < nnode; ++i )
    corr_frac[i] = pts[i].corr;
  if( have_diag )
  {
    uncorr_frac.resize( nnode );
    for( size_t i = 0; i < nnode; ++i )
      uncorr_frac[i] = pts[i].uncorr;
  }
  answer->setComponentSplit( corr_frac, uncorr_frac );

  return answer;
}//fromCorrelatedPlusDiagonal(...)


void DetectorEfficiencyUncert::setNodeCovariance( const vector<float> &energies,
                                             const vector<float> &covRowMajor )
{
  const size_t nnode = energies.size();

  if( !nnode )
  {
    m_covEnergies.clear();
    m_covMatrix.clear();
    m_corrLength = -1.0;
    m_corrComponent.clear();
    m_uncorrComponent.clear();
    return;
  }

  if( nnode > sm_maxCovarianceNodes )
    throw runtime_error( "DetectorEfficiencyUncert::setNodeCovariance: too many nodes" );

  if( covRowMajor.size() != (nnode * nnode) )
    throw runtime_error( "DetectorEfficiencyUncert::setNodeCovariance: covariance"
                         " matrix size must be N*N" );

  for( size_t i = 0; i < nnode; ++i )
  {
    if( (energies[i] <= 0.0f) || IsNan(energies[i]) || IsInf(energies[i]) )
      throw runtime_error( "DetectorEfficiencyUncert::setNodeCovariance: node energies must be > 0" );

    if( i && (energies[i] <= energies[i-1]) )
      throw runtime_error( "DetectorEfficiencyUncert::setNodeCovariance: node energies"
                           " must be strictly increasing" );
  }//for( size_t i = 0; i < nnode; ++i )

  // Validate approximate symmetry and non-negative diagonal, then symmetrize.
  vector<float> cov = covRowMajor;
  for( size_t i = 0; i < nnode; ++i )
  {
    const float diag = cov[i*nnode + i];
    if( (diag < 0.0f) || IsNan(diag) || IsInf(diag) )
      throw runtime_error( "DetectorEfficiencyUncert::setNodeCovariance: diagonal"
                           " elements must be >= 0" );

    for( size_t j = i + 1; j < nnode; ++j )
    {
      const float a = cov[i*nnode + j];
      const float b = cov[j*nnode + i];

      if( IsNan(a) || IsInf(a) || IsNan(b) || IsInf(b) )
        throw runtime_error( "DetectorEfficiencyUncert::setNodeCovariance: NaN/Inf"
                             " covariance element" );

      const float scale = std::max( fabs(a), fabs(b) );
      if( fabs(a - b) > std::max( 1.0E-4f * scale, 1.0E-12f ) )
        throw runtime_error( "DetectorEfficiencyUncert::setNodeCovariance: covariance"
                             " matrix is not symmetric" );

      const float sym = 0.5f * (a + b);
      cov[i*nnode + j] = sym;
      cov[j*nnode + i] = sym;
    }//for( size_t j = i + 1; j < nnode; ++j )
  }//for( size_t i = 0; i < nnode; ++i )

  m_covEnergies = energies;
  m_covMatrix = cov;
  m_corrLength = -1.0;

  // A directly-set covariance has no correlated/uncorrelated split; the factories that do know the
  //  split call setComponentSplit(...) after this.
  m_corrComponent.clear();
  m_uncorrComponent.clear();
}//setNodeCovariance(...)


bool DetectorEfficiencyUncert::covarianceIsUsable( const vector<double> &covRowMajor,
                                                   std::string *why )
{
  auto fail = [why]( const char *msg ) -> bool {
    if( why )
      *why = msg;
    return false;
  };//fail lambda

  if( covRowMajor.empty() )
    return true;  //"no covariance" is a usable statement

  const size_t n = static_cast<size_t>( std::lround( std::sqrt( static_cast<double>(covRowMajor.size()) ) ) );
  if( (n * n) != covRowMajor.size() )
    return fail( "matrix is not square" );

  double max_diag = 0.0;
  for( size_t i = 0; i < n; ++i )
  {
    const double val = covRowMajor[i*n + i];
    if( IsNan(val) || IsInf(val) )
      return fail( "matrix holds a non-finite value" );
    if( val < 0.0 )
      return fail( "matrix has a negative variance on its diagonal" );
    max_diag = std::max( max_diag, val );
  }//for( size_t i = 0; i < n; ++i )

  if( max_diag <= 0.0 )
    return true;  //all-zero: no information, but not impossible

  // Symmetry, scaled by the matrix's own magnitude so the test means the same for a covariance of
  //  1e-3-sized entries and one of 1e3-sized ones.
  for( size_t i = 0; i < n; ++i )
  {
    for( size_t j = i + 1; j < n; ++j )
    {
      const double a = covRowMajor[i*n + j], b = covRowMajor[j*n + i];
      if( IsNan(a) || IsInf(a) || IsNan(b) || IsInf(b) )
        return fail( "matrix holds a non-finite value" );
      if( fabs(a - b) > (1.0E-5 * max_diag) )
        return fail( "matrix is not symmetric" );
    }
  }//for( size_t i = 0; i < n; ++i )

  // Positive semi-definite: no direction may imply a negative variance.  The tolerance is relative
  //  to the matrix scale, so a fit covariance whose smallest eigenvalue is a rounding artifact is
  //  accepted, while a hand-entered impossible correlation set (e.g. rho01 = rho02 = 0.99 with
  //  rho12 = -0.99) is not.
  Eigen::MatrixXd m( n, n );
  for( size_t i = 0; i < n; ++i )
    for( size_t j = 0; j < n; ++j )
      m(i,j) = 0.5*(covRowMajor[i*n + j] + covRowMajor[j*n + i]);

  const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver( m, Eigen::EigenvaluesOnly );
  if( solver.info() != Eigen::Success )
    return fail( "matrix eigenvalues could not be computed" );

  // The tolerance is what separates float rounding from an impossible entry.  A fitted covariance can
  //  be badly conditioned (a log-power-series fit routinely is), and an earlier version saving it as
  //  floats perturbs its smallest eigenvalue by of order 1e-7 of the matrix scale; a hand-entered
  //  impossible set of correlations is negative by of order 0.1 to 1 of it.
  if( solver.eigenvalues().minCoeff() < (-1.0E-6 * max_diag) )
    return fail( "matrix is not positive semi-definite - these uncertainties and correlations"
                 " cannot describe any real set of errors" );

  return true;
}//covarianceIsUsable(...)


vector<double> DetectorEfficiencyUncert::coefCovarianceInUnits( const vector<double> &covRowMajor,
                                                                const double fromUnits, const double toUnits )
{
  const size_t n = static_cast<size_t>( std::lround( std::sqrt( static_cast<double>(covRowMajor.size()) ) ) );
  assert( (n * n) == covRowMajor.size() );

  if( ((n * n) != covRowMajor.size()) || same_energy_units( fromUnits, toUnits ) )
    return covRowMajor;

  // With ln(E/from) = ln(E/to) + shift, the new coefficients are c'_j = sum_k binomial(k,j)*shift^(k-j)*c_k
  const double shift = std::log( toUnits / fromUnits );
  Eigen::MatrixXd trans = Eigen::MatrixXd::Zero( n, n ), cov( n, n );
  for( size_t j = 0; j < n; ++j )
  {
    double term = 1.0;
    for( size_t k = j; k < n; ++k )
    {
      trans(j,k) = term;
      term *= shift * static_cast<double>( k + 1 ) / static_cast<double>( k + 1 - j );
    }

    for( size_t k = 0; k < n; ++k )
      cov(j,k) = covRowMajor[j*n + k];
  }//for( size_t j = 0; j < n; ++j )

  const Eigen::MatrixXd restated = trans * cov * trans.transpose();

  vector<double> answer( n * n );
  for( size_t i = 0; i < n; ++i )
    for( size_t j = 0; j < n; ++j )
      answer[i*n + j] = 0.5*(restated(i,j) + restated(j,i));
  return answer;
}//coefCovarianceInUnits(...)


bool DetectorEfficiencyUncert::checkCoefCovarianceRounding( vector<double> &covRowMajor, const double energyUnits )
{
  const auto is_float = []( const double val ) -> bool {
    return (fabs(val - static_cast<float>(val)) <= 1.0E-8*fabs(val));  //to nine digits
  };

  const size_t n = static_cast<size_t>( std::lround( std::sqrt( static_cast<double>(covRowMajor.size()) ) ) );
  if( (n * n) != covRowMajor.size() )
    return true;  //not for us to say

  double epsilon = std::numeric_limits<double>::epsilon();
  if( std::all_of( begin(covRowMajor), end(covRowMajor), is_float ) )
  {
    epsilon = std::numeric_limits<float>::epsilon();
    for( double &val : covRowMajor )
      val = static_cast<float>( val );

    // What was rounded off the factor in a URL, which is much more, has to be looked at as well
    if( is_from_url_factor( covRowMajor, n ) )
    {
      Eigen::MatrixXd m( n, n );
      for( size_t i = 0; i < n; ++i )
        for( size_t j = 0; j < n; ++j )
          m(i,j) = covRowMajor[i*n + j];

      const Eigen::LLT<Eigen::MatrixXd> llt( m );
      if( llt.info() != Eigen::Success )
        return false;

      const Eigen::MatrixXd factor = llt.matrixL();
      vector<double> L( n*n, 0.0 );
      for( size_t i = 0; i < n; ++i )
        for( size_t j = 0; j <= i; ++j )
          L[i*n + j] = factor(i,j);

      if( !url_factor_is_precise( L, n, energyUnits, 4 ) )
        return false;
    }//if( the detector was once in a URL )
  }//if( saved by an earlier version )

  // Compare the variance of the efficiency, sum_ij C_ij*ln(E)^(i+j), to what was rounded off its terms, from about 5 keV
  for( double energy = 60.0*PhysicalUnits::keV/std::pow(1.2, 14.0); energy < 3.0*PhysicalUnits::MeV; energy *= 1.2 )
  {
    const double lnx = std::log( energy / energyUnits );
    double variance = 0.0, sum_sq_terms = 0.0;
    for( size_t i = 0; i < n; ++i )
    {
      for( size_t j = 0; j < n; ++j )
      {
        const double term = covRowMajor[i*n + j] * std::pow( lnx, static_cast<double>(i + j) );
        variance += term;
        sum_sq_terms += term * term;
      }
    }//for( size_t i = 0; i < n; ++i )

    const double rounding = 0.25 * epsilon * std::sqrt( sum_sq_terms );
    if( rounding > 0.25*fabs(variance) )
      return false;
  }//for( loop over energies )

  return true;
}//checkCoefCovarianceRounding(...)


void DetectorEfficiencyUncert::setCoefficientCovariance( const vector<double> &covRowMajor, const double energyUnits )
{
  if( covRowMajor.empty() )
  {
    m_coefCovMatrix.clear();
    return;
  }

  if( !(energyUnits > 0.0) || IsInf(energyUnits) )
    throw runtime_error( "DetectorEfficiencyUncert::setCoefficientCovariance: invalid energy units" );

  const size_t n = static_cast<size_t>( std::lround( std::sqrt( static_cast<double>(covRowMajor.size()) ) ) );
  if( (n * n) != covRowMajor.size() )
    throw runtime_error( "DetectorEfficiencyUncert::setCoefficientCovariance:"
                         " matrix must be square" );

  // Refused rather than stored: for an equation curve this matrix takes precedence over the node
  //  covariance, so an impossible one would both hide a usable covariance and (through a failed
  //  Cholesky in the fit) reduce the apparent uncertainty.
  std::string why;
  if( !covarianceIsUsable( covRowMajor, &why ) )
    throw runtime_error( "DetectorEfficiencyUncert::setCoefficientCovariance: " + why );

  m_coefCovMatrix = covRowMajor;
  m_coefCovUnits = energyUnits;
}//setCoefficientCovariance(...)


void DetectorEfficiencyUncert::setComponentSplit( const vector<float> &correlatedFrac,
                                                  const vector<float> &uncorrelatedFrac )
{
  const size_t nnode = m_covEnergies.size();

  // setNodeCovariance(...) clears the split, so it must be called first; otherwise the provenance
  //  we are being handed has nothing to be index-aligned with.
  assert( nnode || (correlatedFrac.empty() && uncorrelatedFrac.empty()) );

  const auto check = []( const vector<float> &vals, const size_t nnode, const char *which ){
    if( vals.empty() )
      return;

    if( vals.size() != nnode )
      throw runtime_error( string("DetectorEfficiencyUncert::setComponentSplit: ") + which
                           + " component must be empty or match the number of node energies" );

    for( const float val : vals )
    {
      if( (val < 0.0f) || IsNan(val) || IsInf(val) )
        throw runtime_error( string("DetectorEfficiencyUncert::setComponentSplit: ") + which
                             + " component values must be >= 0" );
    }
  };//check lambda

  check( correlatedFrac, nnode, "correlated" );
  check( uncorrelatedFrac, nnode, "uncorrelated" );

  m_corrComponent = correlatedFrac;
  m_uncorrComponent = uncorrelatedFrac;
}//setComponentSplit(...)


bool DetectorEfficiencyUncert::hasComponentSplit() const
{
  return (!m_corrComponent.empty() || !m_uncorrComponent.empty());
}


const vector<float> &DetectorEfficiencyUncert::covarianceEnergies() const
{
  return m_covEnergies;
}


const vector<float> &DetectorEfficiencyUncert::covarianceMatrix() const
{
  return m_covMatrix;
}


const vector<double> &DetectorEfficiencyUncert::coefficientCovariance() const
{
  return m_coefCovMatrix;
}


double DetectorEfficiencyUncert::coefficientCovarianceUnits() const
{
  return m_coefCovUnits;
}


const vector<float> &DetectorEfficiencyUncert::correlatedComponent() const
{
  return m_corrComponent;
}


const vector<float> &DetectorEfficiencyUncert::uncorrelatedComponent() const
{
  return m_uncorrComponent;
}


double DetectorEfficiencyUncert::correlationLength() const
{
  return m_corrLength;
}


void DetectorEfficiencyUncert::toXml( ::rapidxml::xml_node<char> *parent,
                                 ::rapidxml::xml_document<char> *doc,
                                 const double energyUnits ) const
{
  using namespace rapidxml;

  xml_node<char> *base_node = doc->allocate_node( node_element, "EfficiencyUncert" );
  parent->append_node( base_node );

  if( !m_covEnergies.empty() )
  {
    append_float_list_node( base_node, doc, "CovEnergies", m_covEnergies );
    append_float_list_node( base_node, doc, "CovMatrix", m_covMatrix );

    // Provenance only: the split the covariance above was built from.  Optional, so older readers
    //  (which look up children by name) simply ignore these and rebuild the identical covariance.
    if( !m_corrComponent.empty() )
      append_float_list_node( base_node, doc, "CorrFrac", m_corrComponent );
    if( !m_uncorrComponent.empty() )
      append_float_list_node( base_node, doc, "UncorrFrac", m_uncorrComponent );
  }

  if( !m_coefCovMatrix.empty() )
  {
    if( same_energy_units( m_coefCovUnits, energyUnits ) )
      append_double_list_node( base_node, doc, "CoefCovMatrix", m_coefCovMatrix );
    else
      append_double_list_node( base_node, doc, "CoefCovMatrixMeV",
                               coefCovarianceInUnits( m_coefCovMatrix, m_coefCovUnits, PhysicalUnits::MeV ) );
  }

  if( m_corrLength > 0.0 )
  {
    char buffer[64];
    snprintf( buffer, sizeof(buffer), "%1.8E", m_corrLength );
    const char *val = doc->allocate_string( buffer );
    xml_node<char> *node = doc->allocate_node( node_element, "CorrelationLength", val );
    base_node->append_node( node );
  }
}//DetectorEfficiencyUncert::toXml(...)


void DetectorEfficiencyUncert::fromXml( const ::rapidxml::xml_node<char> *node, const double energyUnits )
{
  using ::rapidxml::internal::compare;

  if( !node )
    throw runtime_error( "DetectorEfficiencyUncert::fromXml: null node" );

  if( !compare( node->name(), node->name_size(), "EfficiencyUncert", 16, false ) )
    throw runtime_error( "DetectorEfficiencyUncert::fromXml: invalid node name" );

  m_covEnergies.clear();
  m_covMatrix.clear();
  m_coefCovMatrix.clear();
  m_corrLength = -1.0;
  m_corrComponent.clear();
  m_uncorrComponent.clear();

  const vector<float> cov_energies = parse_float_list_node( node, "CovEnergies" );
  if( !cov_energies.empty() )
  {
    const vector<float> cov_matrix = parse_float_list_node( node, "CovMatrix" );
    setNodeCovariance( cov_energies, cov_matrix );

    // After setNodeCovariance(...), which clears the split.
    const vector<float> corr_frac = parse_float_list_node( node, "CorrFrac" );
    const vector<float> uncorr_frac = parse_float_list_node( node, "UncorrFrac" );
    if( !corr_frac.empty() || !uncorr_frac.empty() )
      setComponentSplit( corr_frac, uncorr_frac );
  }

  // A stored covariance that is not a possible set of errors is dropped, not thrown on: these files
  //  predate the check, and losing the whole DRF (or, through the DB blob's catch, all of its extras)
  //  over one unusable matrix would be a worse answer than losing the matrix.  It is dropped rather
  //  than kept because for an equation curve it would take precedence over the node covariance while
  //  contributing nothing but a failed Cholesky downstream.
  vector<double> coef_cov = parse_double_list_node( node, "CoefCovMatrixMeV" );
  const double coef_cov_units = coef_cov.empty() ? energyUnits : PhysicalUnits::MeV;
  if( coef_cov.empty() )
    coef_cov = parse_double_list_node( node, "CoefCovMatrix" );

  if( !checkCoefCovarianceRounding( coef_cov, coef_cov_units ) )
  {
    cerr << "DetectorEfficiencyUncert::fromXml: dropping the stored coefficient covariance: it was rounded too much" << endl;
  }else if( !coef_cov.empty() )
  {
    try
    {
      setCoefficientCovariance( coef_cov, coef_cov_units );
    }catch( std::exception &e )
    {
      m_coefCovMatrix.clear();
      cerr << "DetectorEfficiencyUncert::fromXml: dropping the stored coefficient covariance: "
           << e.what() << endl;
#if( PERFORM_DEVELOPER_CHECKS )
      log_developer_error( __func__, ("Stored coefficient covariance was unusable: "
                                      + string(e.what())).c_str() );
#endif
    }
  }//if( the matrix was rounded too much ) / else

  const ::rapidxml::xml_node<char> *corr_node = node->first_node( "CorrelationLength" );
  if( corr_node && corr_node->value_size() )
  {
    double val;
    if( !SpecUtils::parse_double( corr_node->value(), corr_node->value_size(), val ) )
      throw runtime_error( "DetectorEfficiencyUncert::fromXml: invalid CorrelationLength" );
    m_corrLength = val;
  }
}//DetectorEfficiencyUncert::fromXml(...)


void DetectorEfficiencyUncert::toUrlParts( map<string,string> &parts, const string &prefix,
                                           const double energyUnits ) const
{
  if( !m_covEnergies.empty() )
  {
    const size_t nnode = m_covEnergies.size();

    // Lines of two sources can be a few hundredths of a keV apart, and must stay different energies
    parts[prefix + "EFUE"] = to_url_flt_array( m_covEnergies, std::numeric_limits<float>::max_digits10 );

    // Upper triangle (including diagonal), N*(N+1)/2 values
    vector<float> upper;
    upper.reserve( (nnode * (nnode + 1)) / 2 );
    for( size_t i = 0; i < nnode; ++i )
      for( size_t j = i; j < nnode; ++j )
        upper.push_back( m_covMatrix[i*nnode + j] );

    parts[prefix + "EFUC"] = to_url_flt_array( upper, 5 );

    if( m_corrLength > 0.0 )
      parts[prefix + "EFUL"] = SpecUtils::printCompact( m_corrLength, 5 );

    // The correlated/uncorrelated split is deliberately not encoded - it is editing provenance, and
    //  the covariance written above round-trips without it.
  }//if( !m_covEnergies.empty() )

  // The coefficient covariance, as the lower-triangular Cholesky factor - see the header.  For an
  //  equation curve this is the authoritative uncertainty, so it is written whether or not there is
  //  a node covariance (and is the last uncertainty the size-reduction ladder gives up).
  if( !m_coefCovMatrix.empty() )
  {
    const size_t n = static_cast<size_t>( std::lround( std::sqrt( static_cast<double>(m_coefCovMatrix.size()) ) ) );
    if( (n*n) == m_coefCovMatrix.size() )
    {
      const vector<double> cov = coefCovarianceInUnits( m_coefCovMatrix, m_coefCovUnits, PhysicalUnits::MeV );
      Eigen::MatrixXd m( n, n );
      for( size_t i = 0; i < n; ++i )
        for( size_t j = 0; j < n; ++j )
          m(i,j) = 0.5*(cov[i*n + j] + cov[j*n + i]);

      // A fit covariance is positive definite, but with coefficients the data did not determine, some of its
      //  eigenvalues are zero, or due to rounding even negative, and it may not factor.  Then the factor is
      //  made from the eigenvectors, without the negative eigenvalues.  The coefficients are scaled to an
      //  uncertainty of one for this, since only then nothing gets lost to rounding.
      Eigen::MatrixXd factor;
      const Eigen::LLT<Eigen::MatrixXd> llt( m );
      if( llt.info() == Eigen::Success )
      {
        factor = llt.matrixL();
      }else
      {
        Eigen::VectorXd sigmas( n );
        for( size_t i = 0; i < n; ++i )
          sigmas(i) = (m(i,i) > 0.0) ? std::sqrt( m(i,i) ) : 1.0;

        const Eigen::MatrixXd scaled = sigmas.cwiseInverse().asDiagonal() * m * sigmas.cwiseInverse().asDiagonal();
        const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver( scaled );
        if( solver.info() == Eigen::Success )
        {
          const Eigen::VectorXd roots = solver.eigenvalues().cwiseMax( 0.0 ).cwiseSqrt();
          const Eigen::MatrixXd any_factor = sigmas.asDiagonal() * solver.eigenvectors() * roots.asDiagonal();
          const Eigen::HouseholderQR<Eigen::MatrixXd> qr( any_factor.transpose() );
          factor = Eigen::MatrixXd( qr.matrixQR().triangularView<Eigen::Upper>() ).transpose();
        }
      }//if( it factors ) / else

      if( factor.size() != 0 )
      {
        vector<double> lower, L( n*n, 0.0 );
        lower.reserve( (n * (n + 1)) / 2 );
        for( size_t j = 0; j < n; ++j )        //column by column, so a row of L is contiguous on read
        {
          for( size_t i = j; i < n; ++i )
          {
            L[i*n + j] = factor(i,j);
            lower.push_back( factor(i,j) );
          }
        }

        // Only an equation with many terms, at low energies, needs more than five digits
        size_t num_digits = 5;
        while( (num_digits < 12) && !cov_factor_is_precise( L, n, PhysicalUnits::MeV, num_digits, 0.1, 0.0, 1.01 ) )
          ++num_digits;

        const bool in_MeV = same_energy_units( energyUnits, PhysicalUnits::MeV );
        parts[prefix + (in_MeV ? "EFCC" : "EFCM")] = to_url_flt_array( lower, num_digits );
      }else
      {
        cerr << "DetectorEfficiencyUncert::toUrlParts: the coefficient covariance would not factor,"
                " so it is not in this URL." << endl;
      }//if( there is a factor ) / else
    }//if( the matrix is square )
  }//if( !m_coefCovMatrix.empty() )
}//DetectorEfficiencyUncert::toUrlParts(...)


shared_ptr<DetectorEfficiencyUncert> DetectorEfficiencyUncert::fromUrlParts(
                                            const map<string,string> &parts,
                                            const string &prefix,
                                            const double energyUnits )
{
  const auto energies_pos = parts.find( prefix + "EFUE" );
  const auto cov_pos = parts.find( prefix + "EFUC" );
  const auto corr_pos = parts.find( prefix + "EFUL" );

  const auto coef_mev_pos = parts.find( prefix + "EFCM" );
  const bool coef_is_mev = (coef_mev_pos != end(parts));
  const auto coef_pos = coef_is_mev ? coef_mev_pos : parts.find( prefix + "EFCC" );

  if( (energies_pos == end(parts)) && (coef_pos == end(parts)) )
    return nullptr;

  auto answer = make_shared<DetectorEfficiencyUncert>();

  if( energies_pos != end(parts) )
  {
    if( cov_pos == end(parts) )
      throw runtime_error( "DetectorEfficiencyUncert::fromUrlParts: EFUE without EFUC" );

    const vector<float> given_energies = from_url_flt_array( energies_pos->second );
    const vector<float> upper = from_url_flt_array( cov_pos->second );

    // Earlier versions rounded the energies to four digits, which can make neighbors equal
    vector<float> energies = given_energies;
    for( size_t i = 1; i < energies.size(); ++i )
    {
      if( given_energies[i] == given_energies[i-1] )
        energies[i] = std::nextafter( energies[i-1], std::numeric_limits<float>::max() );
    }

    const size_t nnode = energies.size();

    if( upper.size() != ((nnode * (nnode + 1)) / 2) )
      throw runtime_error( "DetectorEfficiencyUncert::fromUrlParts: EFUC has wrong"
                           " number of entries" );

    vector<float> cov( nnode * nnode, 0.0f );
    size_t pos = 0;
    for( size_t i = 0; i < nnode; ++i )
    {
      for( size_t j = i; j < nnode; ++j )
      {
        cov[i*nnode + j] = upper[pos];
        cov[j*nnode + i] = upper[pos];
        ++pos;
      }
    }

    answer->setNodeCovariance( energies, cov );

    if( corr_pos != end(parts) )
    {
      double val;
      if( !(stringstream(corr_pos->second) >> val) || (val <= 0.0) )
        throw runtime_error( "DetectorEfficiencyUncert::fromUrlParts: invalid EFUL" );
      answer->m_corrLength = val;
    }
  }//if( energies_pos != end(parts) )

  // The coefficient covariance arrives as the lower triangle of its Cholesky factor (column by
  //  column), so rebuilding it as L*L^T is positive semi-definite however the values were rounded.
  if( coef_pos != end(parts) )
  {
    // Trailing zeros are not written, and integers have all their digits, so the number of digits is
    //  the one of the longest value that is not an integer
    size_t num_digits = 4;
    vector<double> lower;
    vector<string> values;
    SpecUtils::split( values, coef_pos->second, "*" );
    for( const string &value : values )
    {
      double val;
      if( !(stringstream(value) >> val) )
        throw runtime_error( "DetectorEfficiencyUncert::fromUrlParts: invalid EFCC entry '" + value + "'" );
      lower.push_back( val );

      if( value.find_first_of(".eE") == string::npos )
        continue;

      string digits = value.substr( 0, value.find_first_of("eE") );
      digits.erase( std::remove_if( begin(digits), end(digits),
                                    []( const char c ){ return (c < '0') || (c > '9'); } ), end(digits) );
      const size_t first = digits.find_first_not_of( '0' );
      if( first != string::npos )
        num_digits = std::max( num_digits, digits.find_last_not_of('0') + 1 - first );
    }//for( const string &value : values )

    // n from n*(n+1)/2 entries
    size_t n = 0;
    while( ((n * (n + 1)) / 2) < lower.size() )
      ++n;
    if( ((n * (n + 1)) / 2) != lower.size() )
      throw runtime_error( "DetectorEfficiencyUncert::fromUrlParts: EFCC has wrong number of entries" );

    vector<double> L( n * n, 0.0 );
    size_t pos = 0;
    for( size_t j = 0; j < n; ++j )
      for( size_t i = j; i < n; ++i )
        L[i*n + j] = lower[pos++];

    vector<double> cov( n * n, 0.0 );
    for( size_t i = 0; i < n; ++i )
    {
      for( size_t j = 0; j <= i; ++j )
      {
        double sum = 0.0;
        for( size_t k = 0; k <= j; ++k )   //L is lower triangular
          sum += L[i*n + k] * L[j*n + k];
        cov[i*n + j] = cov[j*n + i] = sum;
      }
    }//for( size_t i = 0; i < n; ++i )

    // A malformed factor must not abandon the whole DRF the URL carries - that is a deep-link or QR
    //  load, where the rest of the detector is still perfectly good.  Dropped, like on the XML path.
    const double coef_units = coef_is_mev ? PhysicalUnits::MeV : energyUnits;
    try
    {
      if( !url_factor_is_precise( L, n, coef_units, num_digits ) )
        throw runtime_error( "it was rounded too much" );
      answer->setCoefficientCovariance( cov, coef_units );
    }catch( std::exception &e )
    {
      cerr << "DetectorEfficiencyUncert::fromUrlParts: dropping the coefficient covariance: "
           << e.what() << endl;
    }
  }//if( coef_pos != end(parts) )

  return answer;
}//DetectorEfficiencyUncert::fromUrlParts(...)


void DetectorEfficiencyUncert::appendToHash( ceelo::ContentHasher &hasher ) const
{
  hasher.integer( static_cast<int64_t>(m_covEnergies.size()) );
  for( const float val : m_covEnergies )
    hasher.number( val );

  hasher.integer( static_cast<int64_t>(m_covMatrix.size()) );
  for( const float val : m_covMatrix )
    hasher.number( val );

  hasher.integer( static_cast<int64_t>(m_coefCovMatrix.size()) );
  for( const double val : m_coefCovMatrix )
    hasher.number( val );  //without m_coefCovUnits, so detectors made before it existed keep their hash

  hasher.flag( m_corrLength > 0.0 );  //only as saved
  if( m_corrLength > 0.0 )
    hasher.number( m_corrLength );

  // The correlated/uncorrelated split is presentation-only provenance, and is dropped by the
  //  URL/QR encoding - hashing it would make the same DRF hash differently depending on how it
  //  reached us.  The covariance it describes is already hashed above.
}//DetectorEfficiencyUncert::appendToHash(...)


bool DetectorEfficiencyUncert::operator==( const DetectorEfficiencyUncert &rhs ) const
{
  return (m_covEnergies == rhs.m_covEnergies)
         && (m_covMatrix == rhs.m_covMatrix)
         && (m_coefCovMatrix == rhs.m_coefCovMatrix)
         && (m_coefCovMatrix.empty() || (m_coefCovUnits == rhs.m_coefCovUnits))
         && (m_corrComponent == rhs.m_corrComponent)
         && (m_uncorrComponent == rhs.m_uncorrComponent)
         && (m_corrLength == rhs.m_corrLength);
}//DetectorEfficiencyUncert::operator==


#if( PERFORM_DEVELOPER_CHECKS )
namespace
{
  /** Throws if the two float vectors differ by more than small numerical
   rounding (serialization round-trips may be off in the last ULP).
   */
  template<typename T = float>
  void check_float_vectors_close( const vector<T> &lhs, const vector<T> &rhs,
                                  const char *what )
  {
    if( lhs.size() != rhs.size() )
      throw runtime_error( string(what) + ": size of LHS ("
                           + std::to_string(lhs.size()) + ") doesnt match RHS ("
                           + std::to_string(rhs.size()) + ")" );

    for( size_t i = 0; i < lhs.size(); ++i )
    {
      const T a = lhs[i], b = rhs[i];
      const T scale = std::max( fabs(a), fabs(b) );
      if( (fabs(a - b) > (1.0E-5f * scale)) && (fabs(a - b) > 1.0E-9f) )
        throw runtime_error( string(what) + ": element " + std::to_string(i)
                             + " of LHS (" + std::to_string(a) + ") doesnt match RHS ("
                             + std::to_string(b) + ")" );
    }
  }//check_float_vectors_close(...)
}//namespace


void DetectorEfficiencyUncert::equalEnough( const DetectorEfficiencyUncert &lhs,
                                       const DetectorEfficiencyUncert &rhs )
{
  check_float_vectors_close( lhs.m_covEnergies, rhs.m_covEnergies,
                             "DetectorEfficiencyUncert covariance energies" );
  check_float_vectors_close( lhs.m_covMatrix, rhs.m_covMatrix,
                             "DetectorEfficiencyUncert covariance matrix" );
  check_float_vectors_close( lhs.m_coefCovMatrix, rhs.m_coefCovMatrix,
                             "DetectorEfficiencyUncert coefficient covariance" );
  if( !lhs.m_coefCovMatrix.empty() )
    check_float_vectors_close<double>( { lhs.m_coefCovUnits }, { rhs.m_coefCovUnits },
                                       "DetectorEfficiencyUncert coefficient covariance units" );
  check_float_vectors_close( lhs.m_corrComponent, rhs.m_corrComponent,
                             "DetectorEfficiencyUncert correlated component" );
  check_float_vectors_close( lhs.m_uncorrComponent, rhs.m_uncorrComponent,
                             "DetectorEfficiencyUncert uncorrelated component" );

  const double corr_diff = fabs( lhs.m_corrLength - rhs.m_corrLength );
  const double corr_scale = std::max( fabs(lhs.m_corrLength), fabs(rhs.m_corrLength) );
  if( (corr_diff > (1.0E-5 * corr_scale)) && (corr_diff > 1.0E-9) )
    throw runtime_error( "DetectorEfficiencyUncert: correlation length of LHS ("
                         + std::to_string(lhs.m_corrLength) + ") doesnt match RHS ("
                         + std::to_string(rhs.m_corrLength) + ")" );
}//DetectorEfficiencyUncert::equalEnough(...)
#endif //PERFORM_DEVELOPER_CHECKS


bool MeasuredEffPoint::hasProvenance() const
{
  return (peakArea != 0.0f) || (peakAreaUncert != 0.0f) || (liveTime != 0.0f)
         || (distanceUncert != 0.0f) || (bkgPeakArea >= 0.0f) || (bkgPeakAreaUncert != 0.0f)
         || !fileName.empty() || !sampleNumbers.empty() || summingCorrected();
}//MeasuredEffPoint::hasProvenance()


bool MeasuredEffPoint::summingCorrected() const
{
  return (summingFactor != 1.0f) || (cascadeFactor != 1.0f) || (pileupLoss != 1.0f)
         || (pileupRate != 0.0f) || (randomSumInPerTau != 0.0f);
}//MeasuredEffPoint::summingCorrected()


bool MeasuredEffPoint::operator==( const MeasuredEffPoint &rhs ) const
{
  return (energy == rhs.energy)
         && (efficiency == rhs.efficiency)
         && (fracStatUncert == rhs.fracStatUncert)
         && (fracCertUncert == rhs.fracCertUncert)
         && (sourceKey == rhs.sourceKey)
         && (distance == rhs.distance)
         && (peakArea == rhs.peakArea)
         && (peakAreaUncert == rhs.peakAreaUncert)
         && (liveTime == rhs.liveTime)
         && (distanceUncert == rhs.distanceUncert)
         && (bkgPeakArea == rhs.bkgPeakArea)
         && (bkgPeakAreaUncert == rhs.bkgPeakAreaUncert)
         && (fileName == rhs.fileName)
         && (sampleNumbers == rhs.sampleNumbers)
         && (summingFactor == rhs.summingFactor)
         && (cascadeFactor == rhs.cascadeFactor)
         && (pileupLoss == rhs.pileupLoss)
         && (pileupRate == rhs.pileupRate)
         && (randomSumInPerTau == rhs.randomSumInPerTau);
}//MeasuredEffPoint::operator==


bool MeasuredSourceInfo::operator==( const MeasuredSourceInfo &rhs ) const
{
  return (sourceKey == rhs.sourceKey)
         && (nuclide == rhs.nuclide)
         && (activity == rhs.activity)
         && (fracActivityUncert == rhs.fracActivityUncert)
         && (age == rhs.age)
         && (distance == rhs.distance)
         && (distanceUncert == rhs.distanceUncert)
         && (shieldAtomicNumber == rhs.shieldAtomicNumber)
         && (shieldArealDensity == rhs.shieldArealDensity)
         && (shieldMaterial == rhs.shieldMaterial)
         && (assayInfo == rhs.assayInfo);
}//MeasuredSourceInfo::operator==


MeasuredDrfPoints::MeasuredDrfPoints()
{
}


bool MeasuredDrfPoints::empty() const
{
  return m_points.empty();
}


const vector<MeasuredEffPoint> &MeasuredDrfPoints::points() const
{
  return m_points;
}


void MeasuredDrfPoints::setPoints( vector<MeasuredEffPoint> points )
{
  for( const MeasuredEffPoint &p : points )
  {
    if( (p.energy <= 0.0f) || (p.fracStatUncert < 0.0f) || (p.fracCertUncert < 0.0f)
        || (p.peakAreaUncert < 0.0f) || (p.distanceUncert < 0.0f) || (p.bkgPeakAreaUncert < 0.0f) )
      throw runtime_error( "MeasuredDrfPoints::setPoints: invalid point" );
  }

  std::stable_sort( begin(points), end(points),
    []( const MeasuredEffPoint &lhs, const MeasuredEffPoint &rhs ) {
      return lhs.energy < rhs.energy;
  } );

  m_points = std::move( points );
}//setPoints(...)


const vector<MeasuredSourceInfo> &MeasuredDrfPoints::sources() const
{
  return m_sources;
}


void MeasuredDrfPoints::setSources( vector<MeasuredSourceInfo> sources )
{
  for( const MeasuredSourceInfo &s : sources )
  {
    if( s.sourceKey.empty() || (s.fracActivityUncert < 0.0f) || (s.distanceUncert < 0.0f) )
      throw runtime_error( "MeasuredDrfPoints::setSources: invalid source" );
  }

  m_sources = std::move( sources );
}//setSources(...)


const MeasuredSourceInfo *MeasuredDrfPoints::sourceForKey( const std::string &key ) const
{
  for( const MeasuredSourceInfo &s : m_sources )
  {
    if( s.sourceKey == key )
      return &s;
  }
  return nullptr;
}//sourceForKey(...)


bool MeasuredDrfPoints::hasProvenance() const
{
  if( !m_sources.empty() )
    return true;

  for( const MeasuredEffPoint &p : m_points )
  {
    if( p.hasProvenance() )
      return true;
  }

  return false;
}//hasProvenance()


std::shared_ptr<DetectorEfficiencyUncert> MeasuredDrfPoints::toEfficiencyUncert() const
{
  // Merge (near) duplicate energies: inverse-variance weighted stat part,
  //  largest certificate part, first source key kept.
  struct MergedPt
  {
    float energy;
    double invStatVar; //sum of 1/stat^2
    float cert;
    std::string sourceKey;
  };//struct MergedPt

  vector<MergedPt> merged;
  for( const MeasuredEffPoint &p : m_points )  //m_points sorted by energy
  {
    const double stat = std::max( 1.0E-4, static_cast<double>(p.fracStatUncert) );
    if( !merged.empty() && (fabs(merged.back().energy - p.energy) < 0.01f) )
    {
      MergedPt &m = merged.back();
      m.invStatVar += 1.0 / (stat * stat);
      m.cert = std::max( m.cert, p.fracCertUncert );
      continue;
    }
    MergedPt m;
    m.energy = p.energy;
    m.invStatVar = 1.0 / (stat * stat);
    m.cert = p.fracCertUncert;
    m.sourceKey = p.sourceKey;
    merged.push_back( std::move(m) );
  }//for( const MeasuredEffPoint &p : m_points )

  if( merged.size() < 2 )
    return nullptr;

  // More points than the covariance may have nodes (a detector characterized with many-line
  //  sources - Eu-152 alone can give seventy): the two nodes nearest in log-energy are merged, as
  //  duplicates are above, until they fit.  The points themselves are all kept, and the curve fit
  //  to them has its own covariance; this one is the fallback for other representations.
  while( merged.size() > DetectorEfficiencyUncert::sm_maxCovarianceNodes )
  {
    size_t closest = 0;
    double closest_dist = std::numeric_limits<double>::max();
    for( size_t i = 0; (i + 1) < merged.size(); ++i )
    {
      const double dist = std::log( static_cast<double>(merged[i+1].energy) / merged[i].energy );
      if( dist < closest_dist )
      {
        closest_dist = dist;
        closest = i;
      }
    }//for( loop over adjacent nodes )

    MergedPt &keep = merged[closest];
    const MergedPt &drop = merged[closest + 1];
    
    // The merged node is of the source that weighs the more in it, so it stays correlated with
    //  that source's other nodes
    if( (drop.invStatVar * drop.cert) > (keep.invStatVar * keep.cert) )
      keep.sourceKey = drop.sourceKey;
    
    keep.energy = static_cast<float>( (keep.energy*keep.invStatVar + drop.energy*drop.invStatVar)
                                      / (keep.invStatVar + drop.invStatVar) );
    keep.invStatVar += drop.invStatVar;
    keep.cert = std::max( keep.cert, drop.cert );
    merged.erase( begin(merged) + static_cast<std::ptrdiff_t>( closest + 1 ) );
  }//while( there are more nodes than the covariance may have )

  const size_t n = merged.size();
  vector<float> energies( n );
  vector<float> cov( n * n, 0.0f );
  for( size_t i = 0; i < n; ++i )
  {
    energies[i] = merged[i].energy;
    cov[i*n + i] = static_cast<float>( 1.0 / merged[i].invStatVar );
    for( size_t j = 0; j < n; ++j )
    {
      if( !merged[i].sourceKey.empty() && (merged[i].sourceKey == merged[j].sourceKey) )
        cov[i*n + j] += merged[i].cert * merged[j].cert;
    }
  }//for( size_t i = 0; i < n; ++i )

  auto answer = make_shared<DetectorEfficiencyUncert>();
  answer->setNodeCovariance( energies, cov );

  // Deliberately no setComponentSplit(...): the cert part is correlated in blocks per sourceKey,
  //  not as one common mode across all energies, so a two-vector split cannot represent it.

  return answer;
}//toEfficiencyUncert()


void MeasuredDrfPoints::toXml( ::rapidxml::xml_node<char> *parent,
                               ::rapidxml::xml_document<char> *doc ) const
{
  using namespace rapidxml;

  xml_node<char> *base_node = doc->allocate_node( node_element, "MeasuredEffPoints" );
  parent->append_node( base_node );

  char buffer[64];
  for( const MeasuredEffPoint &p : m_points )
  {
    xml_node<char> *pt = doc->allocate_node( node_element, "Pt" );
    base_node->append_node( pt );

    auto add_attrib = [&]( const char *name, const float value ){
      snprintf( buffer, sizeof(buffer), "%1.8E", value );
      const char *val = doc->allocate_string( buffer );
      pt->append_attribute( doc->allocate_attribute( name, val ) );
    };

    auto add_str_attrib = [&]( const char *name, const std::string &value ){
      if( value.empty() )
        return;
      const char *val = doc->allocate_string( value.c_str() );
      pt->append_attribute( doc->allocate_attribute( name, val ) );
    };

    add_attrib( "E", p.energy );
    add_attrib( "eff", p.efficiency );
    add_attrib( "statSig", p.fracStatUncert );
    add_attrib( "certSig", p.fracCertUncert );
    add_str_attrib( "src", p.sourceKey );
    if( p.distance >= 0.0f )
      add_attrib( "d", p.distance );

    // Provenance (all optional; omitted when at their defaults so pre-existing files are unchanged)
    if( p.distanceUncert > 0.0f )
      add_attrib( "dSig", p.distanceUncert );
    if( (p.peakArea != 0.0f) || (p.peakAreaUncert != 0.0f) )
    {
      add_attrib( "area", p.peakArea );
      add_attrib( "areaSig", p.peakAreaUncert );
    }
    if( p.liveTime > 0.0f )
      add_attrib( "lt", p.liveTime );
    if( p.bkgPeakArea >= 0.0f )
    {
      add_attrib( "bkgArea", p.bkgPeakArea );
      add_attrib( "bkgAreaSig", p.bkgPeakAreaUncert );
    }
    add_str_attrib( "file", p.fileName );
    add_str_attrib( "samples", p.sampleNumbers );
    if( p.summingCorrected() )
    {
      add_attrib( "sumF", p.summingFactor );
      add_attrib( "sumCascade", p.cascadeFactor );
      add_attrib( "sumPileup", p.pileupLoss );
      add_attrib( "sumRate", p.pileupRate );
      add_attrib( "sumInPerTau", p.randomSumInPerTau );
    }
  }//for( const MeasuredEffPoint &p : m_points )

  if( !m_sources.empty() )
  {
    xml_node<char> *srcs_node = doc->allocate_node( node_element, "Sources" );
    base_node->append_node( srcs_node );

    for( const MeasuredSourceInfo &s : m_sources )
    {
      xml_node<char> *src = doc->allocate_node( node_element, "Src" );
      srcs_node->append_node( src );

      auto add_dbl = [&]( const char *name, const double value ){
        snprintf( buffer, sizeof(buffer), "%1.16E", value );  //17 significant digits: exact for a double
        const char *val = doc->allocate_string( buffer );
        src->append_attribute( doc->allocate_attribute( name, val ) );
      };
      auto add_str = [&]( const char *name, const std::string &value ){
        if( value.empty() )
          return;
        const char *val = doc->allocate_string( value.c_str() );
        src->append_attribute( doc->allocate_attribute( name, val ) );
      };

      add_str( "key", s.sourceKey );
      add_str( "nuc", s.nuclide );
      add_dbl( "act", s.activity );
      add_dbl( "actSig", s.fracActivityUncert );
      if( s.age >= 0.0 )
        add_dbl( "age", s.age );
      if( s.distance >= 0.0f )
        add_dbl( "d", s.distance );
      if( s.distanceUncert > 0.0f )
        add_dbl( "dSig", s.distanceUncert );
      if( (s.shieldAtomicNumber > 0.0f) || (s.shieldArealDensity > 0.0f) )
      {
        add_dbl( "shieldAN", s.shieldAtomicNumber );
        add_dbl( "shieldAD", s.shieldArealDensity );
      }
      add_str( "shieldMat", s.shieldMaterial );
      add_str( "info", s.assayInfo );
    }//for( const MeasuredSourceInfo &s : m_sources )
  }//if( !m_sources.empty() )
}//MeasuredDrfPoints::toXml(...)


void MeasuredDrfPoints::fromXml( const ::rapidxml::xml_node<char> *node )
{
  using ::rapidxml::internal::compare;

  if( !node )
    throw runtime_error( "MeasuredDrfPoints::fromXml: null node" );

  if( !compare( node->name(), node->name_size(), "MeasuredEffPoints", 17, false ) )
    throw runtime_error( "MeasuredDrfPoints::fromXml: invalid node name" );

  vector<MeasuredEffPoint> points;
  for( auto pt = node->first_node( "Pt", 2 ); pt; pt = pt->next_sibling( "Pt", 2 ) )
  {
    auto attrib_float = [&]( const char *name, float &value, const bool required ){
      const auto att = pt->first_attribute( name );
      if( !att || !att->value_size() )
      {
        if( required )
          throw runtime_error( string("MeasuredDrfPoints::fromXml: missing '")
                               + name + "' attribute" );
        return;
      }
      if( !XmlUtils::parse_exact_float( att->value(), att->value_size(), value ) )
        throw runtime_error( string("MeasuredDrfPoints::fromXml: invalid '")
                             + name + "' attribute" );
    };

    auto attrib_str = [&]( const char *name, std::string &value ){
      const auto att = pt->first_attribute( name );
      if( att && att->value_size() )
        value = string( att->value(), att->value() + att->value_size() );
    };

    MeasuredEffPoint p;
    attrib_float( "E", p.energy, true );
    attrib_float( "eff", p.efficiency, true );
    attrib_float( "statSig", p.fracStatUncert, true );
    attrib_float( "certSig", p.fracCertUncert, false );
    attrib_float( "d", p.distance, false );
    attrib_str( "src", p.sourceKey );

    // Optional provenance - absent in files written before it was recorded
    attrib_float( "dSig", p.distanceUncert, false );
    attrib_float( "area", p.peakArea, false );
    attrib_float( "areaSig", p.peakAreaUncert, false );
    attrib_float( "lt", p.liveTime, false );
    attrib_float( "bkgArea", p.bkgPeakArea, false );
    attrib_float( "bkgAreaSig", p.bkgPeakAreaUncert, false );
    attrib_str( "file", p.fileName );
    attrib_str( "samples", p.sampleNumbers );
    attrib_float( "sumF", p.summingFactor, false );
    attrib_float( "sumCascade", p.cascadeFactor, false );
    attrib_float( "sumPileup", p.pileupLoss, false );
    attrib_float( "sumRate", p.pileupRate, false );
    attrib_float( "sumInPerTau", p.randomSumInPerTau, false );

    points.push_back( std::move(p) );
  }//for( loop over Pt nodes )

  vector<MeasuredSourceInfo> sources;
  const auto srcs_node = node->first_node( "Sources", 7 );
  for( auto src = (srcs_node ? srcs_node->first_node("Src",3) : nullptr);
       src; src = src->next_sibling("Src",3) )
  {
    auto attrib_dbl = [&]( const char *name, double &value ){
      const auto att = src->first_attribute( name );
      if( !att || !att->value_size() )
        return;
      if( !SpecUtils::parse_double( att->value(), att->value_size(), value ) )
        throw runtime_error( string("MeasuredDrfPoints::fromXml: invalid source '")
                             + name + "' attribute" );
    };
    auto attrib_flt = [&]( const char *name, float &value ){
      double dval = value;
      attrib_dbl( name, dval );
      value = static_cast<float>( dval );
    };
    auto attrib_str = [&]( const char *name, std::string &value ){
      const auto att = src->first_attribute( name );
      if( att && att->value_size() )
        value = string( att->value(), att->value() + att->value_size() );
    };

    MeasuredSourceInfo info;
    attrib_str( "key", info.sourceKey );
    attrib_str( "nuc", info.nuclide );
    attrib_dbl( "act", info.activity );
    attrib_flt( "actSig", info.fracActivityUncert );
    attrib_dbl( "age", info.age );
    attrib_flt( "d", info.distance );
    attrib_flt( "dSig", info.distanceUncert );
    attrib_flt( "shieldAN", info.shieldAtomicNumber );
    attrib_flt( "shieldAD", info.shieldArealDensity );
    attrib_str( "shieldMat", info.shieldMaterial );
    attrib_str( "info", info.assayInfo );

    if( info.sourceKey.empty() )
      throw runtime_error( "MeasuredDrfPoints::fromXml: source without a key" );

    sources.push_back( std::move(info) );
  }//for( loop over Src nodes )

  setPoints( std::move(points) );
  setSources( std::move(sources) );
}//MeasuredDrfPoints::fromXml(...)


void MeasuredDrfPoints::appendToHash( ceelo::ContentHasher &hasher ) const
{
  hasher.integer( static_cast<int64_t>(m_points.size()) );
  for( const MeasuredEffPoint &p : m_points )
  {
    hasher.number( p.energy );
    hasher.number( p.efficiency );
    hasher.number( p.fracStatUncert );
    hasher.number( p.fracCertUncert );
    hasher.text( p.sourceKey );
    hasher.number( p.distance );

    hasher.flag( p.hasProvenance() );
    if( p.hasProvenance() )
    {
      hasher.number( p.peakArea );
      hasher.number( p.peakAreaUncert );
      hasher.number( p.liveTime );
      hasher.number( p.distanceUncert );
      hasher.number( p.bkgPeakArea );
      hasher.number( p.bkgPeakAreaUncert );
      hasher.text( p.fileName );
      hasher.text( p.sampleNumbers );
    }

    hasher.flag( p.summingCorrected() );
    if( p.summingCorrected() )
    {
      hasher.number( p.summingFactor );
      hasher.number( p.cascadeFactor );
      hasher.number( p.pileupLoss );
      hasher.number( p.pileupRate );
      hasher.number( p.randomSumInPerTau );
    }
  }//for( const MeasuredEffPoint &p : m_points )

  hasher.integer( static_cast<int64_t>(m_sources.size()) );
  for( const MeasuredSourceInfo &s : m_sources )
  {
    hasher.text( s.sourceKey );
    hasher.text( s.nuclide );
    hasher.number( s.activity );
    hasher.number( s.fracActivityUncert );
    hasher.number( s.age );
    hasher.number( s.distance );
    hasher.number( s.distanceUncert );
    hasher.number( s.shieldAtomicNumber );
    hasher.number( s.shieldArealDensity );
    hasher.text( s.shieldMaterial );
    hasher.text( s.assayInfo );
  }//for( const MeasuredSourceInfo &s : m_sources )
}//MeasuredDrfPoints::appendToHash(...)


bool MeasuredDrfPoints::operator==( const MeasuredDrfPoints &rhs ) const
{
  return (m_points == rhs.m_points) && (m_sources == rhs.m_sources);
}


#if( PERFORM_DEVELOPER_CHECKS )
void MeasuredDrfPoints::equalEnough( const MeasuredDrfPoints &lhs,
                                     const MeasuredDrfPoints &rhs )
{
  if( lhs.m_points.size() != rhs.m_points.size() )
    throw runtime_error( "MeasuredDrfPoints: number of points doesnt match" );

  for( size_t i = 0; i < lhs.m_points.size(); ++i )
  {
    const MeasuredEffPoint &a = lhs.m_points[i];
    const MeasuredEffPoint &b = rhs.m_points[i];
    if( (a.sourceKey != b.sourceKey) || (a.fileName != b.fileName)
        || (a.sampleNumbers != b.sampleNumbers) )
      throw runtime_error( "MeasuredDrfPoints: source key/file/samples of point "
                           + std::to_string(i) + " doesnt match" );
    check_float_vectors_close( { a.energy, a.efficiency, a.fracStatUncert,
                                 a.fracCertUncert, a.distance, a.peakArea, a.peakAreaUncert,
                                 a.liveTime, a.distanceUncert, a.bkgPeakArea, a.bkgPeakAreaUncert,
                                 a.summingFactor, a.cascadeFactor, a.pileupLoss,
                                 a.pileupRate, a.randomSumInPerTau },
                               { b.energy, b.efficiency, b.fracStatUncert,
                                 b.fracCertUncert, b.distance, b.peakArea, b.peakAreaUncert,
                                 b.liveTime, b.distanceUncert, b.bkgPeakArea, b.bkgPeakAreaUncert,
                                 b.summingFactor, b.cascadeFactor, b.pileupLoss,
                                 b.pileupRate, b.randomSumInPerTau },
                               "MeasuredDrfPoints point" );
  }//for( size_t i = 0; i < lhs.m_points.size(); ++i )

  if( lhs.m_sources.size() != rhs.m_sources.size() )
    throw runtime_error( "MeasuredDrfPoints: number of sources doesnt match" );

  for( size_t i = 0; i < lhs.m_sources.size(); ++i )
  {
    const MeasuredSourceInfo &a = lhs.m_sources[i];
    const MeasuredSourceInfo &b = rhs.m_sources[i];
    if( (a.sourceKey != b.sourceKey) || (a.nuclide != b.nuclide)
        || (a.shieldMaterial != b.shieldMaterial) || (a.assayInfo != b.assayInfo) )
      throw runtime_error( "MeasuredDrfPoints: strings of source "
                           + std::to_string(i) + " dont match" );
    check_float_vectors_close( { static_cast<float>(a.activity), a.fracActivityUncert,
                                 static_cast<float>(a.age), a.distance, a.distanceUncert,
                                 a.shieldAtomicNumber, a.shieldArealDensity },
                               { static_cast<float>(b.activity), b.fracActivityUncert,
                                 static_cast<float>(b.age), b.distance, b.distanceUncert,
                                 b.shieldAtomicNumber, b.shieldArealDensity },
                               "MeasuredDrfPoints source" );
  }//for( size_t i = 0; i < lhs.m_sources.size(); ++i )
}//MeasuredDrfPoints::equalEnough(...)
#endif //PERFORM_DEVELOPER_CHECKS


DetectorEfficiencyCurve::DetectorEfficiencyCurve()
  : m_form( DetectorPeakResponse::kNumEfficiencyFnctForms ),
    m_energyUnits( static_cast<float>(PhysicalUnits::keV) ),
    m_energyEfficiencies{},
    m_formula{},
    m_fcn{},
    m_expOfLogCoeffs{},
    m_expOfLogCoeffUncerts{},
    m_uncert{}
{
}//DetectorEfficiencyCurve()


void DetectorEfficiencyCurve::reset()
{
  m_form = DetectorPeakResponse::kNumEfficiencyFnctForms;
  m_energyUnits = static_cast<float>( PhysicalUnits::keV );
  m_energyEfficiencies.clear();
  m_formula.clear();
  m_fcn = std::function<float(float)>();
  m_expOfLogCoeffs.clear();
  m_expOfLogCoeffUncerts.clear();
  m_uncert.reset();
}//DetectorEfficiencyCurve::reset()


bool DetectorEfficiencyCurve::isValid() const
{
  switch( m_form )
  {
    case DetectorPeakResponse::kEnergyEfficiencyPairs:
      return (m_energyEfficiencies.size() >= 2);
    case DetectorPeakResponse::kFunctialEfficienyForm:
      return !!m_fcn;
    case DetectorPeakResponse::kExpOfLogPowerSeries:
      return !m_expOfLogCoeffs.empty();
    case DetectorPeakResponse::kNumEfficiencyFnctForms:
      break;
  }//switch( m_form )

  return false;
}//DetectorEfficiencyCurve::isValid()


float DetectorEfficiencyCurve::efficiency( const float energy ) const
{
  const float x = energy / m_energyUnits;

  switch( m_form )
  {
    case DetectorPeakResponse::kEnergyEfficiencyPairs:
      if( m_energyEfficiencies.size() < 2 )
        break;
      return DetectorPeakResponse::akimaInterpolate( x, m_energyEfficiencies );

    case DetectorPeakResponse::kFunctialEfficienyForm:
      if( !m_fcn )
        break;
      return m_fcn( x );

    case DetectorPeakResponse::kExpOfLogPowerSeries:
      if( m_expOfLogCoeffs.empty() )
        break;
      return DetectorPeakResponse::expOfLogPowerSeriesEfficiency( x, m_expOfLogCoeffs );

    case DetectorPeakResponse::kNumEfficiencyFnctForms:
      break;
  }//switch( m_form )

  throw runtime_error( "DetectorEfficiencyCurve::efficiency: curve has not been initialized" );
}//DetectorEfficiencyCurve::efficiency(...)


void DetectorEfficiencyCurve::setFromPairs(
                  const vector<DetectorPeakResponse::EnergyEfficiencyPair> &pairs,
                  const float energyUnits )
{
  if( pairs.size() < 2 )
    throw runtime_error( "DetectorEfficiencyCurve::setFromPairs: need at least two points" );

  if( (energyUnits <= 0.0f) || IsNan(energyUnits) || IsInf(energyUnits) )
    throw runtime_error( "DetectorEfficiencyCurve::setFromPairs: invalid energy units" );

  // Stable, so that of several points sharing an energy it is the first-given one that
  //  the de-duplication below keeps.
  vector<DetectorPeakResponse::EnergyEfficiencyPair> sorted_pairs = pairs;
  std::stable_sort( begin(sorted_pairs), end(sorted_pairs) );

  for( const DetectorPeakResponse::EnergyEfficiencyPair &p : sorted_pairs )
  {
    if( (p.energy < 0.0f) || (p.efficiency < 0.0f)
        || IsNan(p.energy) || IsInf(p.energy)
        || IsNan(p.efficiency) || IsInf(p.efficiency) )
      throw runtime_error( "DetectorEfficiencyCurve::setFromPairs: energies and"
                           " efficiencies must be >= 0" );
  }

  // Repeated energies must not reach the curve: DetectorPeakResponse::akimaInterpolate(...)
  //  divides by the gaps between neighboring points, so a zero-width interval would give a
  //  NaN efficiency over the surrounding energy range.
  const auto same_energy = []( const DetectorPeakResponse::EnergyEfficiencyPair &lhs,
                              const DetectorPeakResponse::EnergyEfficiencyPair &rhs ){
    return DetectorPeakResponse::nearlySameEnergy( lhs.energy, rhs.energy );
  };
  sorted_pairs.erase( std::unique( begin(sorted_pairs), end(sorted_pairs), same_energy ),
                      end(sorted_pairs) );

  if( sorted_pairs.size() < 2 )
    throw runtime_error( "DetectorEfficiencyCurve::setFromPairs: need at least two"
                         " distinct energies" );

  m_form = DetectorPeakResponse::kEnergyEfficiencyPairs;
  m_energyUnits = energyUnits;
  m_energyEfficiencies = sorted_pairs;
  m_formula.clear();
  m_fcn = std::function<float(float)>();
  m_expOfLogCoeffs.clear();
  m_expOfLogCoeffUncerts.clear();
}//DetectorEfficiencyCurve::setFromPairs(...)


void DetectorEfficiencyCurve::setFromFormula( const string &formula, const float energyUnits )
{
  if( (energyUnits <= 0.0f) || IsNan(energyUnits) || IsInf(energyUnits) )
    throw runtime_error( "DetectorEfficiencyCurve::setFromFormula: invalid energy units" );

  // Throws if the formula is invalid
  const std::function<float(float)> fcn = DetectorPeakResponse::makeEfficiencyFunctionFromFormula( formula );

  m_form = DetectorPeakResponse::kFunctialEfficienyForm;
  m_energyUnits = energyUnits;
  m_energyEfficiencies.clear();
  m_formula = formula;
  m_fcn = fcn;
  m_expOfLogCoeffs.clear();
  m_expOfLogCoeffUncerts.clear();
}//DetectorEfficiencyCurve::setFromFormula(...)


void DetectorEfficiencyCurve::setFromExpOfLogPowerSeries( const vector<float> &coefs,
                                                     const vector<float> &uncerts,
                                                     const float energyUnits )
{
  if( coefs.empty() )
    throw runtime_error( "DetectorEfficiencyCurve::setFromExpOfLogPowerSeries: no coefficients" );

  if( (energyUnits <= 0.0f) || IsNan(energyUnits) || IsInf(energyUnits) )
    throw runtime_error( "DetectorEfficiencyCurve::setFromExpOfLogPowerSeries: invalid energy units" );

  if( !uncerts.empty() && (uncerts.size() != coefs.size()) )
    throw runtime_error( "DetectorEfficiencyCurve::setFromExpOfLogPowerSeries: number of"
                         " uncertainties must be empty or match the coefficients" );

  m_form = DetectorPeakResponse::kExpOfLogPowerSeries;
  m_energyUnits = energyUnits;
  m_energyEfficiencies.clear();
  m_formula.clear();
  m_fcn = std::function<float(float)>();
  m_expOfLogCoeffs = coefs;
  m_expOfLogCoeffUncerts = uncerts;
}//DetectorEfficiencyCurve::setFromExpOfLogPowerSeries(...)


void DetectorEfficiencyCurve::setRawFields(
                  const DetectorPeakResponse::EfficiencyFnctForm form,
                  const float energyUnits,
                  const vector<DetectorPeakResponse::EnergyEfficiencyPair> &pairs,
                  const string &formula,
                  const vector<float> &coefs,
                  const vector<float> &coefUncerts )
{
  // Preserve the rich uncertainty (serialized separately); only the
  //  representation fields are (re)set here.
  switch( form )
  {
    case DetectorPeakResponse::kEnergyEfficiencyPairs:
      setFromPairs( pairs, energyUnits );
      break;

    case DetectorPeakResponse::kFunctialEfficienyForm:
      setFromFormula( formula, energyUnits );
      break;

    case DetectorPeakResponse::kExpOfLogPowerSeries:
      setFromExpOfLogPowerSeries( coefs, coefUncerts, energyUnits );
      break;

    case DetectorPeakResponse::kNumEfficiencyFnctForms:
    {
      // An invalid/empty efficiency - keep the units, clear the rest.
      std::shared_ptr<const DetectorEfficiencyUncert> uncert = m_uncert;
      reset();
      m_energyUnits = ((energyUnits > 0.0f) && !IsNan(energyUnits) && !IsInf(energyUnits))
                          ? energyUnits : static_cast<float>(PhysicalUnits::keV);
      m_uncert = uncert;
      break;
    }
  }//switch( form )
}//DetectorEfficiencyCurve::setRawFields(...)


DetectorPeakResponse::EfficiencyFnctForm DetectorEfficiencyCurve::form() const
{
  return m_form;
}


float DetectorEfficiencyCurve::energyUnits() const
{
  return m_energyUnits;
}


const vector<DetectorPeakResponse::EnergyEfficiencyPair> &DetectorEfficiencyCurve::energyEfficiencies() const
{
  return m_energyEfficiencies;
}


const string &DetectorEfficiencyCurve::formula() const
{
  return m_formula;
}


const std::function<float(float)> &DetectorEfficiencyCurve::efficiencyFcn() const
{
  return m_fcn;
}


const vector<float> &DetectorEfficiencyCurve::expOfLogPowerSeriesCoeffs() const
{
  return m_expOfLogCoeffs;
}


const vector<float> &DetectorEfficiencyCurve::expOfLogPowerSeriesUncerts() const
{
  return m_expOfLogCoeffUncerts;
}


vector<double> DetectorEfficiencyCurve::fracCovariance( const vector<double> &energies ) const
{
  if( energies.empty() || !m_uncert )
    return {};

  const size_t ne = energies.size();
  const size_t ncoef = m_expOfLogCoeffs.size();
  const vector<double> &coef_cov = m_uncert->coefficientCovariance();

  // An equation's uncertainty is the uncertainty of its coefficients.  Only trust the matrix while
  //  its rank still matches the coefficient count - a term added or removed since it was stored
  //  makes it meaningless, and falling back beats silently misapplying it.
  const bool use_coefs = (m_form == DetectorPeakResponse::kExpOfLogPowerSeries)
                         && ncoef && (coef_cov.size() == (ncoef * ncoef));

  if( use_coefs )
  {
    // J[i][k] = L_i^k, L_i = ln(E_i / units); fractional covariance = J * Sigma * J^T.  The units are the
    //  ones the covariance is for; the curve, and so its uncertainty, does not depend on them.
    vector<double> jac( ne * ncoef, 0.0 );
    for( size_t i = 0; i < ne; ++i )
    {
      const double x = energies[i] / m_uncert->coefficientCovarianceUnits();
      if( x <= 0.0 )
        continue;  //no information at or below zero energy; leave the row zero

      const double lx = std::log( x );
      double term = 1.0;
      for( size_t k = 0; k < ncoef; ++k )
      {
        jac[i*ncoef + k] = term;
        term *= lx;
      }
    }//for( size_t i = 0; i < ne; ++i )

    // tmp = J * Sigma, size (ne x ncoef)
    vector<double> tmp( ne * ncoef, 0.0 );
    for( size_t i = 0; i < ne; ++i )
    {
      for( size_t k = 0; k < ncoef; ++k )
      {
        const double j_ik = jac[i*ncoef + k];
        if( j_ik == 0.0 )
          continue;
        for( size_t l = 0; l < ncoef; ++l )
          tmp[i*ncoef + l] += j_ik * coef_cov[k*ncoef + l];
      }
    }//for( size_t i = 0; i < ne; ++i )

    vector<double> answer( ne * ne, 0.0 );
    for( size_t i = 0; i < ne; ++i )
    {
      for( size_t j = 0; j < ne; ++j )
      {
        double sum = 0.0;
        for( size_t l = 0; l < ncoef; ++l )
          sum += tmp[i*ncoef + l] * jac[j*ncoef + l];
        answer[i*ne + j] = sum;
      }
    }//for( size_t i = 0; i < ne; ++i )

    // Symmetrize away the last-bit asymmetry the two passes can leave.
    for( size_t i = 0; i < ne; ++i )
    {
      for( size_t j = i + 1; j < ne; ++j )
      {
        const double sym = 0.5 * (answer[i*ne + j] + answer[j*ne + i]);
        answer[i*ne + j] = answer[j*ne + i] = sym;
      }
    }

    return answer;
  }//if( use_coefs )

  if( m_uncert->hasNodeCovariance() )
    return m_uncert->efficiencyFracCovariance( energies );

  // No node covariance, and any coefficient matrix does not apply to this form.  Nothing usable.
  return {};
}//DetectorEfficiencyCurve::fracCovariance(...)


vector<double> DetectorEfficiencyCurve::fracUncertainties( const vector<double> &energies ) const
{
  const vector<double> cov = fracCovariance( energies );
  if( cov.size() != (energies.size() * energies.size()) )
    return {};

  const size_t ne = energies.size();
  vector<double> answer( ne, 0.0 );
  for( size_t i = 0; i < ne; ++i )
    answer[i] = std::sqrt( std::max( 0.0, cov[i*ne + i] ) );

  return answer;
}//DetectorEfficiencyCurve::fracUncertainties(...)


shared_ptr<const DetectorEfficiencyUncert> DetectorEfficiencyCurve::uncertainty() const
{
  return m_uncert;
}


void DetectorEfficiencyCurve::setUncertainty( shared_ptr<const DetectorEfficiencyUncert> uncert )
{
  m_uncert = uncert;
}


DetectorEfficiencyCurve DetectorEfficiencyCurve::scaledByConstant( const double factor ) const
{
  if( !isValid() )
    throw runtime_error( "DetectorEfficiencyCurve::scaledByConstant: invalid curve" );

  if( (factor <= 0.0) || IsNan(factor) || IsInf(factor) )
    throw runtime_error( "DetectorEfficiencyCurve::scaledByConstant: factor must be > 0" );

  DetectorEfficiencyCurve answer( *this );

  switch( m_form )
  {
    case DetectorPeakResponse::kEnergyEfficiencyPairs:
      for( DetectorPeakResponse::EnergyEfficiencyPair &p : answer.m_energyEfficiencies )
        p.efficiency = static_cast<float>( factor * p.efficiency );
      break;

    case DetectorPeakResponse::kFunctialEfficienyForm:
    {
      char factor_str[64];
      snprintf( factor_str, sizeof(factor_str), "%.9g", factor );
      answer.setFromFormula( string(factor_str) + "*(" + m_formula + ")", m_energyUnits );
      break;
    }

    case DetectorPeakResponse::kExpOfLogPowerSeries:
      answer.m_expOfLogCoeffs[0] += static_cast<float>( std::log(factor) );
      break;

    case DetectorPeakResponse::kNumEfficiencyFnctForms:
      break;
  }//switch( m_form )

  return answer;
}//DetectorEfficiencyCurve::scaledByConstant(...)


void DetectorEfficiencyCurve::toXml( ::rapidxml::xml_node<char> *parent,
                                ::rapidxml::xml_document<char> *doc,
                                const char *node_name ) const
{
  using namespace rapidxml;

  xml_node<char> *base_node = doc->allocate_node( node_element,
                                                  doc->allocate_string(node_name) );
  parent->append_node( base_node );

  const char *form_str = "Undefined";
  switch( m_form )
  {
    case DetectorPeakResponse::kEnergyEfficiencyPairs: form_str = "EnergyEfficiencyPairs"; break;
    case DetectorPeakResponse::kFunctialEfficienyForm: form_str = "FunctialEfficienyForm"; break;
    case DetectorPeakResponse::kExpOfLogPowerSeries:   form_str = "ExpOfLogPowerSeries";   break;
    case DetectorPeakResponse::kNumEfficiencyFnctForms:                                    break;
  }//switch( m_form )

  xml_node<char> *node = doc->allocate_node( node_element, "EfficiencyForm", form_str );
  base_node->append_node( node );

  char buffer[64];
  snprintf( buffer, sizeof(buffer), "%1.8E", m_energyUnits );
  const char *val = doc->allocate_string( buffer );
  node = doc->allocate_node( node_element, "EfficiencyEnergyUnits", val );
  base_node->append_node( node );

  if( !m_energyEfficiencies.empty() )
  {
    vector<float> values;
    values.reserve( 2 * m_energyEfficiencies.size() );
    for( const DetectorPeakResponse::EnergyEfficiencyPair &p : m_energyEfficiencies )
    {
      values.push_back( p.energy );
      values.push_back( p.efficiency );
    }
    append_float_list_node( base_node, doc, "EnergyEfficiencies", values );
  }//if( !m_energyEfficiencies.empty() )

  if( !m_formula.empty() )
  {
    val = doc->allocate_string( m_formula.c_str() );
    node = doc->allocate_node( node_element, "EfficiencyFormula", val );
    base_node->append_node( node );
  }

  if( !m_expOfLogCoeffs.empty() )
    append_float_list_node( base_node, doc, "ExpOfLogPowerSeriesCoeffs", m_expOfLogCoeffs );

  if( !m_expOfLogCoeffUncerts.empty() )
    append_float_list_node( base_node, doc, "ExpOfLogPowerSeriesUncerts", m_expOfLogCoeffUncerts );

  if( m_uncert && !m_uncert->isEmpty() )
    m_uncert->toXml( base_node, doc, m_energyUnits );
}//DetectorEfficiencyCurve::toXml(...)


void DetectorEfficiencyCurve::fromXml( const ::rapidxml::xml_node<char> *node )
{
  using ::rapidxml::internal::compare;

  if( !node )
    throw runtime_error( "DetectorEfficiencyCurve::fromXml: null node" );

  m_form = DetectorPeakResponse::kNumEfficiencyFnctForms;
  m_energyUnits = static_cast<float>( PhysicalUnits::keV );
  m_energyEfficiencies.clear();
  m_formula.clear();
  m_fcn = std::function<float(float)>();
  m_expOfLogCoeffs.clear();
  m_expOfLogCoeffUncerts.clear();
  m_uncert.reset();

  const ::rapidxml::xml_node<char> *form_node = node->first_node( "EfficiencyForm" );
  if( !form_node || !form_node->value_size() )
    throw runtime_error( "DetectorEfficiencyCurve::fromXml: missing EfficiencyForm" );

  DetectorPeakResponse::EfficiencyFnctForm form;
  if( compare(form_node->value(), form_node->value_size(), "EnergyEfficiencyPairs", 21, false) )
    form = DetectorPeakResponse::kEnergyEfficiencyPairs;
  else if( compare(form_node->value(), form_node->value_size(), "FunctialEfficienyForm", 21, false) )
    form = DetectorPeakResponse::kFunctialEfficienyForm;
  else if( compare(form_node->value(), form_node->value_size(), "ExpOfLogPowerSeries", 19, false) )
    form = DetectorPeakResponse::kExpOfLogPowerSeries;
  else
    throw runtime_error( "DetectorEfficiencyCurve::fromXml: invalid EfficiencyForm" );

  float energy_units = static_cast<float>( PhysicalUnits::keV );
  const ::rapidxml::xml_node<char> *units_node = node->first_node( "EfficiencyEnergyUnits" );
  if( units_node && units_node->value_size() )
  {
    if( !XmlUtils::parse_exact_float( units_node->value(), units_node->value_size(), energy_units ) )
      throw runtime_error( "DetectorEfficiencyCurve::fromXml: invalid EfficiencyEnergyUnits" );
  }

  switch( form )
  {
    case DetectorPeakResponse::kEnergyEfficiencyPairs:
    {
      const vector<float> values = parse_float_list_node( node, "EnergyEfficiencies" );
      if( values.size() < 4 || (values.size() % 2) != 0 )
        throw runtime_error( "DetectorEfficiencyCurve::fromXml: invalid EnergyEfficiencies" );

      vector<DetectorPeakResponse::EnergyEfficiencyPair> pairs;
      for( size_t i = 0; i < values.size(); i += 2 )
      {
        DetectorPeakResponse::EnergyEfficiencyPair p;
        p.energy = values[i];
        p.efficiency = values[i+1];
        pairs.push_back( p );
      }
      setFromPairs( pairs, energy_units );
      break;
    }//case kEnergyEfficiencyPairs

    case DetectorPeakResponse::kFunctialEfficienyForm:
    {
      const ::rapidxml::xml_node<char> *formula_node = node->first_node( "EfficiencyFormula" );
      if( !formula_node || !formula_node->value_size() )
        throw runtime_error( "DetectorEfficiencyCurve::fromXml: missing EfficiencyFormula" );
      setFromFormula( string(formula_node->value(), formula_node->value() + formula_node->value_size()),
                      energy_units );
      break;
    }//case kFunctialEfficienyForm

    case DetectorPeakResponse::kExpOfLogPowerSeries:
    {
      const vector<float> coefs = parse_float_list_node( node, "ExpOfLogPowerSeriesCoeffs" );
      if( coefs.empty() || (coefs.size() > 25) )
        throw runtime_error( "DetectorEfficiencyCurve::fromXml: invalid ExpOfLogPowerSeriesCoeffs" );

      vector<float> uncerts = parse_float_list_node( node, "ExpOfLogPowerSeriesUncerts" );
      if( !uncerts.empty() && (uncerts.size() != coefs.size()) )
        throw runtime_error( "DetectorEfficiencyCurve::fromXml: ExpOfLogPowerSeriesUncerts"
                             " size doesnt match coefficients" );

      setFromExpOfLogPowerSeries( coefs, uncerts, energy_units );
      break;
    }//case kExpOfLogPowerSeries

    case DetectorPeakResponse::kNumEfficiencyFnctForms:
      break;
  }//switch( form )

  const ::rapidxml::xml_node<char> *uncert_node = node->first_node( "EfficiencyUncert" );
  if( uncert_node )
  {
    auto uncert = make_shared<DetectorEfficiencyUncert>();
    uncert->fromXml( uncert_node, m_energyUnits );
    m_uncert = uncert;
  }
}//DetectorEfficiencyCurve::fromXml(...)


void DetectorEfficiencyCurve::toUrlParts( map<string,string> &parts, const string &prefix ) const
{
  switch( m_form )
  {
    case DetectorPeakResponse::kEnergyEfficiencyPairs:
    {
      parts[prefix + "EFT"] = "P";

      vector<float> energies, effs;
      for( const DetectorPeakResponse::EnergyEfficiencyPair &p : m_energyEfficiencies )
      {
        energies.push_back( p.energy );
        effs.push_back( p.efficiency );
      }
      parts[prefix + "EFX"] = to_url_flt_array( energies, 4 );
      parts[prefix + "EFY"] = to_url_flt_array( effs, 5 );
      break;
    }//case kEnergyEfficiencyPairs

    case DetectorPeakResponse::kFunctialEfficienyForm:
      parts[prefix + "EFT"] = "F";
      // Note: caller (DetectorPeakResponse::toAppUrl) url-encodes all values
      //  for keys ending in "EFE".
      parts[prefix + "EFE"] = m_formula;
      break;

    case DetectorPeakResponse::kExpOfLogPowerSeries:
      parts[prefix + "EFT"] = "E";
      parts[prefix + "EFC"] = to_url_flt_array( m_expOfLogCoeffs, std::numeric_limits<float>::max_digits10 );
      if( !m_expOfLogCoeffUncerts.empty() )
        parts[prefix + "EFU"] = to_url_flt_array( m_expOfLogCoeffUncerts, 7 );
      break;

    case DetectorPeakResponse::kNumEfficiencyFnctForms:
      return;
  }//switch( m_form )

  const bool notKeV = (fabs(m_energyUnits - PhysicalUnits::keV) > 0.001);
  if( notKeV )
    parts[prefix + "EUNIT"] = SpecUtils::printCompact( m_energyUnits, 4 );

  if( m_uncert && !m_uncert->isEmpty() )
    m_uncert->toUrlParts( parts, prefix, m_energyUnits );
}//DetectorEfficiencyCurve::toUrlParts(...)


shared_ptr<DetectorEfficiencyCurve> DetectorEfficiencyCurve::fromUrlParts(
                                            const map<string,string> &parts,
                                            const string &prefix )
{
  const auto form_pos = parts.find( prefix + "EFT" );
  if( form_pos == end(parts) )
    return nullptr;

  float energy_units = static_cast<float>( PhysicalUnits::keV );
  const auto units_pos = parts.find( prefix + "EUNIT" );
  if( units_pos != end(parts) )
  {
    if( !(stringstream(units_pos->second) >> energy_units) || (energy_units <= 0.0f) )
      throw runtime_error( "DetectorEfficiencyCurve::fromUrlParts: invalid "
                           + prefix + "EUNIT" );
  }

  auto answer = make_shared<DetectorEfficiencyCurve>();

  string form_str = form_pos->second;
  SpecUtils::to_upper_ascii( form_str );

  if( form_str == "P" )
  {
    const auto x_pos = parts.find( prefix + "EFX" );
    const auto y_pos = parts.find( prefix + "EFY" );
    if( (x_pos == end(parts)) || (y_pos == end(parts)) )
      throw runtime_error( "DetectorEfficiencyCurve::fromUrlParts: missing "
                           + prefix + "EFX/" + prefix + "EFY" );

    const vector<float> x = from_url_flt_array( x_pos->second );
    const vector<float> y = from_url_flt_array( y_pos->second );

    if( (x.size() < 2) || (x.size() != y.size()) )
      throw runtime_error( "DetectorEfficiencyCurve::fromUrlParts: invalid "
                           + prefix + "EFX/" + prefix + "EFY" );

    vector<DetectorPeakResponse::EnergyEfficiencyPair> pairs;
    for( size_t i = 0; i < x.size(); ++i )
    {
      DetectorPeakResponse::EnergyEfficiencyPair p;
      p.energy = x[i];
      p.efficiency = y[i];
      pairs.push_back( p );
    }
    answer->setFromPairs( pairs, energy_units );
  }else if( form_str == "F" )
  {
    const auto eqn_pos = parts.find( prefix + "EFE" );
    if( eqn_pos == end(parts) )
      throw runtime_error( "DetectorEfficiencyCurve::fromUrlParts: missing " + prefix + "EFE" );
    answer->setFromFormula( eqn_pos->second, energy_units );
  }else if( form_str == "E" )
  {
    const auto coef_pos = parts.find( prefix + "EFC" );
    if( coef_pos == end(parts) )
      throw runtime_error( "DetectorEfficiencyCurve::fromUrlParts: missing " + prefix + "EFC" );

    const vector<float> coefs = from_url_flt_array( coef_pos->second );
    if( coefs.empty() )
      throw runtime_error( "DetectorEfficiencyCurve::fromUrlParts: invalid " + prefix + "EFC" );

    vector<float> uncerts;
    const auto uncert_pos = parts.find( prefix + "EFU" );
    if( uncert_pos != end(parts) )
    {
      uncerts = from_url_flt_array( uncert_pos->second );
      if( !uncerts.empty() && (uncerts.size() != coefs.size()) )
        throw runtime_error( "DetectorEfficiencyCurve::fromUrlParts: " + prefix
                             + "EFC and " + prefix + "EFU different lengths" );
    }

    answer->setFromExpOfLogPowerSeries( coefs, uncerts, energy_units );
  }else
  {
    throw runtime_error( "DetectorEfficiencyCurve::fromUrlParts: invalid "
                         + prefix + "EFT value '" + form_pos->second + "'" );
  }

  answer->m_uncert = DetectorEfficiencyUncert::fromUrlParts( parts, prefix, energy_units );

  return answer;
}//DetectorEfficiencyCurve::fromUrlParts(...)


void DetectorEfficiencyCurve::appendToHash( ceelo::ContentHasher &hasher ) const
{
  hasher.integer( static_cast<int64_t>(m_form) );
  hasher.number( m_energyUnits );

  hasher.integer( static_cast<int64_t>(m_energyEfficiencies.size()) );
  for( const DetectorPeakResponse::EnergyEfficiencyPair &p : m_energyEfficiencies )
  {
    hasher.number( p.energy );
    hasher.number( p.efficiency );
  }

  hasher.text( m_formula );

  hasher.integer( static_cast<int64_t>(m_expOfLogCoeffs.size()) );
  for( const float val : m_expOfLogCoeffs )
    hasher.number( val );

  hasher.integer( static_cast<int64_t>(m_expOfLogCoeffUncerts.size()) );
  for( const float val : m_expOfLogCoeffUncerts )
    hasher.number( val );

  hasher.flag( !!m_uncert );
  if( m_uncert )
    m_uncert->appendToHash( hasher );
}//DetectorEfficiencyCurve::appendToHash(...)


bool DetectorEfficiencyCurve::operator==( const DetectorEfficiencyCurve &rhs ) const
{
  return (m_form == rhs.m_form)
         && (m_energyUnits == rhs.m_energyUnits)
         && (m_energyEfficiencies == rhs.m_energyEfficiencies)
         && (m_formula == rhs.m_formula)
         && ((!m_fcn) == (!rhs.m_fcn))
         && (m_expOfLogCoeffs == rhs.m_expOfLogCoeffs)
         && (m_expOfLogCoeffUncerts == rhs.m_expOfLogCoeffUncerts)
         && ((!m_uncert && !rhs.m_uncert)
             || (m_uncert && rhs.m_uncert && (*m_uncert == *rhs.m_uncert)));
}//DetectorEfficiencyCurve::operator==


#if( PERFORM_DEVELOPER_CHECKS )
void DetectorEfficiencyCurve::equalEnough( const DetectorEfficiencyCurve &lhs,
                                      const DetectorEfficiencyCurve &rhs )
{
  if( lhs.m_form != rhs.m_form )
    throw runtime_error( "DetectorEfficiencyCurve: efficiency form of LHS ("
                         + std::to_string(int(lhs.m_form)) + ") doesnt match RHS ("
                         + std::to_string(int(rhs.m_form)) + ")" );

  check_float_vectors_close( { lhs.m_energyUnits }, { rhs.m_energyUnits },
                             "DetectorEfficiencyCurve energy units" );

  if( lhs.m_energyEfficiencies.size() != rhs.m_energyEfficiencies.size() )
    throw runtime_error( "DetectorEfficiencyCurve: number of energy/efficiency pairs doesnt match" );

  for( size_t i = 0; i < lhs.m_energyEfficiencies.size(); ++i )
  {
    check_float_vectors_close(
        { lhs.m_energyEfficiencies[i].energy, lhs.m_energyEfficiencies[i].efficiency },
        { rhs.m_energyEfficiencies[i].energy, rhs.m_energyEfficiencies[i].efficiency },
        "DetectorEfficiencyCurve energy/efficiency pair" );
  }

  if( lhs.m_formula != rhs.m_formula )
    throw runtime_error( "DetectorEfficiencyCurve: formula of LHS ('" + lhs.m_formula
                         + "') doesnt match RHS ('" + rhs.m_formula + "')" );

  if( (!lhs.m_fcn) != (!rhs.m_fcn) )
    throw runtime_error( "DetectorEfficiencyCurve: availability of parsed formula doesnt match" );

  check_float_vectors_close( lhs.m_expOfLogCoeffs, rhs.m_expOfLogCoeffs,
                             "DetectorEfficiencyCurve exp-of-log coefficients" );

  check_float_vectors_close( lhs.m_expOfLogCoeffUncerts, rhs.m_expOfLogCoeffUncerts,
                             "DetectorEfficiencyCurve exp-of-log coefficient uncertainties" );

  if( (!lhs.m_uncert) != (!rhs.m_uncert) )
    throw runtime_error( "DetectorEfficiencyCurve: availability of uncertainty doesnt match" );

  if( lhs.m_uncert && rhs.m_uncert )
    DetectorEfficiencyUncert::equalEnough( *lhs.m_uncert, *rhs.m_uncert );
}//DetectorEfficiencyCurve::equalEnough(...)
#endif //PERFORM_DEVELOPER_CHECKS
