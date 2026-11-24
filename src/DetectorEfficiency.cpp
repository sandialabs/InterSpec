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
#include <sstream>
#include <iostream>
#include <algorithm>
#include <stdexcept>

#include <boost/functional/hash.hpp>

#include <Eigen/Dense>  // eigenvalues for the positive-semi-definite check, Cholesky for the URL form

#include "rapidxml/rapidxml.hpp"

#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/RapidXmlUtils.hpp"

#include "InterSpec/DetectorEfficiency.h"
#include "InterSpec/PhysicalUnits.h"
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
  string to_url_flt_array( const std::vector<float> &vals, const size_t num_sig_fig )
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
      if( !SpecUtils::split_to_floats( node->value(), node->value_size(), answer ) )
        throw runtime_error( string("Invalid float list in <") + name + ">" );
    }
    return answer;
  }//parse_float_list_node(...)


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
  if( energies.size() != fracUncerts.size() )
    throw runtime_error( "DetectorEfficiencyUncert::fromPointUncerts: number of"
                         " energies and uncertainties must match" );

  if( energies.empty() )
    throw runtime_error( "DetectorEfficiencyUncert::fromPointUncerts: no input points" );

  // Sort by energy, removing exact-duplicate energies (keeping the first).
  vector<pair<float,float>> pts;
  pts.reserve( energies.size() );
  for( size_t i = 0; i < energies.size(); ++i )
  {
    if( (energies[i] <= 0.0f) || IsNan(energies[i]) || IsInf(energies[i]) )
      throw runtime_error( "DetectorEfficiencyUncert::fromPointUncerts: energies must be > 0" );
    if( (fracUncerts[i] < 0.0f) || IsNan(fracUncerts[i]) || IsInf(fracUncerts[i]) )
      throw runtime_error( "DetectorEfficiencyUncert::fromPointUncerts: uncertainties must be >= 0" );
    pts.emplace_back( energies[i], fracUncerts[i] );
  }

  std::stable_sort( begin(pts), end(pts),
    []( const pair<float,float> &lhs, const pair<float,float> &rhs ) -> bool {
      return lhs.first < rhs.first;
  } );

  pts.erase( std::unique( begin(pts), end(pts),
    []( const pair<float,float> &lhs, const pair<float,float> &rhs ) -> bool {
      return lhs.first == rhs.first;
  } ), end(pts) );

  if( pts.size() > sm_maxCovarianceNodes )
    throw runtime_error( "DetectorEfficiencyUncert::fromPointUncerts: too many points" );

  const size_t nnode = pts.size();
  vector<float> node_energies( nnode ), cov( nnode * nnode, 0.0f );
  for( size_t i = 0; i < nnode; ++i )
    node_energies[i] = pts[i].first;

  for( size_t j = 0; j < nnode; ++j )
  {
    for( size_t k = j; k < nnode; ++k )
    {
      double rho = (j == k) ? 1.0 : 0.0;
      if( (j != k) && (corrLength > 0.0) )
      {
        const double dlne = std::log( static_cast<double>(pts[j].first) )
                            - std::log( static_cast<double>(pts[k].first) );
        rho = std::exp( -0.5 * std::pow( dlne / corrLength, 2.0 ) );
      }

      const double c_jk = rho * pts[j].second * pts[k].second;
      cov[j*nnode + k] = static_cast<float>( c_jk );
      cov[k*nnode + j] = static_cast<float>( c_jk );
    }//for( size_t k = j; k < nnode; ++k )
  }//for( size_t j = 0; j < nnode; ++j )

  auto answer = make_shared<DetectorEfficiencyUncert>();
  answer->setNodeCovariance( node_energies, cov );
  answer->m_corrLength = (corrLength > 0.0) ? corrLength : -1.0;

  // Provenance, taken from the sorted/de-duplicated nodes so it stays index-aligned with them.
  //  This model is purely correlated, so there is no uncorrelated component.
  vector<float> corr_frac( nnode );
  for( size_t i = 0; i < nnode; ++i )
    corr_frac[i] = pts[i].second;
  answer->setComponentSplit( corr_frac, {} );

  return answer;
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

  if( pts.size() > sm_maxCovarianceNodes )
    throw runtime_error( "DetectorEfficiencyUncert::fromCorrelatedPlusDiagonal: too many points" );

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
  //  be badly conditioned (a log-power-series fit routinely is), and storing it as float perturbs its
  //  smallest eigenvalue by of order 1e-7 of the matrix scale; a hand-entered impossible set of
  //  correlations is negative by of order 0.1 to 1 of it.
  if( solver.eigenvalues().minCoeff() < (-1.0E-6 * max_diag) )
    return fail( "matrix is not positive semi-definite - these uncertainties and correlations"
                 " cannot describe any real set of errors" );

  return true;
}//covarianceIsUsable(...)


void DetectorEfficiencyUncert::setCoefficientCovariance( const vector<float> &covRowMajor )
{
  if( covRowMajor.empty() )
  {
    m_coefCovMatrix.clear();
    return;
  }

  const size_t n = static_cast<size_t>( std::lround( std::sqrt( static_cast<double>(covRowMajor.size()) ) ) );
  if( (n * n) != covRowMajor.size() )
    throw runtime_error( "DetectorEfficiencyUncert::setCoefficientCovariance:"
                         " matrix must be square" );

  // Refused rather than stored: for an equation curve this matrix takes precedence over the node
  //  covariance, so an impossible one would both hide a usable covariance and (through a failed
  //  Cholesky in the fit) reduce the apparent uncertainty.
  const vector<double> as_dbl( begin(covRowMajor), end(covRowMajor) );
  std::string why;
  if( !covarianceIsUsable( as_dbl, &why ) )
    throw runtime_error( "DetectorEfficiencyUncert::setCoefficientCovariance: " + why );

  m_coefCovMatrix = covRowMajor;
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


const vector<float> &DetectorEfficiencyUncert::coefficientCovariance() const
{
  return m_coefCovMatrix;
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
                                 ::rapidxml::xml_document<char> *doc ) const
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
    append_float_list_node( base_node, doc, "CoefCovMatrix", m_coefCovMatrix );

  if( m_corrLength > 0.0 )
  {
    char buffer[64];
    snprintf( buffer, sizeof(buffer), "%1.8E", m_corrLength );
    const char *val = doc->allocate_string( buffer );
    xml_node<char> *node = doc->allocate_node( node_element, "CorrelationLength", val );
    base_node->append_node( node );
  }
}//DetectorEfficiencyUncert::toXml(...)


void DetectorEfficiencyUncert::fromXml( const ::rapidxml::xml_node<char> *node )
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
  const vector<float> coef_cov = parse_float_list_node( node, "CoefCovMatrix" );
  if( !coef_cov.empty() )
  {
    try
    {
      setCoefficientCovariance( coef_cov );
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
  }//if( !coef_cov.empty() )

  const ::rapidxml::xml_node<char> *corr_node = node->first_node( "CorrelationLength" );
  if( corr_node && corr_node->value_size() )
  {
    double val;
    if( !SpecUtils::parse_double( corr_node->value(), corr_node->value_size(), val ) )
      throw runtime_error( "DetectorEfficiencyUncert::fromXml: invalid CorrelationLength" );
    m_corrLength = val;
  }
}//DetectorEfficiencyUncert::fromXml(...)


void DetectorEfficiencyUncert::toUrlParts( map<string,string> &parts, const string &prefix ) const
{
  if( !m_covEnergies.empty() )
  {
    const size_t nnode = m_covEnergies.size();

    parts[prefix + "EFUE"] = to_url_flt_array( m_covEnergies, 4 );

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
      Eigen::MatrixXd m( n, n );
      double max_diag = 0.0;
      for( size_t i = 0; i < n; ++i )
      {
        max_diag = std::max( max_diag, static_cast<double>(m_coefCovMatrix[i*n + i]) );
        for( size_t j = 0; j < n; ++j )
          m(i,j) = 0.5*(m_coefCovMatrix[i*n + j] + m_coefCovMatrix[j*n + i]);
      }

      // A fit covariance is positive definite, but a rank-deficient one (a coefficient the data did
      //  not constrain) needs a nudge before it will factor; the nudge is far below the 4
      //  significant figures written out.
      //  The last rung is above `covarianceIsUsable`'s tolerance, so a matrix that only just passed
      //  that check still factors rather than being dropped from the URL without a word.
      Eigen::MatrixXd factor;
      bool have_factor = false;
      for( const double rel_jitter : { 0.0, 1.0E-12, 1.0E-9, 1.0E-6, 1.0E-4 } )
      {
        Eigen::MatrixXd trial = m;
        if( rel_jitter > 0.0 )
          trial += (rel_jitter * std::max(max_diag, 1.0E-300)) * Eigen::MatrixXd::Identity( n, n );

        const Eigen::LLT<Eigen::MatrixXd> llt( trial );
        if( llt.info() == Eigen::Success )
        {
          factor = llt.matrixL();
          have_factor = true;
          break;
        }
      }//for( const double rel_jitter : ... )

      if( have_factor )
      {
        vector<float> lower;
        lower.reserve( (n * (n + 1)) / 2 );
        for( size_t j = 0; j < n; ++j )        //column by column, so a row of L is contiguous on read
          for( size_t i = j; i < n; ++i )
            lower.push_back( static_cast<float>( factor(i,j) ) );

        parts[prefix + "EFCC"] = to_url_flt_array( lower, 4 );
      }else
      {
        cerr << "DetectorEfficiencyUncert::toUrlParts: the coefficient covariance would not factor,"
                " so it is not in this URL." << endl;
      }//if( have_factor ) / else
    }//if( the matrix is square )
  }//if( !m_coefCovMatrix.empty() )
}//DetectorEfficiencyUncert::toUrlParts(...)


shared_ptr<DetectorEfficiencyUncert> DetectorEfficiencyUncert::fromUrlParts(
                                            const map<string,string> &parts,
                                            const string &prefix )
{
  const auto energies_pos = parts.find( prefix + "EFUE" );
  const auto cov_pos = parts.find( prefix + "EFUC" );
  const auto corr_pos = parts.find( prefix + "EFUL" );
  const auto coef_pos = parts.find( prefix + "EFCC" );

  if( (energies_pos == end(parts)) && (coef_pos == end(parts)) )
    return nullptr;

  auto answer = make_shared<DetectorEfficiencyUncert>();

  if( energies_pos != end(parts) )
  {
    if( cov_pos == end(parts) )
      throw runtime_error( "DetectorEfficiencyUncert::fromUrlParts: EFUE without EFUC" );

    const vector<float> energies = from_url_flt_array( energies_pos->second );
    const vector<float> upper = from_url_flt_array( cov_pos->second );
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
    const vector<float> lower = from_url_flt_array( coef_pos->second );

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

    vector<float> cov( n * n, 0.0f );
    for( size_t i = 0; i < n; ++i )
    {
      for( size_t j = 0; j <= i; ++j )
      {
        double sum = 0.0;
        for( size_t k = 0; k <= j; ++k )   //L is lower triangular
          sum += L[i*n + k] * L[j*n + k];
        cov[i*n + j] = cov[j*n + i] = static_cast<float>( sum );
      }
    }//for( size_t i = 0; i < n; ++i )

    // A malformed factor must not abandon the whole DRF the URL carries - that is a deep-link or QR
    //  load, where the rest of the detector is still perfectly good.  Dropped, like on the XML path.
    try
    {
      answer->setCoefficientCovariance( cov );
    }catch( std::exception &e )
    {
      cerr << "DetectorEfficiencyUncert::fromUrlParts: dropping the coefficient covariance: "
           << e.what() << endl;
    }
  }//if( coef_pos != end(parts) )

  return answer;
}//DetectorEfficiencyUncert::fromUrlParts(...)


void DetectorEfficiencyUncert::appendToHash( std::size_t &seed ) const
{
  for( const float val : m_covEnergies )
    boost::hash_combine( seed, val );

  for( const float val : m_covMatrix )
    boost::hash_combine( seed, val );

  for( const float val : m_coefCovMatrix )
    boost::hash_combine( seed, val );

  if( m_corrLength > 0.0 )
    boost::hash_combine( seed, m_corrLength );

  // The correlated/uncorrelated split is presentation-only provenance, and is dropped by the
  //  URL/QR encoding - hashing it would make the same DRF hash differently depending on how it
  //  reached us, and would change the identity of every .ecc DRF already in a users database.
  //  The covariance it describes is already hashed above.
}//DetectorEfficiencyUncert::appendToHash(...)


bool DetectorEfficiencyUncert::operator==( const DetectorEfficiencyUncert &rhs ) const
{
  return (m_covEnergies == rhs.m_covEnergies)
         && (m_covMatrix == rhs.m_covMatrix)
         && (m_coefCovMatrix == rhs.m_coefCovMatrix)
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
  void check_float_vectors_close( const vector<float> &lhs, const vector<float> &rhs,
                                  const char *what )
  {
    if( lhs.size() != rhs.size() )
      throw runtime_error( string(what) + ": size of LHS ("
                           + std::to_string(lhs.size()) + ") doesnt match RHS ("
                           + std::to_string(rhs.size()) + ")" );

    for( size_t i = 0; i < lhs.size(); ++i )
    {
      const float a = lhs[i], b = rhs[i];
      const float scale = std::max( fabs(a), fabs(b) );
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
      if( !SpecUtils::parse_float( att->value(), att->value_size(), value ) )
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


void MeasuredDrfPoints::appendToHash( std::size_t &seed ) const
{
  for( const MeasuredEffPoint &p : m_points )
  {
    boost::hash_combine( seed, p.energy );
    boost::hash_combine( seed, p.efficiency );
    boost::hash_combine( seed, p.fracStatUncert );
    boost::hash_combine( seed, p.fracCertUncert );
    boost::hash_combine( seed, p.sourceKey );
    boost::hash_combine( seed, p.distance );

    // Provenance is hashed only when present, so DRFs stored before it existed keep their hash.
    if( p.hasProvenance() )
    {
      boost::hash_combine( seed, p.peakArea );
      boost::hash_combine( seed, p.peakAreaUncert );
      boost::hash_combine( seed, p.liveTime );
      boost::hash_combine( seed, p.distanceUncert );
      boost::hash_combine( seed, p.bkgPeakArea );
      boost::hash_combine( seed, p.bkgPeakAreaUncert );
      boost::hash_combine( seed, p.fileName );
      boost::hash_combine( seed, p.sampleNumbers );
    }

    // Likewise the summing correction, only when the point has one
    if( p.summingCorrected() )
    {
      boost::hash_combine( seed, p.summingFactor );
      boost::hash_combine( seed, p.cascadeFactor );
      boost::hash_combine( seed, p.pileupLoss );
      boost::hash_combine( seed, p.pileupRate );
      boost::hash_combine( seed, p.randomSumInPerTau );
    }
  }//for( const MeasuredEffPoint &p : m_points )

  for( const MeasuredSourceInfo &s : m_sources )
  {
    boost::hash_combine( seed, s.sourceKey );
    boost::hash_combine( seed, s.nuclide );
    boost::hash_combine( seed, s.activity );
    boost::hash_combine( seed, s.fracActivityUncert );
    boost::hash_combine( seed, s.age );
    boost::hash_combine( seed, s.distance );
    boost::hash_combine( seed, s.distanceUncert );
    boost::hash_combine( seed, s.shieldAtomicNumber );
    boost::hash_combine( seed, s.shieldArealDensity );
    boost::hash_combine( seed, s.shieldMaterial );
    boost::hash_combine( seed, s.assayInfo );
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

  const bool isMeV = (energyUnits > 10.0f);

  // Throws if the formula is invalid
  std::function<float(float)> fcn
            = DetectorPeakResponse::makeEfficiencyFunctionFromFormula( formula, isMeV );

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
  const vector<float> &coef_cov = m_uncert->coefficientCovariance();

  // An equation's uncertainty is the uncertainty of its coefficients.  Only trust the matrix while
  //  its rank still matches the coefficient count - a term added or removed since it was stored
  //  makes it meaningless, and falling back beats silently misapplying it.
  const bool use_coefs = (m_form == DetectorPeakResponse::kExpOfLogPowerSeries)
                         && ncoef && (coef_cov.size() == (ncoef * ncoef));

  if( use_coefs )
  {
    // J[i][k] = L_i^k, L_i = ln(E_i / energyUnits); fractional covariance = J * Sigma * J^T.
    vector<double> jac( ne * ncoef, 0.0 );
    for( size_t i = 0; i < ne; ++i )
    {
      const double x = energies[i] / static_cast<double>( m_energyUnits );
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
          tmp[i*ncoef + l] += j_ik * static_cast<double>( coef_cov[k*ncoef + l] );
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
      // Wrap the parsed function; leave the stored formula string unchanged
      //  (matches the legacy DetectorPeakResponse::convertFixedGeometryType).
      const std::function<float(float)> old_fcn = m_fcn;
      answer.m_fcn = [old_fcn, factor]( float energy ) -> float {
        return static_cast<float>( factor * old_fcn(energy) );
      };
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
    m_uncert->toXml( base_node, doc );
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
    if( !SpecUtils::parse_float( units_node->value(), units_node->value_size(), energy_units ) )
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
    uncert->fromXml( uncert_node );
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
      parts[prefix + "EFC"] = to_url_flt_array( m_expOfLogCoeffs, 7 );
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
    m_uncert->toUrlParts( parts, prefix );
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

  answer->m_uncert = DetectorEfficiencyUncert::fromUrlParts( parts, prefix );

  return answer;
}//DetectorEfficiencyCurve::fromUrlParts(...)


void DetectorEfficiencyCurve::appendToHash( std::size_t &seed ) const
{
  boost::hash_combine( seed, static_cast<int>(m_form) );
  boost::hash_combine( seed, m_energyUnits );

  for( const DetectorPeakResponse::EnergyEfficiencyPair &p : m_energyEfficiencies )
  {
    boost::hash_combine( seed, p.energy );
    boost::hash_combine( seed, p.efficiency );
  }

  boost::hash_combine( seed, m_formula );

  for( const float val : m_expOfLogCoeffs )
    boost::hash_combine( seed, val );

  for( const float val : m_expOfLogCoeffUncerts )
    boost::hash_combine( seed, val );

  if( m_uncert )
    m_uncert->appendToHash( seed );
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
