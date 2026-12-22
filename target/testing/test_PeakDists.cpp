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
#include <chrono>
#include <string>
#include <iostream>
#include <functional>


//#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE PeakDists_suite
//#include <boost/test/unit_test.hpp>
#include <boost/test/included/unit_test.hpp>

#include <boost/math/special_functions/erf.hpp>

#include "SpecUtils/DateTime.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakDists.h"

#if ( defined( WIN32 ) )
#undef min
#undef max
#endif

using namespace std;
using namespace PeakDists;
using namespace boost::unit_test;


BOOST_AUTO_TEST_CASE( Erfc )
{
  for( double x = -10; x <= 10; x += 0.01 )
  {
    const double our_val = PeakDists::boost_erf_imp(x);
    const double boost_val = boost::math::erf(x);
    BOOST_CHECK_CLOSE( our_val, boost_val, 1.0E-12 );
  }
  
  for( double z = -30; z <= 30; z += 0.01 )
  {
    const double our_val = PeakDists::boost_erfc_imp(z);
    const double boost_val = boost::math::erfc(z);
    // For large z, erfc(z) underflows: boost returns exactly 0 while our impl
    // may return the smallest (sub)normal.  Both are effectively zero, but a
    // relative check divides by zero and blows up, so compare against an
    // absolute floor once the value is below where the relative test is
    // meaningful.
    if( std::fabs(boost_val) < 1.0E-290 )
      BOOST_CHECK_SMALL( our_val, 1.0E-290 );
    else
      BOOST_CHECK_CLOSE( our_val, boost_val, 1.0E-10 );
  }
}//BOOST_AUTO_TEST_CASE( Erfc )


BOOST_AUTO_TEST_CASE( GaussianDist )
{
  // Check Gaussian has unit area
  {
    double mean = 100;
    double sigma = 5;
    double x0 = mean - 10*sigma;
    double x1 = mean + 10*sigma;
    
    double answer = gaussian_integral( mean, sigma, x0, x1 );
    // Note that `BOOST_CHECK_CLOSE(...)` checks for percentages, so 1E-10% is really fractionally 1E-12
    BOOST_CHECK_CLOSE( answer, 1.0, 1.0E-10 );
    
    
    x0 = mean - sigma;
    x1 = mean + sigma;
    answer = gaussian_integral( mean, sigma, x0, x1 );
    BOOST_CHECK_CLOSE( answer, 0.682689492137, 1.0E-10 );
    
    x0 = mean - 2.0*sigma;
    x1 = mean + 2.0*sigma;
    answer = gaussian_integral( mean, sigma, x0, x1 );
    BOOST_CHECK_CLOSE( answer, 0.954499736104, 1.0E-10 );
    
    x0 = mean - 3.0*sigma;
    x1 = mean + 3.0*sigma;
    answer = gaussian_integral( mean, sigma, x0, x1 );
    BOOST_CHECK_CLOSE( answer, 0.997300203937, 1.0E-10 );
  }
  
  // Check fast Gaussian has unit area
  {
    double mean = 100;
    double sigma = 5;
    const double amplitude = 1.1231;
    double x0 = mean - 10*sigma;
    double x1 = mean + 10*sigma;
    size_t num_channels = 1024;
    vector<double> counts( num_channels, 0.0 );
    vector<float> energies( num_channels + 1, 0.0 );
    for( size_t i = 0; i < energies.size(); ++i )
      energies[i] = x0 + (i*(x1 - x0) / num_channels);
    
    gaussian_integral( mean, sigma, amplitude, &(energies[0]), &(counts[0]), num_channels );
    
    double answer_sum = std::accumulate( begin(counts), end(counts), 0.0 );
    BOOST_CHECK_CLOSE( answer_sum, amplitude, amplitude*1.0E-10 );
  }
  
}//BOOST_AUTO_TEST_CASE( GaussianDist )



BOOST_AUTO_TEST_CASE( BortelDist )
{
  // Check Bortel has unit area
  {
    double mean = 100;
    double sigma = 5;
    double skew = 0.5;
    double x0 = mean - 10*sigma;
    double x1 = mean + 10*sigma;
    
    // `bortel_integral(...)` calls `bortel_indefinite_integral(...)`
    double answer = bortel_integral( mean, sigma, skew, x0, x1 );
    BOOST_CHECK_CLOSE( answer, 1.0, 1.0E-10 );
  }
  
  // Check fast Bortel has unit area
  {
    double mean = 964.4019;
    double sigma = (1.9450 / 2.355);
    double skew = 0.3187;
    const double amplitude = 1.2521;
    double x0 = mean - 30*sigma;
    double x1 = mean + 10*sigma;
    size_t num_channels = 1024;
    vector<double> counts( num_channels, 0.0 );
    vector<float> energies( num_channels + 1, 0.0 );
    for( size_t i = 0; i < energies.size(); ++i )
      energies[i] = x0 + (i*(x1 - x0) / num_channels);
    
    bortel_integral( mean, sigma, amplitude, skew, &(energies[0]), &(counts[0]), num_channels );
    
    double answer_sum = std::accumulate( begin(counts), end(counts), 0.0 );
    BOOST_CHECK_CLOSE( answer_sum, amplitude, amplitude*1.0E-10 );
  }
  
  
  // Check Bortel PDF has unit area
  {
    double mean = 964.4019;
    double sigma = (1.9450 / 2.355);
    double skew = 0.3187;
    const double amplitude = 1.1235;
    double x0 = mean - 30*sigma;
    double x1 = mean + 10*sigma;
    size_t num_channels = 2048;
    
    double answer_sum = 0.0;
    for( size_t i = 0; i < num_channels; ++i )
    {
      const double lower_energy = x0 + (i*(x1 - x0) / (num_channels + 1));
      const double upper_energy = x0 + ((i+1)*(x1 - x0) / (num_channels + 1));
      const double x = 0.5*(lower_energy + upper_energy);
      const double dx = upper_energy - lower_energy;
      
      double pdf_val = bortel_pdf( mean, sigma, skew, x );
      
      answer_sum += dx * pdf_val;
    }
    
    BOOST_CHECK_CLOSE( answer_sum, 1.0, 1.0E-6 );
  }
  
  { //test bortel_coverage_limits
    double mean = 100;
    double sigma = 1;
    double skew = 0.5;
    double prob = 0.000000573303;
    
    pair<double,double> limits = bortel_coverage_limits( mean, sigma, skew, prob );
    double fraction = 1.0 - bortel_integral( mean, sigma, skew, limits.first, limits.second );
    BOOST_CHECK_CLOSE( fraction, prob, 0.01 );
    
    prob = 0.317310507863;
    limits = bortel_coverage_limits( mean, sigma, skew, prob );
    fraction = 1.0 - bortel_integral( mean, sigma, skew, limits.first, limits.second );
    BOOST_CHECK_CLOSE( fraction, prob, 0.1 );
  }
  
}//BOOST_AUTO_TEST_CASE( BortelDist )


BOOST_AUTO_TEST_CASE( GaussExp )
{
  // Check GaussExp has unit area
  {
    double mean = 964.4019;
    double sigma = (1.9450 / 2.355);
    double skew = 1.9055;
    double x0 = mean - 20*sigma;
    double x1 = mean + 10*sigma;
    
    double answer = gauss_exp_integral( mean, sigma, skew, x0, x1 );
    BOOST_CHECK_CLOSE( answer, 1.0, 1.0E-10 );
  }
  
  // Check fast GaussExp has unit area
  {
    
    double mean = 964.4019;
    double sigma = (1.9450 / 2.355);
    double skew = 1.9055;
    const double amplitude = 1.2345;
    double x0 = mean - 30*sigma;
    double x1 = mean + 10*sigma;
    size_t num_channels = 2*2*1024;
    vector<double> counts( num_channels, 0.0 );
    vector<float> energies( num_channels + 1, 0.0 );
    for( size_t i = 0; i < energies.size(); ++i )
      energies[i] = x0 + (i*(x1 - x0) / num_channels);
    
    //const double start_cpu = SpecUtils::get_cpu_time();
    
    gauss_exp_integral( mean, sigma, amplitude, skew, &(energies[0]), &(counts[0]), num_channels );
    
    //const double end_cpu = SpecUtils::get_cpu_time();
    //cout << "GaussExp Took " << (end_cpu - start_cpu) << " seconds" << endl;
    
    double answer_sum = std::accumulate( begin(counts), end(counts), 0.0 );
    BOOST_CHECK_CLOSE( answer_sum, amplitude, amplitude*1.0E-10 );
  }
  
  
  // Check GaussExp PDF has unit area
  {
    double mean = 964.4019;
    double sigma = (1.9450 / 2.355);
    double skew = 1.9055;
    const double amplitude = 1.2345;
    double x0 = mean - 40*sigma;
    double x1 = mean + 10*sigma;
    size_t num_channels = 2048;
    
    double answer_sum = 0.0;
    for( size_t i = 0; i < num_channels; ++i )
    {
      const double lower_energy = x0 + (i*(x1 - x0) / (num_channels + 1));
      const double upper_energy = x0 + ((i+1)*(x1 - x0) / (num_channels + 1));
      const double x = 0.5*(lower_energy + upper_energy);
      const double dx = upper_energy - lower_energy;
      
      double pdf_val = gauss_exp_pdf( mean, sigma, skew, x );
      
      answer_sum += dx * pdf_val;
    }
    
    BOOST_CHECK_CLOSE( answer_sum, 1.0, 1.0E-6 );
  }
  
  
  {
    double mean = 100;
    double sigma = 1;
    double skew = 0.5; //0.15, 3.25;
    double prob = 0.000000573303;
    
    pair<double,double> limits = gauss_exp_coverage_limits( mean, sigma, skew, prob );
    double fraction = 1.0 - gauss_exp_integral( mean, sigma, skew, limits.first, limits.second );
    BOOST_CHECK_CLOSE( fraction, prob, 0.01 );
    
    prob = 0.317310507863;
    limits = gauss_exp_coverage_limits( mean, sigma, skew, prob );
    fraction = 1.0 - gauss_exp_integral( mean, sigma, skew, limits.first, limits.second );
    BOOST_CHECK_CLOSE( fraction, prob, 0.01 );
  }
  
  /*
  double gauss_exp_norm( const double sigma, const double skew );
  double gauss_exp_pdf(const double mean,
                       const double sigma,
                       const double skew,
                       const double x );
  
  double gauss_exp_tail_indefinite(const double mean,
                                  const double sigma,
                                  const double skew,
                                   const double x );
  
  double gauss_exp_indefinite(const double mean,
                             const double sigma,
                             const double skew,
                              const double x );
   */
}//BOOST_AUTO_TEST_CASE( GaussExp )


BOOST_AUTO_TEST_CASE( SkewBoundsNumericalStability )
{
  // Review item A12: the GaussExp/ExpGaussExp upper skew bound was widened 3.25 -> 4.0, and the
  //  CrystalBall/DSCB alpha upper bound 4.0 -> 5.0 (see PeakDef::skew_parameter_range).  Confirm the
  //  distributions stay finite, normalized, and well-behaved at - and approaching - the new bounds,
  //  i.e. nothing the fitter now reaches breaks down numerically.  The area-form integral is a single
  //  indefinite-integral evaluation, so the fat-tailed low-skew cases just use a very wide window.
  //
  // Review item A26: the single-sided CrystalBall tail is now evaluated in a cancellation-free form
  //  that never builds the (n/alpha)^n constant, so the small-alpha / large-n corner (where that
  //  constant used to overflow / lose precision) is exercised at the end of this test.

  const double mean = 500.0;
  const double sigma = 1.0;

  // --- GaussExp ---------------------------------------------------------------------------------
  {
    const double x0 = mean - 200.0*sigma, x1 = mean + 15.0*sigma;  // wide enough for skew=0.15
    const double skews[] = { 0.15, 1.0, 2.05, 3.25, 4.0 };         // floor ... new ceiling

    double prev_tail_frac = 2.0;  // larger than any real fraction
    for( const double skew : skews )
    {
      const double norm = gauss_exp_norm( sigma, skew );
      BOOST_CHECK_MESSAGE( std::isfinite(norm) && (norm > 0.0), "GaussExp norm not finite/positive at skew=" << skew );

      const double area = gauss_exp_integral( mean, sigma, skew, x0, x1 );
      BOOST_CHECK_MESSAGE( std::isfinite(area), "GaussExp area not finite at skew=" << skew );
      BOOST_CHECK_CLOSE( area, 1.0, 1.0E-6 );

      // Fraction of area in the exponential tail (below the junction mean - skew*sigma) must shrink
      //  monotonically as skew grows (larger skew = less tail).
      const double tail_end = mean - skew*sigma;
      const double tail_frac = gauss_exp_integral( mean, sigma, skew, x0, tail_end );
      BOOST_CHECK( std::isfinite(tail_frac) && (tail_frac >= 0.0) );
      BOOST_CHECK_MESSAGE( tail_frac < prev_tail_frac, "GaussExp tail fraction not decreasing at skew=" << skew );
      prev_tail_frac = tail_frac;
    }

    // At the new ceiling the retained tail is < ~0.01% of the area (a de-pinned peak is ~Gaussian).
    const double tail_at_ceiling = gauss_exp_integral( mean, sigma, 4.0, x0, mean - 4.0*sigma );
    BOOST_CHECK( tail_at_ceiling < 1.0E-4 );

    // Channel (fit-path) evaluation at the ceiling: every channel finite & non-negative, summing to amp.
    const double amplitude = 1.2345;
    const size_t num_channels = 4096;
    const double cx0 = mean - 40.0*sigma, cx1 = mean + 15.0*sigma;
    vector<double> counts( num_channels, 0.0 );
    vector<float> energies( num_channels + 1, 0.0f );
    for( size_t i = 0; i < energies.size(); ++i )
      energies[i] = static_cast<float>( cx0 + (i*(cx1 - cx0)/num_channels) );
    gauss_exp_integral( mean, sigma, amplitude, 4.0, &(energies[0]), &(counts[0]), num_channels );
    for( const double c : counts )
      BOOST_CHECK( std::isfinite(c) && (c >= 0.0) );
    const double sum = std::accumulate( begin(counts), end(counts), 0.0 );
    BOOST_CHECK_CLOSE( sum, amplitude, amplitude*1.0E-6 );
  }

  // --- ExpGaussExp (both tails at the new ceiling) ----------------------------------------------
  {
    const double x0 = mean - 50.0*sigma, x1 = mean + 50.0*sigma;
    const double area = exp_gauss_exp_integral( mean, sigma, 4.0, 4.0, x0, x1 );
    BOOST_CHECK( std::isfinite(area) );
    BOOST_CHECK_CLOSE( area, 1.0, 1.0E-6 );
  }

  // --- CrystalBall (alpha at the new ceiling) ---------------------------------------------------
  //  Widening alpha upward only shrinks the (n/alpha)^n term, so this cannot trip the small-alpha
  //  overflow corner; just confirm the normalization stays finite/positive across power laws.
  {
    const double ns[] = { 1.05, 2.5, 10.0, 100.0 };
    for( const double n : ns )
    {
      const double norm = crystal_ball_norm( sigma, 5.0, n );
      BOOST_CHECK_MESSAGE( std::isfinite(norm) && (norm > 0.0), "CrystalBall norm not finite/positive at alpha=5, n=" << n );
    }

    // Unit area at alpha=5 (n=2.5, same wide window/tolerance as the CrystalBall case above).
    const double x0 = mean - 100.0*sigma, x1 = mean + 20.0*sigma;
    const double area = crystal_ball_integral( mean, sigma, 5.0, 2.5, x0, x1 );
    BOOST_CHECK( std::isfinite(area) );
    BOOST_CHECK_CLOSE( area, 1.0, 5.0E-3 );
  }

  // --- CrystalBall (small-alpha / large-n: the A26 overflow corner) -----------------------------
  //  This is the corner the old A = (n/alpha)^n form overflowed / lost precision at: at the bound
  //  corner alpha=0.5, n=100 we have (n/alpha)^n = 200^100 ~ 1.6e230.  The cancellation-free tail
  //  form never builds that constant; confirm the normalization (both bound ends), the scalar area
  //  integral, and the channel/fit (Jet) path all stay finite & normalized there.
  {
    const double alpha = 0.5;             // the floor (heaviest tail / largest n/alpha)
    const double ns[] = { 1.05, 100.0 };  // pole-guard floor ... ceiling (the overflow corner)
    for( const double n : ns )
    {
      const double norm = crystal_ball_norm( sigma, alpha, n );
      BOOST_CHECK_MESSAGE( std::isfinite(norm) && (norm > 0.0), "CrystalBall norm not finite/positive at alpha=0.5, n=" << n );
    }

    // Scalar area at the overflow corner (alpha=0.5, n=100; the n~1 end has an un-windowable fat
    //  tail, so area is only checked at n=100 where the tail is ~exponential).
    const double x0 = mean - 60.0*sigma, x1 = mean + 20.0*sigma;
    const double area = crystal_ball_integral( mean, sigma, alpha, 100.0, x0, x1 );
    BOOST_CHECK( std::isfinite(area) );
    BOOST_CHECK_CLOSE( area, 1.0, 5.0E-3 );

    // Channel (fit-path) evaluation at the overflow corner: every channel finite & non-negative,
    //  summing to the amplitude - this is the path the Jacobian/Jet fit takes.
    const double amplitude = 1.2345;
    const size_t num_channels = 4096;
    vector<double> counts( num_channels, 0.0 );
    vector<float> energies( num_channels + 1, 0.0f );
    for( size_t i = 0; i < energies.size(); ++i )
      energies[i] = static_cast<float>( x0 + (i*(x1 - x0)/num_channels) );
    crystal_ball_integral( mean, sigma, amplitude, alpha, 100.0, &(energies[0]), &(counts[0]), num_channels );
    for( const double c : counts )
      BOOST_CHECK( std::isfinite(c) && (c >= 0.0) );
    const double sum = std::accumulate( begin(counts), end(counts), 0.0 );
    BOOST_CHECK_CLOSE( sum, amplitude, amplitude*5.0E-3 );
  }
}//BOOST_AUTO_TEST_CASE( SkewBoundsNumericalStability )


BOOST_AUTO_TEST_CASE( ExpGaussExp )
{
  // Check ExpGaussExp has unit area
  {
    double mean = 964.4019;
    double sigma = (1.9450 / 2.355);
    double skew_low = 1.9055;
    double skew_high = 1.2;
    double x0 = mean - 20*sigma;
    double x1 = mean + 20*sigma;
    
    double answer = exp_gauss_exp_integral( mean, sigma, skew_low, skew_high, x0, x1 );
    BOOST_CHECK_CLOSE( answer, 1.0, 1.0E-8 );
  }
  
  // Check fast ExpGaussExp has unit area
  {
    double mean = 964.4019;
    double sigma = (1.9450 / 2.355);
    double skew_low = 1.9055;
    double skew_high = 1.2;
    const double amplitude = 1.23456;
    double x0 = mean - 30*sigma;
    double x1 = mean + 30*sigma;
    size_t num_channels = 1024;
    vector<double> counts( num_channels, 0.0 );
    vector<float> energies( num_channels + 1, 0.0 );
    for( size_t i = 0; i < energies.size(); ++i )
      energies[i] = x0 + (i*(x1 - x0) / num_channels);
    
    exp_gauss_exp_integral( mean, sigma, amplitude, skew_low, skew_high, &(energies[0]), &(counts[0]), num_channels );
    
    double answer_sum = std::accumulate( begin(counts), end(counts), 0.0 );
    BOOST_CHECK_CLOSE( answer_sum, amplitude, 0.01 );  // Within 0.01% (allows for coverage limits precision)
  }
  
  
  // Check ExpGaussExp PDF has unit area
  {
    double mean = 964.4019;
    double sigma = (1.9450 / 2.355);
    double skew_low = 1.9055;
    double skew_high = 1.2;
    const double amplitude = 1.23456;
    double x0 = mean - 40*sigma;
    double x1 = mean + 10*sigma;
    size_t num_channels = 2048;
    vector<double> counts( num_channels, 0.0 );
    vector<float> energies( num_channels + 1, 0.0 );
    for( size_t i = 0; i < energies.size(); ++i )
      energies[i] = x0 + (i*(x1 - x0) / num_channels);
    
    
    double answer_sum = 0.0;
    for( size_t i = 0; i < num_channels; ++i )
    {
      const double lower_energy = x0 + (i*(x1 - x0) / (num_channels + 1));
      const double upper_energy = x0 + ((i+1)*(x1 - x0) / (num_channels + 1));
      const double x = 0.5*(lower_energy + upper_energy);
      const double dx = upper_energy - lower_energy;
      
      double pdf_val = exp_gauss_exp_pdf( mean, sigma, skew_low, skew_high, x );
      
      answer_sum += dx * pdf_val;
    }
    
    BOOST_CHECK_CLOSE( answer_sum, 1.0, 1.0E-3 );
  }
  
  {
    double mean = 100;
    double sigma = 1.0;
    double left_skew = 1.05;
    double right_skew = 1.75;
    double prob = 0.000000573303;
    
    pair<double,double> limits = exp_gauss_exp_coverage_limits( mean, sigma, left_skew, right_skew, prob );
    double fraction = 1.0 - exp_gauss_exp_integral( mean, sigma, left_skew, right_skew, limits.first, limits.second );
    BOOST_CHECK_CLOSE( fraction, prob, 0.01 );
    
    prob = 0.317310507863;
    limits = exp_gauss_exp_coverage_limits( mean, sigma, left_skew, right_skew, prob );
    fraction = 1.0 - exp_gauss_exp_integral( mean, sigma, left_skew, right_skew, limits.first, limits.second );
    BOOST_CHECK_CLOSE( fraction, prob, 0.01 );
    
    prob = 0.1;
    limits = exp_gauss_exp_coverage_limits( mean, sigma, left_skew, right_skew, prob );
    fraction = 1.0 - exp_gauss_exp_integral( mean, sigma, left_skew, right_skew, limits.first, limits.second );
    BOOST_CHECK_CLOSE( fraction, prob, 0.01 );
    
    prob = 0.2;
    limits = exp_gauss_exp_coverage_limits( mean, sigma, left_skew, right_skew, prob );
    fraction = 1.0 - exp_gauss_exp_integral( mean, sigma, left_skew, right_skew, limits.first, limits.second );
    BOOST_CHECK_CLOSE( fraction, prob, 0.01 );
    
    prob = 0.4;
    limits = exp_gauss_exp_coverage_limits( mean, sigma, left_skew, right_skew, prob );
    fraction = 1.0 - exp_gauss_exp_integral( mean, sigma, left_skew, right_skew, limits.first, limits.second );
    BOOST_CHECK_CLOSE( fraction, prob, 0.01 );
    
    prob = 0.001;
    limits = exp_gauss_exp_coverage_limits( mean, sigma, left_skew, right_skew, prob );
    fraction = 1.0 - exp_gauss_exp_integral( mean, sigma, left_skew, right_skew, limits.first, limits.second );
    BOOST_CHECK_CLOSE( fraction, prob, 0.01 );
  }
  /*
  double exp_gauss_exp_norm( const double sigma, const double skew_left, const double skew_right );

  
  double exp_gauss_exp_left_tail_indefinite( const double mean,
                                          const double sigma,
                                          const double skew_left,
                                          const double skew_right,
                                            const double x );

  double exp_gauss_exp_right_tail_indefinite( const double mean,
                                           const double sigma,
                                           const double skew_left,
                                           const double skew_right,
                                             const double x );

  double exp_gauss_exp_gauss_indefinite( const double mean,
                                      const double sigma,
                                      const double skew_left,
                                      const double skew_right,
                                        const double x );
  
  double exp_gauss_exp_indefinite( const double mean,
                                const double sigma,
                                const double skew_left,
                                const double skew_right,
                                  const double x );
   */
}//BOOST_AUTO_TEST_CASE( ExpGaussExp )


BOOST_AUTO_TEST_CASE( CrystalBall )
{
  // Check CrystalBall has unit area
  {
    double mean = 964.4019;
    double sigma = (1.9450 / 2.355);
    double alpha = 2.1699;
    double n = 2.5000;
    double x0 = mean - 100*sigma;
    double x1 = mean + 20*sigma;
    
    double answer = crystal_ball_integral( mean, sigma, alpha, n, x0, x1 );
    BOOST_CHECK_CLOSE( answer, 1.0, 5.0E-3 );
  }
  
  // Check fast CrystalBall has unit area
  {
    double mean = 964.4019;
    double sigma = (1.9450 / 2.355);
    double alpha = 2.1699;
    double n = 2.5000;
    const double amplitude = 1.64;
    double x0 = mean - 100*sigma;
    double x1 = mean + 20*sigma;
    size_t num_channels = 1024; //65536;
    vector<double> counts( num_channels, 0.0 );
    vector<float> energies( num_channels + 1, 0.0 );
    for( size_t i = 0; i < energies.size(); ++i )
      energies[i] = x0 + (i*(x1 - x0) / num_channels);
    
    //const double start_cpu = SpecUtils::get_cpu_time();
    
    crystal_ball_integral( mean, sigma, amplitude, alpha, n, &(energies[0]), &(counts[0]), num_channels );
    
    //const double end_cpu = SpecUtils::get_cpu_time();
    //cout << "CrystalBall Took " << (end_cpu - start_cpu) << " seconds" << endl;
    
    double answer_sum = std::accumulate( begin(counts), end(counts), 0.0 );
    BOOST_CHECK_CLOSE( answer_sum/amplitude, 1.0, 5.0E-3 );
    
    for( size_t i = 0; i < num_channels; ++i )
    {
      if( counts[i] > amplitude*1.0E-8 )
      {
        const double val_check = amplitude*PeakDists::crystal_ball_integral( mean, sigma, alpha, n, energies[i], energies[i+1] );
        BOOST_CHECK_CLOSE( counts[i], val_check, 1.0E-6 );
      }
    }
  }
  
  
  // Check CrystalBall PDF has unit area
  {
    double mean = 964.4019;
    double sigma = (1.9450 / 2.355);
    double alpha = 2.1699;
    double n = 2.5000;
    double x0 = mean - 100*sigma;
    double x1 = mean + 10*sigma;
    size_t num_channels = 2*2*2048;
    vector<double> counts( num_channels, 0.0 );
    vector<float> energies( num_channels + 1, 0.0 );
    for( size_t i = 0; i < energies.size(); ++i )
      energies[i] = x0 + (i*(x1 - x0) / num_channels);
    
    
    double answer_sum = 0.0;
    for( size_t i = 0; i < num_channels; ++i )
    {
      const double lower_energy = x0 + (i*(x1 - x0) / (num_channels + 1));
      const double upper_energy = x0 + ((i+1)*(x1 - x0) / (num_channels + 1));
      const double x = 0.5*(lower_energy + upper_energy);
      const double dx = upper_energy - lower_energy;
      
      double pdf_val = crystal_ball_pdf( mean, sigma, alpha, n, x );
      
      answer_sum += dx * pdf_val;
    }
    
    BOOST_CHECK_CLOSE( answer_sum, 1.0, 5.0E-3 );
  }
  
  {
    double mean = 100;
    double sigma = 1.0;
    double alpha = 2.25;
    double n = 8;
    double prob = 0.000000573303;
    
    pair<double,double> limits = crystal_ball_coverage_limits( mean, sigma, alpha, n, prob );
    double fraction = 1.0 - crystal_ball_integral( mean, sigma, alpha, n, limits.first, limits.second );
    BOOST_CHECK_CLOSE( fraction, prob, 0.01 );
    
    prob = 0.317310507863;
    limits = crystal_ball_coverage_limits( mean, sigma, alpha, n, prob );
    fraction = 1.0 - crystal_ball_integral( mean, sigma, alpha, n, limits.first, limits.second );
    BOOST_CHECK_CLOSE( fraction, prob, 0.01 );
  }
  
  
  
  /*
  double crystal_ball_norm( const double sigma,
                           const double alpha,
                           const double n );

  double crystal_ball_tail_indefinite_t( const double sigma, const double alpha,
                                        const double n, const double t );
  */
  
}//BOOST_AUTO_TEST_CASE( CrystalBall )


BOOST_AUTO_TEST_CASE( DoubleSidedCrystalBall )
{
  //Check on some norms
  {
    double mean=714.891615, sigma=3.106207, alpha_low=0.500000, n_low=2.163142, alpha_high=1.796941, n_high=1.145615;

    const double ltail_norm = DSCB_left_tail_indefinite_non_norm_t( alpha_low, n_low, -alpha_low );

    const double expected_ltail_norm = (n_low * exp(-0.5*alpha_low*alpha_low)) / ((n_low - 1) * alpha_low);

    const double expected_rtail_norm = (n_high * exp(-0.5*alpha_high*alpha_high)) / ((n_high - 1) * alpha_high);

    const double expected_rtail_norm_2 = (DSCB_right_tail_indefinite_non_norm_t( alpha_high, n_high, 1.0E32 )
                                           - DSCB_right_tail_indefinite_non_norm_t( alpha_high, n_high, alpha_high ));

    const double rtail_norm = -DSCB_right_tail_indefinite_non_norm_t( alpha_high, n_high, alpha_high );

    assert( fabs( expected_rtail_norm_2 - rtail_norm ) < 1.0E-3 );
    BOOST_CHECK_CLOSE( expected_rtail_norm_2, rtail_norm, 5.0E-1 );

    const double one_div_root_two = boost::math::constants::one_div_root_two<double>(); //0.707106781186547524400
    const double root_half_pi = boost::math::constants::root_half_pi<double>(); //1.2533141373155002512078826424

    const double gaus_norm = root_half_pi * (std::erf(alpha_low*one_div_root_two) + std::erf(alpha_high*one_div_root_two));
    const double expected_norm = 1.0 / (ltail_norm + rtail_norm + gaus_norm);
    const double norm = DSCB_norm( alpha_low, n_low, alpha_high, n_high );

    assert( fabs(norm - expected_norm) < 1.0E-6 );
    BOOST_CHECK_CLOSE( norm, expected_norm, 5.0E-4 );
  }

  //
  {
    double mean=0, sigma=3.106207, alpha_low=0.500000, n_low=2.163142, alpha_high=0.500000, n_high=2.163142;

    // alpha=0.5 is the lower bound of the fitted skew range, and at n=2.163 that leaves 87% of the
    //  area in the two tails, so the p=1E-6 limits sit 5.5E5 sigma (1.7 MeV!) out.  That is past
    //  `sk_max_coverage_limit_nsigma`, so it is now reported as unreachable rather than returned;
    //  the symmetry this block is really checking is done at a `p` whose limits are usable.
    BOOST_CHECK_THROW( double_sided_crystal_ball_coverage_limits( mean, sigma, alpha_low, n_low,
                                                                alpha_high, n_high, 0.000001 ),
                      std::runtime_error );

    pair<double,double> limits = double_sided_crystal_ball_coverage_limits( mean, sigma, alpha_low, n_low, alpha_high, n_high, 0.01 );

    BOOST_CHECK_CLOSE( limits.first, -limits.second, 5.0E-4 );


    alpha_low=3.0000;
    n_low=10.0000;
    alpha_high=3.0000;
    n_high=10.0000;

    limits = double_sided_crystal_ball_coverage_limits( mean, sigma, alpha_low, n_low, alpha_high, n_high, 0.000001 );
    BOOST_CHECK_CLOSE( limits.first, -limits.second, 5.0E-4 );

    limits = double_sided_crystal_ball_coverage_limits( mean, sigma, alpha_low, n_low, alpha_high, n_high, 0.001 );
    BOOST_CHECK_CLOSE( limits.first, -limits.second, 5.0E-4 );
  }


  // Check DoubleSidedCrystalBall has unit area
  {
    double mean = 964.4019;
    double sigma = (1.9450 / 2.355);
    double alpha_low = 2.1699;
    double n_low = 2.5000;
    double alpha_high = 1.8;
    double n_high = 3.5000;
    double x0 = mean - 250*sigma;
    double x1 = mean + 250*sigma;
    
    double answer = double_sided_crystal_ball_integral( mean, sigma, alpha_low, n_low, alpha_high, n_high, x0, x1 );
    BOOST_CHECK_CLOSE( answer, 1.0, 5.0E-3 );
    
    
    // Make sure the indefinite integrals can have boundaries, not just right at their limits
    answer = 0;
    answer += double_sided_crystal_ball_integral( mean, sigma, alpha_low, n_low, alpha_high, n_high, x0, mean-alpha_low*sigma - 3*sigma );
    answer += double_sided_crystal_ball_integral( mean, sigma, alpha_low, n_low, alpha_high, n_high, mean-alpha_low*sigma - 3*sigma, mean-alpha_low*sigma );
    answer += double_sided_crystal_ball_integral( mean, sigma, alpha_low, n_low, alpha_high, n_high, mean-alpha_low*sigma, mean-alpha_low*sigma + sigma );
    answer += double_sided_crystal_ball_integral( mean, sigma, alpha_low, n_low, alpha_high, n_high, mean-alpha_low*sigma + sigma, mean+alpha_high*sigma );
    answer += double_sided_crystal_ball_integral( mean, sigma, alpha_low, n_low, alpha_high, n_high, mean+alpha_high*sigma, mean+alpha_high*sigma + sigma );
    answer += double_sided_crystal_ball_integral( mean, sigma, alpha_low, n_low, alpha_high, n_high, mean+alpha_high*sigma + sigma, x1 );
    BOOST_CHECK_CLOSE( answer, 1.0, 1.0E-2 );
    
    double norm = DSCB_norm( alpha_low, n_low, alpha_high, n_high );
    double left_contrib = norm*DSCB_left_tail_indefinite_non_norm_t( alpha_low, n_low, (x0 - mean)/sigma );
    double right_contrib = -norm*DSCB_right_tail_indefinite_non_norm_t( alpha_high, n_high, (x1 - mean)/sigma );
    
    answer = double_sided_crystal_ball_integral( mean, sigma, alpha_low, n_low, alpha_high, n_high, -1000, 3000.0 );
    BOOST_CHECK_CLOSE( answer, 1.0, 5.0E-3 );
  }
  
  // Check fast DoubleSidedCrystalBall has unit area
  {
    double mean = 964.4019;
    double sigma = (1.9450 / 2.355);
    double alpha_low = 2.1699;
    double n_low = 4.5000;
    double alpha_high = 1.8;
    double n_high = 4.1000;
    const double amplitude = 1.12345;
    double x0 = mean - 30*sigma;
    double x1 = mean + 30*sigma;
    size_t num_channels = 1024;
    vector<double> counts( num_channels, 0.0 );
    vector<float> energies( num_channels + 1, 0.0 );
    for( size_t i = 0; i < energies.size(); ++i )
      energies[i] = x0 + (i*(x1 - x0) / num_channels);
    
    //const double start_cpu = SpecUtils::get_cpu_time();
    
    double_sided_crystal_ball_integral( mean, sigma, amplitude, alpha_low, n_low, alpha_high, n_high, &(energies[0]), &(counts[0]), num_channels );
    
    //const double end_cpu = SpecUtils::get_cpu_time();
    //cout << "DoubleSidedCrystalBall Took " << (end_cpu - start_cpu) << " seconds" << endl;
    
    double answer_sum = std::accumulate( begin(counts), end(counts), 0.0 );
    
    const double norm = DSCB_norm( alpha_low, n_low, alpha_high, n_high );
    answer_sum += norm*DSCB_left_tail_indefinite_non_norm_t( alpha_low, n_low, (x0 - mean)/sigma );
    answer_sum += -norm*DSCB_right_tail_indefinite_non_norm_t( alpha_high, n_high, (x1 - mean)/sigma );
    
    BOOST_CHECK_CLOSE( answer_sum, amplitude, 1.0E-3 );
    
    
    for( size_t i = 0; i < num_channels; ++i )
    {
      if( counts[i] > amplitude*1.0E-8 )
      {
        const double val_check = amplitude*PeakDists::double_sided_crystal_ball_integral( mean, sigma, alpha_low, n_low, alpha_high, n_high, energies[i], energies[i+1] );
        BOOST_CHECK_CLOSE( counts[i], val_check, 1.0E-6 );
      }
    }//for( size_t i = 0; i < num_channels; ++i )
  }
  
  {
    double sigma = (1.9450 / 2.355);
    double alpha_low = 2.1699;
    double n_low = 2.5000;
    double alpha_high = 1.8;
    double n_high = 2.1000;
    
    const double norm = DSCB_norm( alpha_low, n_low, alpha_high, n_high );
    double non_norm_sum = DSCB_left_tail_indefinite_non_norm_t(alpha_low, n_low, -alpha_low)
                          + DSCB_gauss_indefinite_non_norm_t(alpha_high)
                          - DSCB_gauss_indefinite_non_norm_t(-alpha_low)
                          - DSCB_right_tail_indefinite_non_norm_t(alpha_high, n_high, alpha_high);
    
    const double mult = non_norm_sum * norm;
    
    BOOST_CHECK_CLOSE( mult, 1.0, 1.0E-6 );
  }
  
  
  /*
   20231109 - the `DSCB_pdf_non_norm` function will fail the test with `alpha_low` and `alpha_high`
   both smaller, with smaller `n` values.  Area comes up to be like 0.82, instead of 1.
   If we  effectively only have either the left or right tail (but not both), then the areas
   are pretty close (which implies its probably in the normalization... but I dont see it).
   Totally unsure why.
   Since I cant figure out why, we just wont use the `DSCB_pdf_non_norm` anywhere...
   
  // Check near-Gaussian DoubleSidedCrystalBall PDF has unit area
  {
    double mean = 100;
    double sigma = 1;
    double alpha_low = 10;
    double n_low = 2.5;
    double alpha_high = 10;
    double n_high = 2.1000;
    double x0 = mean - 10*sigma;
    double x1 = mean + 10*sigma;
    size_t num_channels = 65536;
    
    double answer_sum = 0.0;
    for( size_t i = 0; i < num_channels; ++i )
    {
      const double lower_energy = x0 + (i*(x1 - x0) / (num_channels + 1));
      const double upper_energy = x0 + ((i+1)*(x1 - x0) / (num_channels + 1));
      const double x = 0.5*(lower_energy + upper_energy);
      const double dx = upper_energy - lower_energy;
      
      double pdf_val = DSCB_pdf_non_norm( mean, sigma, alpha_low, n_low, alpha_high, n_high, x );
      
      answer_sum += dx * pdf_val;
    }
    
    answer_sum += DSCB_left_tail_indefinite_non_norm_t( alpha_low, n_low, (x0 - mean)/sigma );
    answer_sum += -DSCB_right_tail_indefinite_non_norm_t( alpha_high, n_high, (x1 - mean)/sigma );
    
    double norm = DSCB_norm( alpha_low, n_low, alpha_high, n_high );
    const double area = norm*answer_sum;
    BOOST_CHECK_CLOSE( area, 1.0, 1.0E-3 );
  }
  
  // Check nearly-only-left-skew DoubleSidedCrystalBall PDF has unit area
  {
    double mean = 100;
    double sigma = 1;
    double alpha_low = 1.5;
    double n_low = 2.5;
    double alpha_high = 10;
    double n_high = 2.1000;
    double x0 = mean - 10*sigma;
    double x1 = mean + 10*sigma;
    size_t num_channels = 65536;
    
    double answer_sum = 0.0;
    for( size_t i = 0; i < num_channels; ++i )
    {
      const double lower_energy = x0 + (i*(x1 - x0) / (num_channels + 1));
      const double upper_energy = x0 + ((i+1)*(x1 - x0) / (num_channels + 1));
      const double x = 0.5*(lower_energy + upper_energy);
      const double dx = upper_energy - lower_energy;
      
      double pdf_val = DSCB_pdf_non_norm( mean, sigma, alpha_low, n_low, alpha_high, n_high, x );
      
      answer_sum += dx * pdf_val;
    }
    
    answer_sum += DSCB_left_tail_indefinite_non_norm_t( alpha_low, n_low, (x0 - mean)/sigma );
    answer_sum += -DSCB_right_tail_indefinite_non_norm_t( alpha_high, n_high, (x1 - mean)/sigma );
    
    double norm = DSCB_norm( alpha_low, n_low, alpha_high, n_high );
    const double area = norm*answer_sum;
    BOOST_CHECK_CLOSE( area, 1.0, 1.0E-6 );
  }
  
  // Check nearly-only-right-skew DoubleSidedCrystalBall PDF has unit area
  {
    double mean = 100;
    double sigma = 1;
    double alpha_low = 10;
    double n_low = 2.5;
    double alpha_high = 1.5;
    double n_high = 2.1000;
    double x0 = mean - 10*sigma;
    double x1 = mean + 10*sigma;
    size_t num_channels = 65536;
    
    double answer_sum = 0.0;
    for( size_t i = 0; i < num_channels; ++i )
    {
      const double lower_energy = x0 + (i*(x1 - x0) / (num_channels + 1));
      const double upper_energy = x0 + ((i+1)*(x1 - x0) / (num_channels + 1));
      const double x = 0.5*(lower_energy + upper_energy);
      const double dx = upper_energy - lower_energy;
      
      double pdf_val = DSCB_pdf_non_norm( mean, sigma, alpha_low, n_low, alpha_high, n_high, x );
      
      answer_sum += dx * pdf_val;
    }
    
    double below_contrib = DSCB_left_tail_indefinite_non_norm_t( alpha_low, n_low, (x0 - mean)/sigma );
    double above_contrib = -DSCB_right_tail_indefinite_non_norm_t( alpha_high, n_high, (x1 - mean)/sigma );
    
    answer_sum += below_contrib;
    answer_sum += above_contrib;
    
    double norm = DSCB_norm( alpha_low, n_low, alpha_high, n_high );
    const double area = norm*answer_sum;
    BOOST_CHECK_CLOSE( area, 1.0, 1.0E-4 );
  }
  
  
  // Check DoubleSidedCrystalBall PDF has unit area
  {
    double mean = 964.4019;
    double sigma = (1.9450 / 2.355);
    double alpha_low = 8.1699;
    double n_low = 2.5000;
    double alpha_high = 9.8;
    double n_high = 2.1000;
    double x0 = mean - 10*sigma;
    double x1 = mean + 10*sigma;
    size_t num_channels = 4096;
    
    double norm = DSCB_norm( alpha_low, n_low, alpha_high, n_high );
    
    double answer_sum = 0.0;
    for( size_t i = 0; i < num_channels; ++i )
    {
      const double lower_energy = x0 + (i*(x1 - x0) / (num_channels + 1));
      const double upper_energy = x0 + ((i+1)*(x1 - x0) / (num_channels + 1));
      const double x = 0.5*(lower_energy + upper_energy);
      const double dx = upper_energy - lower_energy;
      
      double pdf_val = DSCB_pdf_non_norm( mean, sigma, alpha_low, n_low, alpha_high, n_high, x );
      const double area = dx * pdf_val;
      
      //double integrated = double_sided_crystal_ball_integral( mean, sigma, alpha_low, n_low, alpha_high, n_high, lower_energy, upper_energy );
      //double integrated_non_norm = integrated / norm;
      //const double diff_frac = fabs(integrated_non_norm - area) / (std::max)(integrated_non_norm,area);
      //if( diff_frac > 1.0E-4 )
      //{
      //  cout << "Starting at t=" << (x-mean)/sigma << ", diff=" << diff_frac << ", area=" << area << ", integrated_non_norm=" << integrated_non_norm << endl;
      //}
      answer_sum += area;
    }
    
    double t_0 = (x0 - mean)/sigma;
    double t_1 = (x1 - mean)/sigma;
    double below_contrib = DSCB_left_tail_indefinite_non_norm_t( alpha_low, n_low, t_0 );
    double above_contrib = -DSCB_right_tail_indefinite_non_norm_t( alpha_high, n_high, t_1 );
    
    answer_sum += below_contrib;
    answer_sum += above_contrib;
    
    
    const double area = norm*answer_sum;
    
    BOOST_CHECK_CLOSE( area, 1.0, 1.0E-3 );
  }
  */
  
  {
    // Check Gaussian component of DSCB is normalized correctly
    double gaus_limit_norm = DSCB_norm( 10.0, 5.0, 10.0, 5.0 );
    double gause_com = DSCB_gauss_indefinite_non_norm_t( 10 )
                        - DSCB_gauss_indefinite_non_norm_t( -10 );
    
    BOOST_CHECK_CLOSE( gause_com*gaus_limit_norm, 1.0, 1.0E-8 );
    
    
    // Check left and right tail integrals are implemented equivalently
    double left_indef = DSCB_left_tail_indefinite_non_norm_t( 1.5, 5, -1.6 );
    double right_indef = DSCB_right_tail_indefinite_non_norm_t( 1.5, 5, 1.6 );
    
    BOOST_CHECK_CLOSE( left_indef, -right_indef, 1.0E-8 );
    
    // Check that the normalization function is implemented correctly
    const double alpha_low = 1.3;
    const double n_low = 4;
    const double alpha_high = 2.3;
    const double n_high = 6.1;
    
    const double norm = DSCB_norm( alpha_low, n_low, alpha_high, n_high );
    double left_integral = DSCB_left_tail_indefinite_non_norm_t( alpha_low, n_low, -alpha_low );
    double right_integral = -DSCB_right_tail_indefinite_non_norm_t( alpha_high, n_high, alpha_high );
    double mid_integral = DSCB_gauss_indefinite_non_norm_t( alpha_high )
                          - DSCB_gauss_indefinite_non_norm_t( -alpha_low );
    
    BOOST_CHECK_CLOSE( left_integral + right_integral + mid_integral, 1.0/norm, 1.0E-8 );
  }
  
  
  {
    double mean = 100;
    double sigma = 1.5;
    double alpha_low = 1.7;
    double n_low = 8;
    double alpha_high = 2.5;
    double n_high = 20;
    
    double prob = 0.000000573303;
    pair<double,double> limits = double_sided_crystal_ball_coverage_limits( mean, sigma, alpha_low,
                                                                           n_low, alpha_high, n_high, prob );
    double fraction = 1.0 - double_sided_crystal_ball_integral( mean, sigma, alpha_low, n_low,
                                                               alpha_high, n_high,
                                                               limits.first, limits.second );
    BOOST_CHECK_CLOSE( fraction, prob, 0.01 );
    
    
    prob = 1.0E-3;
    limits = double_sided_crystal_ball_coverage_limits( mean, sigma, alpha_low,
                                                       n_low, alpha_high, n_high, prob );
    fraction = 1.0 - double_sided_crystal_ball_integral( mean, sigma, alpha_low, n_low,
                                                        alpha_high, n_high,
                                                        limits.first, limits.second );
    BOOST_CHECK_CLOSE( fraction, prob, 0.01 );
    
    prob = 1.0E-2;
    limits = double_sided_crystal_ball_coverage_limits( mean, sigma, alpha_low,
                                                       n_low, alpha_high, n_high, prob );
    fraction = 1.0 - double_sided_crystal_ball_integral( mean, sigma, alpha_low, n_low,
                                                        alpha_high, n_high,
                                                        limits.first, limits.second );
    BOOST_CHECK_CLOSE( fraction, prob, 0.01 );
    
    prob = 1.0E-1;
    limits = double_sided_crystal_ball_coverage_limits( mean, sigma, alpha_low,
                                                       n_low, alpha_high, n_high, prob );
    fraction = 1.0 - double_sided_crystal_ball_integral( mean, sigma, alpha_low, n_low,
                                                        alpha_high, n_high,
                                                        limits.first, limits.second );
    BOOST_CHECK_CLOSE( fraction, prob, 0.01 );
    
    prob = 0.317310507863;
    limits = double_sided_crystal_ball_coverage_limits( mean, sigma, alpha_low,
                                                       n_low, alpha_high, n_high, prob );
    fraction = 1.0 - double_sided_crystal_ball_integral( mean, sigma, alpha_low, n_low,
                                                        alpha_high, n_high,
                                                        limits.first, limits.second );
    BOOST_CHECK_CLOSE( fraction, prob, 0.1 );
    
    
    mean = 200;
    sigma = 1.25;
    alpha_low = 1.0;
    n_low = 2.3;
    alpha_high = 2.0;
    n_high = 1.5;
    prob = 1.0E-3;
    
    // This used to return {-215.032, 14154.5} - an upper limit 1.1E4 sigma above a peak at 200 keV,
    //  which no caller can use.  It is now reported as unreachable; see
    //  `PeakDists::sk_max_coverage_limit_nsigma`.
    BOOST_CHECK_THROW( double_sided_crystal_ball_coverage_limits( mean, sigma, alpha_low,
                                                                 n_low, alpha_high, n_high, prob ),
                      std::runtime_error );
    
    // This case used to hang up the fallback bracket search (n_high pinned at its 1.05 bound puts
    //  the p=1E-6 upper limit 3E116 sigma out); it now fails immediately and explicitly.
    mean = 5577.6396484375;
    sigma = 1.2235283851623535;
    alpha_low = 0.79716122150421142;
    n_low = 5.5732345581054688;
    alpha_high = 1.9554067850112915;
    n_high = 1.0500000715255737;
    prob = 1.0E-6;
    BOOST_CHECK_THROW( double_sided_crystal_ball_coverage_limits( mean, sigma, alpha_low,
                                                                 n_low, alpha_high, n_high, prob ),
                      std::runtime_error );
  }
  
  
  /*

    double DSCB_norm( const double alpha_low,
                                          const double n_low,
                                          const double alpha_high,
                                          const double n_high );
    
    double DSCB_left_tail_indefinite_non_norm_t( const double alpha_low,
                                                            const double n_low,
                                                            const double t);
    
    double DSCB_right_tail_indefinite_non_norm_t( const double alpha_high,
                                                             const double n_high,
                                                             const double t);
    
    double DSCB_gauss_indefinite_non_norm_t( const double t);
   */
}//BOOST_AUTO_TEST_CASE( DoubleSidedCrystalBall )


// The channel integrals of the three-piece shapes (left tail, Gaussian core, right tail) against their
//  scalar integrals, channel by channel, wherever the junctions fall: a ROI wholly within one tail,
//  channels wide enough that both junctions fall in one, and ordinary ones; with a negative amplitude
//  too (a fit may give one).
BOOST_AUTO_TEST_CASE( ThreePieceShapeChannelIntegrals )
{
  const double mean = 500.0, sigma = 1.2;
  const double egexp_left = 1.3, egexp_right = 0.9;
  const double dscb_alpha_low = 1.1, dscb_n_low = 2.4, dscb_alpha_high = 1.7, dscb_n_high = 3.3;

  struct Roi
  {
    double lower, upper;
    size_t nchannel;
  };
  const vector<Roi> rois = {
    { mean - 15.0*sigma, mean + 15.0*sigma, 120 },  // ordinary
    { mean - 15.0*sigma, mean + 15.0*sigma, 7 },    // ~4 sigma wide channels: both junctions in one
    { mean + 3.0*sigma, mean + 25.0*sigma, 40 },    // all right tail
    { mean - 25.0*sigma, mean - 3.0*sigma, 40 },    // all left tail
    { mean - 0.5*sigma, mean + 0.5*sigma, 3 }       // all Gaussian core
  };

  for( const double amplitude : { 1234.5, -321.0 } )
  {
    for( const Roi &roi : rois )
    {
      vector<float> energies( roi.nchannel + 1 );
      for( size_t i = 0; i <= roi.nchannel; ++i )
        energies[i] = static_cast<float>( roi.lower + (roi.upper - roi.lower)*i/roi.nchannel );

      vector<double> egexp( roi.nchannel, 0.0 ), dscb( roi.nchannel, 0.0 );
      exp_gauss_exp_integral( mean, sigma, amplitude, egexp_left, egexp_right, energies.data(),
                              egexp.data(), roi.nchannel );
      double_sided_crystal_ball_integral( mean, sigma, amplitude, dscb_alpha_low, dscb_n_low,
                                          dscb_alpha_high, dscb_n_high, energies.data(), dscb.data(),
                                          roi.nchannel );

      for( size_t i = 0; i < roi.nchannel; ++i )
      {
        const double lo = energies[i], hi = energies[i+1];
        const double egexp_expected = amplitude * exp_gauss_exp_integral( mean, sigma, egexp_left, egexp_right, lo, hi );
        const double dscb_expected = amplitude * double_sided_crystal_ball_integral( mean, sigma, dscb_alpha_low,
                                                              dscb_n_low, dscb_alpha_high, dscb_n_high, lo, hi );

        BOOST_CHECK_SMALL( egexp[i] - egexp_expected, 1.0E-9*fabs(amplitude) );
        BOOST_CHECK_SMALL( dscb[i] - dscb_expected, 1.0E-9*fabs(amplitude) );
      }
    }//for( const Roi &roi : rois )
  }//for( loop over amplitudes )
}//BOOST_AUTO_TEST_CASE( ThreePieceShapeChannelIntegrals )


/** Pins the behaviour of CrystalBall / DSCB coverage limits when the power-law exponent sits near
 its 1.05 fit bound (`PeakDef::skew_parameter_range`).
 
 A tail with exponent `n` falls off as |t|^(1-n), so as n -> 1 the x-value holding a given tail
 probability runs away without bound - the motivating case below has its p=0.001 limit 4E47 sigma
 below the mean.  Such an answer is finite and arithmetically correct, but it is not a detector
 response and no caller can use it, so it is reported as unreachable.
 */
BOOST_AUTO_TEST_CASE( CrystalBallTailReachability )
{
  // The case that motivated this test: a RelActAuto fit pinned `left_n` at 1.05 and then asked for
  //  a 99.9% coverage window, ~370k times in one run.
  const double mean = 260.5, sigma = 0.705058;
  const double left_skew = 2.511494, left_n = 1.05;
  const double right_skew = 5.0, right_n = 2.0;
  const double prob = 0.001;
  
  // Note the symbolic inverse *succeeds* here, returning x = -2.8E47 keV.  The point is that such an
  //  answer must be rejected - not returned, and not "searched harder" for.
  BOOST_CHECK_THROW( double_sided_crystal_ball_coverage_limits( mean, sigma, left_skew, left_n,
                                                               right_skew, right_n, prob ),
                    std::runtime_error );
  
  // ...and this is why: over 10% of the peak area sits beyond 20 sigma.
  const double frac_beyond = dscb_tail_frac_beyond( left_skew, left_n, right_skew, right_n,
                                                   sk_tail_frac_nsigma );
  BOOST_CHECK_CLOSE( frac_beyond, 0.10384912, 1.0E-3 );
  
  // The single-sided CrystalBall must agree - it used to silently hand back the ~1E47 value.
  BOOST_CHECK_THROW( crystal_ball_coverage_limits( mean, sigma, left_skew, left_n, prob ),
                    std::runtime_error );
  BOOST_CHECK_CLOSE( crystal_ball_tail_frac_beyond( left_skew, left_n, sk_tail_frac_nsigma ),
                    0.10384915, 1.0E-3 );
  
  // Failing has to be CHEAP.  The old code burned 40 CDF evaluations plus a bisection that could
  //  not converge - and, in developer-check builds, a globally-locked log write - on every call.
  //  The ceiling is deliberately loose: this guards against re-entering that path, it is not a
  //  benchmark.
  {
    const size_t ntries = 20000;
    size_t nthrown = 0;
    const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
    for( size_t i = 0; i < ntries; ++i )
    {
      try
      {
        double_sided_crystal_ball_coverage_limits( mean, sigma, left_skew, left_n,
                                                  right_skew, right_n, prob );
      }catch( std::exception & )
      {
        ++nthrown;
      }
    }
    const double elapsed = std::chrono::duration<double>( std::chrono::steady_clock::now() - start ).count();
    
    BOOST_CHECK_EQUAL( nthrown, ntries );
    BOOST_CHECK_MESSAGE( elapsed < 10.0, "Unreachable DSCB coverage limits took " << elapsed
                        << " s for " << ntries << " calls (" << (1.0E6*elapsed/ntries)
                        << " us each) - the bounded-search path has likely regressed." );
    cout << "CrystalBallTailReachability: " << (1.0E6*elapsed/ntries)
         << " us per unreachable coverage-limit call." << endl;
  }
  
  // Regression guard for the sentinel bug this replaced: `lower_x` used to be initialised to -999
  //  as a "not computed" marker, so a legitimate limit below -998 keV was mistaken for a failure and
  //  sent into the bracket search.  Here the true limit is -2202 keV, which is 801 sigma out - well
  //  below -998, but comfortably inside `sk_max_coverage_limit_nsigma` - so it must be RETURNED.
  {
    const double s_mean = 200.0, s_sigma = 3.0;
    const double s_alpha = 0.5, s_n = 2.163142;
    const double s_prob = 0.002;
    
    const pair<double,double> limits = double_sided_crystal_ball_coverage_limits( s_mean, s_sigma,
                                                      s_alpha, s_n, s_alpha, s_n, s_prob );
    
    BOOST_CHECK_CLOSE( limits.first, -2202.300215, 1.0E-4 );
    BOOST_CHECK_LT( limits.first, -998.0 );
    BOOST_CHECK_CLOSE( limits.first - s_mean, -(limits.second - s_mean), 5.0E-4 );
    
    const double fraction = 1.0 - double_sided_crystal_ball_integral( s_mean, s_sigma, s_alpha, s_n,
                                                    s_alpha, s_n, limits.first, limits.second );
    BOOST_CHECK_CLOSE( fraction, s_prob, 0.01 );
  }
  
  // The tail-fraction helpers: strictly monotone in `n` (which is what makes the inverse
  //  well-defined), and round-tripping to numerical precision.
  {
    const double alphas[] = { 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0 };
    const double ns[] = { 1.05, 1.1, 1.5, 2.0, 3.0, 5.0, 10.0, 50.0, 100.0 };
    
    for( const double alpha : alphas )
    {
      double prev_dscb = 2.0, prev_cb = 2.0;
      for( const double n : ns )
      {
        const double f_dscb = dscb_tail_frac_beyond( alpha, n, 2.0, 2.0, sk_tail_frac_nsigma );
        const double f_cb = crystal_ball_tail_frac_beyond( alpha, n, sk_tail_frac_nsigma );
        
        BOOST_CHECK_LT( f_dscb, prev_dscb );
        BOOST_CHECK_LT( f_cb, prev_cb );
        prev_dscb = f_dscb;
        prev_cb = f_cb;
        
        BOOST_CHECK_CLOSE( dscb_n_from_tail_frac( alpha, f_dscb, 2.0, 2.0, sk_tail_frac_nsigma ),
                          n, 1.0E-6 );
        BOOST_CHECK_CLOSE( crystal_ball_n_from_tail_frac( alpha, f_cb, sk_tail_frac_nsigma ), n,
                          1.0E-6 );
      }//for( const double n : ns )
    }//for( const double alpha : alphas )
    
    // At `nsigma == alpha` the "beyond" fraction is the whole tail mass.
    BOOST_CHECK_CLOSE( dscb_tail_frac_beyond( left_skew, left_n, right_skew, right_n, left_skew ),
                      0.1253114051, 1.0E-3 );
    
    // Invalid input is rejected rather than returning nonsense.
    BOOST_CHECK_THROW( dscb_tail_frac_beyond( 2.0, 1.0, 2.0, 2.0, 20.0 ), std::runtime_error );
    BOOST_CHECK_THROW( crystal_ball_tail_frac_beyond( 0.0, 2.0, 20.0 ), std::runtime_error );
  }
}//BOOST_AUTO_TEST_CASE( CrystalBallTailReachability )


/** The Crystal Ball tail-fraction helpers.
 
 These are diagnostics, not constraints - nothing in the fitters reads them.  They exist because the
 tail fraction beyond a reference distance is the quantity that actually correlates with peak-area
 accuracy (see `PeakDists::sk_tail_frac_max` for the truth-area measurement and for what was tried
 and reverted), so any future attempt to constrain the Crystal Ball tail needs them and needs them
 verified.
 */
BOOST_AUTO_TEST_CASE( CrystalBallTailFractionHelpers )
{
  const double K = sk_tail_frac_nsigma;
  const double alphas[] = { 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0 };
  const double ns[] = { 1.05, 1.1, 1.3, 2.0, 3.0, 5.0, 10.0, 50.0, 100.0 };

  // The analytic derivative, against central differences.  It is what makes the inverse solvable by
  //  Newton, and it must be negative everywhere or the inverse is not single-valued.
  for( const double alpha : alphas )
  {
    for( const double n : ns )
    {
      const double h = 1.0E-6*n;
      const double numeric = (crystal_ball_tail_frac_beyond( alpha, n + h, K )
                              - crystal_ball_tail_frac_beyond( alpha, n - h, K )) / (2.0*h);
      const double analytic = crystal_ball_tail_frac_beyond_dn( alpha, n, K );

      BOOST_CHECK_MESSAGE( analytic < 0.0, "dB/dn must be negative (alpha=" << alpha
                          << ", n=" << n << ") - the inverse relies on strict monotonicity" );
      BOOST_CHECK_CLOSE( analytic, numeric, 1.0E-3 );
    }
  }

  // Round-trip through the inverse.
  for( const double alpha : alphas )
  {
    for( const double n : ns )
    {
      const double frac = crystal_ball_tail_frac_beyond( alpha, n, K );
      if( (frac <= 1.0E-30) || (frac >= 1.0) )
        continue;
      BOOST_CHECK_CLOSE( crystal_ball_n_from_tail_frac( alpha, frac, K ), n, 1.0E-6 );
    }
  }

  BOOST_CHECK_THROW( crystal_ball_tail_frac_beyond_dn( 2.0, 1.0, K ), std::runtime_error );
  BOOST_CHECK_THROW( crystal_ball_tail_frac_beyond_dn( 2.0, 2.0, 1.0 ), std::runtime_error );

  // The two anchors quoted in `sk_tail_frac_max`'s documentation: a real measured CZT peak sits an
  //  order of magnitude inside the knee, the pathological fit sits above it.
  BOOST_CHECK_LT( crystal_ball_tail_frac_beyond( 1.79967, 2.03026, K ), sk_tail_frac_max );
  BOOST_CHECK_GT( crystal_ball_tail_frac_beyond( 2.511494, 1.05, K ), sk_tail_frac_max );
}//BOOST_AUTO_TEST_CASE( CrystalBallTailFractionHelpers )


BOOST_AUTO_TEST_CASE( VoigtPlusBortel )
{
  // Check VoigtPlusBortel has unit area
  {
    double mean = 14.0; // keV (typical x-ray energy)
    double sigma = 0.0005; // ~1.2 eV FWHM at 14 keV
    double gamma_lor = 0.0001; // ~0.1 eV Lorentzian HWHM (more realistic)
    double tail_ratio = 0.15;
    double tail_slope = 0.001; // More realistic tail parameter (1 eV scale)

    // Use coverage_limits to get proper integration range that captures the tail
    pair<double,double> limits = voigt_exp_coverage_limits( mean, sigma, gamma_lor, tail_ratio, tail_slope, 1.0E-6 );
    double x0 = limits.first;
    double x1 = limits.second;

    double answer = voigt_exp_integral( mean, sigma, gamma_lor, tail_ratio, tail_slope, x0, x1 );
    BOOST_CHECK_CLOSE( answer, 1.0, 0.01 );  // Within 0.01% of 1.0 (allows for coverage limits precision)
  }

  // Check fast VoigtExpTail has unit area
  {
    double mean = 14.0;
    double sigma = 0.0005;
    double gamma_lor = 0.006;
    double tail_ratio = 0.15;
    double tail_slope = 1.0;
    const double amplitude = 1.23456;

    // Use coverage_limits to get proper integration range that captures the tail
    pair<double,double> limits = voigt_exp_coverage_limits( mean, sigma, gamma_lor, tail_ratio, tail_slope, 1.0E-6 );
    double x0 = limits.first;
    double x1 = limits.second;

    size_t num_channels = 2048;
    vector<double> counts( num_channels, 0.0 );
    vector<float> energies( num_channels + 1, 0.0 );
    for( size_t i = 0; i < energies.size(); ++i )
      energies[i] = x0 + (i*(x1 - x0) / num_channels);

    voigt_exp_integral( mean, sigma, amplitude, gamma_lor, tail_ratio, tail_slope,
                        &(energies[0]), &(counts[0]), num_channels );

    double answer_sum = std::accumulate( begin(counts), end(counts), 0.0 );
    
  }

  // Check the VoigtExpTail coverage limits leave out the requested area (1E-6) - the CDF reaches 1.0
  {
    double mean = 14.0;
    double sigma = 0.0005;
    double gamma_lor = 0.006;
    double tail_ratio = 0.15;
    double tail_slope = 1.0;

    // Use coverage_limits to get proper integration range that captures the tail
    pair<double,double> limits = voigt_exp_coverage_limits( mean, sigma, gamma_lor, tail_ratio, tail_slope, 1.0E-6 );
    double x0 = limits.first;
    double x1 = limits.second;

    double total_area = voigt_exp_integral( mean, sigma, gamma_lor, tail_ratio, tail_slope, x0, x1 );

    // (the limits leave 1E-6 of the area outside them)
    BOOST_CHECK_CLOSE( total_area, 1.0 - 1.0E-6, 1.0E-6 );
  }

  // Test limiting case: gamma_lor=0, tail_ratio=0 should produce Gaussian-like behavior
  {
    double mean = 100.0;
    double sigma = 1.0;
    double gamma_lor = 0.0;
    double tail_ratio = 0.0;
    double tail_slope = 1.0;
    double x0 = mean - 10*sigma;
    double x1 = mean + 10*sigma;

    double voigt_area = voigt_exp_integral( mean, sigma, gamma_lor, tail_ratio, tail_slope, x0, x1 );
    double gauss_area = gaussian_integral( mean, sigma, x0, x1 );

    BOOST_CHECK_CLOSE( voigt_area, gauss_area, 1.0 );
  }

  // Test limiting case: gamma_lor=0 should produce GaussExp-like tail behavior
  {
    double mean = 14.0;
    double sigma = 0.0005;
    double gamma_lor = 0.0;
    double tail_ratio = 0.2;
    double tail_slope = 1.5;

    // Use coverage_limits to get proper integration range that captures the tail
    pair<double,double> limits = voigt_exp_coverage_limits( mean, sigma, gamma_lor, tail_ratio, tail_slope, 1.0E-6 );
    double x0 = limits.first;
    double x1 = limits.second;

    double answer = voigt_exp_integral( mean, sigma, gamma_lor, tail_ratio, tail_slope, x0, x1 );
    BOOST_CHECK_CLOSE( answer, 1.0, 0.01 );  // Within 0.01% of 1.0 (allows for coverage limits precision)
  }

  // Test voigt_exp_coverage_limits
  {
    double mean = 14.0;
    double sigma = 0.0005;
    double gamma_lor = 0.006;
    double tail_ratio = 0.15;
    double tail_slope = 1.0;
    double prob = 0.000001;

    pair<double,double> limits = voigt_exp_coverage_limits( mean, sigma, gamma_lor,
                                                            tail_ratio, tail_slope, prob );
    double fraction = 1.0 - voigt_exp_integral( mean, sigma, gamma_lor, tail_ratio,
                                                tail_slope, limits.first, limits.second );
    BOOST_CHECK_CLOSE( fraction, prob, 1.0 );

    prob = 0.001;
    limits = voigt_exp_coverage_limits( mean, sigma, gamma_lor, tail_ratio, tail_slope, prob );
    fraction = 1.0 - voigt_exp_integral( mean, sigma, gamma_lor, tail_ratio, tail_slope,
                                         limits.first, limits.second );
    BOOST_CHECK_CLOSE( fraction, prob, 1.0 );
  }

  // Test array integral matches point-by-point integral
  {
    double mean = 14.0;
    double sigma = 0.0005;
    double gamma_lor = 0.006;
    double tail_ratio = 0.15;
    double tail_slope = 1.0;
    const double amplitude = 1.5;
    double x0 = mean - 30*sigma;
    double x1 = mean + 30*sigma;
    size_t num_channels = 512;
    vector<double> counts( num_channels, 0.0 );
    vector<float> energies( num_channels + 1, 0.0 );
    for( size_t i = 0; i < energies.size(); ++i )
      energies[i] = x0 + (i*(x1 - x0) / num_channels);

    // Fill using fast array method
    voigt_exp_integral( mean, sigma, amplitude, gamma_lor, tail_ratio, tail_slope,
                        &(energies[0]), &(counts[0]), num_channels );

    // Compare each channel against point-by-point integral
    for( size_t i = 0; i < num_channels; ++i )
    {
      if( counts[i] > amplitude*1.0E-8 )
      {
        const double val_check = amplitude * voigt_exp_integral( mean, sigma, gamma_lor,
                                                                 tail_ratio, tail_slope,
                                                                 energies[i], energies[i+1] );
        BOOST_CHECK_CLOSE( counts[i], val_check, 1.0E-4 );
      }
    }
  }

}//BOOST_AUTO_TEST_CASE( VoigtPlusBortel )


BOOST_AUTO_TEST_CASE( GaussPlusBortel )
{
  // Test GaussPlusBortel distribution
  // PDF(x) = (1-R)*Gaussian(x) + R*Bortel(x)

  const double mean = 100.0;  // keV
  const double sigma = 0.5;   // keV

  // Test 1: R=0 should equal pure Gaussian
  {
    const double R = 0.0;
    const double tau = 0.5;

    // Get coverage limits
    pair<double,double> limits = gauss_plus_bortel_coverage_limits( mean, sigma, R, tau, 1.0E-6 );
    double x0 = limits.first;
    double x1 = limits.second;

    double integral = gauss_plus_bortel_integral( mean, sigma, R, tau, x0, x1 );
    BOOST_CHECK_CLOSE( integral, 1.0, 0.01 );  // Within 0.01% of 1.0 (allows for coverage limits precision)

    // Should match gaussian_integral
    double gauss_integral_val = gaussian_integral( mean, sigma, x0, x1 );
    BOOST_CHECK_CLOSE( integral, gauss_integral_val, 0.01 );
  }

  // Test 2: R=1 should equal pure Bortel
  {
    const double R = 1.0;
    const double tau = 0.5;

    pair<double,double> limits = gauss_plus_bortel_coverage_limits( mean, sigma, R, tau, 1.0E-6 );
    double x0 = limits.first;
    double x1 = limits.second;

    double integral = gauss_plus_bortel_integral( mean, sigma, R, tau, x0, x1 );
    BOOST_CHECK_CLOSE( integral, 1.0, 0.01 );  // Within 0.01% of 1.0 (allows for coverage limits precision)

    // Should match bortel_integral
    double bortel_integral_val = bortel_integral( mean, sigma, tau, x0, x1 );
    BOOST_CHECK_CLOSE( integral, bortel_integral_val, 0.01 );
  }

  // Test 3: Intermediate R values should have unit area
  {
    const double R = 0.5;
    const double tau = 0.5;

    pair<double,double> limits = gauss_plus_bortel_coverage_limits( mean, sigma, R, tau, 1.0E-6 );
    double x0 = limits.first;
    double x1 = limits.second;

    double integral = gauss_plus_bortel_integral( mean, sigma, R, tau, x0, x1 );
    BOOST_CHECK_CLOSE( integral, 1.0, 0.001 );
  }

  // Test 4: Array-filling function should match scalar function
  {
    const double R = 0.3;
    const double tau = 0.8;
    const double amplitude = 1000.0;

    pair<double,double> limits = gauss_plus_bortel_coverage_limits( mean, sigma, R, tau, 1.0E-6 );

    const size_t nchannel = 100;
    vector<float> energies( nchannel + 1 );
    for( size_t i = 0; i <= nchannel; ++i )
      energies[i] = static_cast<float>( limits.first + i * (limits.second - limits.first) / nchannel );

    vector<double> counts( nchannel, 0.0 );
    gauss_plus_bortel_integral( mean, sigma, amplitude, R, tau,
                                energies.data(), counts.data(), nchannel );

    // Check that array method matches scalar method
    for( size_t i = 0; i < nchannel; ++i )
    {
      double val_check = amplitude * gauss_plus_bortel_integral( mean, sigma, R, tau,
                                                                  energies[i], energies[i+1] );
      BOOST_CHECK_CLOSE( counts[i], val_check, 1.0E-4 );
    }
  }

  // Test 5: Should match VoigtPlusBortel when gamma_lor=0
  {
    const double R = 0.4;
    const double tau = 0.6;
    const double gamma_lor = 0.0;

    pair<double,double> gauss_bortel_limits = gauss_plus_bortel_coverage_limits( mean, sigma, R, tau, 1.0E-6 );
    pair<double,double> voigt_bortel_limits = voigt_exp_coverage_limits( mean, sigma, gamma_lor, R, tau, 1.0E-6 );

    double x0 = (std::min)( gauss_bortel_limits.first, voigt_bortel_limits.first );
    double x1 = (std::max)( gauss_bortel_limits.second, voigt_bortel_limits.second );

    double gauss_bortel_val = gauss_plus_bortel_integral( mean, sigma, R, tau, x0, x1 );
    double voigt_bortel_val = voigt_exp_integral( mean, sigma, gamma_lor, R, tau, x0, x1 );

    // Both should be approximately unit area and match each other
    BOOST_CHECK_CLOSE( gauss_bortel_val, voigt_bortel_val, 1.0 );
  }
}//BOOST_AUTO_TEST_CASE( GaussPlusBortel )


BOOST_AUTO_TEST_CASE( DoubleBortel )
{
  // Test DoubleBortel distribution from Bortels & Collaers 1987
  // PDF(x) = (1-eta)*Bortel(tau1) + eta*Bortel(tau2), where tau2 = tau1 + tau2_delta

  const double mean = 100.0;  // keV
  const double sigma = 0.5;   // keV

  // Test 1: tau2_delta=0 should equal single Bortel (regardless of eta)
  {
    const double tau1 = 0.5;
    const double tau2_delta = 0.0;
    const double eta = 0.3;  // Arbitrary value

    pair<double,double> limits = double_bortel_coverage_limits( mean, sigma, tau1, tau2_delta, eta, 1.0E-6 );
    double x0 = limits.first;
    double x1 = limits.second;

    double integral = double_bortel_integral( mean, sigma, tau1, tau2_delta, eta, x0, x1 );
    BOOST_CHECK_CLOSE( integral, 1.0, 0.01 );  // Within 0.01% of 1.0 (allows for coverage limits precision)

    // Should match single Bortel with tau1
    double bortel_val = bortel_integral( mean, sigma, tau1, x0, x1 );
    BOOST_CHECK_CLOSE( integral, bortel_val, 0.01 );
  }

  // Test 2: eta=0 should equal Bortel with tau1
  {
    const double tau1 = 0.5;
    const double tau2_delta = 1.0;
    const double eta = 0.0;

    pair<double,double> limits = double_bortel_coverage_limits( mean, sigma, tau1, tau2_delta, eta, 1.0E-6 );
    double x0 = limits.first;
    double x1 = limits.second;

    double integral = double_bortel_integral( mean, sigma, tau1, tau2_delta, eta, x0, x1 );
    BOOST_CHECK_CLOSE( integral, 1.0, 0.01 );  // Within 0.01% of 1.0 (allows for coverage limits precision)

    double bortel_val = bortel_integral( mean, sigma, tau1, x0, x1 );
    BOOST_CHECK_CLOSE( integral, bortel_val, 0.01 );
  }

  // Test 3: eta=1 should equal Bortel with tau2
  {
    const double tau1 = 0.5;
    const double tau2_delta = 1.0;
    const double eta = 1.0;
    const double tau2 = tau1 + tau2_delta;

    pair<double,double> limits = double_bortel_coverage_limits( mean, sigma, tau1, tau2_delta, eta, 1.0E-6 );
    double x0 = limits.first;
    double x1 = limits.second;

    double integral = double_bortel_integral( mean, sigma, tau1, tau2_delta, eta, x0, x1 );
    BOOST_CHECK_CLOSE( integral, 1.0, 0.01 );  // Within 0.01% of 1.0 (allows for coverage limits precision)

    double bortel_val = bortel_integral( mean, sigma, tau2, x0, x1 );
    BOOST_CHECK_CLOSE( integral, bortel_val, 0.01 );
  }

  // Test 4: Intermediate eta values should have unit area
  {
    const double tau1 = 0.5;
    const double tau2_delta = 1.0;
    const double eta = 0.5;

    pair<double,double> limits = double_bortel_coverage_limits( mean, sigma, tau1, tau2_delta, eta, 1.0E-6 );
    double x0 = limits.first;
    double x1 = limits.second;

    double integral = double_bortel_integral( mean, sigma, tau1, tau2_delta, eta, x0, x1 );
    BOOST_CHECK_CLOSE( integral, 1.0, 0.001 );
  }

  // Test 5: Array-filling function should match scalar function
  {
    const double tau1 = 0.4;
    const double tau2_delta = 0.8;
    const double eta = 0.35;
    const double amplitude = 1000.0;

    pair<double,double> limits = double_bortel_coverage_limits( mean, sigma, tau1, tau2_delta, eta, 1.0E-6 );

    const size_t nchannel = 100;
    vector<float> energies( nchannel + 1 );
    for( size_t i = 0; i <= nchannel; ++i )
      energies[i] = static_cast<float>( limits.first + i * (limits.second - limits.first) / nchannel );

    vector<double> counts( nchannel, 0.0 );
    double_bortel_integral( mean, sigma, amplitude, tau1, tau2_delta, eta,
                            energies.data(), counts.data(), nchannel );

    // Check that array method matches scalar method
    for( size_t i = 0; i < nchannel; ++i )
    {
      double val_check = amplitude * double_bortel_integral( mean, sigma, tau1, tau2_delta, eta,
                                                              energies[i], energies[i+1] );
      BOOST_CHECK_CLOSE( counts[i], val_check, 1.0E-4 );
    }
  }

  // Test 6: Realistic HPGe parameters (uranium x-rays)
  {
    const double mean_u_xray = 98.4;  // U Ka1 x-ray energy
    const double sigma_hpge = 0.25;   // ~0.6 keV FWHM
    const double tau1 = 0.3;          // Close to sigma (per Bortels 1987)
    const double tau2_delta = 0.6;    // tau2 ~3x tau1
    const double eta = 0.4;

    pair<double,double> limits = double_bortel_coverage_limits( mean_u_xray, sigma_hpge, tau1, tau2_delta, eta, 1.0E-6 );

    double integral = double_bortel_integral( mean_u_xray, sigma_hpge, tau1, tau2_delta, eta,
                                              limits.first, limits.second );
    BOOST_CHECK_CLOSE( integral, 1.0, 0.01 );
  }
}//BOOST_AUTO_TEST_CASE( DoubleBortel )


namespace
{
  // Reference Bortel indefinite integral, computed with boost WITHOUT the production cutoff.
  // Valid wherever exp(exp_arg) does not overflow (erfc_arg up to ~26); used to confirm the A23
  // fix no longer drops the tail term in the exp_arg>87 || erfc_arg>10 region.
  double bortel_F_ref( double mean, double sigma, double skew, double x )
  {
    const double inv_root_two = 0.70710678118654752440;
    const double t = (x - mean)/sigma;
    const double erf_arg = inv_root_two*t;
    if( skew <= 0.0 )
      return 0.5*boost::math::erf(erf_arg);
    const double exp_arg = sigma*(2.0*skew*t + sigma)/(2.0*skew*skew);
    const double erfc_arg = inv_root_two*(t + sigma/skew);
    return 0.5*( boost::math::erf(erf_arg) + std::exp(exp_arg)*boost::math::erfc(erfc_arg) );
  }
}//namespace


BOOST_AUTO_TEST_CASE( HalfMaxMeanOffset )
{
  // `half_max_mean_offset(...)` against the middle of the half-maximum points of the actual shape
  const double mean = 1000.0, sigma = 1.3;

  const auto actual_offset = [mean, sigma]( const PeakDef::SkewType type, const vector<double> &skew ) -> double {
    PeakDef peak( mean, sigma, 1.0 );
    peak.setSkewType( type );
    for( size_t i = 0; i < skew.size(); ++i )
      peak.set_coefficient( skew[i], PeakDef::CoefficientType( PeakDef::SkewPar0 + i ) );
    const auto height = [&peak]( const double x ){ return peak.gauss_integral( x - 5.0E-4, x + 5.0E-4 ); };

    double lower = mean - 8.0*sigma, upper = mean + 2.0*sigma;  //the maximum
    while( (upper - lower) > 1.0E-5 )
    {
      const double a = lower + (upper - lower)/3.0, b = upper - (upper - lower)/3.0;
      (height( a ) < height( b ) ? lower : upper) = (height( a ) < height( b ) ? a : b);
    }

    const double maximum = lower, half = 0.5*height( maximum );
    const auto crossing = [&]( double inside, double outside ) -> double {
      while( fabs( outside - inside ) > 1.0E-6 )
      {
        const double mid = 0.5*(inside + outside);
        (height( mid ) > half ? inside : outside) = mid;
      }
      return inside;
    };//crossing

    return mean - 0.5*(crossing( maximum, mean - 60.0*sigma ) + crossing( maximum, mean + 10.0*sigma ));
  };//actual_offset

  const auto check = [&]( const PeakDef::SkewType type, const vector<double> &skew, const double tolerance ){
    BOOST_REQUIRE( has_exgauss_tail( type ) );
    const double offset = half_max_mean_offset( type, skew.data(), sigma );
    BOOST_TEST_INFO( PeakDef::to_string( type ) << " {" << skew[0] << ", " << (skew.size() > 1 ? skew[1] : 0.0)
                     << ", " << (skew.size() > 2 ? skew[2] : 0.0) << "}: " << offset );
    BOOST_CHECK_SMALL( offset - actual_offset( type, skew ), tolerance*sigma );
  };//check

  for( const double u : { 0.0, 0.1, 0.3, 0.6, 1.0, 1.5, 2.0 } )
    check( PeakDef::Bortel, { u*sigma }, 0.03 );
  for( const double u : { 3.0, 5.0, 10.0 } )
    check( PeakDef::Bortel, { u*sigma }, 0.15 );

  for( const double fraction : { 0.0, 0.05, 0.3, 0.6, 1.0 } )
  {
    for( const double u : { 0.4, 1.0, 2.0 } )  //the length of the (longer) tail
    {
      check( PeakDef::GaussPlusBortel, { fraction, u*sigma }, 0.15 );
      check( PeakDef::DoubleBortel, { 0.3*sigma, (u - 0.3)*sigma, fraction }, 0.15 );
    }
  }

  // One tail, had as each type
  const double single[1] = { 0.7 }, plus[2] = { 1.0, 0.7 }, doubled[3] = { 0.7, 2.0, 0.0 };
  const double expected = half_max_mean_offset( PeakDef::Bortel, single, sigma );
  BOOST_CHECK_CLOSE( half_max_mean_offset( PeakDef::GaussPlusBortel, plus, sigma ), expected, 1.0E-9 );
  BOOST_CHECK_CLOSE( half_max_mean_offset( PeakDef::DoubleBortel, doubled, sigma ), expected, 1.0E-9 );

  const double other[6] = { 1.0, 2.0, 1.5, 3.0, 1.0, 1.0 };
  for( const PeakDef::SkewType type : { PeakDef::NoSkew, PeakDef::GaussExp, PeakDef::CrystalBall,
                                        PeakDef::VoigtPlusBortel, PeakDef::GadrasGeneric } )
  {
    BOOST_CHECK( !has_exgauss_tail( type ) );
    BOOST_CHECK_EQUAL( half_max_mean_offset( type, other, sigma ), 0.0 );
  }
}//BOOST_AUTO_TEST_CASE( HalfMaxMeanOffset )


BOOST_AUTO_TEST_CASE( BortelTailNoDrop )
{
  // Previous to 20260615 the Bortel tail term exp(exp_arg)*erfc(erfc_arg) used to be DROPPED when
  // exp_arg>87 || erfc_arg>10 (a value+Jacobian discontinuity worth up to ~0.6 counts).  With a
  // small skew the erfc_arg>10 cutoff triggers across the whole peak; verify the integral now
  // matches an independent boost reference there (the old code would be off by several percent).
  const double mean = 100.0, sigma = 5.0, skew = sigma/15.0;  // sigma/skew=15 -> erfc_arg>10 for t>-0.9

  // Confirm this configuration sits in the old cutoff region at/above the mean.
  const double erfc_arg_at_mean = 0.70710678118654752440*(0.0 + sigma/skew);
  BOOST_CHECK( erfc_arg_at_mean > 10.0 );

  for( double x0 : { mean - 0.5*sigma, mean, mean + 1.0*sigma } )
  {
    for( double x1 : { mean + 2.0*sigma, mean + 4.0*sigma } )
    {
      const double got = bortel_integral( mean, sigma, skew, x0, x1 );
      const double ref = bortel_F_ref(mean,sigma,skew,x1) - bortel_F_ref(mean,sigma,skew,x0);
      BOOST_CHECK_CLOSE( got, ref, 1.0E-5 );
    }
  }
}//BOOST_AUTO_TEST_CASE( BortelTailNoDrop )


BOOST_AUTO_TEST_CASE( BortelDeepWindowFinite )
{
  // bortel_indefinite_integral is reached at very negative t by the *_coverage_limits
  // bisectors (which start from mean-50*sigma) and by the gauss_plus_/double_bortel array windows
  // (which reach mean-(12+20*tau)*sigma).  A naive "erfcx everywhere" rewrite gives inf*0 = NaN
  // there; verify the shipped fix stays finite (and ~unit area).
  const double mean = 100.0, sigma = 0.5;

  // Scalar Bortel evaluated at t=-50 (sigma/skew small -> erfc_arg ~ -34, the NaN-prone region).
  for( double skew : { 0.25, 1.0, 2.5 } )
  {
    const double v = bortel_integral( mean, sigma, skew, mean - 50.0*sigma, mean + 10.0*sigma );
    BOOST_CHECK( std::isfinite(v) );
    BOOST_CHECK_CLOSE( v, 1.0, 1.0 );
  }

  // Multi-Bortel array fills over deep windows (down to mean-(12+20*tau)*sigma) for large tau --
  // these reach bortel_indefinite_integral at very negative t.  Check finite + ~unit area.
  for( double tau : { 1.0, 5.0, 15.0 } )
  {
    const size_t n = 2048;
    const double lo = mean - (12.0 + 20.0*tau)*sigma, hi = mean + 12.0*sigma;
    vector<float> e( n + 1 );
    for( size_t i = 0; i <= n; ++i )
      e[i] = static_cast<float>( lo + i*(hi - lo)/n );

    vector<double> gc( n, 0.0 ), dc( n, 0.0 );
    gauss_plus_bortel_integral( mean, sigma, 1.0, 1.0, tau, e.data(), gc.data(), n ); // amp=1, R=1
    double_bortel_integral( mean, sigma, 1.0, tau, 0.0, 0.5, e.data(), dc.data(), n ); // amp=1, delta=0

    double gsum = 0.0, dsum = 0.0;
    bool finite = true;
    for( size_t i = 0; i < n; ++i )
    {
      gsum += gc[i];
      dsum += dc[i];
      finite = finite && std::isfinite(gc[i]) && std::isfinite(dc[i]);
    }
    BOOST_CHECK( finite );
    BOOST_CHECK_CLOSE( gsum, 1.0, 1.0 );
    BOOST_CHECK_CLOSE( dsum, 1.0, 1.0 );
  }
}//BOOST_AUTO_TEST_CASE( BortelDeepWindowFinite )


// The Bortel family's coverage limits, for tails short and long against the width: each limit leaves
//  p/2 of the area beyond it.  (A lower search range of `mean - tau*sigma` - keV squared - and of only
//  50 sigma below the mean, made long tails throw, or miss.)
BOOST_AUTO_TEST_CASE( BortelCoverageLimitsLongTails )
{
  const double mean = 300.0;
  for( const double sigma : { 0.3, 1.0, 30.0 } )
  {
    for( const double tau : { 0.0, 0.01, 0.5, 3.0, 15.0 } )
    {
      for( const double p : { 0.999, 0.05, 1.0E-6, 1.0E-10 } )
      {
        BOOST_TEST_CONTEXT( "sigma=" << sigma << ", tau=" << tau << ", p=" << p )
        {
          const auto check = [&]( const pair<double,double> &limits, const std::function<double(double)> &cdf ){
            BOOST_CHECK_CLOSE( cdf( limits.first ), 0.5*p, 0.05 );
            BOOST_CHECK_CLOSE( 1.0 - cdf( limits.second ), 0.5*p, 0.05 );
          };

          const auto bortel_cdf = [&]( const double tau_val ){
            return [&, tau_val]( const double x ){ return bortel_indefinite_integral( x, mean, sigma, tau_val ) + 0.5; };
          };

          pair<double,double> limits;
          BOOST_REQUIRE_NO_THROW( limits = bortel_coverage_limits( mean, sigma, tau, p ) );
          check( limits, bortel_cdf( tau ) );

          const double R = 0.6;
          BOOST_REQUIRE_NO_THROW( limits = gauss_plus_bortel_coverage_limits( mean, sigma, R, tau, p ) );
          check( limits, [&]( const double x ){
            const double gauss = 0.5*(1.0 + std::erf( (x - mean)/(sigma*std::sqrt(2.0)) ));
            return (1.0 - R)*gauss + R*bortel_cdf( tau )( x );
          } );

          const double tau2_delta = 2.0, eta = 0.4;
          BOOST_REQUIRE_NO_THROW( limits = double_bortel_coverage_limits( mean, sigma, std::max( tau, 0.01 ), tau2_delta, eta, p ) );
          check( limits, [&]( const double x ){
            const double tau1 = std::max( tau, 0.01 );
            return (1.0 - eta)*bortel_cdf( tau1 )( x ) + eta*bortel_cdf( tau1 + tau2_delta )( x );
          } );

          // The pseudo-Voigt plus Bortel, mostly tail (no Lorentzian: its own tails need a range of
          //  their own), against its integral from far below.
          if( tau > 0.0 )
          {
            const double voigt_R = 0.9, far_below = mean - 100.0*sigma - 30.0*tau;
            BOOST_REQUIRE_NO_THROW( limits = voigt_exp_coverage_limits( mean, sigma, 0.0, voigt_R, tau, p ) );
            check( limits, [&]( const double x ){
              return voigt_exp_integral( mean, sigma, 0.0, voigt_R, tau, far_below, x );
            } );
          }
        }//BOOST_TEST_CONTEXT
      }//for( loop over p )
    }//for( loop over tau )
  }//for( loop over sigma )
}//BOOST_AUTO_TEST_CASE( BortelCoverageLimitsLongTails )


// A Bortel peak without a ROI range extends low enough that 2.5% of its area is below its `lowerX()`,
//  but no lower than 8 sigma below the mean, nor higher than 4 sigma below it.
BOOST_AUTO_TEST_CASE( BortelPeakLowerX )
{
  const double mean = 661.0, sigma = 1.0;
  for( const double tau : { 0.05, 1.5, 5.0 } )
  {
    BOOST_TEST_CONTEXT( "tau=" << tau )
    {
      PeakDef peak( mean, sigma, 1000.0 );
      peak.setSkewType( PeakDef::SkewType::Bortel );
      peak.set_coefficient( tau, PeakDef::CoefficientType::SkewPar0 );
      BOOST_REQUIRE( !peak.continuum()->energyRangeDefined() );

      const double lower_x = peak.lowerX();
      const auto cdf = [&]( const double x ){ return bortel_indefinite_integral( x, mean, sigma, tau ) + 0.5; };

      BOOST_CHECK_GE( lower_x, mean - 8.0*sigma - 1.0E-9 );
      BOOST_CHECK_LE( lower_x, mean - 4.0*sigma + 1.0E-9 );
      if( tau == 0.05 )
        BOOST_CHECK_CLOSE( lower_x, mean - 4.0*sigma, 1.0E-9 );   // a short tail: 2.5% is above -4 sigma
      else if( tau == 5.0 )
        BOOST_CHECK_CLOSE( lower_x, mean - 8.0*sigma, 1.0E-9 );   // a long one: more than 2.5% is below -8 sigma
      else
      {
        BOOST_CHECK_GE( cdf( lower_x ), 0.025 );
        BOOST_CHECK_LE( cdf( lower_x - 0.1*sigma ), 0.025 );
      }
    }//BOOST_TEST_CONTEXT
  }//for( loop over tau )
}//BOOST_AUTO_TEST_CASE( BortelPeakLowerX )


// Review issue #8: the CrystalBall / DoubleSidedCrystalBall CDF (PeakDists::peak_cdf) used to
//  integrate the heavy power-law tail only from mean-50*sigma.  For small n (~1.05) a large part
//  of the tail lies beyond 50 sigma, so the (analytically normalized) CDF was biased low and never
//  reached 1.  The tail antiderivatives have an EXACT zero limit at -infinity, so peak_cdf now
//  integrates from -inf.  These checks (monotone, and -> 1 on the right) fail against the old
//  50-sigma truncation, which dropped a large fraction of the n~1.05 left-tail mass.
BOOST_AUTO_TEST_CASE( PeakCdfTailToInfinity )
{
  const double mean = 1000.0;
  const double sigma = 1.5;

  // --- CrystalBall: heavy left power-law tail (n=1.05).  skew_pars = {alpha, n} -------------------
  {
    const double skew_pars[2] = { 1.0, 1.05 };
    const PeakDef::SkewType skew = PeakDef::SkewType::CrystalBall;

    // Monotone non-decreasing across a wide window, and within [0,1].
    double prev = -1.0;
    for( double t = -60.0; t <= 30.0; t += 0.5 )
    {
      const double cdf = peak_cdf( mean + t*sigma, mean, sigma, skew, skew_pars );
      BOOST_CHECK_MESSAGE( (cdf >= -1.0e-9) && (cdf <= 1.0 + 1.0e-9),
                           "CB CDF out of [0,1] at t=" << t << ": " << cdf );
      BOOST_CHECK_MESSAGE( cdf >= (prev - 1.0e-9),
                           "CB CDF not monotone at t=" << t << ": " << cdf << " < prev " << prev );
      prev = cdf;
    }

    // Reaches 1 on the right (the property the 50-sigma truncation broke: the old code maxed out
    //  well below 1 because most of the n=1.05 left-tail mass sits beyond -50 sigma).
    const double cdf_right = peak_cdf( mean + 20.0*sigma, mean, sigma, skew, skew_pars );
    BOOST_CHECK_MESSAGE( cdf_right > 0.999, "CB CDF should reach ~1 to the right; got " << cdf_right );
  }

  // --- DoubleSidedCrystalBall: heavy left (n_low=1.05), light right (n_high=10) -------------------
  //  skew_pars = {alpha_low, n_low, alpha_high, n_high}
  {
    const double skew_pars[4] = { 1.0, 1.05, 2.0, 10.0 };
    const PeakDef::SkewType skew = PeakDef::SkewType::DoubleSidedCrystalBall;

    double prev = -1.0;
    for( double t = -60.0; t <= 30.0; t += 0.5 )
    {
      const double cdf = peak_cdf( mean + t*sigma, mean, sigma, skew, skew_pars );
      BOOST_CHECK_MESSAGE( (cdf >= -1.0e-9) && (cdf <= 1.0 + 1.0e-9),
                           "DSCB CDF out of [0,1] at t=" << t << ": " << cdf );
      BOOST_CHECK_MESSAGE( cdf >= (prev - 1.0e-9),
                           "DSCB CDF not monotone at t=" << t << ": " << cdf << " < prev " << prev );
      prev = cdf;
    }

    const double cdf_right = peak_cdf( mean + 20.0*sigma, mean, sigma, skew, skew_pars );
    BOOST_CHECK_MESSAGE( cdf_right > 0.999, "DSCB CDF should reach ~1 to the right; got " << cdf_right );

    // Cross-check the CDF increments against the independent array integral
    //  double_sided_crystal_ball_integral over a few finite mid-range intervals.
    const double pts[5] = { mean - 8.0*sigma, mean - 2.0*sigma, mean, mean + 2.0*sigma, mean + 8.0*sigma };
    for( int i = 0; (i + 1) < 5; ++i )
    {
      const double a = pts[i], b = pts[i+1];
      const double via_cdf = peak_cdf( b, mean, sigma, skew, skew_pars )
                           - peak_cdf( a, mean, sigma, skew, skew_pars );
      const double via_int = double_sided_crystal_ball_integral( mean, sigma,
                                  skew_pars[0], skew_pars[1], skew_pars[2], skew_pars[3], a, b );
      BOOST_CHECK_MESSAGE( std::fabs(via_cdf - via_int) < 1.0e-6,
                           "DSCB CDF increment [" << a << "," << b << "] = " << via_cdf
                           << " disagrees with array integral " << via_int );
    }
  }
}//BOOST_AUTO_TEST_CASE( PeakCdfTailToInfinity )
