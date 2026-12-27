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
#include <string>
#include <vector>
#include <memory>
#include <limits>
#include <fstream>
#include <iostream>


#define BOOST_TEST_MODULE GadrasShieldScatter_suite
#include <boost/test/included/unit_test.hpp>


#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"

#include "InterSpec/InterSpec.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/MassAttenuationTool.h"
#include "InterSpec/GadrasShieldScatter.h"


using namespace std;
using namespace boost::unit_test;


namespace
{
  string find_data_dir( const string &probe )
  {
    int argc = boost::unit_test::framework::master_test_suite().argc;
    char **argv = boost::unit_test::framework::master_test_suite().argv;

    string datadir;
    for( int i = 1; i < argc; ++i )
    {
      const string arg = argv[i];
      if( SpecUtils::istarts_with( arg, "--datadir=" ) )
        datadir = arg.substr( 10 );
    }
    SpecUtils::ireplace_all( datadir, "%20", " " );

    if( datadir.empty() )
    {
      const string trials[] = {
        "data", "../data", "../../data", "../../../data"
      };
      for( const string &d : trials )
      {
        if( SpecUtils::is_file( SpecUtils::append_path( d, probe ) ) )
        {
          datadir = d;
          break;
        }
      }
    }
    return datadir;
  }


}//anonymous namespace


static unique_ptr<GadrasShieldScatter> g_new;
static bool g_loaded = false;


static void ensure_loaded()
{
  if( g_loaded )
    return;
  g_loaded = true;

  const string data_dir = find_data_dir( "sandia.shieldscatter.db" );
  const string new_file = SpecUtils::append_path( data_dir, "sandia.shieldscatter.db" );

  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( new_file ), "Missing " << new_file );

  // GadrasShieldScatter needs MassAttenuationTool, which needs the static data dir.
  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( data_dir ) );

  BOOST_REQUIRE_NO_THROW( g_new.reset( new GadrasShieldScatter( new_file ) ) );
}


BOOST_AUTO_TEST_CASE( LoadFiles )
{
  ensure_loaded();
  BOOST_REQUIRE( g_new );
  BOOST_CHECK( g_new->groupCount() > 0 );
}


// Sanity: shapeFactor extremes (point=0, slab=1) should both produce
// non-negative finite results, and they should differ from each other for
// nontrivial shielding (otherwise the geometry knob does nothing).
BOOST_AUTO_TEST_CASE( ShapeFactorEndpoints )
{
  ensure_loaded();

  BOOST_REQUIRE( g_new );

  vector<double> point_scatter, slab_scatter;
  g_new->computeShieldScatter( 661.7, 26.0, 5.0, 0.0, 0.0, point_scatter );
  g_new->computeShieldScatter( 661.7, 26.0, 5.0, 0.0, 1.0, slab_scatter );

  BOOST_REQUIRE_EQUAL( point_scatter.size(), slab_scatter.size() );

  double point_sum = 0.0, slab_sum = 0.0, abs_diff = 0.0;
  for( size_t i = 0; i < point_scatter.size(); ++i )
  {
    BOOST_CHECK( std::isfinite( point_scatter[i] ) );
    BOOST_CHECK( std::isfinite( slab_scatter[i] ) );
    BOOST_CHECK( point_scatter[i] >= 0.0 );
    BOOST_CHECK( slab_scatter[i] >= 0.0 );
    point_sum += point_scatter[i];
    slab_sum += slab_scatter[i];
    abs_diff += std::abs( point_scatter[i] - slab_scatter[i] );
  }

  BOOST_CHECK_MESSAGE( point_sum > 0.0 || slab_sum > 0.0,
    "Both point and slab scatter are zero, table likely empty" );
  if( point_sum > 1e-6 && slab_sum > 1e-6 )
  {
    const double rel = abs_diff / ( point_sum + slab_sum );
    BOOST_CHECK_MESSAGE( rel > 1e-3,
      "Point and slab geometry give identical scatter -- shape blending broken" );
  }
}


// Sanity: zero areal density should give zero scatter.
BOOST_AUTO_TEST_CASE( ZeroShielding )
{
  ensure_loaded();

  BOOST_REQUIRE( g_new );

  vector<double> scatter;
  g_new->computeShieldScatter( 661.7, 26.0, 0.0, 0.0, 0.0, scatter );

  BOOST_REQUIRE_EQUAL( scatter.size(), static_cast<size_t>( g_new->groupCount() ) );
  for( double v : scatter )
    BOOST_CHECK_EQUAL( v, 0.0 );

  // Same via getContinuum: scatter answer should be all zero, transmission == intensity.
  vector<float> binning( 1024 );
  for( size_t i = 0; i < 1024; ++i )
    binning[i] = ( 800.0f * static_cast<float>( i ) ) / 1023.0f;

  vector<float> ans;
  const float trans = g_new->getContinuum( ans, 661.7f, 1.0f, 26.0f, 0.0f, 0.0f, binning );

  BOOST_CHECK_CLOSE( trans, 1.0f, 0.001f );
  for( float v : ans )
    BOOST_CHECK_EQUAL( v, 0.0f );
}


// The table is not extrapolated past its atomic-number and hydrogen axes.
// Extrapolated, Z=3 gave three times carbon's scatter at 662 keV and 60 g/cm2
// (where neither photoabsorbs), and pure hydrogen 3E7 scattered photons per
// uncollided one at 140 keV and 30 g/cm2.  Instead:
//  - a lighter (non-hydrogen) part is scattered like the lightest tabulated
//    element (carbon), at the same areal density;
//  - a hydrogen-richer shield is scattered like the hydrogen-richest tabulated
//    mixture with the same total atomic number, at the areal density holding the
//    same electrons per cm2 (hydrogen has one electron per nucleon, the other
//    light elements a half) - so pure hydrogen is not under-scattered, and a
//    trace of a heavy element is not inflated to 86% of the mixture.
BOOST_AUTO_TEST_CASE( TableAxesNotExtrapolated )
{
  ensure_loaded();
  BOOST_REQUIRE( g_new );

  const double min_an = g_new->minAtomicNumber();
  const double max_h = g_new->maxHydrogenMassFraction();
  BOOST_CHECK_CLOSE( min_an, 6.0, 1.0E-6 );
  BOOST_CHECK( (max_h > 0.1) && (max_h < 0.2) );

  // Scattered photons per uncollided one, summed over the groups.
  auto total = []( const double energy, const double an, const double ad, const double frac_h ) -> double {
    vector<double> scatter;
    g_new->computeShieldScatter( energy, an, ad, frac_h, 0.0, scatter );
    double sum = 0.0;
    for( const double v : scatter )
      sum += v;
    return sum;
  };

  // Electrons per gram relative to the hydrogen-richest tabulated mixture.
  auto electron_ratio = [max_h]( const double frac_h ) -> double {
    const double h_epn = 1.0 / 1.00794, other_epn = 0.5;
    return (frac_h*h_epn + (1.0 - frac_h)*other_epn) / (max_h*h_epn + (1.0 - max_h)*other_epn);
  };
  BOOST_CHECK_CLOSE( electron_ratio( 1.0 ), 1.737, 0.1 );

  for( const double energy : { 60.0, 140.0, 661.7, 1332.5 } )
  {
    for( const double ad : { 5.0, 20.0, 60.0 } )
    {
      const double carbon = total( energy, min_an, ad, 0.0 );
      BOOST_REQUIRE( std::isfinite( carbon ) && (carbon > 0.0) );

      for( const double an : { 1.0, 3.0, 4.0, 5.0 } )
        BOOST_CHECK_MESSAGE( total( energy, an, ad, 0.0 ) == carbon,
                             "Z=" << an << " at " << energy << " keV, " << ad << " g/cm2 gives "
                             << total( energy, an, ad, 0.0 ) << " scattered per uncollided; carbon "
                             << carbon );

      // Hydrogen beyond the table, the rest oxygen; the atomic number passed includes the hydrogen.
      const double z_rest = 8.0;
      for( const double frac_h : { 0.2, 0.5, 0.9, 1.0 } )
      {
        const double an = frac_h + (1.0 - frac_h)*z_rest;
        const double equivalent = total( energy, an, ad*electron_ratio( frac_h ), max_h );
        BOOST_CHECK_CLOSE( total( energy, an, ad, frac_h ), equivalent, 1.0E-3 );
      }

      // A trace of lead in hydrogen is hydrogen, not lead.
      const double pure_h = total( energy, 1.0, ad, 1.0 );
      const double h_with_pb = total( energy, 0.999 + 0.001*82.0, ad, 0.999 );
      BOOST_CHECK_MESSAGE( std::isfinite( pure_h ) && (pure_h > 0.0)
                           && (h_with_pb > 0.9*pure_h) && (h_with_pb < 1.1*pure_h),
                           "At " << energy << " keV, " << ad << " g/cm2: pure hydrogen gives " << pure_h
                           << ", with 0.1% lead " << h_with_pb );

      // NaN in gives no scatter (not the table's edge).
      BOOST_CHECK_EQUAL( total( energy, 8.0, ad, std::numeric_limits<double>::quiet_NaN() ), 0.0 );
    }//for( const double ad : { 5.0, 20.0, 60.0 } )
  }//for( const double energy : ... )

  // getContinuum's own transmission for pure hydrogen: all of it is hydrogen (this used to divide
  //  0 by 0 and throw).
  vector<float> binning( 1024 ), answer;
  for( size_t i = 0; i < binning.size(); ++i )
    binning[i] = 200.0f * i / 1023.0f;
  float transmitted = -1.0f;
  BOOST_REQUIRE_NO_THROW( transmitted = g_new->getContinuum( answer, 140.0f, 1.0f, 1.0f, 10.0f, 1.0f, binning ) );
  const double mu_h = MassAttenuation::massAttenuationCoefficientElement( 1, 140.0 )
                      / (PhysicalUnits::cm2 / PhysicalUnits::g);
  BOOST_CHECK_CLOSE( transmitted, std::exp( -10.0 * mu_h ), 1.0E-3 );
}//BOOST_AUTO_TEST_CASE( TableAxesNotExtrapolated )


// A damaged file must be refused, rather than read (or later interpolated on) out of bounds.
namespace
{
  /** Writes a file whose header has the given counts, followed by `num_after` zeros; returns if it can be loaded. */
  bool loads_with_counts( const int groups, const int energies, const int ans, const int ads, const int hs,
                          const size_t num_after )
  {
    const string path = SpecUtils::temp_file_name( "shieldscatter", SpecUtils::temp_dir() );
    {
      ofstream out( path.c_str(), ios::out | ios::binary );
      const auto write_int = [&out]( const int val ){ out.write( reinterpret_cast<const char *>(&val), sizeof(val) ); };
      const auto write_floats = [&out]( const size_t num, const float first ){
        for( size_t i = 0; i < num; ++i )
        {
          const float val = (first > 0.0f) ? first*(i + 1) : 0.0f;
          out.write( reinterpret_cast<const char *>(&val), sizeof(val) );
        }
      };

      write_int( groups );
      write_int( energies );
      write_floats( energies, 100.0f );
      write_int( ans );
      write_floats( ans, 6.0f );
      write_floats( 6*ans, 0.0f );  //the edge energies, and the ends of their regions
      write_int( ads );
      write_floats( ads, 1.0f );
      write_int( hs );
      write_floats( hs, 0.0f );
      write_int( 1 );  //log scaled
      write_floats( num_after, 0.0f );
    }

    bool loaded = false;
    try
    {
      const GadrasShieldScatter db( path );
      loaded = true;
    }catch( std::exception & )
    {
    }
    SpecUtils::remove_file( path );
    return loaded;
  }//loads_with_counts(...)
}//namespace


BOOST_AUTO_TEST_CASE( DamagedFileIsRefused )
{
  const auto num_values = []( const int groups, const int energies, const int ans, const int ads, const int hs ) -> size_t {
    return size_t(3)*groups*energies*ans*ads*hs + size_t(3)*ans*ads;
  };

  BOOST_CHECK( loads_with_counts( 3, 2, 2, 2, 2, num_values( 3, 2, 2, 2, 2 ) ) );
  BOOST_CHECK( loads_with_counts( 1, 2, 2, 2, 2, num_values( 1, 2, 2, 2, 2 ) ) );

  // Interpolating needs two values
  BOOST_CHECK( !loads_with_counts( 3, 1, 2, 2, 2, num_values( 3, 1, 2, 2, 2 ) ) );
  BOOST_CHECK( !loads_with_counts( 3, 2, 1, 2, 2, num_values( 3, 2, 1, 2, 2 ) ) );
  BOOST_CHECK( !loads_with_counts( 3, 2, 2, 1, 2, num_values( 3, 2, 2, 1, 2 ) ) );
  BOOST_CHECK( !loads_with_counts( 3, 2, 2, 2, 1, num_values( 3, 2, 2, 2, 1 ) ) );

  // More values than are in the file
  BOOST_CHECK( !loads_with_counts( 4, 2, 2, 2, 2, num_values( 3, 2, 2, 2, 2 ) ) );
}//BOOST_AUTO_TEST_CASE( DamagedFileIsRefused )


// The product of these counts is 2^32, which is zero as a 32-bit integer.
BOOST_AUTO_TEST_CASE( OverflowingCountsAreRefused )
{
  BOOST_CHECK( !loads_with_counts( 4096, 1024, 32, 16, 2, 3*32*16 ) );
}//BOOST_AUTO_TEST_CASE( OverflowingCountsAreRefused )
