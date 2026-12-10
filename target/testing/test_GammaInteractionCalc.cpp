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

#include <array>
#include <cmath>
#include <tuple>
#include <cstdio>
#include <limits>
#include <random>
#include <string>
#include <vector>
#include <iomanip>
#include <utility>
#include <iostream>
#include <algorithm>
#include <stdexcept>

#include "ceres/jet.h"

#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/InterSpec.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/GammaInteractionCalc_imp.hpp"
#include "InterSpec/MassAttenuationTool_imp.hpp"

#include "io/DetectorResponse.h"
#include "materials/Material.h"

#include "GeometryReference.h"

//#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE GammaInteractionCalc_suite
//#include <boost/test/unit_test.hpp>
#include <boost/test/included/unit_test.hpp>


using namespace std;
using namespace boost::unit_test;
using namespace GammaInteractionCalc;


std::string g_test_file_dir;

// We need to set the static data directory, so the code knows where
//  like sandia.decay.xml is located.
void set_data_dir()
{
  // We only need to initialize things once
  static bool s_have_set = false;
  if( s_have_set )
    return;
  
  s_have_set = true;
  
  int argc = boost::unit_test::framework::master_test_suite().argc;
  char **argv = boost::unit_test::framework::master_test_suite().argv;
  
  string datadir;
  
  for( int i = 1; i < argc; ++i )
  {
    cout << "Arg " << i << ": '" << argv[i] << "'" << endl;
    const string arg = argv[i];
    if( SpecUtils::istarts_with( arg, "--datadir=" ) )
      datadir = arg.substr( 10 );
    
    if( SpecUtils::istarts_with( arg, "--testfiledir=" ) )
      g_test_file_dir = arg.substr( 14 );
  }//for( int arg = 1; arg < argc; ++ arg )
  
  SpecUtils::ireplace_all( datadir, "%20", " " );
  SpecUtils::ireplace_all( g_test_file_dir, "%20", " " );
  
  // Search around a little for the data directory, if it wasnt specified
  if( datadir.empty() )
  {
    for( const auto &d : { "data", "../data", "../../data", "../../../data", "/Users/wcjohns/rad_ana/InterSpec/data" } )
    {
      if( SpecUtils::is_file( SpecUtils::append_path(d, "sandia.decay.xml") ) )
      {
        datadir = d;
        break;
      }
    }//for( loop over candidate dirs )
  }//if( datadir.empty() )
  
  const string required_data_file = "findCharacteristics/202204_example_problem_1.n42";
  if( g_test_file_dir.empty() )
  {
    for( const auto &d : { "test_data", "../test_data", "../../test_data", "../target/testing/test_data/", "/Users/wcjohns/rad_ana/InterSpec/target/testing/test_data" } )
    {
      if( SpecUtils::is_file( SpecUtils::append_path(d, required_data_file) ) )
      {
        g_test_file_dir = d;
        break;
      }
    }//for( loop over candidate dirs )
  }
  
  const string sandia_deacay_file = SpecUtils::append_path(datadir, "sandia.decay.xml");
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( sandia_deacay_file ), "sandia.decay.xml not at '" << sandia_deacay_file << "'" );
  
  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );
  
  // Make sure we can actually init the decay database
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );
  BOOST_REQUIRE_MESSAGE( db->nuclide("U238"), "SandiaDecayDataBase empty?" );
  
  const string required_data_path = SpecUtils::append_path(g_test_file_dir, required_data_file);
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( required_data_path ), "'" << required_data_file << "' not at '" << required_data_path << "' - CWD='" << SpecUtils::get_working_path() << "'"  );
}//void set_data_dir()


namespace
{
  // A simple structure to represent a 2D point.
  struct Point {
    long double x, y;
  };
  
  /**
   * @brief Finds the intersection points of a line and a circle centered at the origin.
   * The points are ordered by their distance from source.
   * @param source The first point defining the line.
   * @param detector The second point defining the line.
   * @param r The radius of the circle.
   * @return A pair of intersection points.
   * @throws std::runtime_error if there are no intersections.
   */
  std::pair<Point, Point> findIntersections(Point source, Point detector, double r) {
    // Line parametrically: P(t) = source + t*(detector-source)
    // x = source.x + t*(detector.x - source.x)
    // y = source.y + t*(detector.y - source.y)
    
    long double dx = detector.x - source.x;
    long double dy = detector.y - source.y;
    
    // Substitute into circle equation x² + y² = r²:
    // (source.x + t*dx)² + (source.y + t*dy)² = r²
    //
    // Expanding and rearranging into quadratic form: at² + bt + c = 0
    long double a = dx*dx + dy*dy;
    long double b = 2.0*(source.x*dx + source.y*dy);
    long double c = source.x*source.x + source.y*source.y - r*r;
    
    // Calculate discriminant
    long double discriminant = b*b - 4.0*a*c;
    
    if (discriminant < 0) {
      throw std::runtime_error("No intersection points found between line and circle");
    }
    
    // Calculate the parameter values for intersection points
    long double sqrt_discriminant = sqrt(discriminant);
    long double t1 = (-b - sqrt_discriminant) / (2.0*a);
    long double t2 = (-b + sqrt_discriminant) / (2.0*a);
    
    // Calculate intersection points
    Point point1 = {source.x + t1*dx, source.y + t1*dy};
    Point point2 = {source.x + t2*dx, source.y + t2*dy};
    
    // Calculate distances from source to order the points
    long double dist1_sq = (point1.x - source.x)*(point1.x - source.x) + (point1.y - source.y)*(point1.y - source.y);
    long double dist2_sq = (point2.x - source.x)*(point2.x - source.x) + (point2.y - source.y)*(point2.y - source.y);
    
    // Return points ordered by distance from source (closest first)
    if (dist1_sq <= dist2_sq) {
      return std::make_pair(point1, point2);
    } else {
      return std::make_pair(point2, point1);
    }
  }

  // The independent long-double reference for #cylinder_line_intersection lives in
  //  GeometryReference.h now, so test_GeometryLegacyParity.cpp can share it - see
  //  GeomRef::reference_cyl_exit.
}


BOOST_AUTO_TEST_CASE( CylinderLineIntersection )
{
  // This function doesnt exhaustively test #cylinder_line_intersection, but I think it hits all the
  //  lines of its code, so is decent, although there is probably some permutation or possible test
  //  case left out.
  
  const double oneOverSqrt2 = 1.0 / sqrt(2.0);
  
  double dist;
  double radius = 1.0;
  double half_length = 0.5;
  double source_xyz[3], detector_xyz[3], exit_point[3], start_point[3];
  
  
  // Start tests of a point in the cylinder, and going to the detector
  source_xyz[0] = 0.0; source_xyz[1] = 0.0; source_xyz[2] = 0.0;
  detector_xyz[0] = 0.0; detector_xyz[1] = 2.0; detector_xyz[2] = 0.0;
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::TowardDetector, exit_point );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - 0.0), 1.0E-14 );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - 1.0), 1.0E-14 );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - 0.0), 1.0E-14 );
  BOOST_CHECK_SMALL( fabs(dist - 1.0), 1.0E-14 );
  
  
  source_xyz[0] = 0.5; source_xyz[1] = 0.5; source_xyz[2] = 0.0;
  detector_xyz[0] = 2.0; detector_xyz[1] = 2.0; detector_xyz[2] = 0.0;
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::TowardDetector, exit_point );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - oneOverSqrt2), 1.0E-14 );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - oneOverSqrt2), 1.0E-14 );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - 0.0), 1.0E-14 );
  BOOST_CHECK_SMALL( fabs(dist - 0.292893), 1.0E-5 );
  
  
  source_xyz[0] = 0.0; source_xyz[1] = 0.0; source_xyz[2] = 0.0;
  detector_xyz[0] = -2.0; detector_xyz[1] = 0.0; detector_xyz[2] = -2.0;
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::TowardDetector, exit_point );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - -0.5), 1.0E-14 );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - 0), 1.0E-14 );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - -0.5), 1.0E-14 );
  BOOST_CHECK_SMALL( fabs(dist - oneOverSqrt2), 1.0E-14 );
  
  
  source_xyz[0] = 0.5; source_xyz[1] = 0.5; source_xyz[2] = 0.0;
  detector_xyz[0] = 0.5; detector_xyz[1] = 0.5; detector_xyz[2] = 1.0;
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::TowardDetector, exit_point );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - 0.5), 1.0E-14 );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - 0.5), 1.0E-14 );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - 0.5), 1.0E-14 );
  BOOST_CHECK_SMALL( fabs(dist - 0.5), 1.0E-14 );
  
  
  source_xyz[0] = 0.5; source_xyz[1] = 0.5; source_xyz[2] = 0.0;
  detector_xyz[0] = 0.0; detector_xyz[1] = 0.0; detector_xyz[2] = 1.0;
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::TowardDetector, exit_point );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - 0.25), 1.0E-14 );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - 0.25), 1.0E-14 );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - 0.5), 1.0E-14 );
  BOOST_CHECK_SMALL( fabs(dist - sqrt(2*0.25*0.25 + 0.5*0.5)), 1.0E-14 );
  
  
  radius = 1.0;
  half_length = 1.0;
  source_xyz[0] = 0.0; source_xyz[1] = 0.0; source_xyz[2] = 0.0;
  detector_xyz[0] = 0; detector_xyz[1] = 5; detector_xyz[2] = 5;
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::TowardDetector, exit_point );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - 0.0), 1.0E-14 );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - 1.0), 1.0E-14 );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - 1.0), 1.0E-14 );
  BOOST_CHECK_SMALL( fabs(dist - sqrt(2.0)), 1.0E-14 );
  
  
  radius = 1.0;
  half_length = 1.0;
  source_xyz[0] = 0.25; source_xyz[1] = 0.25; source_xyz[2] = 0.25;
  detector_xyz[0] = 0.25; detector_xyz[1] = 0.25; detector_xyz[2] = 5;
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::TowardDetector, exit_point );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - 0.25), 1.0E-14 );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - 0.25), 1.0E-14 );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - 1.0), 1.0E-14 );
  BOOST_CHECK_SMALL( fabs(dist - 0.75), 1.0E-14 );
  

  radius = 225000;
  half_length = 1000;
  source_xyz[0] = 112500.0; source_xyz[1] = 0.0; source_xyz[2] = 0.0;
  detector_xyz[0] = 0.0; detector_xyz[1] = 0.0; detector_xyz[2] = 2000;
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::TowardDetector, exit_point );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - 0.5*source_xyz[0]), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - source_xyz[1]), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - half_length), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(dist - sqrt(half_length*half_length + 0.25*source_xyz[0]*source_xyz[0])), 1.0E-12 );
  
  
  // Start tests of a point outside the cylinder, and going through to the detector on other side
  radius = 1;
  half_length = 1;
  source_xyz[0] = 0.0; source_xyz[1] = 0.0; source_xyz[2] = -2.0;
  detector_xyz[0] = 0.0; detector_xyz[1] = 0.0; detector_xyz[2] = 2;
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::TowardDetector, exit_point );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - source_xyz[0]), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - source_xyz[1]), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - half_length), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(dist - 3.0), 1.0E-12 );
  
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::AwayFromDetector, exit_point );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - source_xyz[0]), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - source_xyz[1]), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(exit_point[2] + half_length), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(dist - 1.0), 1.0E-12 );
  
  dist = cylinder_line_intersection( radius, half_length, exit_point, detector_xyz, CylExitDir::TowardDetector, exit_point );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - source_xyz[0]), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - source_xyz[1]), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - half_length), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(dist - 2.0), 1.0E-12 );
  
  
  radius = 1;
  half_length = 1;
  source_xyz[0] = 10.0; source_xyz[1] = 10.0; source_xyz[2] = 0.0;
  detector_xyz[0] = 0.0; detector_xyz[1] = 0.0; detector_xyz[2] = 10.0;
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::TowardDetector, exit_point );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - source_xyz[0]), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - source_xyz[1]), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - source_xyz[2]), 1.0E-12 );
  BOOST_CHECK_EQUAL( dist, 0.0 );
  
  radius = 1;
  half_length = 1;
  source_xyz[0] = -10.0; source_xyz[1] = 0.0; source_xyz[2] = -10.0;
  detector_xyz[0] = 10.0; detector_xyz[1] = 0.0; detector_xyz[2] = 10;
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::TowardDetector, exit_point );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - 1.0), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - 0.0), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - 1.0), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(dist - sqrt(11.0*11.0 + 11.0*11.0)), 1.0E-12 );
  
  
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::AwayFromDetector, exit_point );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - -1.0), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - 0.0), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - -1.0), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(dist - sqrt(2*81.0)), 1.0E-12 );
  
  // {-1,0,-1} to {1,0,1}
  dist = cylinder_line_intersection( radius, half_length, exit_point, detector_xyz, CylExitDir::TowardDetector, exit_point );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - 1.0), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - 0.0), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - 1.0), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(dist - sqrt(8.0)), 1.0E-12 );
  
  
  radius = 1;
  half_length = 1;
  source_xyz[0] = -5; source_xyz[1] = 5; source_xyz[2] = 0.0;
  detector_xyz[0] = 5; detector_xyz[1] = 4; detector_xyz[2] = 10.0;
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::TowardDetector, exit_point );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - source_xyz[0]), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - source_xyz[1]), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - source_xyz[2]), 1.0E-12 );
  BOOST_CHECK_EQUAL( dist, 0.0 );
  
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::AwayFromDetector, exit_point );
  BOOST_CHECK_EQUAL( dist, 0.0 );
  
  radius = 1;
  half_length = 1;
  source_xyz[0] = 5; source_xyz[1] = 5; source_xyz[2] = -10.0;
  detector_xyz[0] = 5; detector_xyz[1] = 5; detector_xyz[2] = 10.0;
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::TowardDetector, exit_point );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - source_xyz[0]), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - source_xyz[1]), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - source_xyz[2]), 1.0E-12 );
  BOOST_CHECK_EQUAL( dist, 0.0 );
  
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::AwayFromDetector, exit_point );
  BOOST_CHECK_EQUAL( dist, 0.0 );
  
  
  radius = 0.0;
  half_length = 0.0;
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::TowardDetector, exit_point );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - source_xyz[0]), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - source_xyz[1]), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - source_xyz[2]), 1.0E-12 );
  BOOST_CHECK_EQUAL( dist, 0.0 );
  
  
  radius = 1;
  half_length = 1;
  source_xyz[0] = 2; source_xyz[1] = 2; source_xyz[2] = -10.0;
  detector_xyz[0] = 2; detector_xyz[1] = 3; detector_xyz[2] = 10.0;
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::TowardDetector, exit_point );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - source_xyz[0]), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - source_xyz[1]), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - source_xyz[2]), 1.0E-12 );
  BOOST_CHECK_EQUAL( dist, 0.0 );
  
  
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::AwayFromDetector, exit_point );
  BOOST_CHECK_EQUAL( dist, 0.0 );
  
  
  radius = 1;
  half_length = 1;
  source_xyz[0] = 0.5; source_xyz[1] = 0; source_xyz[2] = 2;
  detector_xyz[0] = 0.5; detector_xyz[1] = 2; detector_xyz[2] = 10.0;
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::TowardDetector, exit_point );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - source_xyz[0]), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - source_xyz[1]), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - source_xyz[2]), 1.0E-12 );
  BOOST_CHECK_EQUAL( dist, 0.0 );
  
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::AwayFromDetector, exit_point );
  BOOST_CHECK_EQUAL( dist, 0.0 );
  
  
  radius = 1;
  half_length = 1;
  source_xyz[0] = 0.0; source_xyz[1] = 2; source_xyz[2] = -2.0;
  detector_xyz[0] = 0.0; detector_xyz[1] = 1; detector_xyz[2] = 2.0;
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::TowardDetector, exit_point );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - source_xyz[0]), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - source_xyz[1]), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - source_xyz[2]), 1.0E-12 );
  BOOST_CHECK_EQUAL( dist, 0.0 );
  
  
  // Now do some cases to simulate what will happen when integrating over a volume and there is a
  //  sub-volume
  
  radius = 1;
  half_length = 1;
  source_xyz[0] = 1.5; source_xyz[1] = 0; source_xyz[2] = 0;
  detector_xyz[0] = -1.5; detector_xyz[1] = 0; detector_xyz[2] = 0;
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::AwayFromDetector, start_point );
  BOOST_CHECK_SMALL( fabs(start_point[0] - 1.0), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(start_point[1] - 0), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(start_point[2] - 0), 1.0E-12 );
  BOOST_CHECK_EQUAL( dist, 0.5 );
  
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::TowardDetector, exit_point );
  BOOST_CHECK_SMALL( fabs(exit_point[0] + 1.0), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - 0), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - 0), 1.0E-12 );
  BOOST_CHECK_EQUAL( dist, 2.5 );
  
  dist = cylinder_line_intersection( radius, half_length, start_point, detector_xyz, CylExitDir::TowardDetector, exit_point );
  BOOST_CHECK_SMALL( exit_point[0] + 1.0, 1.0E-12 );
  BOOST_CHECK_SMALL( exit_point[1] - 0, 1.0E-12 );
  BOOST_CHECK_SMALL( exit_point[2] - 0, 1.0E-12 );
  BOOST_CHECK_SMALL( dist - 2.0, 1.0E-12 );
  
  
  
  
  radius = 1;
  half_length = 1;
  source_xyz[0] = -1.5; source_xyz[1] = 0; source_xyz[2] = 0;
  detector_xyz[0] = 1.5; detector_xyz[1] = 0; detector_xyz[2] = 0;
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::AwayFromDetector, start_point );
  BOOST_CHECK_SMALL( fabs(start_point[0] + 1.0), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(start_point[1] - 0), 1.0E-12 );
  BOOST_CHECK_SMALL( fabs(start_point[2] - 0), 1.0E-12 );
  BOOST_CHECK_EQUAL( dist, 0.5 );
  
  dist = cylinder_line_intersection( radius, half_length, start_point, detector_xyz, CylExitDir::TowardDetector, exit_point );
  BOOST_CHECK_SMALL( exit_point[0] - 1.0, 1.0E-12 );
  BOOST_CHECK_SMALL( exit_point[1] - 0, 1.0E-12 );
  BOOST_CHECK_SMALL( exit_point[2] - 0, 1.0E-12 );
  BOOST_CHECK_SMALL( dist - 2.0, 1.0E-12 );
  
  
  // Test on boundaries
  
  // Here we'll make the line pass *just* inside the circle to get around how exact intersections
  //  arent totally worked out yet.
  radius = 1.0;
  half_length = 1;
  source_xyz[0] = 1.0; source_xyz[1] = -1.0; source_xyz[2] = 0;
  // Note: if we set `detector_xyz[0] = (1.0 - 1.0E-6)` - or smaller delta, then tests will fail on Windows, but not macOS - have not yet checked if `findIntersections(...)` or `cylinder_line_intersection(...)` is giving the more accurate answer, but it seems like one (or likely both), are causing some reall numerical roundoffs and such...
  detector_xyz[0] = (1.0 - 5.0E-5); detector_xyz[1] = 1; detector_xyz[2] = 0;
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::TowardDetector, exit_point );
  pair<Point, Point> intersections = findIntersections({source_xyz[0],source_xyz[1]}, {detector_xyz[0],detector_xyz[1]}, radius);
  
  long double tollerance = 1.0E-6;
  BOOST_CHECK_SMALL( exit_point[0] - intersections.second.x, tollerance ); //0.999998998585
  BOOST_CHECK_SMALL( exit_point[1] - intersections.second.y, tollerance ); //0.001415
  BOOST_CHECK_SMALL( exit_point[2] - 0, 1.0E-9 );
  long double test_dist = sqrt(pow( (source_xyz[0] - intersections.second.x), 2.0 ) + pow( (source_xyz[1] - intersections.second.y), 2.0 ));
  BOOST_CHECK_SMALL( dist - test_dist, tollerance );
  
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::AwayFromDetector, exit_point );
  BOOST_CHECK_SMALL( exit_point[0] - intersections.first.x, tollerance ); //0.999999001413
  BOOST_CHECK_SMALL( exit_point[1] - intersections.first.y, tollerance ); //-0.001413
  BOOST_CHECK_SMALL( exit_point[2] - 0, 1.0E-9 );
  test_dist = sqrt(pow( (source_xyz[0] - intersections.first.x), 2.0 ) + pow( (source_xyz[1] - intersections.first.y), 2.0 ));
  BOOST_CHECK_SMALL( dist - test_dist, tollerance );
  
  dist = cylinder_line_intersection( radius, half_length, exit_point, detector_xyz, CylExitDir::TowardDetector, exit_point );
  BOOST_CHECK_SMALL( exit_point[0] - intersections.second.x, tollerance );
  BOOST_CHECK_SMALL( exit_point[1] - intersections.second.y, tollerance );
  BOOST_CHECK_SMALL( exit_point[2] - 0, 1.0E-6 );
  test_dist = sqrt(pow( (intersections.first.x - intersections.second.x), 2.0 ) + pow( (intersections.first.y - intersections.second.y), 2.0 ));
  BOOST_CHECK_SMALL( dist - test_dist, tollerance );

  
  radius = 1;
  half_length = 1;
  source_xyz[0] = 1.0; source_xyz[1] = 0; source_xyz[2] = -5;
  detector_xyz[0] = 1.0; detector_xyz[1] = 0; detector_xyz[2] = 5;
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::AwayFromDetector, exit_point );
  BOOST_CHECK_SMALL( exit_point[0] - 1.0, 1.0E-12 );
  BOOST_CHECK_SMALL( exit_point[1] - 0, 1.0E-12 );
  BOOST_CHECK_SMALL( exit_point[2] - -1.0, 1.0E-12 );
  BOOST_CHECK_EQUAL( dist, 4.0 );
  
  
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::TowardDetector, exit_point );
  BOOST_CHECK_SMALL( exit_point[0] - 1.0, 1.0E-12 );
  BOOST_CHECK_SMALL( exit_point[1] - 0, 1.0E-12 );
  BOOST_CHECK_SMALL( exit_point[2] - 1.0, 1.0E-12 );
  BOOST_CHECK_EQUAL( dist, 6.0 );
  
   
  // TODO: need more tests for exactly on boundary, or whatever
  
  // Check case where source is between cylinder and detector, so line segment doesnt actually
  //  intersect the cylinder, although it would if line was infinitely long.
  radius = 6.3499999999999996;
  half_length = 106.67999999999999;
  source_xyz[0] = 12.691863768989704; source_xyz[1] = 0.050459131221286244; source_xyz[2] = 0.0;
  detector_xyz[0] = 269.23999999999995; detector_xyz[1] = 0; detector_xyz[2] = 5;
  double to_enter_dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::AwayFromDetector, exit_point );
  double to_exit_dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::TowardDetector, exit_point );
  BOOST_CHECK_EQUAL( to_enter_dist, 0.0 );
  BOOST_CHECK_EQUAL( to_exit_dist, 0.0 );
  
  
  
  //radius = 6.3499999999999996;
  //half_length = 106.67999999999999;
  //// source is at radius 6.35002389242
  //source[0] = -2.430014265260013; source[1] = 5.8666714672787954; source[2] = 106.68019720704258;
  //detector[0] = 269.23999999999995; detector[1] = 0; detector[2] = 0;
  //dist = cylinder_line_intersection( radius, half_length, source, detector, CylExitDir::AwayFromDetector, exit_point );
  //dist = cylinder_line_intersection( radius, half_length, source, detector, CylExitDir::TowardDetector, exit_point );

  
  radius = 6.3499999999999996;
  half_length = 106.67999999999999;
  source_xyz[0] = 4.4901280605345768; source_xyz[1] = 4.4901280605345759; source_xyz[2] = 0;
  detector_xyz[0] = 269.23999999999995; detector_xyz[1] = 0; detector_xyz[2] = 0;
  
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::TowardDetector, exit_point );
  BOOST_CHECK_SMALL( dist, 1.0E-12 );  //source on the radius: 0 to within rounding
  
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::AwayFromDetector, exit_point );
  BOOST_CHECK_EQUAL( dist, 0.0 );
  
  
  radius = 6.3499999999999996;
  half_length = 106.67999999999999;
  source_xyz[0] = -2.430014265260013; source_xyz[1] = 5.8666714672787954; source_xyz[2] = 106.68019720704258;
  detector_xyz[0] = 269.23999999999995; detector_xyz[1] = 0 ;detector_xyz[2] = 0;
  
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::TowardDetector, exit_point );
  BOOST_CHECK_SMALL( radius - sqrt(exit_point[0]*exit_point[0] + exit_point[1]*exit_point[1]), 1.0E-9*(std::max)(1.0,radius) );
  
  dist = cylinder_line_intersection( radius, half_length, source_xyz, detector_xyz, CylExitDir::AwayFromDetector, exit_point );
  BOOST_CHECK_SMALL( exit_point[2] - half_length, 1.0E-9*(std::max)(1.0,half_length) ); //exit on end
}

BOOST_AUTO_TEST_CASE( CylinderEndOnExitCap )
{
  // For end-on geometry the detector sits on the cylinder axis, so the detector's xy-projection is
  //  the circle's *center*, and both crossings of the infinite cylinder are exactly equidistant from
  //  it.  Ordering the crossings by that distance (which #cylinder_line_intersection used to do) is
  //  therefore a rounding-noise coin flip, and when it flips the ray is sent out the wrong end cap.
  //  Every case below has an analytic answer, so this pins the ordering down.

  const double radius = 2.0;
  const double half_length = 0.15;
  const double det_dist = 100.0;
  const double detector[3] = { 0.0, 0.0, det_dist };

  const double radial_fracs[] = { 0.0, 0.01, 0.3, 0.7, 0.999 };
  const double z_fracs[] = { -0.99, -0.5, 0.0, 0.5, 0.99 };
  const size_t num_theta = 72;

  for( const double r_frac : radial_fracs )
  {
    const double r = r_frac * radius;

    for( const double z_frac : z_fracs )
    {
      const double z = z_frac * half_length;

      for( size_t theta_index = 0; theta_index < num_theta; ++theta_index )
      {
        const double theta = (2.0 * PhysicalUnits::pi * theta_index) / num_theta;
        const double source[3] = { r*cos(theta), r*sin(theta), z };

        // Heading toward an on-axis detector the ray's radius only shrinks, so it always leaves
        //  through the +half_length cap.
        const double t_toward = (half_length - z) / (det_dist - z);
        const double expected_toward[3] = {
          source[0]*(1.0 - t_toward), source[1]*(1.0 - t_toward), half_length
        };
        const double expected_toward_dist = sqrt( (r*t_toward)*(r*t_toward)
                                                 + (half_length - z)*(half_length - z) );

        double exit_toward[3];
        const double dist_toward = cylinder_line_intersection( radius, half_length, source, detector,
                                                        CylExitDir::TowardDetector, exit_toward );

        BOOST_CHECK_SMALL( exit_toward[0] - expected_toward[0], 1.0E-12*radius );
        BOOST_CHECK_SMALL( exit_toward[1] - expected_toward[1], 1.0E-12*radius );
        BOOST_CHECK_SMALL( exit_toward[2] - expected_toward[2], 1.0E-12*half_length );
        BOOST_CHECK_SMALL( dist_toward - expected_toward_dist, 1.0E-12*(std::max)(1.0,expected_toward_dist) );

        // Going away from the detector the ray leaves either through the -half_length cap, or - if
        //  it reaches the radius first - through the side wall.  The crossings of the infinite
        //  cylinder are at t = 1 -+ radius/r (for an on-axis detector), so the backward one is
        //  1 - radius/r; whichever of that and the -half_length cap comes first (largest t, since
        //  both are negative) is where we leave.
        const double t_cap_away = (-half_length - z) / (det_dist - z);
        const double t_side_away = (r > 0.0) ? (1.0 - radius/r)
                                             : -std::numeric_limits<double>::infinity();
        const double t_away = (std::max)( t_cap_away, t_side_away );

        const double expected_away[3] = {
          source[0]*(1.0 - t_away), source[1]*(1.0 - t_away), z + t_away*(det_dist - z)
        };
        const double expected_away_dist = fabs(t_away) * sqrt( r*r + (det_dist - z)*(det_dist - z) );

        double exit_away[3];
        const double dist_away = cylinder_line_intersection( radius, half_length, source, detector,
                                                        CylExitDir::AwayFromDetector, exit_away );

        BOOST_CHECK_SMALL( exit_away[0] - expected_away[0], 1.0E-12*radius );
        BOOST_CHECK_SMALL( exit_away[1] - expected_away[1], 1.0E-12*radius );
        BOOST_CHECK_SMALL( exit_away[2] - expected_away[2], 1.0E-12*half_length );
        BOOST_CHECK_SMALL( dist_away - expected_away_dist, 1.0E-12*(std::max)(1.0,expected_away_dist) );

        // Both exit points must be on the surface, and on opposite sides of the source, so the two
        //  distances must add up to the chord between them.
        const double chord = GammaInteractionCalc::distance( exit_toward, exit_away );
        BOOST_CHECK_SMALL( (dist_toward + dist_away) - chord, 1.0E-11*(std::max)(1.0,chord) );
      }//for( loop over theta )
    }//for( loop over z )
  }//for( loop over radius )
}//BOOST_AUTO_TEST_CASE( CylinderEndOnExitCap )


BOOST_AUTO_TEST_CASE( CylinderIntersectionRotationalInvariance )
{
  // With the detector on the cylinder axis the whole problem is symmetric about z, so rotating the
  //  source about the axis must not change the exit radius, exit z, or path length at all.  This is
  //  the cleanest statement of the coin-flip bug: it used to hold for only ~2/3 of the angles.

  const double radius = 6.35;
  const double half_length = 106.68;
  const double det_dist = 269.24;
  const double detector[3] = { 0.0, 0.0, det_dist };

  const double sources_r_z[][2] = {
    { 0.1*radius, 0.0 }, { 0.5*radius, 0.9*half_length }, { 0.99*radius, -0.5*half_length },
    { 0.25*radius, 0.999*half_length }, { 0.75*radius, -0.999*half_length }
  };

  for( const auto &r_and_z : sources_r_z )
  {
    const double r = r_and_z[0], z = r_and_z[1];

    for( const CylExitDir dir : { CylExitDir::TowardDetector, CylExitDir::AwayFromDetector } )
    {
      double ref_rad = -1.0, ref_z = 0.0, ref_dist = 0.0;

      for( size_t theta_index = 0; theta_index < 128; ++theta_index )
      {
        const double theta = (2.0 * PhysicalUnits::pi * theta_index) / 128;
        const double source[3] = { r*cos(theta), r*sin(theta), z };

        double exit_point[3];
        const double dist = cylinder_line_intersection( radius, half_length, source, detector,
                                                       dir, exit_point );
        const double exit_rad = sqrt( exit_point[0]*exit_point[0] + exit_point[1]*exit_point[1] );

        if( theta_index == 0 )
        {
          ref_rad = exit_rad;
          ref_z = exit_point[2];
          ref_dist = dist;
        }else
        {
          BOOST_CHECK_SMALL( exit_rad - ref_rad, 1.0E-12*(std::max)(1.0,ref_rad) );
          BOOST_CHECK_SMALL( exit_point[2] - ref_z, 1.0E-12*(std::max)(1.0,fabs(ref_z)) );
          BOOST_CHECK_SMALL( dist - ref_dist, 1.0E-12*(std::max)(1.0,ref_dist) );
        }

        // The azimuth of the exit point must also be preserved (the ray stays in the plane
        //  containing the axis and the source)
        BOOST_CHECK_SMALL( exit_point[0]*sin(theta) - exit_point[1]*cos(theta),
                          1.0E-11*(std::max)(1.0,ref_rad) );
      }//for( loop over theta )
    }//for( loop over direction )
  }//for( loop over source r,z )
}//BOOST_AUTO_TEST_CASE( CylinderIntersectionRotationalInvariance )


BOOST_AUTO_TEST_CASE( CylinderIntersectionReferenceSweep )
{
  // Compare against an independent long-double t-interval tracer, for sources strictly inside the
  //  cylinder (so both crossings always exist, and neither of the "line misses the volume"
  //  early-outs applies).  Covers end-on, side-on, and off-axis detector placements.

  std::mt19937 rng( 20260726 );
  std::uniform_real_distribution<double> uniform( 0.0, 1.0 );

  const double cyl_dims[][2] = { {2.0, 0.15}, {6.35, 106.68}, {225000.0, 1000.0}, {0.5, 0.5} };

  for( const auto &dims : cyl_dims )
  {
    const double radius = dims[0], half_length = dims[1];
    const double det_dist = 20.0 * (std::max)( radius, half_length );

    for( size_t iter = 0; iter < 2000; ++iter )
    {
      // Sources strictly inside; the 0.999 keeps us off the exact boundary, where the "on the
      //  surface counts as outside" convention is still not nailed down (see the TODO in
      //  cylinder_line_intersection).
      const double r = 0.999 * radius * uniform(rng);
      const double theta = 2.0 * PhysicalUnits::pi * uniform(rng);
      const double source[3] = { r*cos(theta), r*sin(theta), 0.999*half_length*(2.0*uniform(rng) - 1.0) };

      double detector[3];
      switch( iter % 3 )
      {
        case 0:  //end-on: detector on the axis
          detector[0] = 0.0; detector[1] = 0.0; detector[2] = det_dist;
          break;

        case 1:  //side-on: detector on the x-axis
          detector[0] = det_dist; detector[1] = 0.0; detector[2] = 0.0;
          break;

        default: //arbitrary direction
        {
          const double det_theta = 2.0 * PhysicalUnits::pi * uniform(rng);
          const double det_phi = PhysicalUnits::pi * uniform(rng);
          detector[0] = det_dist * sin(det_phi) * cos(det_theta);
          detector[1] = det_dist * sin(det_phi) * sin(det_theta);
          detector[2] = det_dist * cos(det_phi);
          break;
        }
      }//switch( iter % 3 )

      for( const bool toward : { true, false } )
      {
        const CylExitDir dir = toward ? CylExitDir::TowardDetector : CylExitDir::AwayFromDetector;

        double ref_exit[3], ref_dist;
        BOOST_REQUIRE( GeomRef::reference_cyl_exit( radius, half_length, source, detector, toward,
                                          ref_exit, ref_dist ) );

        double exit_point[3];
        const double dist = cylinder_line_intersection( radius, half_length, source, detector,
                                                       dir, exit_point );

        const double scale = (std::max)( radius, half_length );
        BOOST_CHECK_SMALL( exit_point[0] - ref_exit[0], 1.0E-9*scale );
        BOOST_CHECK_SMALL( exit_point[1] - ref_exit[1], 1.0E-9*scale );
        BOOST_CHECK_SMALL( exit_point[2] - ref_exit[2], 1.0E-9*scale );
        BOOST_CHECK_SMALL( dist - ref_dist, 1.0E-9*(std::max)(scale,ref_dist) );
      }//for( loop over direction )
    }//for( loop over random configurations )
  }//for( loop over cylinder dimensions )
}//BOOST_AUTO_TEST_CASE( CylinderIntersectionReferenceSweep )


BOOST_AUTO_TEST_CASE( CylinderThinOuterShellPathLength )
{
  // The symptom that made this matter: for a multi-layer end-on cylinder, `eval_cylinder` walks the
  //  ray out of the source cylinder and then charges each outer shell whatever
  //  #cylinder_line_intersection returns for it.  When the toward/away pick flipped, a shell only a
  //  micron thicker than the source got charged the *full stack length*.

  const double radius = 2.0 * PhysicalUnits::cm;
  const double half_length = 0.15 * PhysicalUnits::cm;
  const double shell_thickness = 1.0E-4 * PhysicalUnits::cm;  //1 micron
  const double det_dist = 100.0 * PhysicalUnits::cm;
  const double detector[3] = { 0.0, 0.0, det_dist };

  for( size_t theta_index = 0; theta_index < 64; ++theta_index )
  {
    const double theta = (2.0 * PhysicalUnits::pi * theta_index) / 64;

    for( const double r_frac : { 0.0, 0.05, 0.5, 0.95 } )
    {
      for( const double z_frac : { -0.9, 0.0, 0.9 } )
      {
        const double r = r_frac * radius;
        const double source[3] = { r*cos(theta), r*sin(theta), z_frac*half_length };

        double src_exit[3];
        const double dist_in_src = cylinder_line_intersection( radius, half_length, source, detector,
                                                             CylExitDir::TowardDetector, src_exit );
        BOOST_CHECK_GT( dist_in_src, 0.0 );
        BOOST_CHECK_SMALL( src_exit[2] - half_length, 1.0E-12*half_length );

        double shell_exit[3];
        const double dist_in_shell = cylinder_line_intersection( radius + shell_thickness,
                                                    half_length + shell_thickness, src_exit,
                                                    detector, CylExitDir::TowardDetector, shell_exit );

        // The ray is near-normal to the cap (radius/det_dist ~ 0.02), so the path through the shell
        //  must be the shell thickness to well within a percent - not the ~2*half_length it became
        //  when the ray was sent out the wrong end cap.
        BOOST_CHECK_SMALL( dist_in_shell - shell_thickness, 0.01*shell_thickness );
        BOOST_CHECK_SMALL( shell_exit[2] - (half_length + shell_thickness),
                          1.0E-9*(half_length + shell_thickness) );
      }//for( loop over z )
    }//for( loop over radius )
  }//for( loop over theta )
}//BOOST_AUTO_TEST_CASE( CylinderThinOuterShellPathLength )


BOOST_AUTO_TEST_CASE( CylinderOutsideSourceSegment )
{
  // `eval_cylinder` takes the path through each shell inside the source shell as
  //  dist(TowardDetector) - dist(AwayFromDetector), from a source point OUTSIDE that shell.  So for an
  //  outside source both must be right, and both 0 when the segment to the detector misses.  That was
  //  decided from the angles of the source and detector positions about the axis, which misses
  //  segments that cut across a corner - like this one: a source just beside the cylinder, and an
  //  end-on detector off the axis toward it.
  {
    const double radius = 10.0, half_length = 10.0;
    const double source[3] = { 10.5, 0.0, 0.0 };
    const double detector[3] = { 3.0, 0.0, 50.0 };

    // In through the side at x = 10 (t = 1/15), out through the top at x = 9 (t = 1/5).
    const double ray_len = sqrt( 7.5*7.5 + 50.0*50.0 );

    double exit_pt[3], enter_pt[3];
    const double to_exit = cylinder_line_intersection( radius, half_length, source, detector,
                                                       CylExitDir::TowardDetector, exit_pt );
    const double to_enter = cylinder_line_intersection( radius, half_length, source, detector,
                                                        CylExitDir::AwayFromDetector, enter_pt );

    BOOST_CHECK_SMALL( to_exit - ray_len/5.0, 1.0E-12*ray_len );
    BOOST_CHECK_SMALL( exit_pt[0] - 9.0, 1.0E-12*radius );
    BOOST_CHECK_SMALL( exit_pt[1], 1.0E-12*radius );
    BOOST_CHECK_SMALL( exit_pt[2] - half_length, 1.0E-12*half_length );

    BOOST_CHECK_SMALL( to_enter - ray_len/15.0, 1.0E-12*ray_len );
    BOOST_CHECK_SMALL( enter_pt[0] - radius, 1.0E-12*radius );
    BOOST_CHECK_SMALL( enter_pt[1], 1.0E-12*radius );
    BOOST_CHECK_SMALL( enter_pt[2] - 50.0/15.0, 1.0E-12*half_length );

    const double marched = GeomRef::march_cyl_chord( radius, half_length, source, detector, 1000000 );
    BOOST_TEST_MESSAGE( "CylinderOutsideSourceSegment: corner-cutting chord " << (to_exit - to_enter)
                        << " (brute force " << marched << ")" );
    BOOST_CHECK_SMALL( (to_exit - to_enter) - marched, 1.0E-3 );
  }

  // Random sources outside the cylinder, and detectors around it - end-on (on and off the axis),
  //  side-on, close by in any direction, and far away - so the segments cross edges and corners,
  //  miss, or stop short.  Against the slab-interval segment reference, and the chord against brute
  //  force.
  std::mt19937 rng( 20261209 );
  std::uniform_real_distribution<double> uniform( 0.0, 1.0 );

  const double cyl_dims[][2] = { {2.0, 0.15}, {6.35, 106.68}, {10.0, 10.0}, {0.5, 3.0} };

  size_t num_checked = 0, num_hits = 0, num_bad = 0, num_marched = 0;

  for( const auto &dims : cyl_dims )
  {
    const double radius = dims[0], half_length = dims[1];
    const double scale = (std::max)( radius, half_length );

    // A point 2% or more (of the cylinder's size) outside it, within `extent` times its size.
    const auto outside_point = [&]( const double extent, double pt[3] ){
      do
      {
        pt[0] = extent*radius*(2.0*uniform(rng) - 1.0);
        pt[1] = extent*radius*(2.0*uniform(rng) - 1.0);
        pt[2] = extent*half_length*(2.0*uniform(rng) - 1.0);
      }while( (sqrt(pt[0]*pt[0] + pt[1]*pt[1]) < 1.02*radius) && (fabs(pt[2]) < 1.02*half_length) );
    };

    for( size_t iter = 0; iter < 4000; ++iter )
    {
      double source[3], detector[3];
      outside_point( 3.0, source );

      switch( iter % 4 )
      {
        case 0:  //end-on, off the axis by up to twice the radius
          detector[0] = 2.0*radius*(2.0*uniform(rng) - 1.0);
          detector[1] = 2.0*radius*(2.0*uniform(rng) - 1.0);
          detector[2] = half_length*(1.1 + 5.0*uniform(rng));
          break;

        case 1:  //side-on
          detector[0] = radius*(1.1 + 5.0*uniform(rng));
          detector[1] = 0.0;
          detector[2] = half_length*(2.0*uniform(rng) - 1.0);
          break;

        case 2:  //close by, anywhere
          outside_point( 4.0, detector );
          break;

        default: //far away, in any direction
        {
          const double det_dist = scale*(5.0 + 25.0*uniform(rng));
          const double det_theta = 2.0 * PhysicalUnits::pi * uniform(rng);
          const double det_phi = PhysicalUnits::pi * uniform(rng);
          detector[0] = det_dist * sin(det_phi) * cos(det_theta);
          detector[1] = det_dist * sin(det_phi) * sin(det_theta);
          detector[2] = det_dist * cos(det_phi);
          break;
        }
      }//switch( iter % 4 )

      double ref_exit_pt[3], ref_enter_pt[3];
      const double ref_exit = GeomRef::reference_cyl_segment( radius, half_length, source, detector,
                                                              true, 0.0, ref_exit_pt );
      const double ref_enter = GeomRef::reference_cyl_segment( radius, half_length, source, detector,
                                                               false, 0.0, ref_enter_pt );

      // Skip segments that only graze the cylinder, where rounding can turn a hit into a miss.
      if( (ref_exit > 0.0) && ((ref_exit - ref_enter) < 1.0E-6*scale) )
        continue;

      ++num_checked;
      num_hits += (ref_exit > 0.0);

      double exit_pt[3], enter_pt[3];
      const double to_exit = cylinder_line_intersection( radius, half_length, source, detector,
                                                         CylExitDir::TowardDetector, exit_pt );
      const double to_enter = cylinder_line_intersection( radius, half_length, source, detector,
                                                          CylExitDir::AwayFromDetector, enter_pt );

      const double tol = 1.0E-9*(std::max)( scale, ref_exit );
      bool ok = (fabs(to_exit - ref_exit) <= tol) && (fabs(to_enter - ref_enter) <= tol);
      for( int i = 0; i < 3; ++i )
        ok = ok && (fabs(exit_pt[i] - ref_exit_pt[i]) <= tol) && (fabs(enter_pt[i] - ref_enter_pt[i]) <= tol);

      if( !ok )
      {
        ++num_bad;
        if( num_bad <= 5 )
          BOOST_ERROR( "R=" << radius << ", L/2=" << half_length << ", src={" << source[0] << ","
                       << source[1] << "," << source[2] << "}, det={" << detector[0] << ","
                       << detector[1] << "," << detector[2] << "}: toward " << to_exit << " (ref "
                       << ref_exit << "), away " << to_enter << " (ref " << ref_enter << ")" );
      }

      // The chord, by brute force, for a sample of them.
      if( (iter % 16) == 0 )
      {
        const size_t num_steps = 20000;
        const double ray_len = sqrt( (detector[0] - source[0])*(detector[0] - source[0])
                                     + (detector[1] - source[1])*(detector[1] - source[1])
                                     + (detector[2] - source[2])*(detector[2] - source[2]) );
        const double marched = GeomRef::march_cyl_chord( radius, half_length, source, detector, num_steps );
        BOOST_CHECK_SMALL( (to_exit - to_enter) - marched, 3.0*ray_len/num_steps );
        ++num_marched;
      }
    }//for( iter )
  }//for( cylinder dimensions )

  BOOST_TEST_MESSAGE( "CylinderOutsideSourceSegment: " << num_checked << " segments (" << num_hits
                      << " cross the cylinder), " << num_bad << " wrong; " << num_marched
                      << " chords checked by brute force" );
  BOOST_CHECK_EQUAL( num_bad, 0 );
}//BOOST_AUTO_TEST_CASE( CylinderOutsideSourceSegment )


BOOST_AUTO_TEST_CASE( CylinderAxisParallelRay )
{
  // A ray parallel to the axis has its own branch.  For an outside source with the cylinder behind
  //  it, AwayFromDetector gave the distance back to the far end cap, not the 0 of a segment that
  //  misses; and a cylinder past the detector was not a miss in either direction.
  const double radius = 5.0, half_length = 10.0;

  struct Case
  {
    double src[3], det[3];
    double toward, toward_z, away, away_z;
    const char *what;
  };

  const Case cases[] = {
    { {0,0,12},  {0,0,50},   0.0, 12.0,   0.0, 12.0,   "outside, above the top, moving up" },
    { {1,2,-12}, {1,2,-50},  0.0, -12.0,  0.0, -12.0,  "outside, below the bottom, moving down" },
    { {0,0,-12}, {0,0,50},   22.0, 10.0,  2.0, -10.0,  "outside, below the bottom, moving up through" },
    { {1,2,12},  {1,2,-50},  22.0, -10.0, 2.0, 10.0,   "outside, above the top, moving down through" },
    { {1,2,3},   {1,2,50},   7.0, 10.0,   13.0, -10.0, "inside, moving up" },
    { {1,2,3},   {1,2,-50},  13.0, -10.0, 7.0, 10.0,   "inside, moving down" },
    { {6,0,0},   {6,0,50},   0.0, 0.0,    0.0, 0.0,    "beside the cylinder" },
    { {0,0,-50}, {0,0,-20},  0.0, -50.0,  0.0, -50.0,  "the cylinder past the detector" }
  };

  for( const Case &c : cases )
  {
    for( const bool toward : { true, false } )
    {
      double pt[3];
      const double dist = cylinder_line_intersection( radius, half_length, c.src, c.det,
                            toward ? CylExitDir::TowardDetector : CylExitDir::AwayFromDetector, pt );

      const double expected = toward ? c.toward : c.away;
      const double expected_z = toward ? c.toward_z : c.away_z;
      BOOST_CHECK_MESSAGE( (fabs(dist - expected) < 1.0E-12) && (fabs(pt[2] - expected_z) < 1.0E-12)
                           && (pt[0] == c.src[0]) && (pt[1] == c.src[1]),
                           c.what << ", " << (toward ? "toward" : "away from") << " the detector: "
                           << dist << " to z=" << pt[2] << ", expected " << expected << " to z="
                           << expected_z );
    }//for( direction )
  }//for( cases )
}//BOOST_AUTO_TEST_CASE( CylinderAxisParallelRay )


BOOST_AUTO_TEST_CASE( CylinderSurfaceSourceRays )
{
  // A source on the surface lands, by rounding, either side of it.  When its ray leaves the cylinder
  //  straight away, both directions must give 0: the inner-shell walk in `eval_cylinder` takes
  //  dist(TowardDetector) - dist(AwayFromDetector) as the path inside, and a source rounding inside
  //  gave the full chord behind it for AwayFromDetector - a negative path.  When the ray goes in
  //  instead, AwayFromDetector is 0 and TowardDetector the chord.  Values and Jet derivatives must be
  //  finite either way, and the derivatives the right one-sided ones.
  typedef ceres::Jet<double,2> Jet2;

  std::mt19937 rng( 20261210 );
  std::uniform_real_distribution<double> uniform( 0.0, 1.0 );

  const double cyl_dims[][2] = { {2.0, 0.15}, {6.35, 106.68}, {10.0, 10.0}, {0.5, 3.0} };

  size_t num_out = 0, num_in = 0, num_bad_out = 0, num_bad_in = 0, num_bad_jet = 0;
  size_t num_bad_side = 0, num_negative_path = 0;
  double worst_away_out = 0.0;

  for( const auto &dims : cyl_dims )
  {
    const double radius = dims[0], half_length = dims[1];
    const double scale = (std::max)( radius, half_length );
    const double tol = 1.0E-9*scale;

    for( size_t iter = 0; iter < 20000; ++iter )
    {
      // A point on the side, or on an end cap, and the outward normal there.
      double src[3], normal[3];
      const double theta = 2.0 * PhysicalUnits::pi * uniform(rng);
      const bool on_side = ((iter % 3) != 0);
      if( on_side )
      {
        src[0] = radius*cos(theta);
        src[1] = radius*sin(theta);
        src[2] = 0.99*half_length*(2.0*uniform(rng) - 1.0);
        normal[0] = cos(theta);
        normal[1] = sin(theta);
        normal[2] = 0.0;
      }else
      {
        const double r = 0.99*radius*sqrt( uniform(rng) );
        const double sign = (uniform(rng) < 0.5) ? -1.0 : 1.0;
        src[0] = r*cos(theta);
        src[1] = r*sin(theta);
        src[2] = sign*half_length;
        normal[0] = normal[1] = 0.0;
        normal[2] = sign;
      }

      // A direction at least ~12 degrees off the surface, outward on even iterations.
      double dir[3], dot;
      do
      {
        const double phi = 2.0 * PhysicalUnits::pi * uniform(rng);
        const double cos_theta = 2.0*uniform(rng) - 1.0;
        const double sin_theta = sqrt( 1.0 - cos_theta*cos_theta );
        dir[0] = sin_theta*cos(phi);
        dir[1] = sin_theta*sin(phi);
        dir[2] = cos_theta;
        dot = dir[0]*normal[0] + dir[1]*normal[1] + dir[2]*normal[2];
      }while( fabs(dot) < 0.2 );

      const bool outward = ((iter % 2) == 0);
      if( outward != (dot > 0.0) )
      {
        dir[0] = -dir[0];
        dir[1] = -dir[1];
        dir[2] = -dir[2];
      }

      const double det_dist = scale*(2.0 + 18.0*uniform(rng));
      const double det[3] = { src[0] + det_dist*dir[0], src[1] + det_dist*dir[1], src[2] + det_dist*dir[2] };

      double exit_pt[3], enter_pt[3];
      const double to_exit = cylinder_line_intersection( radius, half_length, src, det,
                                                         CylExitDir::TowardDetector, exit_pt );
      const double to_enter = cylinder_line_intersection( radius, half_length, src, det,
                                                          CylExitDir::AwayFromDetector, enter_pt );

      if( outward )
      {
        ++num_out;
        worst_away_out = (std::max)( worst_away_out, fabs(to_enter) );
        // What the inner-shell walk would make of it: it skips a shell only for to_exit <= 0.
        num_negative_path += ((to_exit > 0.0) && ((to_exit - to_enter) < -tol));

        if( (fabs(to_exit) > tol) || (fabs(to_enter) > tol) )
        {
          ++num_bad_out;
          num_bad_side += on_side;
          if( num_bad_out <= 5 )
            BOOST_ERROR( "Outward ray from the surface, R=" << radius << ", L/2=" << half_length
                         << std::setprecision(17) << ", src={" << src[0] << "," << src[1] << ","
                         << src[2] << "}, det={" << det[0] << "," << det[1] << "," << det[2]
                         << "}: toward " << to_exit << ", away " << to_enter << " (both should be 0)" );
        }
      }else
      {
        ++num_in;
        double ref_pt[3];
        const double ref_chord = GeomRef::reference_cyl_segment( radius, half_length, src, det,
                                                                 true, tol, ref_pt );
        if( (fabs(to_enter) > tol) || (fabs(to_exit - ref_chord) > tol) )
        {
          ++num_bad_in;
          if( num_bad_in <= 5 )
            BOOST_ERROR( "Inward ray from the surface, R=" << radius << ", L/2=" << half_length
                         << std::setprecision(17) << ", src={" << src[0] << "," << src[1] << ","
                         << src[2] << "}: toward " << to_exit << " (ref " << ref_chord << "), away "
                         << to_enter << " (should be 0)" );
        }
      }//if( outward ) / else

      // Finite values and derivatives, with respect to the radius and half-length.  With respect to
      //  the dimension whose surface the source is on, the derivative must be the one-sided one: of
      //  the exit distance as that surface moves out past the source (outward rays), and of the
      //  inner-shell walk's path inside, toward minus away, as it moves in from it (inward rays).
      if( (iter % 8) < 2 )   //an outward ray, and an inward one
      {
        const Jet2 j_rad( radius, 0 ), j_half( half_length, 1 );
        const Jet2 j_src[3] = { Jet2(src[0]), Jet2(src[1]), Jet2(src[2]) };
        const Jet2 j_det[3] = { Jet2(det[0]), Jet2(det[1]), Jet2(det[2]) };
        Jet2 j_pt[3];
        const Jet2 j_toward = cylinder_line_intersection_imp<Jet2>( j_rad, j_half, j_src, j_det,
                                                          CylExitDir::TowardDetector, j_pt );
        const Jet2 j_away = cylinder_line_intersection_imp<Jet2>( j_rad, j_half, j_src, j_det,
                                                          CylExitDir::AwayFromDetector, j_pt );
        bool finite = true;
        for( const Jet2 &j : { j_toward, j_away } )
          finite = finite && std::isfinite(j.a) && std::isfinite(j.v[0]) && std::isfinite(j.v[1]);

        // The toward distance (outward), or toward minus away (inward), with the source's surface
        //  moved out by `delta`.
        const auto path_with = [&]( const double delta ) -> double {
          const double r = radius + (on_side ? delta : 0.0);
          const double h = half_length + (on_side ? 0.0 : delta);
          double pt[3];
          const double toward = cylinder_line_intersection( r, h, src, det, CylExitDir::TowardDetector, pt );
          if( outward )
            return toward;
          return toward - cylinder_line_intersection( r, h, src, det, CylExitDir::AwayFromDetector, pt );
        };

        const int lane = on_side ? 0 : 1;
        const double step = 1.0E-7 * (on_side ? radius : half_length);
        const double numeric = outward ? ((path_with( 2.0*step ) - path_with( step )) / step)
                                       : ((path_with( -step ) - path_with( -2.0*step )) / step);
        const double analytic = outward ? j_toward.v[lane] : (j_toward.v[lane] - j_away.v[lane]);

        if( !finite || (fabs(analytic - numeric) > 1.0E-4*(std::max)( 1.0, fabs(numeric) )) )
        {
          ++num_bad_jet;
          if( num_bad_jet <= 5 )
            BOOST_ERROR( (outward ? "Outward" : "Inward") << " ray from the "
                         << (on_side ? "side" : "end cap") << ", R=" << radius << ", L/2="
                         << half_length << std::setprecision(17) << ", src={" << src[0] << ","
                         << src[1] << "," << src[2] << "}: Jet derivative " << analytic
                         << ", one-sided numeric " << numeric );
        }
      }//if( check the Jet )
    }//for( iter )
  }//for( cylinder dimensions )

  BOOST_TEST_MESSAGE( "CylinderSurfaceSourceRays: " << num_bad_out << " of " << num_out
                      << " outward rays wrong (" << num_bad_side << " from the side, the rest from"
                      " an end cap; largest AwayFromDetector " << worst_away_out << "; "
                      << num_negative_path << " a negative path for the inner-shell walk), "
                      << num_bad_in << " of " << num_in << " inward rays wrong, " << num_bad_jet
                      << " Jets non-finite or with the wrong derivative" );
  BOOST_CHECK_EQUAL( num_bad_out, 0 );
  BOOST_CHECK_EQUAL( num_negative_path, 0 );
  BOOST_CHECK_EQUAL( num_bad_in, 0 );
  BOOST_CHECK_EQUAL( num_bad_jet, 0 );
}//BOOST_AUTO_TEST_CASE( CylinderSurfaceSourceRays )


BOOST_AUTO_TEST_CASE( RectangularIntersections )
{
  bool intersected;
  double half_width, half_height, half_depth, dist_in_shape;
  double source[3], detector[3], exit_point[3], enter_point[3];
  
  // First we'll test the simple case where we know the ray exits the volume on the plane at
  //  +-half_depth on the z-axis
  half_width = 1.0; half_height = 1.0; half_depth = 1.0;
  source[0] = 0.0; source[1] = 0.0; source[2] = 0.0;
  detector[0] = 0.0; detector[1] = 0.0; detector[2] = 10.0;
  dist_in_shape = rectangle_exit_location( half_width, half_height, half_depth, source, detector, exit_point );
  BOOST_CHECK_SMALL( fabs(dist_in_shape - 1.0), 1.0E-9*(std::max)(1.0,dist_in_shape) );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - 0.0), 1.0E-9*(std::max)(1.0,fabs(exit_point[0])) );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - 0.0), 1.0E-9*(std::max)(1.0,fabs(exit_point[1])) );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - half_depth), 1.0E-9*(std::max)(half_depth,fabs(exit_point[2])) );
  
  
  half_width = 1.0; half_height = 1.0; half_depth = 1.0;
  source[0] = 1.0; source[1] = 0.0; source[2] = 0.0;
  detector[0] = 0.0; detector[1] = 0.0; detector[2] = 2.0;
  dist_in_shape = rectangle_exit_location( half_width, half_height, half_depth, source, detector, exit_point );
  BOOST_CHECK_SMALL( fabs(dist_in_shape - sqrt(1.0*1.0 + 0.5*0.5)), 1.0E-9*(std::max)(1.0,dist_in_shape) );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - 0.5), 1.0E-9*(std::max)(1.0,fabs(exit_point[0])) );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - 0.0), 1.0E-9*(std::max)(1.0,fabs(exit_point[1])) );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - half_depth), 1.0E-9*(std::max)(half_depth,fabs(exit_point[2])) );
  
  
  half_width = 1.0; half_height = 1.0; half_depth = 1.0;
  source[0] = 0.5; source[1] = -0.5; source[2] = -1.0;
  detector[0] = 0.0; detector[1] = 0.0; detector[2] = 3.0;
  dist_in_shape = rectangle_exit_location( half_width, half_height, half_depth, source, detector, exit_point );
  BOOST_CHECK_SMALL( fabs(dist_in_shape - sqrt(0.25*0.25 + 0.25*0.25 + 2.0*2.0)), 1.0E-9*(std::max)(1.0,dist_in_shape) );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - 0.25), 1.0E-9*(std::max)(1.0,fabs(exit_point[0])) );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - -0.25), 1.0E-9*(std::max)(1.0,fabs(exit_point[1])) );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - half_depth), 1.0E-9*(std::max)(half_depth,fabs(exit_point[2])) );
  
  
  half_width = 1.0; half_height = 1.0; half_depth = 1.0;
  source[0] = 0.5; source[1] = -0.5; source[2] = -1.0;
  detector[0] = 0.5; detector[1] = -0.5; detector[2] = 3.0;
  dist_in_shape = rectangle_exit_location( half_width, half_height, half_depth, source, detector, exit_point );
  BOOST_CHECK_SMALL( fabs(dist_in_shape - 2), 1.0E-9*(std::max)(1.0,dist_in_shape) );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - 0.5), 1.0E-9*(std::max)(1.0,fabs(exit_point[0])) );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - -0.5), 1.0E-9*(std::max)(1.0,fabs(exit_point[1])) );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - half_depth), 1.0E-9*(std::max)(half_depth,fabs(exit_point[2])) );
  
  
  
  half_width = 1.0; half_height = 1.0; half_depth = 1.0;
  source[0] = 0.0; source[1] = 0.0; source[2] = 0.0;
  detector[0] = 0.5; detector[1] = -0.5; detector[2] = -2.0;
  dist_in_shape = rectangle_exit_location( half_width, half_height, half_depth, source, detector, exit_point );
  BOOST_CHECK_SMALL( fabs(dist_in_shape - sqrt(0.25*0.25 + 0.25*0.25 + 1.0*1.0)), 1.0E-9*(std::max)(1.0,dist_in_shape) );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - 0.25), 1.0E-9*(std::max)(1.0,fabs(exit_point[0])) );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - -0.25), 1.0E-9*(std::max)(1.0,fabs(exit_point[1])) );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - -half_depth), 1.0E-9*(std::max)(half_depth,fabs(exit_point[2])) );
  
  
  // Now test the other cases of the ray exiting the rectangle on an arbitrary face.
  half_width = 1.0; half_height = 1.0; half_depth = 1.0;
  source[0] = 0.0; source[1] = 0.0; source[2] = 0.0;
  detector[0] = 2.0; detector[1] = 0.0; detector[2] = 0.0;
  dist_in_shape = rectangle_exit_location( half_width, half_height, half_depth, source, detector, exit_point );
  BOOST_CHECK_SMALL( fabs(dist_in_shape - 1.0), 1.0E-9*(std::max)(1.0,dist_in_shape) );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - 1.0), 1.0E-9*(std::max)(1.0,fabs(exit_point[0])) );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - 0.0), 1.0E-9*(std::max)(1.0,fabs(exit_point[1])) );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - 0.0), 1.0E-9*(std::max)(half_depth,fabs(exit_point[2])) );
  
  
  half_width = 1.0; half_height = 1.0; half_depth = 1.0;
  source[0] = 0.0; source[1] = 0.0; source[2] = 0.0;
  detector[0] = -2.0; detector[1] = 0.0; detector[2] = 0.0;
  dist_in_shape = rectangle_exit_location( half_width, half_height, half_depth, source, detector, exit_point );
  BOOST_CHECK_SMALL( fabs(dist_in_shape - 1.0), 1.0E-9*(std::max)(1.0,dist_in_shape) );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - -1.0), 1.0E-9*(std::max)(1.0,fabs(exit_point[0])) );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - 0.0), 1.0E-9*(std::max)(1.0,fabs(exit_point[1])) );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - 0.0), 1.0E-9*(std::max)(half_depth,fabs(exit_point[2])) );
  
  
  half_width = 1.0; half_height = 1.0; half_depth = 1.0;
  source[0] = 0.0; source[1] = 0.0; source[2] = 0.0;
  detector[0] = 0.0; detector[1] = 2.0; detector[2] = 0.0;
  dist_in_shape = rectangle_exit_location( half_width, half_height, half_depth, source, detector, exit_point );
  BOOST_CHECK_SMALL( fabs(dist_in_shape - 1.0), 1.0E-9*(std::max)(1.0,dist_in_shape) );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - 0.0), 1.0E-9*(std::max)(1.0,fabs(exit_point[0])) );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - 1.0), 1.0E-9*(std::max)(1.0,fabs(exit_point[1])) );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - 0.0), 1.0E-9*(std::max)(half_depth,fabs(exit_point[2])) );
  
  half_width = 1.0; half_height = 1.0; half_depth = 1.0;
  source[0] = 0.0; source[1] = 0.0; source[2] = 0.0;
  detector[0] = 0.0; detector[1] = -2.0; detector[2] = 0.0;
  dist_in_shape = rectangle_exit_location( half_width, half_height, half_depth, source, detector, exit_point );
  BOOST_CHECK_SMALL( fabs(dist_in_shape - 1.0), 1.0E-9*(std::max)(1.0,dist_in_shape) );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - 0.0), 1.0E-9*(std::max)(1.0,fabs(exit_point[0])) );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - -1.0), 1.0E-9*(std::max)(1.0,fabs(exit_point[1])) );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - 0.0), 1.0E-9*(std::max)(half_depth,fabs(exit_point[2])) );
  
  
  
  half_width = 1.0; half_height = 1.0; half_depth = 1.0;
  source[0] = -1.0; source[1] = 0.5; source[2] = -0.5;
  detector[0] = 3.0; detector[1] = 0.0; detector[2] = 0.0;
  dist_in_shape = rectangle_exit_location( half_width, half_height, half_depth, source, detector, exit_point );
  BOOST_CHECK_SMALL( fabs(dist_in_shape - sqrt(0.25*0.25 + 0.25*0.25 + 2.0*2.0)), 1.0E-9*(std::max)(1.0,dist_in_shape) );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - half_width), 1.0E-9*(std::max)(1.0,fabs(exit_point[0])) );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - 0.25), 1.0E-9*(std::max)(1.0,fabs(exit_point[1])) );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - -0.25), 1.0E-9*(std::max)(1.0,fabs(exit_point[2])) );
  
  
  half_width = 1.0; half_height = 1.0; half_depth = 1.0;
  source[0] = 1.0; source[1] = -1.0; source[2] = -1.0;
  detector[0] = 0.0; detector[1] = 3.0; detector[2] = 0.0;
  dist_in_shape = rectangle_exit_location( half_width, half_height, half_depth, source, detector, exit_point );
  BOOST_CHECK_SMALL( fabs(dist_in_shape - sqrt(0.5*0.5 + 0.5*0.5 + 2.0*2.0)), 1.0E-9*(std::max)(1.0,dist_in_shape) );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - 0.5), 1.0E-9*(std::max)(1.0,fabs(exit_point[0])) );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - 1.0), 1.0E-9*(std::max)(1.0,fabs(exit_point[1])) );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - -0.5), 1.0E-9*(std::max)(1.0,fabs(exit_point[2])) );
  
  
  half_width = 1.0; half_height = 1.0; half_depth = 1.0;
  source[0] = -0.5; source[1] = -0.5; source[2] = 0.5;
  detector[0] = 2.5; detector[1] = 1.0; detector[2] = 1.0;
  dist_in_shape = rectangle_exit_location( half_width, half_height, half_depth, source, detector, exit_point );
  BOOST_CHECK_SMALL( fabs(exit_point[0] - 1.0), 1.0E-9*(std::max)(1.0,fabs(exit_point[0])) );
  BOOST_CHECK_SMALL( fabs(exit_point[1] - 0.25), 1.0E-9*(std::max)(1.0,fabs(exit_point[1])) );
  BOOST_CHECK_SMALL( fabs(exit_point[2] - 0.75), 1.0E-9*(std::max)(1.0,fabs(exit_point[2])) );
  
  
  // Test rectangle_intersections function
  half_width = 1.0; half_height = 1.0; half_depth = 1.0;
  source[0] = -2.0; source[1] = 2.0; source[2] = 0.0;
  detector[0] = 2.0; detector[1] = 2.0; detector[2] = 0.0;
  intersected = rectangle_intersections( half_width, half_height, half_depth,
                                        source, detector, enter_point, exit_point );
  BOOST_CHECK( !intersected );
  
  
  half_width = 1.0; half_height = 1.0; half_depth = 1.0;
  source[0] = -2.0; source[1] = 0.0; source[2] = 0.0;
  detector[0] = 2.0; detector[1] = 0.0; detector[2] = 0.0;
  intersected = rectangle_intersections( half_width, half_height, half_depth,
                                        source, detector, enter_point, exit_point );
  BOOST_CHECK( intersected );
  BOOST_CHECK_EQUAL( enter_point[0], -1.0 );
  BOOST_CHECK_EQUAL( enter_point[1], 0.0 );
  BOOST_CHECK_EQUAL( enter_point[2], 0.0 );
  BOOST_CHECK_EQUAL( exit_point[0], 1.0 );
  BOOST_CHECK_EQUAL( exit_point[1], 0.0 );
  BOOST_CHECK_EQUAL( exit_point[2], 0.0 );
  
  
  
  half_width = 1.0; half_height = 1.0; half_depth = 1.0;
  source[0] = 0.0; source[1] = 0.0; source[2] = -2.0;
  detector[0] = 0.0; detector[1] = 0.0; detector[2] = 2.0;
  intersected = rectangle_intersections( half_width, half_height, half_depth,
                                        source, detector, enter_point, exit_point );
  BOOST_CHECK( intersected );
  BOOST_CHECK_EQUAL( enter_point[0], 0.0 );
  BOOST_CHECK_EQUAL( enter_point[1], 0.0 );
  BOOST_CHECK_EQUAL( enter_point[2], -1.0 );
  BOOST_CHECK_EQUAL( exit_point[0], 0.0 );
  BOOST_CHECK_EQUAL( exit_point[1], 0.0 );
  BOOST_CHECK_EQUAL( exit_point[2], 1.0 );
  
  half_width = 10.0; half_height = 10.0; half_depth = 10.0;
  source[0] = -10; source[1] = 0.0; source[2] = 0.0;
  detector[0] = 0.0; detector[1] = 0.0; detector[2] = 250;
  intersected = rectangle_intersections( half_width, half_height, half_depth,
                                        source, detector, enter_point, exit_point );
  BOOST_CHECK( intersected );
} 


BOOST_AUTO_TEST_CASE( DistributedSrcCalcTests )
{
  set_data_dir();
  
  const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );
  const string materialfile = SpecUtils::append_path( InterSpec::staticDataDirectory(), "MaterialDataBase.txt" );
  
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  BOOST_REQUIRE( MaterialDB::initialized() );

  const std::shared_ptr<const MaterialDB> materialdb = MaterialDB::instance();
  BOOST_REQUIRE( materialdb );

  // The volumetric calculator is templated (double for the display, ceres::Jet for the fit); there
  //  is no longer a separate double-only class.  The integration backend that comes with it is the
  //  adaptive-GL `self_shielding_integration_imp` rather than Cuhre, so the golden below is checked
  //  at the tolerance the two backends agree to, not at Cuhre's own repeatability.
  DistributedSrcCalcT<double> ObjectToIntegrate;

  const double energy = 185.0*PhysicalUnits::keV;
  ObjectToIntegrate.m_geometry = GeometryType::Spherical;
  ObjectToIntegrate.m_materialIndex = 0;
  ObjectToIntegrate.m_attenuateForAir = false;
  ObjectToIntegrate.m_airTransLenCoef = 0.0;
  ObjectToIntegrate.m_isInSituExponential = false;
  ObjectToIntegrate.m_inSituRelaxationLength = 0.0;
  ObjectToIntegrate.m_detector = detector_geom_from_config<double>( GeometryType::Spherical,
                                                                    400.0 * PhysicalUnits::cm,
                                                                    2.0 * PhysicalUnits::cm, 0.0 );

  double sphereRad = 0.0, transLenCoef = 0.0;

  const auto add_shell = [&ObjectToIntegrate]( const double outer_rad, const double coef ){
    DistributedSrcCalcT<double>::ShellInfo shell;
    shell.dims = { outer_rad, 0.0, 0.0 };
    shell.trans_len_coef = coef;
    shell.type = ShellType::Material;
    ObjectToIntegrate.m_shells.push_back( shell );
  };

  std::shared_ptr<const Material> material = materialdb->material( "void" );
  transLenCoef = GammaInteractionCalc::transmition_length_coefficient( material.get(), energy );
  sphereRad += 99.5* PhysicalUnits::cm;
  add_shell( sphereRad, transLenCoef );

  material = materialdb->material( "U" );
  transLenCoef = GammaInteractionCalc::transmition_length_coefficient( material.get(), energy );
  sphereRad += 0.5 * PhysicalUnits::cm;
  add_shell( sphereRad, transLenCoef );
  ObjectToIntegrate.m_materialIndex = ObjectToIntegrate.m_shells.size() - 1;

  material = materialdb->material( "Fe" );
  transLenCoef = GammaInteractionCalc::transmition_length_coefficient( material.get(), energy );
  sphereRad += 0.5 * PhysicalUnits::cm;
  add_shell( sphereRad, transLenCoef );

  BOOST_REQUIRE_NO_THROW( self_shielding_integration_imp<double>( ObjectToIntegrate, 1.0E-5, 5000000 ) );

  BOOST_CHECK_GT( ObjectToIntegrate.m_num_evals, 0u );
  BOOST_CHECK_MESSAGE( ObjectToIntegrate.m_est_rel_error < 1.0E-3,
                       "Integration did not converge: est_rel_error="
                       << ObjectToIntegrate.m_est_rel_error );

  // Golden from the pre-existing Cuhre-based version of this test.
  BOOST_CHECK_CLOSE( ObjectToIntegrate.integral, 2.8626, 0.5 );
}//BOOST_AUTO_TEST_CASE( DistributedSrcCalcTests )


/** Tests #MassAttenuation::mass_atten_coef_frac_an - the C1-continuous
 fractional-atomic-number attenuation coefficient used (via
 massAttenuationCoefficientFracAN and RelActCalc::get_atten_coef_for_an) by
 generic-shielding transmission, and by auto-differentiated fits of atomic
 number.
 */
BOOST_AUTO_TEST_CASE( FracAtomicNumberAttenuationCoef )
{
  set_data_dir();

  const double test_energies[] = { 59.5, 185.7, 661.7, 2614.5 };  //keV

  // 1) Must reproduce the element values exactly at integer atomic number
  for( const double energy : test_energies )
  {
    for( const int an : { 1, 13, 26, 53, 74, 92, 98 } )
    {
      const double frac_mu = MassAttenuation::mass_atten_coef_frac_an<double>( an, energy );
      const double elem_mu = MassAttenuation::massAttenuationCoefficientElement( an, energy );
      BOOST_CHECK_CLOSE( frac_mu, elem_mu, 1.0E-10 );  //exact, up to double rounding of exp(log(mu))
    }
  }//for( loop over energies )

  // 2) Value and derivative continuity across integer atomic numbers.
  //    (the previous linear interpolation had a discontinuous derivative here)
  const double delta = 1.0E-4;
  for( const double energy : test_energies )
  {
    for( const double an : { 26.0, 74.0 } )
    {
      const double mu_below = MassAttenuation::mass_atten_coef_frac_an<double>( an - delta, energy );
      const double mu_at = MassAttenuation::mass_atten_coef_frac_an<double>( an, energy );
      const double mu_above = MassAttenuation::mass_atten_coef_frac_an<double>( an + delta, energy );

      BOOST_CHECK_CLOSE( mu_below, mu_at, 0.1 );
      BOOST_CHECK_CLOSE( mu_above, mu_at, 0.1 );

      const double slope_below = (mu_at - mu_below) / delta;
      const double slope_above = (mu_above - mu_at) / delta;
      BOOST_CHECK_MESSAGE( fabs(slope_above - slope_below) <= 0.01*std::max(fabs(slope_above),fabs(slope_below)),
                           "Derivative discontinuity at AN=" << an << ", E=" << energy
                           << " keV: slope below=" << slope_below << ", above=" << slope_above );
    }
  }//for( loop over energies )

  // 3) ceres::Jet derivative must match a numeric derivative of the double path,
  //    including exactly at an integer atomic number (a knot of the interpolation)
  using Jet1 = ceres::Jet<double,1>;
  const double diff_step = 1.0E-5;
  for( const double energy : { 59.5, 661.7 } )
  {
    for( const double an : { 25.5, 26.0, 73.2 } )
    {
      const Jet1 an_jet( an, 0 );
      const Jet1 mu_jet = MassAttenuation::mass_atten_coef_frac_an( an_jet, energy );

      const double mu_val = MassAttenuation::mass_atten_coef_frac_an<double>( an, energy );
      const double mu_plus = MassAttenuation::mass_atten_coef_frac_an<double>( an + diff_step, energy );
      const double mu_minus = MassAttenuation::mass_atten_coef_frac_an<double>( an - diff_step, energy );
      const double numeric_deriv = (mu_plus - mu_minus) / (2.0*diff_step);

      BOOST_CHECK_CLOSE( mu_jet.a, mu_val, 1.0E-9 );
      BOOST_CHECK_MESSAGE( fabs(mu_jet.v[0] - numeric_deriv) <= 1.0E-4*fabs(numeric_deriv),
                           "Jet derivative (" << mu_jet.v[0] << ") doesnt match numeric ("
                           << numeric_deriv << ") at AN=" << an << ", E=" << energy << " keV" );
    }

    // Exactly on the [1,98] bounds (where Ceres parks a bounded AN) the derivative must stay live,
    //  matching a one-sided numeric derivative taken inside the range.
    for( const double an : { 1.0, 98.0 } )
    {
      const Jet1 mu_jet = MassAttenuation::mass_atten_coef_frac_an( Jet1(an, 0), energy );
      const double step = (an < 50.0) ? diff_step : -diff_step;
      const double numeric_deriv = (MassAttenuation::mass_atten_coef_frac_an<double>( an + step, energy )
                                    - MassAttenuation::mass_atten_coef_frac_an<double>( an, energy )) / step;
      BOOST_CHECK_MESSAGE( fabs(mu_jet.v[0] - numeric_deriv) <= 1.0E-3*fabs(numeric_deriv),
                           "Jet derivative on bound (" << mu_jet.v[0] << ") doesnt match one-sided numeric ("
                           << numeric_deriv << ") at AN=" << an << ", E=" << energy << " keV" );
    }
  }//for( loop over energies )
}//BOOST_AUTO_TEST_CASE( FracAtomicNumberAttenuationCoef )


/** Pins MassAttenuation's contract: energies outside the 10 keV - 20 MeV data range are clamped to
 it (not thrown, and not zero), invalid inputs throw, the total is exactly the sum of its
 (non-Rayleigh) processes, and absorption edges are sharp at their true energies.
 */
BOOST_AUTO_TEST_CASE( MassAttenuationContract )
{
  set_data_dir();

  using MassAttenuation::GammaEmProcces;
  const double kev = PhysicalUnits::keV;
  const double lo = MassAttenuation::sm_min_xs_energy_keV * kev;
  const double hi = MassAttenuation::sm_max_xs_energy_keV * kev;

  for( const int z : { 1, 8, 26, 82, 92, 98 } )
  {
    const double mu_lo = MassAttenuation::massAttenuationCoefficientElement( z, lo );
    const double mu_hi = MassAttenuation::massAttenuationCoefficientElement( z, hi );
    BOOST_CHECK( (mu_lo > 0.0) && (mu_hi > 0.0) );

    for( const double e : { 5.0*kev, 0.0, -1.0*kev } )
      BOOST_CHECK_EQUAL( MassAttenuation::massAttenuationCoefficientElement( z, e ), mu_lo );
    BOOST_CHECK_EQUAL( MassAttenuation::massAttenuationCoefficientElement( z, 50.0*hi ), mu_hi );

    for( const double e : { 15.0, 59.5, 661.7, 2614.5, 15000.0 } )
    {
      const double total = MassAttenuation::massAttenuationCoefficientElement( z, e*kev );
      const double sum = MassAttenuation::massAttenuationCoefficientElement( z, e*kev, GammaEmProcces::ComptonScatter )
                       + MassAttenuation::massAttenuationCoefficientElement( z, e*kev, GammaEmProcces::PhotoElectric )
                       + MassAttenuation::massAttenuationCoefficientElement( z, e*kev, GammaEmProcces::PairProduction );
      BOOST_CHECK_CLOSE( total, sum, 1.0E-10 );
    }
  }//for( loop over atomic numbers )

  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  BOOST_CHECK_THROW( MassAttenuation::massAttenuationCoefficientElement( 0, 100.0*kev ), std::runtime_error );
  BOOST_CHECK_THROW( MassAttenuation::massAttenuationCoefficientElement( 99, 100.0*kev ), std::runtime_error );
  BOOST_CHECK_THROW( MassAttenuation::massAttenuationCoefficientElement( 26, nan ), std::runtime_error );
  BOOST_CHECK_THROW( MassAttenuation::massAttenuationCoefficientElement( 26, inf ), std::runtime_error );
  BOOST_CHECK_THROW( MassAttenuation::massAttenuationCoefficientElement( 26, 100.0*kev,
                                                         GammaEmProcces::NumGammaEmProcces ), std::runtime_error );
  BOOST_CHECK_THROW( MassAttenuation::massAttenuationCoefficientFracAN( nan, 100.0*kev ), std::runtime_error );

  // Pair production only above threshold
  BOOST_CHECK_EQUAL( MassAttenuation::massAttenuationCoefficientElement( 82, 1000.0*kev,
                                                                GammaEmProcces::PairProduction ), 0.0 );
  BOOST_CHECK_GT( MassAttenuation::massAttenuationCoefficientElement( 82, 1100.0*kev,
                                                                GammaEmProcces::PairProduction ), 0.0 );

  // K edges sit at their EADL energies (Pb 88.0 keV, U 115.6 keV), not smeared above them
  const double pb_below = MassAttenuation::massAttenuationCoefficientElement( 82, 87.9*kev );
  const double pb_above = MassAttenuation::massAttenuationCoefficientElement( 82, 88.1*kev );
  BOOST_CHECK_GT( pb_above, 3.0*pb_below );
  const double u_below = MassAttenuation::massAttenuationCoefficientElement( 92, 115.5*kev );
  const double u_above = MassAttenuation::massAttenuationCoefficientElement( 92, 115.7*kev );
  BOOST_CHECK_GT( u_above, 3.0*u_below );
}//BOOST_AUTO_TEST_CASE( MassAttenuationContract )


namespace
{
  /** Sets up a `CylinderEndOn` distributed source: a U cylinder of the given dimensions, optionally
   wrapped in an Fe shell of thickness `shell_thickness` (pass <= 0 for no shell).

   The source material is always the inner-most shell, e.g. `m_materialIndex` is 0.
   */
  DistributedSrcCalcT<double> make_end_on_cylinder( const double energy, const double radius,
                                          const double half_length, const double shell_thickness,
                                          const double obs_dist )
  {
    const std::shared_ptr<const MaterialDB> materialdb = MaterialDB::instance();
    BOOST_REQUIRE( materialdb );

    DistributedSrcCalcT<double> calc;
    calc.m_geometry = GeometryType::CylinderEndOn;
    calc.m_materialIndex = 0;
    calc.m_attenuateForAir = false;
    calc.m_airTransLenCoef = 0.0;
    calc.m_isInSituExponential = false;
    calc.m_inSituRelaxationLength = 0.0;
    calc.m_detector = detector_geom_from_config<double>( GeometryType::CylinderEndOn, obs_dist,
                                                         2.0 * PhysicalUnits::cm, 0.0 );
    calc.m_energy = energy;
    calc.m_nuclide = nullptr;
    calc.m_srcVolumetricActivity = 1.0;
    calc.integral = 0.0;

    const auto add_shell = [&calc]( const double rad, const double half_len, const double coef ){
      DistributedSrcCalcT<double>::ShellInfo shell;
      shell.dims = { rad, half_len, 0.0 };
      shell.trans_len_coef = coef;
      shell.type = ShellType::Material;
      calc.m_shells.push_back( shell );
    };

    const std::shared_ptr<const Material> uranium = materialdb->material( "U" );
    BOOST_REQUIRE( uranium );
    const double u_coef = GammaInteractionCalc::transmition_length_coefficient( uranium.get(), energy );
    add_shell( radius, half_length, u_coef );

    if( shell_thickness > 0.0 )
    {
      const std::shared_ptr<const Material> iron = materialdb->material( "Fe" );
      BOOST_REQUIRE( iron );
      const double fe_coef = GammaInteractionCalc::transmition_length_coefficient( iron.get(), energy );
      add_shell( radius + shell_thickness, half_length + shell_thickness, fe_coef );
    }//if( shell_thickness > 0.0 )

    return calc;
  }//make_end_on_cylinder(...)


  /** Integrates a cylindrical distributed source with the production (adaptive-GL) backend. */
  double integrate_cylindrical( DistributedSrcCalcT<double> calc, const int /*ndim*/ )
  {
    self_shielding_integration_imp<double>( calc, 1.0E-6, 5000000 );
    return calc.integral;
  }//integrate_cylindrical(...)
}//namespace


// NOTE: `CylinderEndOnSingleVsGeneralIntegrand` lived here.  It compared the single-shell end-on
//  fast path `eval_single_cyl_end_on` against the general `eval_cylinder` and found them equal to
//  1e-9 everywhere - including the near-field/contact geometries that commit a446b095 claimed were
//  broken.  Both evaluators shared the same centre-ray model, which is what actually limited them.
//  The fast path is now deleted: it had no per-ray extended-source kernel, so single-shell bare
//  cylinders silently kept the centre-ray attenuation while every other geometry got the per-ray
//  one.  `eval_cylinder` covers the case, and VolumetricNearFieldVsTruth is what guards it now.


/** The Rayleigh DEFLECTION term of the FEP survival-removal coefficient (2026-09-04).

 With no thickness the coefficient must be exactly what it was; with the thickness of a 0.5 cm Fe
 layer at 60 keV it must add the ~9%-of-the-peak loss measured against Monte-Carlo truth
 (mu_Rayleigh * h, h = 0.25 at 4.4 non-Rayleigh mfp), and be negligible where Rayleigh is.
 */
BOOST_AUTO_TEST_CASE( FepSurvivalRemovalRayleighTerm )
{
  set_data_dir();
  const std::shared_ptr<const MaterialDB> materialdb = MaterialDB::instance();
  BOOST_REQUIRE( materialdb );
  const std::shared_ptr<const Material> iron = materialdb->material( "Fe" );
  BOOST_REQUIRE( iron );

  const double cm = PhysicalUnits::cm;
  const double t = 0.5 * cm;

  for( const float energy : { 60.0f, 88.0f, 122.0f, 1332.5f } )
  {
    const double mu_total = transmition_length_coefficient( iron.get(), energy );
    const double no_thick = fep_survival_removal_coefficient( iron.get(), energy, 0.75 );
    const double zero_thick = fep_survival_removal_coefficient( iron.get(), energy, 0.75, 0.0 );
    BOOST_CHECK_EQUAL( no_thick, zero_thick );
    BOOST_CHECK_EQUAL( fep_survival_removal_coefficient( iron.get(), energy, 0.0, 0.0 ), mu_total );

    const double with_thick = fep_survival_removal_coefficient( iron.get(), energy, 0.75, t );
    // The Rayleigh term only ever ADDS removal, and only for a real thickness.
    BOOST_CHECK_GT( with_thick, no_thick );
    BOOST_CHECK_LT( with_thick, mu_total * 1.15 );

    const double extra_trans = std::exp( -(with_thick - no_thick) * t );
    BOOST_TEST_MESSAGE( "Fe 0.5 cm @" << energy << " keV: Rayleigh-deflection survival factor "
                        << extra_trans );
    if( energy < 61.0f )
      BOOST_CHECK_CLOSE( extra_trans, 0.91, 1.5 );           // 9% of the peak, +-1.4 points
    else if( energy < 90.0f )
      BOOST_CHECK_CLOSE( extra_trans, 0.977, 1.0 );          // 2.3%
    else if( energy < 123.0f )
      BOOST_CHECK_CLOSE( extra_trans, 0.992, 0.6 );          // 0.8%
    else
      BOOST_CHECK_GT( extra_trans, 0.999 );                  // Rayleigh is 0.05% of mu here
  }//for( energies )
}//BOOST_AUTO_TEST_CASE( FepSurvivalRemovalRayleighTerm )


BOOST_AUTO_TEST_CASE( CylinderEndOnMultiShellTransport )
{
  // A multi-layer end-on cylinder routes to `eval_cylinder`, which is where the toward/away pick
  //  mattered.  A thin outer shell must attenuate by (essentially) exp(-mu*thickness); previously
  //  rays were charged the full stack length instead, biasing these integrals low by 3-36%.
  set_data_dir();

  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  BOOST_REQUIRE( MaterialDB::initialized() );

  const std::shared_ptr<const MaterialDB> materialdb = MaterialDB::instance();
  BOOST_REQUIRE( materialdb );
  const std::shared_ptr<const Material> iron = materialdb->material( "Fe" );
  BOOST_REQUIRE( iron );

  const double radius = 2.0 * PhysicalUnits::cm;
  const double half_length = 0.15 * PhysicalUnits::cm;
  const double obs_dist = 100.0 * PhysicalUnits::cm;

  // The rays are near-normal to the end cap (radius/obs_dist ~ 0.02), so the path through the shell
  //  is its thickness to within ~0.02%; allow a bit of slop on top of the integration accuracy.
  const double max_obliquity = sqrt( 1.0 + (radius/(obs_dist - half_length))*(radius/(obs_dist - half_length)) );

  for( const double energy : { 60.0*PhysicalUnits::keV, 2614.0*PhysicalUnits::keV } )
  {
    const double fe_coef = GammaInteractionCalc::transmition_length_coefficient( iron.get(), energy );

    const DistributedSrcCalcT<double> bare = make_end_on_cylinder( energy, radius, half_length, -1.0, obs_dist );
    const double bare_integral = integrate_cylindrical( bare, 2 );
    BOOST_REQUIRE_GT( bare_integral, 0.0 );

    double prev_ratio = 1.0;

    for( const double thickness : { 1.0E-4, 1.0E-2, 0.1, 0.5 } )  //cm; first is 1 micron
    {
      const double shell_thickness = thickness * PhysicalUnits::cm;
      const DistributedSrcCalcT<double> shielded = make_end_on_cylinder( energy, radius, half_length,
                                                              shell_thickness, obs_dist );
      const double shielded_integral = integrate_cylindrical( shielded, 2 );
      const double ratio = shielded_integral / bare_integral;

      const double expected_hi = exp( -fe_coef * shell_thickness );
      const double expected_lo = exp( -fe_coef * shell_thickness * max_obliquity );

      BOOST_CHECK_MESSAGE( (ratio <= (1.0 + 1.0E-6)) && (ratio >= (expected_lo - 1.0E-3)),
        "Fe shell of " << thickness << " cm at " << energy/PhysicalUnits::keV << " keV attenuated by "
        << ratio << ", but expected within [" << expected_lo << ", " << expected_hi << "]" );

      // The shell is the only difference between the two integrals, so their ratio is just the
      //  (near-normal-incidence) slab attenuation through it.
      BOOST_CHECK_CLOSE( ratio, expected_hi, 0.1 );

      BOOST_CHECK_LE( ratio, prev_ratio + 1.0E-9 );  //more shielding can only attenuate more
      prev_ratio = ratio;
    }//for( loop over shell thickness )
  }//for( loop over energy )
}//BOOST_AUTO_TEST_CASE( CylinderEndOnMultiShellTransport )


BOOST_AUTO_TEST_CASE( CylinderEndOnHollowCoreRayPath )
{
  // `eval_cylinder` walks the shells inside the source shell from source points outside them.  Off
  //  the axis, from beside an inner core, rays to the detector can cross the core's corner, which the
  //  old position-angle "miss" test skipped.  The flat-disk path (no detector response) aims its ray
  //  at the detector point itself, where that test went wrong; the per-ray response kernel aims far
  //  along each ray, where it did not.  Evaluated at a source point, the integrand with an iron core
  //  over that with a core of the shell's own material is exp(-(mu_core - mu_shell)*chord): the
  //  detector factor and every other path cancel, leaving the core chord, from the reference.
  const double cm = PhysicalUnits::cm;
  const double core_rad = 2.0*cm, core_half_len = 3.0*cm;
  const double outer_rad = 4.0*cm, outer_half_len = 4.0*cm;
  const double det_dist = 6.0*cm;
  const double mu_shell = 0.2/cm, mu_core = 2.0/cm;

  size_t num_checked = 0, num_cross_core = 0, num_bad = 0;

  for( const double offset : { 0.0, 0.5*cm, 1.5*cm } )
  {
    const auto make_calc = [&]( const double core_coef ){
      DistributedSrcCalcT<double> calc;
      calc.m_geometry = GeometryType::CylinderEndOn;
      calc.m_materialIndex = 1;
      calc.m_attenuateForAir = false;
      calc.m_airTransLenCoef = 0.0;
      calc.m_isInSituExponential = false;
      calc.m_inSituRelaxationLength = 0.0;
      calc.m_detector = detector_geom_from_config<double>( GeometryType::CylinderEndOn, det_dist,
                                                           2.0*cm, 0.0, offset );
      calc.m_energy = 100.0*PhysicalUnits::keV;
      calc.m_nuclide = nullptr;
      calc.m_srcVolumetricActivity = 1.0;

      DistributedSrcCalcT<double>::ShellInfo core, shell;
      core.dims = { core_rad, core_half_len, 0.0 };
      core.trans_len_coef = core_coef;
      core.type = ShellType::Material;
      shell.dims = { outer_rad, outer_half_len, 0.0 };
      shell.trans_len_coef = mu_shell;
      shell.type = ShellType::Material;
      calc.m_shells = { core, shell };
      calc.finalize_shell_coefficients();   //what the integration entry points do before evaluating
      return calc;
    };//make_calc lambda

    const DistributedSrcCalcT<double> with_core = make_calc( mu_core );
    const DistributedSrcCalcT<double> without_core = make_calc( mu_shell );
    const double det_pos[3] = { with_core.m_detector.position[0], with_core.m_detector.position[1],
                                with_core.m_detector.position[2] };

    // Source points on a grid over the shell, skipping the core (where there is no source)
    for( int ir = 0; ir < 10; ++ir )
    {
      for( int itheta = 0; itheta < 24; ++itheta )
      {
        for( int iz = 0; iz < 20; ++iz )
        {
          const double xx[3] = { (ir + 0.5)/10.0, (itheta + 0.5)/24.0, (iz + 0.5)/20.0 };
          const double r = xx[0]*outer_rad;
          const double theta = 2.0*PhysicalUnits::pi*xx[1];
          const double z = 2.0*outer_half_len*(xx[2] - 0.5);
          if( (r < core_rad) && (fabs(z) < core_half_len) )
            continue;

          const double src[3] = { r*cos(theta), r*sin(theta), z };
          double pt[3];
          const double chord = GeomRef::reference_cyl_segment( core_rad, core_half_len, src, det_pos, true, 0.0, pt )
                               - GeomRef::reference_cyl_segment( core_rad, core_half_len, src, det_pos, false, 0.0, pt );

          const double ratio = with_core.eval_cylinder( xx, 3 ) / without_core.eval_cylinder( xx, 3 );
          const double expected = exp( -(mu_core - mu_shell)*chord );

          ++num_checked;
          num_cross_core += (chord > 0.0);
          if( fabs(ratio/expected - 1.0) > 1.0E-9 )
          {
            ++num_bad;
            if( num_bad <= 5 )
              BOOST_ERROR( "Offset " << offset/cm << " cm, source {" << src[0]/cm << "," << src[1]/cm
                           << "," << src[2]/cm << "} cm: core transmission " << ratio << ", expected "
                           << expected << " (a " << chord/cm << " cm chord)" );
          }
        }//for( iz )
      }//for( itheta )
    }//for( ir )
  }//for( offset )

  BOOST_TEST_MESSAGE( "CylinderEndOnHollowCoreRayPath: " << num_checked << " source points, "
                      << num_cross_core << " with rays through the core, " << num_bad << " wrong" );
  BOOST_CHECK_GT( num_cross_core, 0 );
  BOOST_CHECK_EQUAL( num_bad, 0 );
}//BOOST_AUTO_TEST_CASE( CylinderEndOnHollowCoreRayPath )


/** The detector face centre's closest approach to an assembly (the cascade-summing gates' estimate),
 for every geometry and off-axis placements.
 */
BOOST_AUTO_TEST_CASE( DetectorFaceClearance )
{
  const double cm = PhysicalUnits::cm;
  const double eps = 1.0E-9 * cm;

  // Sphere: |face| - R, on or off axis.
  {
    const double dims[3] = { 5.0*cm, 0.0, 0.0 };
    BOOST_CHECK_SMALL( detector_face_clearance( GeometryType::Spherical, dims, 15.0*cm, 0.0, 0.0 ) - 10.0*cm, eps );
    BOOST_CHECK_SMALL( detector_face_clearance( GeometryType::Spherical, dims, 3.0*cm, 4.0*cm, 0.0 ) - 0.0, eps );
    BOOST_CHECK_LT( detector_face_clearance( GeometryType::Spherical, dims, 3.0*cm, 0.0, 0.0 ), 0.0 );
  }

  // End-on cylinder, radius 5 cm, half-length 20 cm.
  {
    const double dims[3] = { 5.0*cm, 20.0*cm, 0.0 };
    const GeometryType g = GeometryType::CylinderEndOn;

    // On axis: the old test exactly - distance less half-length.
    BOOST_CHECK_SMALL( detector_face_clearance( g, dims, 25.0*cm, 0.0, 0.0 ) - 5.0*cm, eps );
    BOOST_CHECK_LT( detector_face_clearance( g, dims, 15.0*cm, 0.0, 0.0 ), 0.0 );

    // Beside the cylinder (face 10 cm off axis, 15 cm along it): outside, 5 cm from its side.
    BOOST_CHECK_SMALL( detector_face_clearance( g, dims, 15.0*cm, 10.0*cm, 0.0 ) - 5.0*cm, eps );

    // Off the corner: the distance to the rim.
    BOOST_CHECK_SMALL( detector_face_clearance( g, dims, 23.0*cm, 9.0*cm, 0.0 ) - 5.0*cm, eps );
  }

  // Side-on cylinder: the detector is along +x, the cylinder axis along z.
  {
    const double dims[3] = { 5.0*cm, 20.0*cm, 0.0 };
    const GeometryType g = GeometryType::CylinderSideOn;
    BOOST_CHECK_SMALL( detector_face_clearance( g, dims, 15.0*cm, 0.0, 0.0 ) - 10.0*cm, eps );
    BOOST_CHECK_LT( detector_face_clearance( g, dims, 4.0*cm, 0.0, 0.0 ), 0.0 );
  }

  // Box, half-extents (50, 50, 20) cm: the detector face 15 cm out along z and 15 cm across is
  //  INSIDE it.
  {
    const double dims[3] = { 50.0*cm, 50.0*cm, 20.0*cm };
    const GeometryType g = GeometryType::Rectangular;
    BOOST_CHECK_LT( detector_face_clearance( g, dims, 15.0*cm, 15.0*cm, 0.0 ), 0.0 );
    BOOST_CHECK_SMALL( detector_face_clearance( g, dims, 25.0*cm, 0.0, 0.0 ) - 5.0*cm, eps );
    BOOST_CHECK_SMALL( detector_face_clearance( g, dims, 23.0*cm, 54.0*cm, 0.0 ) - 5.0*cm, eps );
  }
}//BOOST_AUTO_TEST_CASE( DetectorFaceClearance )


/** Whether an assembly stays in front of the detector-face plane - the test the activity fit refuses
 a shell on, whatever the offsets, since nothing beside the detector is modelled.  The old test
 compared the extent along the axis with the offset-aware distance instead, which accepted the
 off-axis cases below.
 */
BOOST_AUTO_TEST_CASE( DetectorFacePlaneClearance )
{
  const double cm = PhysicalUnits::cm;
  const double eps = 1.0E-9 * cm;

  // Each geometry's extent along the detector axis: sphere and side-on cylinder radius, end-on
  //  cylinder half-length, box half-depth.
  {
    const double dims[3] = { 5.0*cm, 20.0*cm, 8.0*cm };
    BOOST_CHECK_SMALL( detector_face_plane_clearance( GeometryType::Spherical, dims, 15.0*cm ) - 10.0*cm, eps );
    BOOST_CHECK_SMALL( detector_face_plane_clearance( GeometryType::CylinderSideOn, dims, 15.0*cm ) - 10.0*cm, eps );
    BOOST_CHECK_SMALL( detector_face_plane_clearance( GeometryType::CylinderEndOn, dims, 15.0*cm ) + 5.0*cm, eps );
    BOOST_CHECK_SMALL( detector_face_plane_clearance( GeometryType::Rectangular, dims, 15.0*cm ) - 7.0*cm, eps );
  }

  // On axis it agrees in sign with the face centre's clearance, for every geometry.
  for( const GeometryType g : { GeometryType::Spherical, GeometryType::CylinderEndOn,
                                GeometryType::CylinderSideOn, GeometryType::Rectangular } )
  {
    const double dims[3] = { 5.0*cm, 20.0*cm, 8.0*cm };
    for( const double dist : { 3.0*cm, 6.0*cm, 10.0*cm, 25.0*cm } )
    {
      const bool plane_ok = (detector_face_plane_clearance( g, dims, dist ) >= 0.0);
      const bool centre_ok = (detector_face_clearance( g, dims, dist, 0.0, 0.0 ) >= 0.0);
      BOOST_CHECK_MESSAGE( plane_ok == centre_ok, "geometry " << static_cast<int>(g) << " at "
                           << dist/cm << " cm: plane " << plane_ok << " vs centre " << centre_ok );
    }
  }

  // Beside the detector: clear of the face centre, but reaching past the face plane - refused.
  {
    // End-on cylinder r 5, half-length 20, face 15 cm along and 10 cm across: 5 cm past the plane.
    const double cyl[3] = { 5.0*cm, 20.0*cm, 0.0 };
    BOOST_CHECK_GT( detector_face_clearance( GeometryType::CylinderEndOn, cyl, 15.0*cm, 10.0*cm, 0.0 ), 0.0 );
    BOOST_CHECK_SMALL( detector_face_plane_clearance( GeometryType::CylinderEndOn, cyl, 15.0*cm ) + 5.0*cm, eps );

    // Sphere r 18, 15 cm along and 10 cm across: the face centre is just outside it (18.03 cm from
    //  its centre), but the detector body behind the face is inside it.
    const double sph[3] = { 18.0*cm, 0.0, 0.0 };
    BOOST_CHECK_GT( detector_face_clearance( GeometryType::Spherical, sph, 15.0*cm, 10.0*cm, 0.0 ), 0.0 );
    BOOST_CHECK_SMALL( detector_face_plane_clearance( GeometryType::Spherical, sph, 15.0*cm ) + 3.0*cm, eps );
  }
}//BOOST_AUTO_TEST_CASE( DetectorFacePlaneClearance )



/** The detector enclosure as a fit places it, and the clearance of sources in front, beside and
 behind it. */
BOOST_AUTO_TEST_CASE( DetectorEnclosureClearance )
{
  const double cm = PhysicalUnits::cm;
  const double eps = 1.0E-6 * cm;

  // A 3"x3" NaI in a 0.5 mm Al can, with a 1 cm back plate.
  ceelo::GeometryDescriptor gd;
  gd.set_dimensions( ceelo::CylinderDims{ 3.81, 7.62 } );
  gd.materials = { ceelo::MaterialSpec::from( ceelo::make_NaI() ),
                   ceelo::MaterialSpec::from( ceelo::make_Aluminum() ) };
  gd.crystal_material_index = 0;
  ceelo::LayerSpec can;
  can.material_index = 1;
  can.front_thickness_cm = 0.05;
  can.side_thickness_cm = 0.05;
  can.z_end_cm = 7.62;
  gd.layers.push_back( can );
  gd.set_layer_back_thickness_cm( 0, 1.0 );
  const double R = 3.86, back = 7.62 + 1.0;   // outer radius; back face behind the crystal face

  // In front, on axis: the face plane is `distance` from the source centre.
  const double sph[3] = { 5.0*cm, 0.0, 0.0 };
  BOOST_CHECK_SMALL( detector_enclosure_clearance( gd, GeometryType::Spherical, sph, 10.0*cm, 0.0, 0.0 )
                     - 5.0*cm, eps );
  BOOST_CHECK_SMALL( detector_enclosure_clearance( gd, GeometryType::Spherical, nullptr, 10.0*cm, 0.0, 0.0 )
                     - 10.0*cm, eps );

  // Beside: an end-on cylinder centred on the face plane, 8 cm off the detector axis.
  const double cyl[3] = { 2.0*cm, 10.0*cm, 0.0 };
  BOOST_CHECK_SMALL( detector_enclosure_clearance( gd, GeometryType::CylinderEndOn, cyl, 0.0, 8.0*cm, 0.0 )
                     - (8.0 - 2.0 - R)*cm, eps );
  // ...and overlapping it when only 5 cm off.
  BOOST_CHECK_SMALL( detector_enclosure_clearance( gd, GeometryType::CylinderEndOn, cyl, 0.0, 5.0*cm, 0.0 ), eps );

  // Behind, on axis: a point 20 cm behind the face plane is (20 - 0.05 - back) from the back plate.
  BOOST_CHECK_SMALL( detector_enclosure_clearance( gd, GeometryType::Spherical, nullptr, -20.0*cm, 0.0, 0.0 )
                     - (20.0 - 0.05 - back)*cm, eps );

  // Side-on geometry puts the detector along +x; a point source beside it, 6 cm off in y.
  BOOST_CHECK_SMALL( detector_enclosure_clearance( gd, GeometryType::CylinderSideOn, nullptr, -2.0*cm, 6.0*cm, 0.0 )
                     - (6.0 - R)*cm, eps );
}//BOOST_AUTO_TEST_CASE( DetectorEnclosureClearance )
