// __BEGIN_LICENSE__
//  Copyright (c) 2006-2026, United States Government as represented by the
//  Administrator of the National Aeronautics and Space Administration. All
//  rights reserved.
//
//  The NASA Vision Workbench is licensed under the Apache License,
//  Version 2.0 (the "License"); you may not use this file except in
//  compliance with the License. You may obtain a copy of the License at
//  http://www.apache.org/licenses/LICENSE-2.0
//
//  Unless required by applicable law or agreed to in writing, software
//  distributed under the License is distributed on an "AS IS" BASIS,
//  WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
//  See the License for the specific language governing permissions and
//  limitations under the License.
// __END_LICENSE__

// Tests for set_srs_string(): how an srs string and a user datum combine.

#include <gtest/gtest_VW.h>
#include <test/Helpers.h>

#include <vw/Cartography/GeoReference.h>
#include <vw/Cartography/Datum.h>
#include <vw/Core/Exception.h>

#include <gdal_priv.h>

#include <string>

namespace {

// Set the srs string with an optional user datum. An empty datum name means
// no user datum.
vw::GeoReference setSrs(std::string const& srs, std::string const& datum_name) {
  vw::GeoReference georef;
  bool have_user_datum = !datum_name.empty();
  vw::Datum user_datum;
  if (have_user_datum)
    user_datum.set_well_known_datum(datum_name);
  vw::set_srs_string(srs, have_user_datum, user_datum, georef);
  return georef;
}

// The georef datum must have exactly these axes
void expectAxes(vw::GeoReference const& georef, double a, double b) {
  EXPECT_NEAR(georef.datum().semi_major_axis(), a, 1e-6);
  EXPECT_NEAR(georef.datum().semi_minor_axis(), b, 1e-6);
}

// The axes stored in the WKT must agree with the datum
void expectWktAxes(vw::GeoReference const& georef, double a, double b) {
  OGRSpatialReference ref;
  ASSERT_EQ(ref.SetFromUserInput(georef.get_wkt().c_str()), OGRERR_NONE);
  EXPECT_NEAR(ref.GetSemiMajor(), a, 1e-6);
  EXPECT_NEAR(ref.GetSemiMinor(), b, 1e-6);
}

// UTM zone 12 north puts lon -111, lat 0 at easting 500 km, northing 0
void expectUtm12(vw::GeoReference const& georef) {
  ASSERT_TRUE(georef.is_projected());
  vw::Vector2 pt = georef.lonlat_to_point(vw::Vector2(-111.0, 0.0));
  EXPECT_NEAR(pt[0], 500000.0, 1e-3);
  EXPECT_NEAR(pt[1], 0.0, 1e-3);
}

const double WGS84_A = 6378137.0, WGS84_B = 6356752.314245179;
const double NAD83_B = 6356752.314140356;
const double NAD27_A = 6378206.4, NAD27_B = 6356583.8;
const double MOON_R = 1737400.0, MARS_R = 3396190.0;

}

TEST(SetSrsString, SrsHasDatum) {
  EXPECT_TRUE(vw::srsHasDatum("EPSG:32612"));
  EXPECT_TRUE(vw::srsHasDatum("+proj=utm +zone=12 +datum=NAD83"));
  EXPECT_TRUE(vw::srsHasDatum("+proj=utm +zone=12 +ellps=GRS80"));
  EXPECT_TRUE(vw::srsHasDatum("+proj=stere +lat_0=-90 +R=1737400"));
  EXPECT_TRUE(vw::srsHasDatum("+proj=eqc +a=3396190 +b=3396190"));
  EXPECT_TRUE(vw::srsHasDatum("  +proj=longlat +datum=WGS84  "));
  EXPECT_FALSE(vw::srsHasDatum(""));
  EXPECT_FALSE(vw::srsHasDatum("+proj=utm +zone=12"));
  EXPECT_FALSE(vw::srsHasDatum("  +proj=stere +lat_0=-90 +lon_0=0"));
}

// An EPSG code with a user datum used to crash
TEST(SetSrsString, EpsgWithUserDatum) {
  vw::GeoReference g = setSrs("EPSG:32612", "WGS84");
  expectAxes(g, WGS84_A, WGS84_B);
  expectUtm12(g);

  g = setSrs("EPSG:32612", "NAD83");
  expectAxes(g, WGS84_A, NAD83_B);
  expectWktAxes(g, WGS84_A, NAD83_B);
  expectUtm12(g);
  // The WGS84 name must not stay on a CRS with another datum
  EXPECT_EQ(g.get_wkt().find("WGS 84 / UTM"), std::string::npos);

  g = setSrs("EPSG:32612", "NAD27");
  expectAxes(g, NAD27_A, NAD27_B);
  expectWktAxes(g, NAD27_A, NAD27_B);
  expectUtm12(g);

  g = setSrs("EPSG:32612", "");
  expectAxes(g, WGS84_A, WGS84_B);
  expectUtm12(g);
}

// The user datum overrides the datum in any srs form
TEST(SetSrsString, UserDatumOverrides) {
  std::string utm = "+proj=utm +zone=12 +datum=WGS84 +units=m +no_defs";
  vw::GeoReference g = setSrs(utm, "NAD27");
  expectAxes(g, NAD27_A, NAD27_B);
  expectWktAxes(g, NAD27_A, NAD27_B);
  expectUtm12(g);

  std::string wkt = setSrs("EPSG:32612", "").get_wkt();
  g = setSrs(wkt, "NAD83");
  expectAxes(g, WGS84_A, NAD83_B);
  expectWktAxes(g, WGS84_A, NAD83_B);
  expectUtm12(g);

  // The same datum keeps the CRS name
  g = setSrs(utm, "WGS84");
  expectAxes(g, WGS84_A, WGS84_B);
  expectUtm12(g);
}

// An srs with the same datum as the user one is kept exactly
TEST(SetSrsString, SameDatumKeepsSrs) {
  std::string wkt = setSrs("EPSG:4326", "").get_wkt();
  vw::GeoReference g = setSrs(wkt, "WGS84");
  EXPECT_EQ(g.get_wkt(), wkt);
  EXPECT_EQ(g.get_wkt().find("298.257223563002"), std::string::npos);

  g = setSrs("EPSG:32612", "WGS84");
  EXPECT_NE(g.get_wkt().find("WGS 84 / UTM zone 12N"), std::string::npos);
  expectUtm12(g);

  // A named datum added to a PROJ string keeps its exact definition
  g = setSrs("", "WGS84");
  EXPECT_EQ(g.get_wkt().find("298.257223563002"), std::string::npos);
  EXPECT_NE(g.get_wkt().find("WGS_1984"), std::string::npos);
  expectAxes(g, WGS84_A, WGS84_B);
  g = setSrs("+proj=utm +zone=12", "WGS84");
  EXPECT_EQ(g.get_wkt().find("298.257223563002"), std::string::npos);
  expectUtm12(g);
  g = setSrs("+proj=utm +zone=12", "NAD27");
  expectAxes(g, NAD27_A, NAD27_B);
  expectUtm12(g);
}

// A PROJ string with no ellipsoid takes the known datum, or fails
TEST(SetSrsString, NoDatumInSrs) {
  EXPECT_THROW(setSrs("+proj=utm +zone=12", ""), vw::ArgumentErr);
  EXPECT_THROW(setSrs("+proj=stere +lat_0=-90 +lon_0=0", ""), vw::ArgumentErr);

  vw::GeoReference g = setSrs("+proj=utm +zone=12 +units=m", "NAD83");
  expectAxes(g, WGS84_A, NAD83_B);
  expectWktAxes(g, WGS84_A, NAD83_B);
  expectUtm12(g);

  // Leading spaces must not matter
  g = setSrs("  +proj=utm +zone=12 +units=m", "NAD27");
  expectAxes(g, NAD27_A, NAD27_B);
  expectUtm12(g);

  g = setSrs("+proj=stere +lat_0=-90 +lon_0=0", "D_MOON");
  expectAxes(g, MOON_R, MOON_R);
  expectWktAxes(g, MOON_R, MOON_R);
  EXPECT_TRUE(g.is_projected());

  g = setSrs("+proj=eqc", "D_MARS");
  expectAxes(g, MARS_R, MARS_R);
  expectWktAxes(g, MARS_R, MARS_R);

  g = setSrs("+proj=longlat", "D_MOON");
  expectAxes(g, MOON_R, MOON_R);
  EXPECT_FALSE(g.is_projected());

  // An empty srs with a user datum is longlat on that datum, and fails with none
  g = setSrs("", "D_MARS");
  expectAxes(g, MARS_R, MARS_R);
  EXPECT_FALSE(g.is_projected());
  g = setSrs("  ", "NAD27");
  expectAxes(g, NAD27_A, NAD27_B);
  EXPECT_THROW(setSrs("", ""), vw::ArgumentErr);
  EXPECT_THROW(setSrs("  ", ""), vw::ArgumentErr);
}

// A datum of another planet is a mistake, not an override
TEST(SetSrsString, OtherPlanetFails) {
  EXPECT_THROW(setSrs("+proj=stere +lat_0=-90 +R=1737400", "WGS84"), vw::ArgumentErr);
  EXPECT_THROW(setSrs("EPSG:32612", "D_MOON"), vw::ArgumentErr);
  EXPECT_THROW(setSrs("+proj=eqc +R=3396190", "D_MOON"), vw::ArgumentErr);
}

// A vertical datum is dropped when the ellipsoid changes, kept otherwise
TEST(SetSrsString, CompoundCrs) {
  vw::GeoReference g = setSrs("EPSG:32612+5703", "NAD83");
  expectAxes(g, WGS84_A, NAD83_B);
  expectWktAxes(g, WGS84_A, NAD83_B);
  expectUtm12(g);
  EXPECT_EQ(g.get_wkt().find("COMPD_CS"), std::string::npos);
  EXPECT_EQ(g.get_wkt().find("NAVD88"), std::string::npos);

  g = setSrs("EPSG:32612+5703", "WGS84");
  expectAxes(g, WGS84_A, WGS84_B);
  expectUtm12(g);
}

// Malformed input fails cleanly
TEST(SetSrsString, BadInput) {
  // GDAL parses this as a coordinate operation, not a CRS
  EXPECT_THROW(setSrs("EPSG:32612 +proj=longlat +datum=WGS84", ""), vw::ArgumentErr);
  EXPECT_THROW(setSrs("EPSG:32612 +proj=longlat +datum=WGS84", "WGS84"), vw::ArgumentErr);
  EXPECT_THROW(setSrs("not a projection", ""), vw::ArgumentErr);
}
