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


#include <gtest/gtest_VW.h>

#include <fstream>
#include <sstream>
#include <vw/BundleAdjustment/ControlNetworkLoader.h>

#include <test/Helpers.h>

using namespace vw;
using namespace vw::test;

// Build a control network with a ground control point and verify the point
// count, its type, and its measures. The old GCP-network file loader this once
// exercised was removed. GCP file loading itself is covered by GCPLoad below.
TEST(ControlNetworkLoad, GroundControlPoint) {

  ControlNetwork net("test");
  net.add_image_name("image1");
  net.add_image_name("image2");

  ControlPoint cp(ControlPoint::GroundControlPoint);
  cp.set_position(Vector3(1,2,3));
  cp.add_measure(ControlMeasure(4,5,1,1,0));
  cp.add_measure(ControlMeasure(7,1,2,2,1));
  net.add_control_point(cp);

  ASSERT_EQ(1u, net.size());
  EXPECT_EQ(ControlPoint::GroundControlPoint, net[0].type());
  EXPECT_EQ(2u, net[0].size()); // two measures
}

TEST(GCPLoad, LoadingGCP) {

  ControlNetwork cnet("testing");
  std::vector<std::string> gcp_files;
  vw::Datum datum;

  cnet.add_image_name("170lo.tif");
  cnet.add_image_name("171lo.tif");
  cnet.add_image_name("172lo.tif");
  cnet.add_image_name("173lo.tif");
  cnet.add_image_name("174lo.tif");
  gcp_files.push_back("sample.gcp");

  vw::add_ground_control_points(cnet, gcp_files, datum);
  EXPECT_EQ(27, cnet.size());
}

// Write a small GCP file with the given header lines and two GCP lines.
static void writeTestGcp(std::string const& file, std::string const& header) {
  std::ofstream ofs(file.c_str());
  ofs << header
      << "0 34.592 -116.363 867.130 1 1 10 170lo.tif 2860.82 4706.84 1 1 "
      << "171lo.tif 2960.33 7969.95 1 1\n"
      << "1 34.617 -116.380 746.655 1 1 10 170lo.tif 1375.60 2233.06 1 1 "
      << "171lo.tif 1473.17 5435.80 1 1\n";
}

// The '# sigma_frame:' header line sets the frame of the GCP sigmas. A file
// without it is unspecified and is compatible with any other file.
TEST(GCPLoad, SigmaFrame) {

  std::string frame;
  EXPECT_TRUE(vw::parseGcpSigmaFrame("# sigma_frame: neu", frame));
  EXPECT_EQ("neu", frame);
  EXPECT_TRUE(vw::parseGcpSigmaFrame("#  sigma_frame:  xyz ", frame));
  EXPECT_EQ("xyz", frame);
  EXPECT_FALSE(vw::parseGcpSigmaFrame("# id lat lon height", frame));
  EXPECT_FALSE(vw::parseGcpSigmaFrame("0 34.5 -116.3 867.1 1 1 1", frame));
  EXPECT_THROW(vw::parseGcpSigmaFrame("# sigma_frame: enu", frame), vw::ArgumentErr);
  EXPECT_THROW(vw::parseGcpSigmaFrame("# sigma_frame:", frame), vw::ArgumentErr);

  UnlinkName neu_file("sigma_frame_neu.gcp"), xyz_file("sigma_frame_xyz.gcp"),
    plain_file("sigma_frame_plain.gcp");
  // The sigma frame line may come before or after the WKT line
  writeTestGcp(neu_file, "# WKT: GEOGCS[\"WGS 84\",DATUM[\"WGS_1984\",SPHEROID[\"WGS 84\","
               "6378137,298.257223563]],PRIMEM[\"Greenwich\",0],"
               "UNIT[\"degree\",0.0174532925199433]]\n# sigma_frame: neu\n");
  writeTestGcp(xyz_file, "# sigma_frame: xyz\n# id lat lon height sigmas\n");
  writeTestGcp(plain_file, "# id lat lon height sigmas\n");

  vw::Datum datum("WGS84");
  auto load = [&](std::vector<std::string> const& files, std::string & out_frame) {
    ControlNetwork cnet("testing");
    cnet.add_image_name("170lo.tif");
    cnet.add_image_name("171lo.tif");
    int num = vw::add_ground_control_points(cnet, files, datum, false, &out_frame);
    EXPECT_EQ(num, (int)cnet.size());
    // The sigmas are kept as in the file, whatever the frame
    EXPECT_EQ(Vector3(1, 1, 10), cnet[0].sigma());
    return num;
  };

  EXPECT_EQ(2, load({neu_file}, frame));
  EXPECT_EQ("neu", frame);
  EXPECT_EQ(2, load({xyz_file}, frame));
  EXPECT_EQ("xyz", frame);
  EXPECT_EQ(2, load({plain_file}, frame));
  EXPECT_EQ("", frame);
  EXPECT_EQ(4, load({plain_file, neu_file}, frame));
  EXPECT_EQ("neu", frame);
  EXPECT_THROW(load({neu_file, xyz_file}, frame), vw::ArgumentErr);

  // The output argument is optional
  ControlNetwork cnet("testing");
  cnet.add_image_name("170lo.tif");
  cnet.add_image_name("171lo.tif");
  EXPECT_EQ(2, vw::add_ground_control_points(cnet, {neu_file}, datum));
}
