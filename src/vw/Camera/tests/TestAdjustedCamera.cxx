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


// TestPinholeModel.h
#include <gtest/gtest_VW.h>
#include <test/Helpers.h>
#include <vw/Math/EulerAngles.h>
#include <vw/Camera/PinholeModel.h>
#include <vw/Camera/LensDistortion.h>

#include <fstream>

using namespace vw;
using namespace vw::test;

TEST(AdjustedCameraModel, StandardConstruct) {
  Matrix<double,3,3> pose;
  pose.set_identity();

  // Create an imaginary 1000x1000 pixel imager
  boost::shared_ptr<CameraModel> pinhole(
      new PinholeModel(Vector3(0,0,0), // camera center
                       pose,           // camera pose
                       500,500,        // fx, fy
                       500,500));     // cx, cy

  AdjustedCameraModel adjcam(pinhole);
  EXPECT_STREQ("Adjusted", adjcam.type().c_str());

  // No mods, so should have equal results
  EXPECT_VECTOR_NEAR(pinhole->camera_center(Vector2()),
                     adjcam.camera_center(Vector2()), 1e-5);
  EXPECT_VECTOR_NEAR(pinhole->pixel_to_vector(Vector2(750,750)),
                     adjcam.pixel_to_vector(Vector2(750,750)),
                     1e-5);
  EXPECT_VECTOR_NEAR(pinhole->pixel_to_vector(Vector2(55,677)),
                     adjcam.pixel_to_vector(Vector2(55,677)),
                     1e-5);
  EXPECT_NEAR(pinhole->camera_pose(Vector2())[0],
              adjcam.camera_pose(Vector2())[0], 1e-5);
  EXPECT_NEAR(pinhole->camera_pose(Vector2())[1],
              adjcam.camera_pose(Vector2())[1], 1e-5);
  EXPECT_NEAR(pinhole->camera_pose(Vector2())[2],
              adjcam.camera_pose(Vector2())[2], 1e-5);
}

TEST(AdjustedCameraModel, AdjustedConstruct) {

  Matrix<double,3,3> pose = vw::euler_to_rotation_matrix(1.3,2.0,-.7,"xyz");

  // Create an imaginary 1000x1000 pixel imager
  boost::shared_ptr<CameraModel> pinhole(
      new PinholeModel(Vector3(0,0,0), // camera center
                       pose,           // camera pose
                       500,500,        // fx, fy
                       500,500));     // cx, cy

  AdjustedCameraModel adjcam(pinhole, Vector3(1,0,0), Quat(1,0,0,0));
  EXPECT_VECTOR_NEAR(Vector3(1,0,0), adjcam.camera_center(Vector2()) -
                     pinhole->camera_center(Vector2()), 1e-5);
  EXPECT_VECTOR_NEAR(pinhole->pixel_to_vector(Vector2(750,750)),
                     adjcam.pixel_to_vector(Vector2(750,750)), 1e-5);
  EXPECT_VECTOR_DOUBLE_EQ(Vector3(1,0,0), adjcam.translation());

  UnlinkName adjustment("adjust.txt");
  adjcam.write(adjustment);

  // Read back in adjustment
  AdjustedCameraModel adjcam2(pinhole);
  adjcam2.read(adjustment);
  EXPECT_VECTOR_NEAR(adjcam.translation(),
                     adjcam2.translation(), 1e-5);
  EXPECT_MATRIX_NEAR(adjcam.rotation_matrix(),
                     adjcam2.rotation_matrix(), 1e-5);
  EXPECT_VECTOR_NEAR(adjcam.axis_angle_rotation(),
                     adjcam2.axis_angle_rotation(), 1e-5);

  // A missing or truncated file fails. A file with no pixel offset and
  // scale, as written by older versions, is read with the defaults.
  AdjustedCameraModel adjcam3(pinhole);
  EXPECT_THROW(adjcam3.read("no_such_file.adjust"), vw::IOErr);
  UnlinkName short_adj("short.adjust");
  {
    std::ofstream ofs(short_adj.c_str());
    ofs << "1 2 3\n1 0\n";
  }
  EXPECT_THROW(adjcam3.read(short_adj), vw::IOErr);
  UnlinkName old_adj("old.adjust");
  {
    std::ofstream ofs(old_adj.c_str());
    ofs << "1 2 3\n1 0 0 0\n";
  }
  adjcam3.read(old_adj);
  EXPECT_VECTOR_NEAR(Vector3(1, 2, 3), adjcam3.translation(), 1e-12);
  EXPECT_NEAR(1.0, adjcam3.scale(), 1e-12);

  // check enforcement that pose returns the rotation from camera
  // frame to world frame.
  Vector2 center_pixel(500,500);
  Quaternion<double> center_pose =
    adjcam2.camera_pose(center_pixel);
  double angle_from_z =
    acos(dot_prod(Vector3(0,0,1),inverse(center_pose).rotate(adjcam2.pixel_to_vector(center_pixel))));
  EXPECT_LT(angle_from_z, 0.5);
}
