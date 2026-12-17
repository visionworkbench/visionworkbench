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
#include <test/Helpers.h>

#include <vw/Cartography/CameraDatumFit.h>
#include <vw/Cartography/Datum.h>
#include <vw/Camera/OpticalBarModel.h>
#include <vw/Math/Quaternion.h>

#include <fstream>
#include <vector>

// A KH-9 forward camera with velocity and a final pose that differs from the
// initial one. The optical center is far from the image center.
TEST(CameraDatumFit, OpticalBarRefineFinalPose) {

  vw::test::UnlinkName tsai_file("kh9_off_center.tsai");
  {
    std::ofstream ofs(tsai_file.c_str());
    ofs << "VERSION_4\n"
        << "OPTICAL_BAR\n"
        << "image_size = 21610 1360\n"
        << "image_center = 16000 680\n"
        << "pitch = 0.112\n"
        << "f = 1524\n"
        << "scan_time = 1\n"
        << "forward_tilt = 0\n"
        << "iC = -1995587.2629994359 -5074607.2397075463 3605978.8043197338\n"
        << "iR = 0.88782597829913401 -0.38903635510516738 0.24579614859405749 "
        << "-0.44360049484259273 -0.58144994122057048 0.68200774689881793 "
        << "-0.12240765185474631 -0.71453948824475844 -0.68880308253253775\n"
        << "speed = 0\n"
        << "mean_earth_radius = 6371000\n"
        << "mean_surface_elevation = 0\n"
        << "motion_compensation_factor = -0.0154\n"
        << "scan_dir = right\n"
        << "velocity = -1525.8404009999999 -1826.761082 -3407.0835630000001\n"
        << "final_pose = 3.8191905486123017 -1.0012725079144098 0.14244864407376795\n";
  }
  vw::OpticalBarModel truth(tsai_file);
  ASSERT_TRUE(truth.get_have_velocity_vec());

  // Ground points seen at the image corners
  vw::Datum datum("WGS84");
  vw::Vector2i size = truth.get_image_size();
  std::vector<vw::Vector2> pixels = {vw::Vector2(0, 0), vw::Vector2(size[0] - 1, 0),
                                     vw::Vector2(size[0] - 1, size[1] - 1),
                                     vw::Vector2(0, size[1] - 1)};
  std::vector<vw::Vector3> xyz_vec;
  std::vector<double> pixel_values;
  for (auto const& pix: pixels) {
    xyz_vec.push_back(vw::datum_intersection(datum, truth.camera_center(pix),
                                             truth.pixel_to_vector(pix)));
    pixel_values.push_back(pix[0]);
    pixel_values.push_back(pix[1]);
  }

  // Perturb the camera rigidly: rotate the initial and final poses and the
  // velocity by the same small rotation, and move the center.
  vw::Quat delta(vw::axis_angle_to_quaternion(vw::Vector3(0.002, -0.003, 0.001)));
  vw::Quat init_quat = truth.camera_pose();
  vw::Quat final_quat = vw::axis_angle_to_quaternion(truth.get_final_pose());
  vw::OpticalBarModel cam = truth;
  cam.set_camera_pose(delta * init_quat);
  cam.set_final_pose((delta * final_quat).axis_angle());
  cam.set_velocity(delta.rotation_matrix() * truth.get_velocity());
  cam.set_camera_center(truth.camera_center() + vw::Vector3(100, -200, 50));

  double cam_height = 0.0, cam_weight = 0.0, cam_ctr_weight = 0.0;
  vw::fitOpticalBar(xyz_vec, cam_height, cam_weight, cam_ctr_weight, datum,
                    pixel_values, cam);

  // The refined camera must reproject the corners, and its final pose and
  // velocity must follow the initial pose
  for (size_t it = 0; it < xyz_vec.size(); it++)
    EXPECT_LT(vw::norm_2(cam.point_to_pixel(xyz_vec[it]) - pixels[it]), 1e-3);
  vw::Quat d_final = vw::axis_angle_to_quaternion(cam.get_final_pose()) *
    inverse(final_quat);
  EXPECT_LT(vw::norm_2(d_final.axis_angle()), 1e-8);
  EXPECT_LT(vw::norm_2(cam.get_velocity() - truth.get_velocity()), 1e-4);
}
