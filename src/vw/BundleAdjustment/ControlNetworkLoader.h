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


#ifndef __VW_BUNDLEADJUSTMENT_CONTROL_NETWORK_LOADER_H__
#define __VW_BUNDLEADJUSTMENT_CONTROL_NETWORK_LOADER_H__

#include <vw/BundleAdjustment/ControlNetwork.h>
#include <vw/Camera/CameraModel.h>
#include <vw/Cartography/SimplePointImageManipulation.h>
#include <vw/Cartography/Datum.h>
#include <vw/Cartography/BathyData.h>

#include <set>
/// \file ControlNetworkLoader.h Functions for generating control networks

namespace vw {

  /// Builds a control network using given camera models and original
  /// image names. This function uses Boost::FS to then find match files
  /// that would have been created by 'ipmatch' by searching the entire
  /// permutation of the image_files vector.
  bool build_control_network(bool triangulate_points,
                             ControlNetwork& cnet,
                             std::vector<boost::shared_ptr<vw::CameraModel>>
                             const& camera_models,
                             std::vector<std::string> const& image_files,
                             std::map< std::pair<int, int>, std::string> const& match_files,
                             size_t min_matches,
                             double min_angle_radians,
                             double forced_triangulation_distance,
                             int max_pairwise_matches,
                             bool matches_as_txt,
                             vw::BathyData const& bathy_data = vw::BathyData());
  
  // Triangulate the points in a control network. Do not triangulate
  // GCP or points constrained to a DEM.
  void triangulate_control_network(vw::ControlNetwork& cnet,
                                   std::vector<boost::shared_ptr<vw::CameraModel>>
                                   const& camera_models,
                                   double min_angle_radians,
                                   double forced_triangulation_distance,
                                   vw::BathyData const& bathy_data = vw::BathyData());

  /// Recomputes the world location of a point based on camera observations.
  /// - Returns the mean triangulation error.
  double triangulate_control_point(ControlPoint& cp,
                                   std::vector<boost::shared_ptr<vw::CameraModel>>
                                   const& camera_models,
                                   double min_angle_radians,
                                   double forced_triangulation_distance,
                                   vw::BathyData const& bathy_data = vw::BathyData());

  /// Adds ground control points from GCP files to an already built
  /// Control Network. The image names in the GCP files must match the image
  /// names that were loaded into the CNET's internal indexing.  Each 
  /// GCP is a line in the file, containing the point
  /// id, 3D point (as lat,lon,height_above_datum), its sigmas, then,
  /// for each image, the image file name, pixel measurements, and their sigmas.
  /// Return the number of added control points. A '# sigma_frame: neu' (or
  /// 'xyz') comment line sets the frame of the GCP sigmas. If sigma_frame is
  /// not null, it receives that frame, or an empty string if no file sets it.
  int add_ground_control_points(ControlNetwork& cnet,
                                 std::vector<std::string> const& gcp_files,
                                 vw::Datum const& datum,
                                 bool skip_datum_check = false,
                                 std::string * sigma_frame = NULL);

  /// Parse a GCP file comment line of the form '# sigma_frame: <value>'. Return
  /// false if the line is not of this form. Throw if the value is not 'xyz' or 'neu'.
  bool parseGcpSigmaFrame(std::string const& line, std::string & frame);

  // Randomly thin the triangulated (tie) points and the ground control points
  // (GCP) of a control network down to at most the given counts, by flagging
  // the surplus as outliers. The control network itself is not modified, and
  // points already flagged as outliers are left untouched and not counted.
  // A negative budget means no limit for that category. The random selection
  // is deterministic (reproducible across runs). The two categories are
  // distinguished by the control point type.
  void subsample_control_network(vw::ControlNetwork const& cnet,
                                  int max_num_tri_points,
                                  int max_num_gcp,
                                  std::set<int> & outliers);

  // Randomly reduce the ground control points (GCP) of a control network so their
  // count is at most the given ratio times the triangulated (tie) point count, by
  // setting the ignore flag on the surplus GCP. Already-ignored points are not
  // counted or touched. A negative ratio does nothing. The random selection is
  // deterministic. This uses the ignore flag (not an outlier set), as expected by
  // bundle_adjust. The tie points are not modified, so interest point matches
  // written out are unaffected.
  void subsample_gcp_by_tri_ratio(vw::ControlNetwork & cnet, double ratio);

} // namespace vw

#endif//__VW_BUNDLEADJUSTMENT_CONTROL_NETWORK_LOADER_H__
