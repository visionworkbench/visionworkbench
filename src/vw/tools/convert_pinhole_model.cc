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

/// Tool to generate a new pinhole camera model that approximates an existing model.
/// - The only current usage is to swap from one model with slow point-to-pixel performance
///   to a TsaiLensDistortion or BrownConradyDistortion with fast point-to-pixel performance.



#include <vw/Core/Exception.h>
#include <vw/Image/ImageView.h>
#include <vw/Image/PixelTypes.h>
#include <vw/Image/Interpolation.h>
#include <vw/FileIO/DiskImageResource.h>
#include <vw/Camera/PinholeModel.h>
#include <vw/Camera/OpticalBarModel.h>
#include <vw/Camera/CameraUtilities.h>
#include <vw/FileIO/GdalWriteOptions.h>
#include <vw/FileIO/GdalWriteOptionsDesc.h>
#include <vw/FileIO/FileUtils.h>
#include <vw/tools/ProgramOptions.h>

#include <iostream>

// TODO(oalexan1): Add option --min-rpc-coeff-val. Check if this results
// in RPC distortion optimizing very small coefficients.

#include <boost/program_options.hpp>
#include <boost/filesystem.hpp>
namespace po = boost::program_options;

using namespace vw;

struct Options: vw::GdalWriteOptions {
  std::string image_file_name, output_file_name, output_model_type, camera_file_name;
  int sample_spacing, rpc_degree;
  double camera_to_ground_dist, penalty_weight;
  vw::Vector2 image_size;
  std::string image_size_str;
  Options(): sample_spacing(0), rpc_degree(0), camera_to_ground_dist(0.0),
             penalty_weight(0.0) {}
};

void handle_arguments(int argc, char *argv[], Options& opt) {

  po::options_description general_options("Options");
  general_options.add_options()
    ("sample-spacing", po::value(&opt.sample_spacing)->default_value(0),    
     "Pick one out of this many consecutive pixels to sample. if not specified, it will "
     "be auto-computed.")
    ("output-type", po::value<std::string>(&opt.output_model_type)->default_value("TsaiLensDistortion"), 
     "The output model type. Options: TsaiLensDistortion, BrownConradyDistortion, RPC.")
    ("rpc-degree", po::value(&opt.rpc_degree)->default_value(3),
     "The degree of the polynomials, if the output distortion model is RPC.")
    ("penalty-weight", po::value(&opt.penalty_weight)->default_value(0.0),
     "Penalty weight to use to keep higher-order RPC coefficients small. Higher penalty weight results in smaller such coefficients.")
    ("camera-to-ground-dist", po::value(&opt.camera_to_ground_dist)->default_value(0),    
     "The distance from the camera to the ground, in meters. This is necessary to convert an optical bar model to pinhole.")
    ("output-file,o", 
     po::value<std::string>(&opt.output_file_name)->default_value("output.tsai"), 
     "Specify the output file. It is expected to have the .tsai extension.")
    ("image-size",
     po::value(&opt.image_size_str)->default_value(""),
     "Image width and height, specified as two numbers in quotes and separated by a "
     "space, unless the input image file is provided.");

  general_options.add(vw::GdalWriteOptionsDescription(opt));

  po::options_description positional("");
  positional.add_options()
    ("input-file", po::value<std::string>(&opt.image_file_name),
     "Explicitly specify the input file.")
    ("camera-file", po::value<std::string>(&opt.camera_file_name),
     "Explicitly specify the camera file.");

  po::positional_options_description positional_desc;
  positional_desc.add("input-file",  1);
  positional_desc.add("camera-file", 1);

  std::string usage("[options] <input image> <camera model>");
  bool allow_unregistered = false;
  std::vector<std::string> unregistered;
  po::variables_map vm
    = vw::tools::checkCommandLine(argc, argv, opt, general_options, general_options,
                                  positional, positional_desc, usage,
                                  allow_unregistered, unregistered);

  create_out_dir(opt.output_file_name);

  // Parse the image size from a string
  if (opt.image_size_str != "") {
    std::istringstream iss(opt.image_size_str);
    if (!(iss >> opt.image_size[0] >> opt.image_size[1]))
      vw_throw(vw::ArgumentErr() << "Could not parse correctly the image size. "
               << "The image dimensions must be in quotes.\n");
  }

  // Check if the image dimensions were specified
  if (opt.image_size[0] && opt.image_size[1] > 0) {

    // If the image size is specified, just the camera must be specified
    if (opt.camera_file_name != "")
      vw_throw(vw::ArgumentErr()
               << "If the image size is provided, the input image file must not be "
               << "specified.\n");

    // If only the camera is specified, it will populate the image file field, as that's the
    // first one.
    if (opt.image_file_name == "")
      vw_throw(vw::ArgumentErr() << "The input camera file is not specified.\n");
    opt.camera_file_name = opt.image_file_name;
    opt.image_file_name = "";

  } else {
    // Must specify both the image and camera
    if ((vm.count("input-file") != 1) || (vm.count("camera-file") != 1))
      vw_throw(vw::ArgumentErr() << "Must specify exactly one image file and one camera "
               << "file. At least provide the image size via the provided option "
               << "if not the image itself.\n\n" << usage << general_options);
  }

  if (opt.rpc_degree <= 0)
    vw_throw(vw::ArgumentErr() << "The RPC degree must be positive.\n\n"
             << usage << general_options);

  if (opt.penalty_weight < 0.0)
    vw_throw(vw::ArgumentErr() << "The penalty weight must be non-negative.\n\n"
             << usage << general_options);

  if (opt.penalty_weight > 0.0 && opt.output_model_type != "RPC")
    vw_out() << "Warning: Penalty weight is only used when the output model is RPC.\n";

  // The log file is named after the output file
  std::string out_prefix
    = boost::filesystem::path(opt.output_file_name).replace_extension("").string();
  vw::tools::logToFile(argc, argv, out_prefix);
}

// Fit a pinhole model to the input camera and write it
void convertModel(Options& opt) {

  // Get the size of the input image, unless the dimensions were already specified
  if (opt.image_size[0] <= 0 || opt.image_size[1] <= 0) {
    boost::shared_ptr<vw::DiskImageResource> image_in
      (vw::DiskImageResource::open(opt.image_file_name));
    opt.image_size = vw::Vector2(image_in->format().cols, image_in->format().rows);
  }

  vw_out() << "Image width and height: " << opt.image_size[0] << ' '
           << opt.image_size[1] << "\n";
  if (opt.sample_spacing <= 0) {
    opt.sample_spacing = auto_compute_sample_spacing(opt.image_size);
    vw_out() << "Sample the image by picking one in every "
             << opt.sample_spacing << " pixels.\n";
  }

  // Here we will accept an optical bar model too, then in_model
  // will be a pointer to either that or to pinhole.
  vw_out() << "Loading camera model file: " << opt.camera_file_name.c_str() << "\n";
  CameraModel * in_model = nullptr;
  OpticalBarModel opb;
  PinholeModel    pin;
  bool success = false;
  try {
    pin.read(opt.camera_file_name);
    in_model = &pin;
    success = true;
    vw_out() << "Read a Pinhole camera model.\n";
  } catch (...) {}

  if (!success) {
    try {
      opb.read(opt.camera_file_name);
      in_model = &opb;
      success = true;
      vw_out() << "Read an OpticalBarModel camera.\n";
    } catch (...) {}
    if (success && opt.camera_to_ground_dist <= 0)
      vw_throw(vw::ArgumentErr() << "Must set the camera to ground distance "
               << "if the input is an optical bar model.\n");
  }

  if (!success)
    vw_throw(ArgumentErr() << "Could not read the camera model.\n");

  bool force_conversion = true;
  PinholeModel out_model
    = fitPinholeModel(in_model, opt.image_size, opt.output_model_type,
                      force_conversion,
                      opt.sample_spacing, opt.rpc_degree, opt.camera_to_ground_dist,
                      opt.penalty_weight);

  vw_out() << "Writing output model: " << opt.output_file_name.c_str() << "\n";
  out_model.write(opt.output_file_name);
}

int main(int argc, char *argv[]) {

  Options opt;
  try {
    handle_arguments(argc, argv, opt);
    convertModel(opt);
  } VW_STANDARD_CATCHES;

  return 0;
}
