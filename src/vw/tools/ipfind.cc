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

/// \file ipfind.cc
///
/// Finds the interest points in an image and outputs them an Binary
/// (default) or ASCII format.  The ASCII format is compatible with
/// the popular Lowe-SIFT toolchain.
///

#include <vw/Core/System.h>
#include <vw/Math/BBox.h>
#include <vw/Math/Vector.h>
#include <vw/Image/AlgorithmFunctions.h>
#include <vw/Image/AutoNormalize.h>
#include <vw/Image/ImageIO.h>
#include <vw/Image/ImageMath.h>
#include <vw/Image/Manipulation.h>
#include <vw/Image/MaskViews.h>
#include <vw/Image/PerPixelViews.h>
#include <vw/FileIO/DiskImageView.h>
#include <vw/InterestPoint/Descriptor.h>
#include <vw/InterestPoint/DetectorBase.h>
#include <vw/InterestPoint/InterestPointDetector.h>
#include <vw/InterestPoint/OpenCvDetector.h>
#include <vw/InterestPoint/IntegralDescriptor.h>
#include <vw/InterestPoint/IntegralDetector.h>
#include <vw/InterestPoint/IntegralInterestOperator.h>
#include <vw/InterestPoint/InterestPoint.h>
#include <vw/InterestPoint/InterestPointUtils.h>
#include <vw/InterestPoint/MatcherIO.h>
#include <vw/FileIO/FileUtils.h>
#include <vw/FileIO/GdalWriteOptions.h>
#include <vw/FileIO/GdalWriteOptionsDesc.h>
#include <vw/tools/Common.h>

using namespace vw;

#include <boost/program_options.hpp>
#include <boost/filesystem/path.hpp>
#include <fstream>
namespace po = boost::program_options;

const float IDEAL_LOG_THRESHOLD    = .03;
const float IDEAL_OBALOG_THRESHOLD = .07;
const float IDEAL_HARRIS_THRESHOLD = 1.2e-5;

struct Options: public vw::GdalWriteOptions {
  std::vector<std::string> input_file_names;
  std::string output_folder, interest_operator, descriptor_generator;
  float ip_gain;
  int ip_per_image, ip_per_tile;
  int nodata_radius, print_num_ip, debug_image;
  bool no_orientation, binary_to_txt, single_scale, normalize, per_tile_normalize,
    lowe, detector_is_opencv, descriptor_is_opencv;
  Options(): ip_gain(1.0), ip_per_image(0), ip_per_tile(250), nodata_radius(1),
             print_num_ip(0), debug_image(0), no_orientation(false),
             binary_to_txt(false), single_scale(false), normalize(false),
             per_tile_normalize(false), lowe(false), detector_is_opencv(false),
             descriptor_is_opencv(false) {}
};

void handle_arguments(int argc, char *argv[], Options& opt) {

  po::options_description general_options("Options");
  general_options.add_options()
    ("interest-operator",    po::value(&opt.interest_operator)->default_value("sift"),
     "Choose an interest point detector from: sift (default), orb, akaze, brisk, kaze, OBALoG, LoG, Harris, IAGD.")
    ("descriptor-generator", po::value(&opt.descriptor_generator)->default_value("sift"),
     "Choose a descriptor generator from: sift (default), orb, akaze, brisk, kaze, sgrad, sgrad2, patch. Some descriptors work only with certain interest point operators (for example, for OBALoG use sgrad, sgrad2, patch).")
    ("ip-per-image",           po::value(&opt.ip_per_image)->default_value(0), 
     "Set the maximum number of IP to find in the whole image. If not specified, use instead --ip-per-tile.")
    ("ip-per-tile",           po::value(&opt.ip_per_tile)->default_value(250), 
     "Set the maximum number of IP to find in each tile. The tile size is set with --tile-size.")
    ("gain,g",               po::value(&opt.ip_gain)->default_value(1.0), 
     "Increasing this number will increase the gain at which interest points are detected. Default: 1.")
    ("single-scale", po::bool_switch(&opt.single_scale)->default_value(false),
     "Turn off scale-invariant interest point detection. This option only searches for interest points in the first octave of the scale space. Harris and LoG only.")
    ("no-orientation",       po::bool_switch(&opt.no_orientation), "Turn off rotational invariance.")
    ("normalize", po::bool_switch(&opt.normalize)->default_value(false),
     "Obsolete. Normalization is always performed. Kept for backward compatibility.")
    ("per-tile-normalize", po::bool_switch(&opt.per_tile_normalize)->default_value(false),
     "Individually normalize each processing tile (only with OpenCV).")
    ("nodata-radius", po::value(&opt.nodata_radius)->default_value(1), 
     "Don't detect IP within this many pixels of image borders or nodata. Default: 1.")
    ("output-folder",  po::value(&opt.output_folder)->default_value(""), 
     "Write output files to this location.")
    // Debug options
    ("debug-image,d", po::value(&opt.debug_image)->default_value(0), 
     "Write out a low-resolution or full-resolution debug image with interest points on it if the value of this flag is respectively 1 or 2. Default: 0 (do nothing).")
    ("print-ip",             po::value(&opt.print_num_ip)->default_value(0), 
     "Print information for this many detected IP. Default: 0.")
    ("lowe", po::bool_switch(&opt.lowe)->default_value(false),
     "Save the interest points in an ASCII data format that is compatible with the Lowe-SIFT toolchain.")
    ("binary-to-txt",
     po::bool_switch(&opt.binary_to_txt)->default_value(false)->implicit_value(true),
     "Convert a .vwip file to a text file. Usage: ipfind --binary-to-txt "
     "input.vwip output.txt.");

  general_options.add(vw::GdalWriteOptionsDescription(opt));

  po::options_description hidden_options("");
  hidden_options.add_options()
    ("input-files", po::value(&opt.input_file_names));

  po::options_description options("Allowed options");
  options.add(general_options).add(hidden_options);

  po::positional_options_description p;
  p.add("input-files", -1);

  std::ostringstream usage;
  usage << "Usage: ipfind [options] <images>\n\n";
  usage << general_options << std::endl;

  po::variables_map vm;
  try {
    po::store(po::command_line_parser(argc, argv).options(options).positional(p).run(), vm);
    po::notify(vm);
  } catch (const po::error& e) {
    vw_throw(vw::ArgumentErr() << "Error parsing input:\n\t" << e.what() << "\n\n"
             << usage.str());
  }

  opt.setVwSettingsFromOpt();

  if (vm.count("help")) {
    vw::vw_out() << usage.str();
    exit(0);
  }

  if (opt.binary_to_txt) {
    if (opt.input_file_names.size() != 2)
      vw_throw(vw::ArgumentErr() << "--binary-to-txt requires exactly two arguments: "
               << "input.vwip output.txt.\n");
    return;
  }

  if (opt.input_file_names.size() < 1)
    vw_throw(vw::ArgumentErr() << "Must specify at least one input file!\n\n"
             << usage.str());

  if (opt.nodata_radius < 1)
    vw_throw(vw::ArgumentErr() << "nodata-radius must be >= 1!\n\n" << usage.str());

  if (opt.normalize)
    vw::vw_out() << "The --normalize option is obsolete. Normalization is always performed.\n";

  // Checking strings
  boost::to_lower(opt.interest_operator);
  boost::to_lower(opt.descriptor_generator);

  // The OpenCV detector types are handled differently than the custom detector types.
  opt.detector_is_opencv = ((opt.interest_operator == "brisk") ||
                            (opt.interest_operator == "surf") ||
                            (opt.interest_operator == "orb") ||
                            (opt.interest_operator == "akaze") ||
                            (opt.interest_operator == "kaze") ||
                            (opt.interest_operator == "sift"));
  opt.descriptor_is_opencv = ((opt.descriptor_generator == "brisk") ||
                              (opt.descriptor_generator == "surf") ||
                              (opt.descriptor_generator == "orb") ||
                              (opt.descriptor_generator == "akaze") ||
                              (opt.descriptor_generator == "kaze") ||
                              (opt.descriptor_generator == "sift"));

  if (opt.per_tile_normalize && !opt.detector_is_opencv)
    vw_throw(vw::ArgumentErr() << "Cannot use per-tile normalize with a non-OpenCV detector!\n");

  // Determine if opt.interest_operator is legitimate
  if (!(opt.interest_operator == "iagd"   ||
          opt.interest_operator == "harris" ||
          opt.interest_operator == "log"    ||
          opt.interest_operator == "obalog" ||
          opt.interest_operator == "brisk"  ||
          opt.interest_operator == "orb"    ||
          opt.interest_operator == "akaze"  ||
          opt.interest_operator == "kaze"   ||
          //opt.interest_operator == "surf"   ||
          opt.interest_operator == "sift"))
    vw_throw(vw::ArgumentErr() << "Unknown interest operator: " << opt.interest_operator
             << ". Options are: sift, orb, akaze, brisk, kaze, OBALoG, LoG, Harris, IAGD.\n");

  // Determine if opt.descriptor_generator is legitimate
  if (!(opt.descriptor_generator == "patch"  ||
          opt.descriptor_generator == "sgrad"  ||
          opt.descriptor_generator == "sgrad2" ||
          opt.descriptor_generator == "brisk"  ||
          opt.descriptor_generator == "orb"    ||
          opt.descriptor_generator == "akaze"  ||
          opt.descriptor_generator == "kaze"   ||
          //opt.descriptor_generator == "surf"   ||
          opt.descriptor_generator == "sift"))
    vw_throw(vw::ArgumentErr() << "Unknown descriptor generator: " << opt.descriptor_generator
             << ". Options are: sift, orb, akaze, brisk, kaze, sgrad, sgrad2, patch.\n");

  if ((opt.detector_is_opencv && !opt.descriptor_is_opencv) &&
      (opt.descriptor_generator != opt.interest_operator)) {
    vw_out() <<"The value of --descriptor-generator is '" << opt.descriptor_generator << "'. ";
    opt.descriptor_generator = opt.interest_operator;
    vw_out() << "Switching it to '" << opt.descriptor_generator << "' to match --interest-operator.\n";
  }

  if (!opt.detector_is_opencv && opt.descriptor_is_opencv) {
    vw_out() <<"The value of --descriptor-generator is '" << opt.descriptor_generator << "'. ";
    opt.descriptor_generator = "sgrad";
    vw_out() << "Switching it to '" << opt.descriptor_generator << "' to match --interest-operator.\n";
    vw_out() << "Can use any of: 'sgrad', 'sgrad2', 'patch'.\n";
  }
}

// Convert a .vwip binary file to a text file
void binaryToTxt(Options const& opt) {
  std::string in_file  = opt.input_file_names[0];
  std::string out_file = opt.input_file_names[1];
  vw_out() << "Reading: " << in_file << "\n";
  std::vector<InterestPoint> ip = read_binary_ip_file(in_file);
  vw_out() << "Found " << ip.size() << " interest points.\n";

  vw_out() << "Writing: " << out_file << "\n";
  std::ofstream ofs(out_file.c_str());
  if (!ofs)
    vw_throw(vw::IOErr() << "Failed to open " << out_file << " for writing.");
  ofs.precision(17);
  for (size_t i = 0; i < ip.size(); i++) {
    ofs << ip[i].x << " " << ip[i].y << " "
        << ip[i].scale << " " << ip[i].orientation << " "
        << ip[i].interest << " " << ip[i].polarity << " "
        << ip[i].octave << " " << ip[i].scale_lvl;
    for (size_t j = 0; j < ip[i].descriptor.size(); j++)
      ofs << " " << ip[i].descriptor[j];
    ofs << "\n";
  }
  ofs.close();
}

// Find the interest points in each input image
void findInterestPoints(Options& opt) {

  // Iterate over the input files and find interest points in each.
  for (size_t i = 0; i < opt.input_file_names.size(); i++) {
    vw_out() << "Finding interest points in \"" << opt.input_file_names[i] << "\".\n";
    if (opt.ip_per_image > 0) {
      vw_out() << "Computing " << opt.ip_per_image << " ip per image.\n";
      int tile_size = vw_settings().default_tile_size();
      Vector2 image_size = vw::file_image_size(opt.input_file_names[i]);
      double num_tiles = image_size[0]*image_size[1]/(double(tile_size*tile_size));
      opt.ip_per_tile = (int)ceil(opt.ip_per_image / num_tiles);
      opt.ip_per_tile = std::max(1, opt.ip_per_tile);
    }
   vw_out() << "Computing " << opt.ip_per_tile << " ip per tile.\n";
    
    std::string file_prefix = boost::filesystem::path(opt.input_file_names[i]).replace_extension().string();
    if (opt.output_folder != "") {
      // Write the output files to the specified output folder.
      boost::filesystem::path of(opt.output_folder);
      of /= boost::filesystem::path(file_prefix).filename();
      file_prefix = of.string();

      vw::create_out_dir(file_prefix);
    }

    // Get reference to the file and convert to floating point
    boost::shared_ptr<vw::DiskImageResource> image_rsrc(vw::DiskImageResourcePtr(opt.input_file_names[i]));
    DiskImageView<PixelGray<float>> raw_image(*image_rsrc);
    ImageViewRef<PixelGray<float>> image;
    ImageViewRef<PixelMask<PixelGray<float>>> masked_image;
    // Load nodata value if present.
    double nodata = 0;
    bool   has_nodata = image_rsrc->has_nodata_read();
    if (has_nodata) {
      nodata = image_rsrc->nodata_read();
      vw_out() << "Read in nodata value: " << nodata << std::endl;
    }

    // Always normalize to [0,1] so IP detection does not depend on
    // the input pixel type (uint8, int16, float32, etc.).
    if (has_nodata) {
      masked_image = normalize(create_mask(raw_image, nodata));
      image        = apply_mask(masked_image);
    } else {
      image = normalize(raw_image);
    }

    // Potentially mask image on a no data value
    if (has_nodata)
      vw_out(DebugMessage,"interest_point") << "Image has a nodata value: " << nodata << "\n";

    const bool describeInDetect = true;
  
    // Detecting Interest Points
    // - Note that only the OpenCV detectors handle masks.
    InterestPointList ip;
    if (opt.interest_operator == "harris") {
      // Harris threshold is inversely proportional to gain.
      HarrisInterestOperator interest_operator(IDEAL_HARRIS_THRESHOLD/opt.ip_gain);
      if (!opt.single_scale) {
        ScaledInterestPointDetector<HarrisInterestOperator> detector(interest_operator, opt.ip_per_tile);
        ip = detect_interest_points(pixel_cast<float>(image), detector, opt.ip_per_tile);
      } else {
        InterestPointDetector<HarrisInterestOperator> detector(interest_operator, opt.ip_per_tile);
        ip = detect_interest_points(pixel_cast<float>(image), detector, opt.ip_per_tile);
      }
    } else if (opt.interest_operator == "log") {
      // Use a scale-space Laplacian of Gaussian feature detector. The
      // associated threshold is abs(interest) > interest_threshold.
      // LoG threshold is inversely proportional to gain..
      LogInterestOperator interest_operator(IDEAL_LOG_THRESHOLD/opt.ip_gain);
      if (!opt.single_scale) {
        ScaledInterestPointDetector<LogInterestOperator> detector(interest_operator, opt.ip_per_tile);
        ip = detect_interest_points(pixel_cast<float>(image), detector, opt.ip_per_tile);
      } else {
        InterestPointDetector<LogInterestOperator> detector(interest_operator, opt.ip_per_tile);
        ip = detect_interest_points(pixel_cast<float>(image), detector, opt.ip_per_tile);
      }
    } else if (opt.interest_operator == "obalog") {
      // OBALoG threshold is inversely proportional to gain ..
      OBALoGInterestOperator interest_operator(IDEAL_OBALOG_THRESHOLD/opt.ip_gain);
      IntegralInterestPointDetector detector(interest_operator, opt.ip_per_tile);
      // Cast to float pixels as that is what the detector expects. Likely the
      // compiler does this implicitly anyway. 
      ip = detect_interest_points(vw::pixel_cast<float>(image), detector, opt.ip_per_tile);
    } else if (opt.interest_operator == "iagd") {
      // This is the default ASP implementation
      IntegralAutoGainDetector detector(opt.ip_per_tile);
      // Cast to float pixels as that is what the detector expects.  
      ip = detect_interest_points(vw::pixel_cast<float>(image), detector, opt.ip_per_tile);
    } else if (opt.detector_is_opencv) {

      OpenCvIpDetectorType ocv_type = OPENCV_IP_DETECTOR_TYPE_SIFT;
      if (opt.interest_operator == "brisk") {
        ocv_type = OPENCV_IP_DETECTOR_TYPE_BRISK;
      } else if (opt.interest_operator == "orb") {
        ocv_type = OPENCV_IP_DETECTOR_TYPE_ORB;
      } else if (opt.interest_operator == "sift") {
        ocv_type = OPENCV_IP_DETECTOR_TYPE_SIFT;
      } else if (opt.interest_operator == "surf") {
        ocv_type = OPENCV_IP_DETECTOR_TYPE_SURF;
      } else if (opt.interest_operator == "akaze") {
        ocv_type = OPENCV_IP_DETECTOR_TYPE_AKAZE;
      } else if (opt.interest_operator == "kaze") {
        ocv_type = OPENCV_IP_DETECTOR_TYPE_KAZE;
      }
      OpenCvInterestPointDetector detector(ocv_type, opt.per_tile_normalize, describeInDetect, opt.ip_per_tile);
      if (has_nodata)
        ip = detect_interest_points(pixel_cast<float>(masked_image), detector, opt.ip_per_tile);
      else
        ip = detect_interest_points(pixel_cast<float>(image), detector, opt.ip_per_tile);
    }

    vw_out() << "Detected " << ip.size() << " raw keypoints.\n";
    if (ip.size() == 0) {
      vw_out() << "No IP, quitting this image. Perhaps the --normalize and/or --ip-per-tile options could be used.\n";
      continue;
    }

    // Removing Interest Points on nodata or within 1/px
    if (opt.nodata_radius > 0) {
      size_t before_size = ip.size();
      remove_ip_near_nodata(raw_image, nodata, ip, opt.nodata_radius);
      
      vw_out(InfoMessage,"interest_point") << "Removed " << before_size-ip.size() << " points close to nodata.\n";
    } // End clearing IP's near nodata

    vw_out() << "\t Found " << ip.size() << " points.\n";

    // Delete the orientation value if requested
    if (opt.no_orientation) {
      for (InterestPoint& i : ip) {
        i.orientation = 0;
      }
    }

    // Generate descriptors for interest points.
    vw_out(InfoMessage) << "\tRunning " << opt.descriptor_generator 
      << " descriptor generator.\n";
    if (opt.descriptor_generator == "patch") {
      PatchDescriptorGenerator descriptor;
      describe_interest_points(image, descriptor, ip);
    } else if (opt.descriptor_generator == "sgrad") {
      SGradDescriptorGenerator descriptor;
      describe_interest_points(image, descriptor, ip);
    } else if (opt.descriptor_generator == "sgrad2") {
      SGrad2DescriptorGenerator descriptor;
      describe_interest_points(image, descriptor, ip);
    // Nothing happens here because we compute the descriptors at the same time we detect IPs.
    }

    // Print raw IP info if requested
    int limit = opt.print_num_ip;
    for (InterestPointList::const_iterator iter=ip.begin(); iter!=ip.end(); ++iter) {
      if (limit <= 0)
        break;
      vw_out() << iter->to_string() << "\n";  
      --limit;
    }

    // If ASCII output was requested, write it out.  Otherwise stick with binary output.
    if (opt.lowe) {
      vw_out() << "Writing output file " << file_prefix + ".key" << std::endl;
      write_lowe_ascii_ip_file(file_prefix + ".key", ip);
    } else {
      // Shorten the name if needed to fit the file system limit. This shares
      // the logic with the rest of ASP. See the match file naming docs.
      std::string vwip_file = vw::shorten_vwip_name(file_prefix);
      vw_out() << "Writing output file " << vwip_file << std::endl;
      write_binary_ip_file(vwip_file, ip);
    }

    // Write Debug image
    if (opt.debug_image > 0) {
      const int WRITE_FULL_RES_DEBUG = 2;
      write_ip_debug_image(file_prefix + "_debug.png",
                           raw_image, ip, has_nodata, nodata,
                           (opt.debug_image==WRITE_FULL_RES_DEBUG),
                           // Orb has large scale values, so shrink them
                           (opt.interest_operator == "orb")); 
    }
                         
  } // End loop through input files
}

int main(int argc, char *argv[]) {

  Options opt;
  try {
    handle_arguments(argc, argv, opt);
    if (opt.binary_to_txt)
      binaryToTxt(opt);
    else
      findInterestPoints(opt);
  } VW_STANDARD_CATCHES;

  return 0;
}
