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

/// Tool to undistort a pinhole camera image given the camera model file.
/// It writes the undistorted image and corresponding undistorted
/// camera models.
/// By default, it write images as float or double, unless multi-channel.
/// TODO: What is the effect of interpolation in affine epipolar alignment?


#include <vw/Core/Exception.h>
#include <vw/Image/ImageView.h>
#include <vw/Image/ImageViewRef.h>
#include <vw/Image/MaskViews.h>
#include <vw/Image/PixelTypes.h>
#include <vw/Image/Interpolation.h>
#include <vw/Math/Functors.h>
#include <vw/FileIO/DiskImageIO.h>
#include <vw/Image/ImageChannels.h>
#include <vw/Camera/PinholeModel.h>
#include <vw/Camera/LensDistortion.h>
#include <vw/FileIO/FileUtils.h>
#include <vw/tools/ProgramOptions.h>
#include <vw/FileIO/GdalWriteOptions.h>
#include <vw/FileIO/GdalWriteOptionsDesc.h>
#include <vw/Cartography/GeoReferenceUtils.h>

#include <iostream>

#include <boost/program_options.hpp>
#include <boost/filesystem/path.hpp>

namespace po = boost::program_options;
namespace fs = boost::filesystem;

using namespace vw;
using vw::PinholeModel;
using vw::LensDistortion;

struct Options: vw::GdalWriteOptions {
  std::string input_file_name, output_file_name, camera_file_name, interpolation_method;
  double output_nodata_value;
  bool output_nodata_value_was_set;
  Options(): output_nodata_value(-std::numeric_limits<float>::max()),
             output_nodata_value_was_set(false) {}
};

template <class ImageT>
class UndistortView: public ImageViewBase< UndistortView<ImageT> >{
  ImageT m_dist_img;
  int m_cols, m_rows;
  Vector2 m_offset;
  typename ImageT::pixel_type m_edge_extension_val;
  PinholeModel m_camera_model;
  std::string m_interpolation_method;
  typedef typename ImageT::pixel_type PixelT;

public:
  UndistortView(ImageT const& dist_img, int cols, int rows,
                Vector2 const& offset,
		typename ImageT::pixel_type const& edge_extension_val,
                PinholeModel const& camera_model,
                std::string const& interpolation_method):
    m_dist_img(dist_img), m_cols(cols), m_rows(rows),
    m_offset(offset),
    m_edge_extension_val(edge_extension_val),
    m_camera_model(camera_model),
    m_interpolation_method(interpolation_method) {}

  typedef PixelT pixel_type;
  typedef PixelT result_type;
  typedef ProceduralPixelAccessor<UndistortView> pixel_accessor;
  typedef typename CompoundChannelType<PixelT>::type channel_type;

  inline int32 cols() const { return m_cols; }
  inline int32 rows() const { return m_rows; }
  inline int32 planes() const { return 1; }

  inline pixel_accessor origin() const { return pixel_accessor(*this, 0, 0); }

  inline pixel_type operator()(double/*i*/, double/*j*/, int32/*p*/ = 0) const {
    vw_throw(NoImplErr() << "UndistortView::operator()(...) is not implemented");
    return pixel_type();
  }

  typedef CropView<ImageView<pixel_type> > prerasterize_type;
  inline prerasterize_type prerasterize(BBox2i const& bbox) const {

    ImageViewRef<pixel_type> interp_dist_img;

    if (m_interpolation_method == "bilinear") 
      interp_dist_img
        = interpolate(m_dist_img, BilinearInterpolation(),
                      ValueEdgeExtension<PixelT>(m_edge_extension_val));
    else if (m_interpolation_method == "bicubic") 
      interp_dist_img
        = interpolate(m_dist_img, BicubicInterpolation(),
                      ValueEdgeExtension<PixelT>(m_edge_extension_val));
    else
      vw_throw(NoImplErr() << "Unknown interpolation method: " << m_interpolation_method
               << "\n");
    
    const LensDistortion* lens_ptr = m_camera_model.lens_distortion();
    const double pitch = m_camera_model.pixel_pitch();

    ImageView<result_type> tile(bbox.width(), bbox.height());

    for (int col = bbox.min().x(); col < bbox.max().x(); col++){
      for (int row = bbox.min().y(); row < bbox.max().y(); row++){

        Vector2 lens_loc = elem_prod(Vector2(col, row) + m_offset, pitch);
        Vector2 out_loc  = lens_ptr->distorted_coordinates(m_camera_model, lens_loc);
        Vector2 in_loc = elem_quot(out_loc, pitch);

        tile(col - bbox.min().x(), row - bbox.min().y())
          = interp_dist_img(in_loc[0], in_loc[1]);
      }
    }
    
    return prerasterize_type(tile, -bbox.min().x(), -bbox.min().y(),
                             cols(), rows());
  }

  template <class DestT>
  inline void rasterize(DestT const& dest, BBox2i bbox) const {
    vw::rasterize(prerasterize(bbox), dest, bbox);
  }
};
template <class ImageT>
UndistortView<ImageT> undistort_image(ImageT const& dist_img,
                                      int cols, int rows,
                                      Vector2 const& offset,
				      typename ImageT::pixel_type edge_extension_val, 
                                      PinholeModel const& camera_model,
                                      std::string const& interpolation_method) {
  return UndistortView<ImageT>(dist_img, cols, rows, offset, edge_extension_val,
                               camera_model, interpolation_method);
}


/// Generates an undistorted view of an input image.
/// - This should be moved somewhere else.
/// - Could easily add the option to keep the image the same size.
template <class PixelT>
void do_work(Options const& opt) {

  // Load the input image
  vw_out() << "Loading input image: " << opt.input_file_name << "\n";
  ImageView<PixelT> dist_img;
  read_image(dist_img, opt.input_file_name);

  // Load the camera
  vw_out() << "Loading camera model file: " << opt.camera_file_name << "\n";
  PinholeModel camera_model(opt.camera_file_name);
  
  const int width_in  = dist_img.cols();
  const int height_in = dist_img.rows();
  const LensDistortion* lens_ptr = camera_model.lens_distortion();
  const double pitch = camera_model.pixel_pitch();

  // Figure out the size of the undistorted image
  // - Iterate along each side of the image and record where the output pixels go
  Vector2 out_loc, lens_loc;
  BBox2   output_area;
  for (int r=0; r<height_in; ++r) {
    lens_loc = elem_prod(Vector2(0, r), pitch);
    out_loc  = lens_ptr->undistorted_coordinates(camera_model, lens_loc);
    output_area.grow(elem_quot(out_loc, pitch));
    
    lens_loc = elem_prod(Vector2(width_in-1, r), pitch);
    out_loc  = lens_ptr->undistorted_coordinates(camera_model, lens_loc);
    output_area.grow(elem_quot(out_loc, pitch));
  }
  for (int c=0; c<width_in; ++c) {
    lens_loc = elem_prod(Vector2(c, 0), pitch);
    out_loc  = lens_ptr->undistorted_coordinates(camera_model, lens_loc);
    output_area.grow(elem_quot(out_loc, pitch));
    
    lens_loc = elem_prod(Vector2(c, height_in-1), pitch);
    out_loc  = lens_ptr->undistorted_coordinates(camera_model, lens_loc);
    output_area.grow(elem_quot(out_loc, pitch));
  }

  Vector2 offset = output_area.min();

  typedef typename CompoundChannelType<PixelT>::type channel_type;
  int n_channels = PixelNumChannels<PixelT>::value;
  bool is_float = boost::is_same<channel_type, float>::value;
  bool is_double = boost::is_same<channel_type, double>::value;
  
  // If to use a no-data value when saving. Always use no-data for
  // single channel output image with float or double pixels. For
  // integer pixels, particularly uint8, it is tricker to decide on
  // the nodata-value, as 0 could be a valid value. Same for
  // multi-channel images.
  bool use_nodata = (n_channels == 1 && (is_float || is_double));
  int cols = floor(output_area.width());
  int rows = floor(output_area.height());
  vw_out() << "Output image size: " << cols << ' ' << rows << std::endl;

  PixelT edge_extension_val = PixelT(0);
  
  bool has_georef = false;
  vw::GeoReference georef;
  vw_out() << "Writing: " << opt.output_file_name << std::endl;
  TerminalProgressCallback tpc("vw", "");

  if (!use_nodata) {
    double nodata = 0;
    block_write_gdal_image(opt.output_file_name,
			   
			   undistort_image(dist_img,  
					   cols, rows,  
					   offset,  
					   edge_extension_val,
					   camera_model,
					   opt.interpolation_method),
			   has_georef,  
			   georef, use_nodata, nodata,  
			   opt, tpc);
  }else{

    // Will use nodata on input and output
    bool has_input_nodata = false;
    double input_nodata = -std::numeric_limits<double>::max();
    {
      // Read the no-data
      DiskImageResourceGDAL rsrc(opt.input_file_name);
      has_input_nodata = rsrc.has_nodata_read();
      if (has_input_nodata) input_nodata = rsrc.nodata_read();
    }

    // If there is input no-data, mask it
    ImageViewRef< PixelMask<PixelT> > masked_dist_img;
    if (!has_input_nodata) 
      masked_dist_img = pixel_cast< PixelMask<PixelT> >(dist_img);
    else
      masked_dist_img = create_mask(dist_img, PixelT(input_nodata));

    // If the user did not set an output nodata value, use the input.
    double output_nodata_value = opt.output_nodata_value;
    if (!opt.output_nodata_value_was_set)
      output_nodata_value = input_nodata;

    // If the pixel type is float, the output nodata must also be float
    if (is_float) 
      output_nodata_value = std::max(output_nodata_value,
				     double(-std::numeric_limits<float>::max()));

    // Non-existing pixels will be set to invalid
    PixelMask<PixelT> masked_edge_extension_val = edge_extension_val;
    masked_edge_extension_val.invalidate();
    
    ImageViewRef< PixelMask<PixelT> > masked_undist_img =
      undistort_image(masked_dist_img,  
		      cols, rows,  
		      offset,  
		      masked_edge_extension_val,
		      camera_model,
		      opt.interpolation_method);

    PixelT output_nodata_value_vec = PixelT(output_nodata_value);
    block_write_gdal_image(opt.output_file_name,
			   apply_mask(masked_undist_img, output_nodata_value_vec),
			   has_georef,  
			   georef, use_nodata, output_nodata_value,  
			   opt, tpc);
  }
  
  // Save the camera model for the undistorted image
  PinholeModel out_model = vw::strip_lens_distortion(camera_model);
  out_model.set_point_offset(out_model.point_offset() - offset*out_model.pixel_pitch());
  
  std::string out_cam_path = fs::path(opt.output_file_name).replace_extension(".tsai").string();
  vw_out() << "Writing: " << out_cam_path << std::endl;
  out_model.write(out_cam_path);

#if 0
  // Write a patchmatch camera matrix
  
  Matrix<double,3,4> camera_matrix = out_model.camera_matrix();
  double pixel_pitch = out_model.pixel_pitch();

  // Adjust the first two columns for the pixel pitch
  for (size_t r = 0; r < camera_matrix.rows(); r++) {
    for (size_t c = 0; c < 2; c++) {
      camera_matrix(r, c) /= pixel_pitch;
    }
  }

  std::string out_mat_path = fs::path(opt.output_file_name).replace_extension(".txt").string();
  vw_out() << "Writing: " << out_mat_path << std::endl;
  std::ofstream mh (out_mat_path.c_str());
  mh.precision(17);
  mh << "CONTOUR\n";
  for (size_t r = 0; r < camera_matrix.rows(); r++) {
    for (size_t c = 0; c < camera_matrix.cols(); c++) {
      mh << camera_matrix(r, c) << " "; 
    }
    mh << std::endl;
  }
  mh.close();
#endif
  
  vw_out() << "Finished!\n";
  
} // End function do_work

// Dispatch based on pixel format, always using float channels
void do_work_all_channels(Options const& opt) {

  ImageFormat fmt = vw::image_format(opt.input_file_name);
  switch (fmt.pixel_format) {
  case VW_PIXEL_GRAY:  do_work<PixelGray<float>>(opt); break;
  case VW_PIXEL_GRAYA: do_work<PixelGrayA<float>>(opt); break;
  case VW_PIXEL_RGB:   do_work<PixelRGB<float>>(opt); break;
  default:             do_work<PixelRGBA<float>>(opt); break;
  }
}

void handle_arguments(int argc, char *argv[], Options& opt) {

  po::options_description general_options("Options");
  general_options.add_options()
    ("output-file,o", po::value<std::string>(&opt.output_file_name), 
     "Specify the output file")
    ("output-nodata-value", po::value(&opt.output_nodata_value)->default_value(-std::numeric_limits<float>::max()),
     "Set the output nodata value. Only applicable if the output is a single-channel image with pixels that are float or double.")
    ("interpolation-method",  po::value<std::string>(&opt.interpolation_method)->default_value("bilinear"), "Interpolation method. Options: bilinear, bicubic. Default: bilinear.");

  general_options.add(vw::GdalWriteOptionsDescription(opt));

  po::options_description positional("");
  positional.add_options()
    ("input-file",  po::value<std::string>(&opt.input_file_name),
     "Explicitly specify the input file")
    ("camera-file", po::value<std::string>(&opt.camera_file_name),
     "Explicitly specify the camera file");

  po::positional_options_description positional_desc;
  positional_desc.add("input-file", 1);
  positional_desc.add("camera-file", 1);

  std::string usage("[options] <input image> <camera model> -o <output image>");
  bool allow_unregistered = false;
  std::vector<std::string> unregistered;
  po::variables_map vm
    = vw::tools::checkCommandLine(argc, argv, opt, general_options, general_options,
                                  positional, positional_desc, usage,
                                  allow_unregistered, unregistered);

  if ((vm.count("input-file") != 1) || (vm.count("camera-file") != 1))
    vw_throw(vw::ArgumentErr() << "Must specify exactly one image file and one camera "
             << "file!\n\n" << usage << general_options);

  opt.output_nodata_value_was_set = !vm["output-nodata-value"].defaulted();

  if (opt.input_file_name.empty() || opt.camera_file_name.empty() ||
      opt.output_file_name.empty())
    vw_throw(vw::ArgumentErr() << "Not all inputs were specified.\n\n"
             << usage << general_options);

  if (opt.interpolation_method != "bilinear" && opt.interpolation_method != "bicubic")
    vw_throw(vw::ArgumentErr() << "Unknown interpolation method: "
             << opt.interpolation_method << ". Options: bilinear, bicubic.\n");

  vw::create_out_dir(opt.output_file_name);

  // The log file is named after the output file
  std::string out_prefix = fs::path(opt.output_file_name).replace_extension("").string();
  vw::tools::logToFile(argc, argv, out_prefix);
}

int main(int argc, char *argv[]) {

  Options opt;
  try {
    handle_arguments(argc, argv, opt);
    do_work_all_channels(opt);
  } VW_STANDARD_CATCHES;

  return 0;
}
