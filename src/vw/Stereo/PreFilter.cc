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

#include <vw/Stereo/PreFilter.h>
#include <vw/Core/Exception.h>

namespace vw {

// Gaussian smoothing that uses only the valid pixels: the smoothed image times
// the mask, divided by the smoothed mask (normalized convolution).
ImageView<PixelGray<float>>
masked_gaussian(ImageView<PixelGray<float>> const& image,
                ImageView<uint8> const& mask, float width) {

  ImageView<PixelGray<float>> masked_image(image.cols(), image.rows());
  ImageView<PixelGray<float>> weight(image.cols(), image.rows());
  for (int col = 0; col < image.cols(); col++) {
    for (int row = 0; row < image.rows(); row++) {
      bool valid = (mask(col, row) != 0);
      masked_image(col, row) = valid ? image(col, row) : PixelGray<float>(0.0f);
      weight(col, row) = PixelGray<float>(valid ? 1.0f : 0.0f);
    }
  }

  ImageView<PixelGray<float>> num = gaussian_filter(masked_image, width);
  ImageView<PixelGray<float>> den = gaussian_filter(weight, width);

  // Where the kernel saw no invalid pixel, keep the plain smoothed value. Far
  // from valid data the weight vanishes, and the value is set to 0.
  ImageView<PixelGray<float>> smooth(image.cols(), image.rows());
  for (int col = 0; col < image.cols(); col++) {
    for (int row = 0; row < image.rows(); row++) {
      float d = den(col, row).v();
      if (d >= 1.0f - 1.0e-6f)
        smooth(col, row) = num(col, row);
      else if (d > 1.0e-3f)
        smooth(col, row) = PixelGray<float>(num(col, row).v() / d);
      else
        smooth(col, row) = PixelGray<float>(0.0f);
    }
  }
  return smooth;
}

ImageView<PixelGray<float>>
prefilter_image_masked(ImageView<PixelGray<float>> const& image,
                       ImageView<uint8> const& mask,
                       PrefilterModeType prefilter_mode,
                       float prefilter_width) {

  if (image.cols() != mask.cols() || image.rows() != mask.rows())
    vw_throw(ArgumentErr() << "prefilter_image_masked: The image and mask "
             << "sizes differ.\n");

  // With no invalid pixels, or no smoothing, use the plain filter
  bool all_valid = true;
  for (int col = 0; col < mask.cols() && all_valid; col++) {
    for (int row = 0; row < mask.rows(); row++) {
      if (mask(col, row) == 0) {
        all_valid = false;
        break;
      }
    }
  }
  if (all_valid ||
      (prefilter_mode != PREFILTER_LOG && prefilter_mode != PREFILTER_MEANSUB))
    return prefilter_image(image, prefilter_mode, prefilter_width);

  ImageView<PixelGray<float>> smooth = masked_gaussian(image, mask, prefilter_width);
  ImageView<PixelGray<float>> out;
  if (prefilter_mode == PREFILTER_LOG)
    out = laplacian_filter(smooth);
  else
    out = edge_extend(image, ConstantEdgeExtension()) - smooth;

  // Invalid pixels carry no signal, so set them to 0, the mean of a filtered
  // image. Then they add no false edge at the boundary of valid data.
  for (int col = 0; col < out.cols(); col++) {
    for (int row = 0; row < out.rows(); row++) {
      if (mask(col, row) == 0)
        out(col, row) = PixelGray<float>(0.0f);
    }
  }
  return out;
}

} // end namespace vw
