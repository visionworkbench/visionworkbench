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


#ifndef __VW_STEREO_PREFILTER_H__
#define __VW_STEREO_PREFILTER_H__

#include <vw/Image/Filter.h>
#include <vw/Stereo/PrefilterEnum.h>

namespace vw {

  // TODO(oalexan1): Make these not use templates. It is enough for it to
  // work on an ImageView clip. Adjust the callers. At the end of day, each
  // caller works on tiles anyway, maybe with padding. So this appears very
  // feasible.

  // This is a base class that is used in other code to make sure the
  // user is passing an actual pre-processing filter as opposed to say an 'int'.
  template <class ImplT>
  struct PreFilterBase {
    inline ImplT& impl() { return static_cast<ImplT&>(*this); }
    inline ImplT const& impl() const { return static_cast<ImplT const&>(*this); }
  };

  struct NullOperation : public PreFilterBase<NullOperation> {
    template <class ImageT>
    EdgeExtensionView<ImageT,ConstantEdgeExtension>
    filter(ImageViewBase<ImageT> const& image) const {
      return edge_extend(image.impl(),ConstantEdgeExtension());
    }
  };

  // This filter does not handle invalid pixels. See prefilter_image_masked().
  struct LaplacianOfGaussian : public PreFilterBase<LaplacianOfGaussian> {
    float kernel_width;
    LaplacianOfGaussian(float size) : kernel_width(size) {}

    template <class ImageT>
    ConvolutionView<SeparableConvolutionView<ImageT, typename DefaultKernelT<typename ImageT::pixel_type>::type, ConstantEdgeExtension>, ImageView<typename DefaultKernelT<typename ImageT::pixel_type>::type>, ConstantEdgeExtension>
    filter(ImageViewBase<ImageT> const& image) const {
      return laplacian_filter(gaussian_filter(image.impl(),kernel_width));
    }
  };

  // This filter does not handle invalid pixels. See prefilter_image_masked().
  struct SubtractedMean : public PreFilterBase<SubtractedMean> {
    float kernel_width;
    SubtractedMean(float size) : kernel_width(size) {}

    template <class ImageT>
    BinaryPerPixelView<EdgeExtensionView<ImageT, ConstantEdgeExtension>,SeparableConvolutionView<ImageT, typename DefaultKernelT<typename ImageT::pixel_type>::type, ConstantEdgeExtension>,vw::ArgArgDifferenceFunctor>
    filter(ImageViewBase<ImageT> const& image) const {
      return edge_extend(image.impl(),ConstantEdgeExtension()) - gaussian_filter(image.impl(), kernel_width);
    }
  };

/// Create the selected prefilter class and apply the filter to an image.
/// - The output image is rasterized to an ImageView.
template <class ImageT>
ImageView<typename ImageT::pixel_type> 
prefilter_image(ImageViewBase<ImageT> const& image,
                PrefilterModeType prefilter_mode,
                float             prefilter_width) {

  if (prefilter_mode == PREFILTER_LOG){  // LOG
    vw::LaplacianOfGaussian prefilter(prefilter_width);
    return prefilter.filter(image);
  }
  if (prefilter_mode == PREFILTER_MEANSUB){  // Subtracted mean
    vw::SubtractedMean prefilter(prefilter_width);
    return prefilter.filter(image);
  }
  //Default: PREFILTER_NONE
  vw::NullOperation prefilter;
  return prefilter.filter(image);
}


/// Apply the selected prefilter, using only the pixels where the mask is
/// nonzero. Invalid pixels do not enter the smoothing, and are set to 0 in the
/// output, so no false edge appears at the boundary of valid data. Where all
/// pixels are valid, the result equals that of prefilter_image().
ImageView<PixelGray<float>>
prefilter_image_masked(ImageView<PixelGray<float>> const& image,
                       ImageView<uint8> const& mask,
                       PrefilterModeType prefilter_mode,
                       float prefilter_width);

} // end namespace vw

#endif//__VW_STEREO_PREFILTER_H__
