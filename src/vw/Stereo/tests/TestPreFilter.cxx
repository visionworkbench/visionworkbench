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


#include <test/Helpers.h>

#include <vw/Stereo/PreFilter.h>

#include <algorithm>
#include <cmath>

using namespace vw;

template <typename PixelT>
class PreProcess : public ::testing::Test {
protected:
  PreProcess() {}

  typedef ImageView<PixelT> image_type;
  image_type input;

  virtual void SetUp() {
    input.set_size(4,4);
    int32 count = 0;
    for (PixelT* p = &input(0,0); p < &input(3,3)+1; p++) {
      count++;
      *p = PixelT(count);
    }
  }
};

typedef PreProcess<PixelGray<uint8> > PreProcessGRAYU8;
typedef PreProcess<PixelGray<int16> > PreProcessGRAYI16;
typedef PreProcess<PixelGray<float> > PreProcessGRAYF32;

TEST_F(PreProcessGRAYU8, NullFilter) {
  image_type result =
    NullOperation().filter(input);
  EXPECT_VW_EQ(input, result);
}

TEST_F(PreProcessGRAYU8, LOGFilter) {
  image_type result =
    LaplacianOfGaussian(25).filter(input);
  image_type truth =
    laplacian_filter(gaussian_filter(input, 25));
  EXPECT_VW_EQ(truth, result);
}

TEST_F(PreProcessGRAYU8, ZeroMeanFilter) {
  image_type result =
    SubtractedMean(25).filter(input);
  image_type truth =
    input - gaussian_filter(input, 25);
  EXPECT_VW_EQ(truth, result);
}

TEST_F(PreProcessGRAYI16, NullFilter) {
  image_type result =
    NullOperation().filter(input);
  EXPECT_VW_EQ(input, result);
}

TEST_F(PreProcessGRAYI16, LOGFilter) {
  image_type result =
    LaplacianOfGaussian(25).filter(input);
  image_type truth =
    laplacian_filter(gaussian_filter(input, 25));
  EXPECT_VW_EQ(truth, result);
}

TEST_F(PreProcessGRAYI16, ZeroMeanFilter) {
  image_type result =
    SubtractedMean(25).filter(input);
  image_type truth =
    input - gaussian_filter(input, 25);
  EXPECT_VW_EQ(truth, result);
}

TEST_F(PreProcessGRAYF32, NullFilter) {
  image_type result =
    NullOperation().filter(input);
  EXPECT_VW_EQ(input, result);
}

TEST_F(PreProcessGRAYF32, LOGFilter) {
  image_type result =
    LaplacianOfGaussian(25).filter(input);
  image_type truth =
    laplacian_filter(gaussian_filter(input, 25));
  EXPECT_VW_EQ(truth, result);
}

TEST_F(PreProcessGRAYF32, ZeroMeanFilter) {
  image_type result =
    SubtractedMean(25).filter(input);
  image_type truth =
    input - gaussian_filter(input, 25);
  EXPECT_VW_EQ(truth, result);
}

// With all pixels valid, the masked prefilter equals the plain one
TEST(PreFilterMasked, AllValid) {
  ImageView<PixelGray<float>> image(20, 15);
  for (int col = 0; col < image.cols(); col++)
    for (int row = 0; row < image.rows(); row++)
      image(col, row) = PixelGray<float>(std::sin(0.3 * col) + 0.1 * row * row);
  ImageView<uint8> mask(20, 15);
  fill(mask, 255);
  for (PrefilterModeType mode: {PREFILTER_LOG, PREFILTER_MEANSUB}) {
    ImageView<PixelGray<float>> plain = prefilter_image(image, mode, 1.4);
    ImageView<PixelGray<float>> masked = prefilter_image_masked(image, mask, mode, 1.4);
    EXPECT_VW_EQ(plain, masked);
  }
}

// A flat image whose no-data half was filled with another value. The plain
// prefilter makes a false edge at the boundary, the masked one does not.
TEST(PreFilterMasked, NoFalseEdge) {
  int cols = 30, rows = 10;
  ImageView<PixelGray<float>> image(cols, rows);
  ImageView<uint8> mask(cols, rows);
  for (int col = 0; col < cols; col++) {
    for (int row = 0; row < rows; row++) {
      bool valid = (col < cols/2);
      image(col, row) = PixelGray<float>(valid ? 5.0 : 100.0);
      mask(col, row) = valid ? 255 : 0;
    }
  }
  for (PrefilterModeType mode: {PREFILTER_LOG, PREFILTER_MEANSUB}) {
    ImageView<PixelGray<float>> plain = prefilter_image(image, mode, 1.4);
    ImageView<PixelGray<float>> masked = prefilter_image_masked(image, mask, mode, 1.4);
    double max_plain = 0.0, max_masked = 0.0;
    for (int col = 0; col < cols; col++) {
      for (int row = 0; row < rows; row++) {
        max_masked = std::max(max_masked, double(std::abs(masked(col, row).v())));
        if (mask(col, row) != 0)
          max_plain = std::max(max_plain, double(std::abs(plain(col, row).v())));
      }
    }
    EXPECT_GT(max_plain, 1.0);
    EXPECT_LT(max_masked, 1e-4);
  }
}
