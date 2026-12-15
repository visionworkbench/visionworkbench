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

/// \file Tracks.h Build tracks of features from pairwise matches

#ifndef __VW_BUNDLEADJUSTMENT_TRACKS_H__
#define __VW_BUNDLEADJUSTMENT_TRACKS_H__

#include <map>
#include <utility>
#include <vector>

namespace vw {

  // A pair of feature indices, one in each of two images
  struct IndMatch {
    int m_left;
    int m_right;
    IndMatch(int i=0, int j=0) : m_left(i), m_right(j) {}
  };

  // Map from (cid1, cid2) -> vector of matches
  typedef std::map<std::pair<int, int>, std::vector<IndMatch>> PairWiseMatches;

  // Map from TrackID -> (ImageID -> FeatureID)
  typedef std::map<int, std::map<int, int>> TrackMap;

  // Build tracks from pairwise matches, greedily. A match grows an existing
  // track or starts a new one. It never merges two tracks, and never adds a
  // second feature from an image already in the track.
  void buildTracks(PairWiseMatches const& pairwise_matches,
                   TrackMap & pid_cid_fid);

} // namespace vw

#endif // __VW_BUNDLEADJUSTMENT_TRACKS_H__
