/******************************************************************************
  Copyright 2015 Matthew The <matthew.the@scilifelab.se>
  Licensed under the Apache License, Version 2.0 (the "License");
  you may not use this file except in compliance with the License.
  You may obtain a copy of the License at

    http://www.apache.org/licenses/LICENSE-2.0

  Unless required by applicable law or agreed to in writing, software
  distributed under the License is distributed on an "AS IS" BASIS,
  WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
  See the License for the specific language governing permissions and
  limitations under the License.

 ******************************************************************************/

#ifndef MARACLUSTER_PPMCONSENSUSMERGE_H_
#define MARACLUSTER_PPMCONSENSUSMERGE_H_

#include <cmath>
#include <cstddef>
#include <vector>

#include "MZIntensityPair.h"
#include "MSClusterMerge.h" /* for PeakWeightTable */

namespace maracluster {

/**
 * Consensus spectra for high-resolution fragment spectra.
 *
 * The consensus merge comes from MS-Cluster (MSClusterMerge), written for
 * ion-trap data: it joins peaks within a fixed number of Thomson, first inside
 * each spectrum (0.34 Th) and then across the cluster (0.22 Th). On Orbitrap-grade fragment
 * spectra, where replicate peaks agree to a few ppm, 0.22 Th is two orders of
 * magnitude too wide: it merges distinct fragments, and because each join
 * moves an intensity-weighted centroid, the surviving peak can land at an m/z
 * that no member spectrum ever recorded. Charge-3 and charge-4 isotope
 * envelopes (0.33 and 0.25 Th apart) are inside the window as well.
 *
 * This merge instead
 *
 *  - works on a ppm scale, ln(m/z), where one tolerance holds at every mass;
 *  - never joins two peaks of the *same* spectrum, since two peaks resolved by
 *    the instrument are evidence of two fragments;
 *  - splits the pooled peaks where consecutive ones lie more than
 *    numSigmas_ * ppmSigma_ apart, and segments any remaining group that would
 *    hold two peaks from one spectrum, optimally over m/z order rather than by
 *    the order the peaks happen to be visited in;
 *  - keeps the binomial occurrence weight of the existing merge, which is
 *    orthogonal to all of the above and works well.
 *
 * The peak cap is retained but can be switched off with maxPeaks_ = 0, which
 * on high-resolution data identifies more spectra than any change to the
 * merge itself.
 */
class PpmConsensusMerge {
 public:
  /** Fragment m/z scatter between two spectra of one cluster, in ppm. */
  static float ppmSigma_;
  /** Peaks further apart than this many ppmSigma_ start a new group. */
  static float numSigmas_;
  /** Most intense peaks to keep; 0 keeps all of them. */
  static unsigned int maxPeaks_;

  static void init();

  /**
   * Build a consensus spectrum from the peak lists of a cluster.
   *
   * Takes unbinned peak lists, i.e. the spectra as measured: unlike
   * MSClusterMerge::merge there is no per-spectrum join beforehand. Each
   * member is scaled to a total intensity of 1000, so the caller's own
   * normalization does not change the result.
   */
  static void merge(std::vector<std::vector<MZIntensityPair> >& cluster,
                    std::vector<MZIntensityPair>& mergedSpectrum);

  static bool mergeUnitTest();

 private:
  struct PooledPeak {
    double logMz;     /* ln(m/z) * 1e6, so that a difference is in ppm */
    double intensity; /* member normalized to a total intensity of 1000 */
    unsigned int member;
  };

  static PeakWeightTable peakWeightTable_;

  inline static bool lessLogMz(const PooledPeak& a, const PooledPeak& b) {
    return a.logMz < b.logMz;
  }

  static void poolPeaks(std::vector<std::vector<MZIntensityPair> >& cluster,
                        std::vector<PooledPeak>& peaks);
  static void groupPeaks(const std::vector<PooledPeak>& peaks,
                         size_t numMembers, std::vector<size_t>& groupIdx);
  static void segmentComponent(const std::vector<PooledPeak>& peaks,
                               size_t begin, size_t end, size_t numMembers,
                               size_t& nextGroupIdx,
                               std::vector<size_t>& groupIdx);

  /* used for unit tests */
  static inline bool isEqual(double a, double b) {
    return (std::abs(a - b) < 1e-5);
  }
};

} /* namespace maracluster */

#endif /* MARACLUSTER_PPMCONSENSUSMERGE_H_ */
