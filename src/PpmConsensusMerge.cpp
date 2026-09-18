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

#include "PpmConsensusMerge.h"

#include <algorithm>
#include <iostream>
#include <limits>

#include "SpectrumHandler.h"

namespace maracluster {

float PpmConsensusMerge::ppmSigma_ = 2.0f;
float PpmConsensusMerge::numSigmas_ = 4.0f;
unsigned int PpmConsensusMerge::maxPeaks_ = 160u;
PeakWeightTable PpmConsensusMerge::peakWeightTable_;

void PpmConsensusMerge::init() {
  peakWeightTable_.initWeights(64, 0.15f);
}

/**
 * Put every peak of every member on a ppm scale, with each member scaled to a
 * total intensity of 1000 so that members contribute comparably.
 */
void PpmConsensusMerge::poolPeaks(
    std::vector<std::vector<MZIntensityPair> >& cluster,
    std::vector<PooledPeak>& peaks) {
  peaks.clear();
  for (size_t i = 0; i < cluster.size(); ++i) {
    double totalIntensity = 0.0;
    for (size_t j = 0; j < cluster[i].size(); ++j) {
      if (cluster[i][j].intensity > 0.0 && cluster[i][j].mz > 0.0) {
        totalIntensity += cluster[i][j].intensity;
      }
    }
    if (totalIntensity <= 0.0) continue;

    const double scale = 1000.0 / totalIntensity;
    for (size_t j = 0; j < cluster[i].size(); ++j) {
      if (cluster[i][j].intensity <= 0.0 || cluster[i][j].mz <= 0.0) continue;
      PooledPeak peak;
      peak.logMz = std::log(cluster[i][j].mz) * 1e6;
      peak.intensity = cluster[i][j].intensity * scale;
      peak.member = static_cast<unsigned int>(i);
      peaks.push_back(peak);
    }
  }
  std::sort(peaks.begin(), peaks.end(), lessLogMz);
}

/**
 * Assign a group index to each pooled peak.
 *
 * Peaks are first cut into components wherever consecutive peaks lie more than
 * numSigmas_ * ppmSigma_ apart. A component holding two peaks of one spectrum
 * cannot be a single fragment and is segmented further.
 */
void PpmConsensusMerge::groupPeaks(const std::vector<PooledPeak>& peaks,
    size_t numMembers, std::vector<size_t>& groupIdx) {
  groupIdx.assign(peaks.size(), 0u);
  if (peaks.empty()) return;

  const double gap = static_cast<double>(numSigmas_) *
                     static_cast<double>(ppmSigma_);
  size_t nextGroupIdx = 0u;
  size_t begin = 0u;
  for (size_t i = 1; i <= peaks.size(); ++i) {
    if (i == peaks.size() || peaks[i].logMz - peaks[i-1].logMz > gap) {
      segmentComponent(peaks, begin, i, numMembers, nextGroupIdx, groupIdx);
      begin = i;
    }
  }
}

/**
 * Segment one component so that no group holds two peaks from one spectrum.
 *
 * Dynamic programming over the m/z order, minimising the within-group scatter
 * in units of the single-peak variance plus a constant numSigmas_^2 per group:
 * the same trade-off the gap criterion makes, applied exactly instead of
 * greedily. The single-peak variance is half the pairwise one, because
 * ppmSigma_ is measured as the difference between two spectra.
 */
void PpmConsensusMerge::segmentComponent(const std::vector<PooledPeak>& peaks,
    size_t begin, size_t end, size_t numMembers, size_t& nextGroupIdx,
    std::vector<size_t>& groupIdx) {
  const size_t numPeaks = end - begin;

  std::vector<int> seen(numMembers, -1);
  bool duplicateMember = false;
  for (size_t i = begin; i < end; ++i) {
    if (seen[peaks[i].member] == 0) {
      duplicateMember = true;
      break;
    }
    seen[peaks[i].member] = 0;
  }

  if (!duplicateMember) {
    for (size_t i = begin; i < end; ++i) groupIdx[i] = nextGroupIdx;
    ++nextGroupIdx;
    return;
  }

  const double gap = static_cast<double>(numSigmas_) *
                     static_cast<double>(ppmSigma_);
  const double peakVariance = 0.5 * static_cast<double>(ppmSigma_) *
                                    static_cast<double>(ppmSigma_);
  const double penalty = static_cast<double>(numSigmas_) *
                         static_cast<double>(numSigmas_);

  std::vector<double> bestCost(numPeaks + 1,
                               (std::numeric_limits<double>::max)());
  std::vector<size_t> bestStart(numPeaks + 1, 0u);
  bestCost[0] = 0.0;
  std::fill(seen.begin(), seen.end(), -1);

  for (size_t i = 1; i <= numPeaks; ++i) {
    double sum = 0.0, sumSquares = 0.0;
    size_t count = 0u;
    for (size_t j = i; j-- > 0; ) {
      const PooledPeak& peak = peaks[begin + j];
      /* a group holds at most one peak per spectrum, and spans at most twice
         the gap that would have cut it in the first place */
      if (seen[peak.member] == static_cast<int>(i)) break;
      if (peaks[begin + i - 1].logMz - peak.logMz > 2.0 * gap) break;
      seen[peak.member] = static_cast<int>(i);

      sum += peak.logMz;
      sumSquares += peak.logMz * peak.logMz;
      ++count;

      const double scatter = sumSquares - sum * sum / static_cast<double>(count);
      const double cost = scatter / peakVariance + penalty + bestCost[j];
      if (cost < bestCost[i]) {
        bestCost[i] = cost;
        bestStart[i] = j;
      }
    }
  }

  std::vector<size_t> starts;
  for (size_t i = numPeaks; i > 0; i = bestStart[i]) {
    starts.push_back(bestStart[i]);
  }
  for (size_t s = starts.size(); s-- > 0; ) {
    const size_t segmentEnd = (s == 0) ? numPeaks : starts[s-1];
    for (size_t i = starts[s]; i < segmentEnd; ++i) {
      groupIdx[begin + i] = nextGroupIdx;
    }
    ++nextGroupIdx;
  }
}

void PpmConsensusMerge::merge(
    std::vector<std::vector<MZIntensityPair> >& cluster,
    std::vector<MZIntensityPair>& mergedSpectrum) {
  mergedSpectrum.clear();
  const size_t numMembers = cluster.size();
  if (numMembers == 0) return;

  std::vector<PooledPeak> peaks;
  poolPeaks(cluster, peaks);
  if (peaks.empty()) return;

  std::vector<size_t> groupIdx;
  groupPeaks(peaks, numMembers, groupIdx);

  size_t numGroups = 0u;
  for (size_t i = 0; i < groupIdx.size(); ++i) {
    numGroups = (std::max)(numGroups, groupIdx[i] + 1);
  }

  std::vector<double> sumIntensity(numGroups, 0.0);
  std::vector<double> sumWeightedLogMz(numGroups, 0.0);
  std::vector<int> memberCounts(numGroups, 0);
  for (size_t i = 0; i < peaks.size(); ++i) {
    const size_t g = groupIdx[i];
    sumIntensity[g] += peaks[i].intensity;
    sumWeightedLogMz[g] += peaks[i].intensity * peaks[i].logMz;
    /* one peak per member per group, so this counts members */
    memberCounts[g] += 1;
  }

  mergedSpectrum.reserve(numGroups);
  for (size_t g = 0; g < numGroups; ++g) {
    if (sumIntensity[g] <= 0.0) continue;
    const double mz = std::exp(sumWeightedLogMz[g] / sumIntensity[g] * 1e-6);
    /* discount peaks seen in few members, as the existing merge does */
    const double intensity = sumIntensity[g] *
        peakWeightTable_.getWeight(memberCounts[g],
                                   static_cast<int>(numMembers));
    mergedSpectrum.push_back(MZIntensityPair(mz, intensity));
  }

  if (maxPeaks_ > 0u && mergedSpectrum.size() > maxPeaks_) {
    std::partial_sort(mergedSpectrum.begin(),
                      mergedSpectrum.begin() + maxPeaks_,
                      mergedSpectrum.end(),
                      SpectrumHandler::greaterIntensity);
    mergedSpectrum.resize(maxPeaks_);
  }

  std::sort(mergedSpectrum.begin(), mergedSpectrum.end(),
            SpectrumHandler::lessMZ);
}

bool PpmConsensusMerge::mergeUnitTest() {
  init();

  /* Three members with the same total intensity, so that the intensity
     weighting inside a group is symmetric and the expected m/z values below
     are exact. */
  std::vector<std::vector<MZIntensityPair> > cluster(3);

  /* One fragment, measured three times within a few ppm: one consensus peak
     at their mean. */
  cluster[0].push_back(MZIntensityPair(500.0000, 100.0));
  cluster[1].push_back(MZIntensityPair(500.0005, 100.0)); /* +1.0 ppm */
  cluster[2].push_back(MZIntensityPair(500.0010, 100.0)); /* +2.0 ppm */

  /* Two fragments 0.25 Th apart in every spectrum: a charge-4 isotope pair,
     which the existing merge joins into a peak at neither position. */
  for (size_t i = 0; i < 3; ++i) {
    cluster[i].push_back(MZIntensityPair(700.0000, 100.0));
    cluster[i].push_back(MZIntensityPair(700.2500, 50.0));
  }

  /* Two fragments 6 ppm apart, inside the 8 ppm gap, in two spectra: the
     component has to be segmented, since one spectrum cannot contribute two
     peaks to one fragment. */
  cluster[0].push_back(MZIntensityPair(900.0000, 100.0));
  cluster[0].push_back(MZIntensityPair(900.0054, 100.0));
  cluster[1].push_back(MZIntensityPair(900.0002, 100.0));
  cluster[1].push_back(MZIntensityPair(900.0056, 100.0));

  /* Two peaks seen in one member only: kept, but discounted. */
  cluster[2].push_back(MZIntensityPair(1100.0000, 100.0));
  cluster[2].push_back(MZIntensityPair(1300.0000, 100.0));

  std::vector<MZIntensityPair> mergedSpectrum;
  merge(cluster, mergedSpectrum);

  const double expectedMz[] = {500.0005, 700.0000, 700.2500,
                               900.0001, 900.0055, 1100.0000, 1300.0000};
  const size_t numExpected = sizeof(expectedMz) / sizeof(expectedMz[0]);

  bool ok = (mergedSpectrum.size() == numExpected);
  if (!ok) {
    std::cerr << "Expected " << numExpected << " consensus peaks, got "
              << mergedSpectrum.size() << "." << std::endl;
  }
  for (size_t i = 0; i < mergedSpectrum.size() && ok; ++i) {
    if (!isEqual(mergedSpectrum[i].mz, expectedMz[i])) {
      std::cerr << "Consensus peak " << i << " is at m/z "
                << mergedSpectrum[i].mz << ", should be at " << expectedMz[i]
                << "." << std::endl;
      ok = false;
    }
  }
  if (!ok) {
    std::cerr << "Consensus spectrum:" << std::endl;
    for (size_t i = 0; i < mergedSpectrum.size(); ++i) {
      std::cerr << "  " << mergedSpectrum[i].mz << " "
                << mergedSpectrum[i].intensity << std::endl;
    }
    return false;
  }

  /* Two groups with the same members and the same raw intensities have to come
     out with the same consensus intensity, whatever the members' peak lists
     looked like elsewhere; and a group seen in one member of three is
     discounted below the intensity it was pooled with. */
  double intensityAt500 = 0.0, intensityAt700 = 0.0, intensityAt1100 = 0.0;
  for (size_t i = 0; i < mergedSpectrum.size(); ++i) {
    if (isEqual(mergedSpectrum[i].mz, 500.0005)) {
      intensityAt500 = mergedSpectrum[i].intensity;
    } else if (isEqual(mergedSpectrum[i].mz, 700.0000)) {
      intensityAt700 = mergedSpectrum[i].intensity;
    } else if (isEqual(mergedSpectrum[i].mz, 1100.0000)) {
      intensityAt1100 = mergedSpectrum[i].intensity;
    }
  }
  if (!isEqual(intensityAt500, intensityAt700)) {
    std::cerr << "Consensus intensities " << intensityAt500 << " and "
              << intensityAt700 << " should have been equal." << std::endl;
    return false;
  }
  /* 100 of a total of 450, scaled to a total of 1000 */
  const double pooledIntensity = 1000.0 * 100.0 / 450.0;
  if (!(intensityAt1100 > 0.0 && intensityAt1100 < pooledIntensity)) {
    std::cerr << "A peak in one of three members has intensity "
              << intensityAt1100 << ", which is not a discounted "
              << pooledIntensity << "." << std::endl;
    return false;
  }

  return true;
}

} /* namespace maracluster */
