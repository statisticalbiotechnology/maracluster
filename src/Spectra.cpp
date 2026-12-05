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
 
#include "Spectra.h"

namespace maracluster {

void Spectra::convertToBatchSpectra(SpectrumFileList& fileList) {
  std::vector<std::string> spectrumFNs = fileList.getFilePaths();
#pragma omp parallel for schedule(dynamic, 1)                
  for (int fileIdx = 0; fileIdx < static_cast<int>(spectrumFNs.size()); ++fileIdx) {
    std::string spectrumFN = spectrumFNs[fileIdx];
    convertToBatchSpectra(spectrumFN, fileList);
  }
}

void Spectra::convertToBatchSpectra(const std::string& spectrumFN, 
    SpectrumFileList& fileList) {
  if (Globals::VERB > 1) {
    std::cerr << "Reading in spectra from " << spectrumFN << std::endl;
  }
  
  SpectrumFiles specFiles;
  std::vector<Spectrum> localSpectra;
  std::vector<ScanInfo> localScanInfos;
  std::vector<ScanIdExtended> localScanTitles;
  specFiles.getBatchSpectra(spectrumFN, fileList, localSpectra, localScanInfos, localScanTitles);
  
#pragma omp critical(append_spectra)
  {
    spectra_.insert(spectra_.end(), localSpectra.begin(), localSpectra.end());
  }
  
  if (Globals::VERB > 1) {
    std::cerr << "Read " << spectra_.size() << " mass charge states." << std::endl;
  }
}

void Spectra::readBatchSpectra(const std::string& batchSpectraFN) {
  if (Globals::VERB > 1) {
    std::cerr << "Reading in spectra from " << batchSpectraFN << std::endl;
  }

  if ( !boost::filesystem::exists( batchSpectraFN ) ) {
    std::cerr << "Ignoring missing file " << batchSpectraFN << std::endl;
    return;
  } 
  
  BinaryInterface::read<Spectrum>(batchSpectraFN, spectra_);
  
  if (Globals::VERB > 1) {
    std::cerr << "Read " << spectra_.size() << " mass charge states." << std::endl;
  }
}

void Spectra::sortSpectraByPrecMz() {
  std::sort(spectra_.begin(), spectra_.end(), lessPrecMz);
}


} /* namespace maracluster */
