// This file is part of https://github.com/PalamaraLab/PrepareDecoding which is released under the GPL-3.0 license.
// See accompanying LICENSE and COPYING for copyright notice and full details.

#include "Data.hpp"
#include "EigenTypes.hpp"
#include "Utils.hpp"

#include <cstring>
#include <fmt/core.h>
#include <fmt/ranges.h>

#include <algorithm>
#include <array>
#include <exception>
#include <filesystem>
#include <fstream>
#include <sstream>

namespace asmc {

namespace fs = std::filesystem;

Data::Data(std::string_view hapsFileRoot) : mFreq{hapsFileRoot} {
  if (mFreq.isFile()) {
    if (mFreq.isGz()) {
      readMinorAlleleFrequenciesGz(mFreq.getFreqIdentifier());
    } else {
      readMinorAlleleFrequencies(mFreq.getFreqIdentifier());
    }
  } else {
    computeMinorAlleleFrequenciesFromHaps(hapsFileRoot);
  }
}

void Data::addFreq(const Frequencies& freq) {
  mFreq = freq;
  if(mFreq.isBuiltIn()) {
    setHaploidSampleSize(mFreq.getNumSamples());
  } else if (mFreq.isGz()) {
    readMinorAlleleFrequenciesGz(mFreq.getFreqIdentifier());
  } else {
    readMinorAlleleFrequencies(mFreq.getFreqIdentifier());
  }
}

std::vector<double> Data::getAllSNPsFreq() { return mAllSNPsFreq; }
std::vector<unsigned int> Data::getAllSNPsMinorAlleles() { return mAllSNPsMinorAlleles; }
std::vector<unsigned int> Data::getAllSNPsAlleleCounts() { return mAllSNPsAlleleCounts; }

void Data::readMinorAlleleFrequenciesLine(const std::string& line) {
  // only call from one of the readMinorAlleleFrequencies* functions
  std::stringstream tokens(line);
  char A1 = {}, A2 = {};
  int chr = {};
  std::string SNP;
  double freq = {};
  unsigned int sampleSize = {};
  tokens >> chr >> SNP >> A1 >> A2 >> freq >> sampleSize;
  mHaploidSampleSize = std::max(mHaploidSampleSize, sampleSize);
  mAllSNPsFreq.emplace_back(freq);
  mAllSNPsMinorAlleles.emplace_back(
      static_cast<unsigned int>(static_cast<double>(sampleSize) * freq));
  mAllSNPsAlleleCounts.emplace_back(sampleSize);
}

void Data::readMinorAlleleFrequenciesGz(std::string_view freqFile) {
  const std::string fileName(freqFile);
  auto gzFile = gzopen(fileName.c_str(), "r");
  if(gzFile) {
    readNextLineFromGzip(gzFile);  // ignore header
    while(!gzeof(gzFile)) {
      const std::string line = readNextLineFromGzip(gzFile);
      if (!line.empty()) readMinorAlleleFrequenciesLine(line);
    }
    gzclose(gzFile);
  } else {
    throw std::runtime_error(fmt::format("Could not read freq file: {}", freqFile));
  }
}

void Data::readMinorAlleleFrequencies(std::string_view freqFile) {
  std::ifstream file{std::string(freqFile)};
  if (file.is_open()) {
    std::string line;
    std::getline(file, line);  // Ignore header
    while(std::getline(file, line)) readMinorAlleleFrequenciesLine(line);
    file.close();
  } else {
    throw std::runtime_error(fmt::format("Could not read freq file: {}", freqFile));
  }
}

void Data::computeMinorAlleleFrequenciesFromHaps(std::string_view hapsFileRoot) {
  const std::string hapsFileName = identifyAppropriateHapsFile(hapsFileRoot);
  int markers = 0;
  int monomorphic = 0;

  // Each line is one marker: five descriptive columns, then one 0/1 allele per haploid sample
  const auto processLine = [&](const std::string& line) {
    std::stringstream tokens(line);
    std::string token;
    for (int i = 0; i < 5; i++) {
      tokens >> token;  // ignore the first five tokens
    }
    unsigned int DAcount = 0;
    unsigned int samples = 0;
    while (tokens >> token) {
      if (token == "1") DAcount++;
      samples++;
    }
    mHaploidSampleSize = std::max(mHaploidSampleSize, samples);
    if (samples % 2 != 0)
      throw std::runtime_error("Haps file contains a line with odd haploid sample size.");
    if (DAcount > samples / 2)
      DAcount = samples - DAcount;
    const double DAFreq = DAcount / static_cast<double>(samples);
    mAllSNPsFreq.emplace_back(std::min(DAFreq, 1 - DAFreq));
    mAllSNPsMinorAlleles.emplace_back(DAcount);
    mAllSNPsAlleleCounts.emplace_back(samples);
    if (DAcount == 0)
      monomorphic++;
    markers++;
  };

  if (fs::path(hapsFileName).extension() == ".gz") {
    auto gzFile = gzopen(hapsFileName.c_str(), "r");
    if (!gzFile) {
      throw std::runtime_error(fmt::format("Could not open haps file: {}", hapsFileName));
    }
    while (!gzeof(gzFile)) {
      const std::string line = readNextLineFromGzip(gzFile);
      if (!line.empty()) processLine(line);
    }
    gzclose(gzFile);
  } else {
    std::ifstream hapsFile(hapsFileName);
    if (!hapsFile.is_open()) {
      throw std::runtime_error(fmt::format("Could not open haps file: {}", hapsFileName));
    }
    std::string line;
    while (std::getline(hapsFile, line)) {
      if (!line.empty()) processLine(line);
    }
  }

  fmt::print("Computed frequencies for {} haploid samples and {} markers, {} of which are monomorphic.\n",
             mHaploidSampleSize, markers, monomorphic);
}

std::string Data::identifyAppropriateHapsFile(std::string_view hapsFileRoot) {
  const std::array<std::string, 4> permittedHapsExt = {".hap.gz", ".hap", ".haps.gz", ".haps"};

  auto use_ext = std::find_if(permittedHapsExt.begin(), permittedHapsExt.end(), [hapsFileRoot](std::string_view ext) {
    return fs::exists(fmt::format("{}{}", hapsFileRoot, ext));
  });

  if (use_ext == permittedHapsExt.end()) {
    throw std::runtime_error(fmt::format("No haps file found at {} with any of the following extensions: {}",
                                         hapsFileRoot, permittedHapsExt));
  }

  return fmt::format("{}{}", hapsFileRoot, *use_ext);
}


const Frequencies& Data::getFreq() const {
  return mFreq;
}

void Data::setHaploidSampleSize(unsigned haploidSampleSize) {
  mHaploidSampleSize = haploidSampleSize;
}

} // namespace asmc
