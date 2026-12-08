// This file is part of https://github.com/PalamaraLab/PrepareDecoding which is released under the GPL-3.0 license.
// See accompanying LICENSE and COPYING for copyright notice and full details.

#include "DecodingQuantities.hpp"
#include "PrepareDecoding.hpp"
#include "ThinParameterTypes.hpp"
#include "Utils.hpp"
#include <cstdlib>
#include <cxxopts.hpp>
#include <fmt/core.h>

using namespace asmc;

/* DecodingQuantities prepareDecoding(std::string_view demographicFile, std::string_view discretizationFile, */
/*                                           int coalescentQuantiles, int mutationAgeIntervals, std::string_view
 * fileRoot, */
/*                                           std::string_view freqFile, double mutRate, unsigned int samples, */
/*                                           std::string_view CSFSFile) { */
int main(int argc, char* argv[]) {

  const std::string VERSION(PREPARE_DECODING_VERSION);
  const std::string YEAR("2018");
  const std::string WEBSITE("https://github.com/PalamaraLab/PrepareDecoding");

  fmt::print(R"header(
 █████╗   ███████╗  ███╗   ███╗   ██████╗
██╔══██╗  ██╔════╝  ████╗ ████║  ██╔════╝
███████║  ███████╗  ██╔████╔██║  ██║
██╔══██║  ╚════██║  ██║╚██╔╝██║  ██║
██║  ██║  ███████║  ██║ ╚═╝ ██║  ╚██████╗
╚═╝  ╚═╝  ╚══════╝  ╚═╝     ╚═╝   ╚═════╝
)header");

  fmt::print("\nAscertained Sequentially Markovian Coalescent (ASMC) - Precompute decoding quantities v.{}\n", VERSION);
  fmt::print("GNU GPL v3, Copyright (C) {} Pier Palamara\n", YEAR);
  fmt::print("Manual: {}\n\n", WEBSITE);

  cxxopts::Options options("prepare_decoding_exe", "Precompute decoding quantities for ASMC and FastSMC");

  // clang-format off
  options.add_options()
      ("D,demography",
       "Required: a demographic model file (.demo), or a built-in population code such as CEU.",
       cxxopts::value<std::string>()->default_value(""))
      ("C,CSFS",
       "File with precomputed CSFS, computed with the same demography, discretization, mutation rate and number of "
       "samples. If not specified, the CSFS is computed.",
       cxxopts::value<std::string>()->default_value(""))
      ("n,samples",
       "Number of haploid samples to be used for emission probability. Capped at the sample size of the "
       "frequencies file.",
       cxxopts::value<unsigned int>()->default_value("300"))
      ("m,mut", "Mutation rate assumed by demographic model",
       cxxopts::value<double>()->default_value("1.65e-8"))
      ("mutationQuantiles", "Not supported: ignored.",
       cxxopts::value<int>()->default_value("0"))
      ("d,discretization", "Required: a time discretization file (.disc).",
       cxxopts::value<std::string>()->default_value(""))
      ("o,outputFileRoot", "Output file root.",
       cxxopts::value<std::string>()->default_value(""))
      ("f,fileRoot", "Not supported: computing frequencies from haps files. Use --freqFile.",
       cxxopts::value<std::string>()->default_value(""))
      ("F,freqFile", "Required: a Plink .frq file of minor allele frequencies, or the built-in UKBB (which needs "
                     "--samples to be 50, 100, 200 or 300).",
       cxxopts::value<std::string>()->default_value(""))
      ("h,help", "Print this help.")
  ;
  // clang-format on

  auto result = options.parse(argc, argv);

  if (result.count("help") != 0) {
    fmt::print("{}\n", options.help());
    return EXIT_SUCCESS;
  }

  const std::string demographicFile = result["demography"].as<std::string>();
  const std::string discretizationFile = result["discretization"].as<std::string>();
  const std::string CSFSFile = result["CSFS"].as<std::string>();
  const std::string freqFile = result["freqFile"].as<std::string>();
  const std::string fileRoot = result["fileRoot"].as<std::string>();
  const std::string outputFileRoot = result["outputFileRoot"].as<std::string>();

  const unsigned int samples = result["samples"].as<unsigned int>();

  const double mutRate = result["mut"].as<double>();

  DecodingQuantities dq = prepareDecoding(Demography(demographicFile), Discretization(discretizationFile),
                                          Frequencies(freqFile, samples), CSFSFile, fileRoot, mutRate, samples);

  dq.saveDecodingQuantities(outputFileRoot);
  dq.saveIntervals(outputFileRoot);
  dq.saveCsfs(outputFileRoot);
  fmt::print("Done\n");
}


