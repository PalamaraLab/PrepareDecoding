// This file is part of https://github.com/PalamaraLab/PrepareDecoding which is released under the GPL-3.0 license.
// See accompanying LICENSE and COPYING for copyright notice and full details.

#include "Data.hpp"
#include "ThinParameterTypes.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <zlib.h>

#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>

using Catch::Matchers::ContainsSubstring;

namespace asmc {

TEST_CASE("Data explicit constructor, no hap file found", "[Data]") {

  CHECK_THROWS_WITH(Data("some/path"), ContainsSubstring("No haps file found at some/path"));

//  Data data("test/data/data");
}

TEST_CASE("Data read frequency file", "[Data]") {

   std::vector<double> freq{0.1684, 0.03716, 0.1382, 0.1465, 0.1098};
   std::vector<unsigned int> counts{302964, 304088, 303726, 287624, 303648};
   std::vector<unsigned int> minorAlleles{51019, 11299, 41974, 42136, 33340};

   {
     Data data;
     data.addFreq(Frequencies(PREPARE_DECODING_TEST_DIR "/data/example.frq"));
     CHECK(data.getAllSNPsFreq() == freq);
     CHECK(data.getAllSNPsAlleleCounts() == counts);
     CHECK(data.getAllSNPsMinorAlleles() == minorAlleles);
   }

   SECTION("gzipped") {
     // Write a gzipped copy of the example file, and read it back from its file root
     const auto root = std::filesystem::temp_directory_path() / "prepare_decoding_example";
     const auto gzPath = std::filesystem::path(root.string() + ".frq.gz");
     std::ifstream plain(PREPARE_DECODING_TEST_DIR "/data/example.frq");
     const std::string contents{std::istreambuf_iterator<char>(plain), std::istreambuf_iterator<char>()};
     gzFile gzOut = gzopen(gzPath.string().c_str(), "w");
     REQUIRE(gzOut != nullptr);
     gzwrite(gzOut, contents.data(), static_cast<unsigned int>(contents.size()));
     gzclose(gzOut);

     Data data;
     const Frequencies frequencies(root.string());
     REQUIRE(frequencies.isGz());
     data.addFreq(frequencies);
     CHECK(data.getAllSNPsFreq() == freq);
     CHECK(data.getAllSNPsAlleleCounts() == counts);
     CHECK(data.getAllSNPsMinorAlleles() == minorAlleles);
     std::filesystem::remove(gzPath);
   }
}

TEST_CASE("Data compute frequencies from haps file", "[Data]") {

  // Three markers in four haploid samples: each marker's counts are its own
  const std::string haps = "1 snp1 100 A G 0 1 1 0\n"
                           "1 snp2 200 A G 1 1 1 0\n"
                           "1 snp3 300 A G 0 0 0 0\n";
  const std::vector<double> freq{0.5, 0.25, 0.0};
  const std::vector<unsigned int> counts{4, 4, 4};
  const std::vector<unsigned int> minorAlleles{2, 1, 0};

  const auto root = (std::filesystem::temp_directory_path() / "prepare_decoding_haps_example").string();

  SECTION("plain") {
    const auto path = root + ".haps";
    std::ofstream(path) << haps;
    Data data(root);
    std::filesystem::remove(path);
    CHECK(data.getAllSNPsFreq() == freq);
    CHECK(data.getAllSNPsAlleleCounts() == counts);
    CHECK(data.getAllSNPsMinorAlleles() == minorAlleles);
    CHECK(data.getHaploidSampleSize() == 4u);
  }

  SECTION("gzipped") {
    const auto path = root + ".haps.gz";
    gzFile gzOut = gzopen(path.c_str(), "w");
    REQUIRE(gzOut != nullptr);
    gzwrite(gzOut, haps.data(), static_cast<unsigned int>(haps.size()));
    gzclose(gzOut);
    Data data(root);
    std::filesystem::remove(path);
    CHECK(data.getAllSNPsFreq() == freq);
    CHECK(data.getAllSNPsMinorAlleles() == minorAlleles);
  }
}

} // namespace asmc
