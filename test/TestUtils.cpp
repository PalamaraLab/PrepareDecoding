// This file is part of https://github.com/PalamaraLab/PrepareDecoding which is released under the GPL-3.0 license.
// See accompanying LICENSE and COPYING for copyright notice and full details.

#include "Utils.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <zlib.h>

#include <filesystem>
#include <string>
#include <vector>

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

namespace asmc {

TEST_CASE("Util: hypergeometric PMF specific values", "[Utils]") {

  Catch::StringMaker<double>::precision = 18;

  CHECK_THAT(hypergeometricPmf(10'000, 4'270, 300, 87), WithinRel(2.209102501827205049068452429E-7, 1e-13));
  CHECK_THAT(hypergeometricPmf(10'000, 4'270, 300, 128), WithinRel(0.047240111763330826329736938358, 1e-13));

  // Population sizes typical of biobank allele counts: exact values from integer arithmetic
  CHECK_THAT(hypergeometricPmf(302'964, 51'019, 50, 0), WithinRel(9.894190203784654e-05, 1e-13));
  CHECK_THAT(hypergeometricPmf(302'964, 51'019, 50, 5), WithinRel(0.07143532200981233, 1e-13));
  CHECK_THAT(hypergeometricPmf(302'964, 51'019, 50, 25), WithinRel(5.712933845048136e-08, 1e-13));

  // Zero where the sample can't contain that many failures
  CHECK(hypergeometricPmf(1'000, 997, 50, 2) == 0.0);
}

TEST_CASE("Util: hypergeometric PMF sums to one", "[Utils]") {

  Catch::StringMaker<double>::precision = 18;

  const int populationSize = 12'345;
  const int numberOfSuccesses = 6'789;
  const int sampleSize = 300;

  double total_probability = 0.0;
  for (int observedSuccesses = 0; observedSuccesses < sampleSize; ++observedSuccesses) {
    total_probability += hypergeometricPmf(populationSize, numberOfSuccesses, sampleSize, observedSuccesses);
  }

  CHECK_THAT(total_probability, WithinAbs(1.0, 1e-9));
}

std::vector<std::string> readLinesFromGzFile(const std::string& fileName) {

  CHECK(std::filesystem::is_regular_file(std::filesystem::path(fileName)));

  auto gzFile = gzopen(fileName.c_str(), "r");
  std::vector<std::string> lines;

  while (!gzeof(gzFile)) {
    lines.emplace_back(readNextLineFromGzip(gzFile));
  }

  gzclose(gzFile);

  return lines;
}

TEST_CASE("Util: read gz lines from basic file", "[Utils]") {

  // Basic file, newline at end
  {
    const auto lines = readLinesFromGzFile(PREPARE_DECODING_TEST_DIR "/data/util/newline_at_end.gz");
    CHECK(lines.size() == 4);
    CHECK(lines.at(0) == "line 1");
    CHECK(lines.at(1) == "line 2");
    CHECK(lines.at(2) == "line 3");
    CHECK(lines.at(3).empty());
  }

  // Basic file, no newline at end
  {
    const auto lines = readLinesFromGzFile(PREPARE_DECODING_TEST_DIR "/data/util/no_newline_at_end.gz");
    CHECK(lines.size() == 3);
    CHECK(lines.at(0) == "line 1");
    CHECK(lines.at(1) == "line 2");
    CHECK(lines.at(2) == "line 3");
  }
}
TEST_CASE("Util: read gz lines of length 1 less than buffer", "[Utils]") {

  // Line with 511 z characters and newline
  {
    const auto lines = readLinesFromGzFile(PREPARE_DECODING_TEST_DIR "/data/util/511z_newline.gz");
    CHECK(lines.size() == 3);
    CHECK(lines.at(0) == "Next line has 511 z:");
    CHECK(lines.at(1) == std::string(511, 'z'));
    CHECK(lines.at(2).empty());
  }

  // Line with 511 z characters and no newline
  {
    const auto lines = readLinesFromGzFile(PREPARE_DECODING_TEST_DIR "/data/util/511z_no_newline.gz");
    CHECK(lines.size() == 2);
    CHECK(lines.at(0) == "Next line has 511 z:");
    CHECK(lines.at(1) == std::string(511, 'z'));
  }
}

TEST_CASE("Util: read gz lines of length same as buffer", "[Utils]") {

  // Line with 512 z characters and newline
  {
    const auto lines = readLinesFromGzFile(PREPARE_DECODING_TEST_DIR "/data/util/512z_newline.gz");
    CHECK(lines.size() == 3);
    CHECK(lines.at(0) == "Next line has 512 z:");
    CHECK(lines.at(1) == std::string(512, 'z'));
    CHECK(lines.at(2).empty());
  }

  // Line with 512 z characters and no newline
  {
    const auto lines = readLinesFromGzFile(PREPARE_DECODING_TEST_DIR "/data/util/512z_no_newline.gz");
    CHECK(lines.size() == 2);
    CHECK(lines.at(0) == "Next line has 512 z:");
    CHECK(lines.at(1) == std::string(512, 'z'));
  }
}

TEST_CASE("Util: read gz lines of length 1 more than buffer", "[Utils]") {

  // Line with 513 z characters and newline
  {
    const auto lines = readLinesFromGzFile(PREPARE_DECODING_TEST_DIR "/data/util/513z_newline.gz");
    CHECK(lines.size() == 3);
    CHECK(lines.at(0) == "Next line has 513 z:");
    CHECK(lines.at(1) == std::string(513, 'z'));
    CHECK(lines.at(2).empty());
  }

  // Line with 513 z characters and no newline
  {
    const auto lines = readLinesFromGzFile(PREPARE_DECODING_TEST_DIR "/data/util/513z_no_newline.gz");
    CHECK(lines.size() == 2);
    CHECK(lines.at(0) == "Next line has 513 z:");
    CHECK(lines.at(1) == std::string(513, 'z'));
  }
}

TEST_CASE("Util: read gz lines that are very long", "[Utils]") {

  // Line with 8192 z characters and newline
  {
    const auto lines = readLinesFromGzFile(PREPARE_DECODING_TEST_DIR "/data/util/very_long_line_newline.gz");
    CHECK(lines.size() == 3);
    CHECK(lines.at(0) == "Next line has 8192 z:");
    CHECK(lines.at(1) == std::string(8192, 'z'));
    CHECK(lines.at(2).empty());
  }

  // Line with 8192 z characters and no newline
  {
    const auto lines = readLinesFromGzFile(PREPARE_DECODING_TEST_DIR "/data/util/very_long_line_no_newline.gz");
    CHECK(lines.size() == 2);
    CHECK(lines.at(0) == "Next line has 8192 z:");
    CHECK(lines.at(1) == std::string(8192, 'z'));
  }
}

TEST_CASE("Util: read gz lines with miscellaneous checks", "[Utils]") {

  // Completely empty file
  {
    const auto lines = readLinesFromGzFile(PREPARE_DECODING_TEST_DIR "/data/util/empty_file.gz");
    CHECK(lines.size() == 1);
    CHECK(lines.at(0).empty());
  }

  // File containing only newline characters
  {
    const auto lines = readLinesFromGzFile(PREPARE_DECODING_TEST_DIR "/data/util/only_newline_characters.gz");
    CHECK(lines.size() == 3);
    CHECK(lines.at(0).empty());
    CHECK(lines.at(1).empty());
    CHECK(lines.at(2).empty());
  }
}

} // namespace asmc
