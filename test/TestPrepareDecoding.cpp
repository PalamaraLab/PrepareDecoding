// This file is part of https://github.com/PalamaraLab/PrepareDecoding which is released under the GPL-3.0 license.
// See accompanying LICENSE and COPYING for copyright notice and full details.

#include "PrepareDecoding.hpp"

#include "DefaultDemographies.hpp"

#include <catch2/catch_test_macros.hpp>

#include <limits>
#include <utility>
#include <vector>

namespace asmc {

TEST_CASE("Discretization boundaries from interval pairs and additional points", "[PrepareDecoding]") {

  // The CEU demography, without the infinite time getDemographicInfo appends, as calculateCsfsAndDecodingQuantities
  // passes it
  auto [times, sizes] = getDemographicInfo(Demography("CEU"));
  times.pop_back();
  sizes.pop_back();

  const std::vector<std::pair<double, int>> threeIntervalsOf30{{30.0, 3}};
  const double inf = std::numeric_limits<double>::infinity();

  SECTION("no additional points: the fixed boundaries, then infinity") {
    // This used to hang, searching to infinity for a quantile that wasn't needed
    const auto boundaries = getDiscretizationInfo(Discretization(threeIntervalsOf30, 0), times, sizes);
    REQUIRE(boundaries == std::vector<double>{0.0, 30.0, 60.0, 90.0, inf});
  }

  SECTION("additional points: one more boundary each, after the fixed ones, then infinity") {
    const auto boundaries = getDiscretizationInfo(Discretization(threeIntervalsOf30, 2), times, sizes);
    REQUIRE(boundaries.size() == 7);
    const std::vector<double> fixedBoundaries(boundaries.begin(), boundaries.begin() + 4);
    REQUIRE(fixedBoundaries == std::vector<double>{0.0, 30.0, 60.0, 90.0});
    REQUIRE(boundaries.at(4) > 90.0);
    REQUIRE(boundaries.at(5) > boundaries.at(4));
    REQUIRE(boundaries.back() == inf);
  }
}

TEST_CASE("Test prepare decoding", "[PrepareDecoding]") {

//  auto dq1 = calculateCsfsAndPrepareDecoding(
//      Demography("CEU"),
//      Discretization({std::make_pair(12.3, 50)}, 50),
//      PREPARE_DECODING_TEST_DIR "/regression/",
//      Frequencies("UKBB", 50), 1.65e-8, 50);
//
//  auto dq2 = calculateCsfsAndPrepareDecoding(
//      Demography("CEU"),
//      Discretization(std::vector<double>{}, 150),
//      PREPARE_DECODING_TEST_DIR "/regression/",
//      Frequencies("UKBB", 50), 1.65e-8, 50);

}

} // namespace asmc
