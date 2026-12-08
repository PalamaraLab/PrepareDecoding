//    This file is part of ASMC, developed by Pier Francesco Palamara.
//
//    ASMC is free software: you can redistribute it and/or modify
//    it under the terms of the GNU General Public License as published by
//    the Free Software Foundation, either version 3 of the License, or
//    (at your option) any later version.
//
//    ASMC is distributed in the hope that it will be useful,
//    but WITHOUT ANY WARRANTY; without even the implied warranty of
//    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//    GNU General Public License for more details.
//
//    You should have received a copy of the GNU General Public License
//    along with ASMC.  If not, see <https://www.gnu.org/licenses/>.

#include "Transition.hpp"
#include "EigenTypes.hpp"

#include <fmt/core.h>
#include <fmt/ranges.h>

#include <array>
#include <cassert>
#include <vector>

#include <unsupported/Eigen/MatrixFunctions>

namespace asmc {

std::string getTransitionTypeString(TransitionType tt) {
  switch (tt) {
  case TransitionType::SMC:
    return "SMC";
  case TransitionType::SMC1:
    return "SMC1";
  case TransitionType::CSC:
    return "CSC";
  }
  return "";
}

std::vector<double> Transition::getTimeExponentialQuantiles(int numQuantiles, const std::vector<double>& timeVector,
                                                            const std::vector<double>& sizeFromVector) {
  assert(!timeVector.empty());
  assert(timeVector.size() == sizeFromVector.size());
  assert(timeVector.back() != std::numeric_limits<double>::infinity());

  // Add infinity to the end of the time vector for any quantiles lying past the final time point
  std::vector<double> timesWithInf = timeVector;
  timesWithInf.push_back(std::numeric_limits<double>::infinity());

  // We choose an arbitrary small time step
  const double timeStep = 0.1;

  double pNotCoal = 1.0;
  double nextQuantile = 1.0 / numQuantiles;
  std::vector<double> quantiles{0.0};

  // A single quantile is the start time, 0. The loop below would never return: it returns only once it finds a second
  // quantile, and its last interval runs to infinity.
  if (numQuantiles <= 1) {
    return quantiles;
  }

  for (auto i = 0ul; i < timesWithInf.size() - 1; i++) {
    const double tStart = timesWithInf.at(i);
    const double tEnd = timesWithInf.at(i + 1);
    const double notCoalRate = 1.0 - timeStep / sizeFromVector.at(i);

    unsigned int count = 0u;
    double t = tStart;
    while (t < tEnd) {

      // Calculate the new prob of not coalescing, avoiding repeated *=
      double newPNotCoal = pNotCoal * std::pow(notCoalRate, count);

      if (1.0 - newPNotCoal > nextQuantile) {
        // Store the current time, and increment the next quantile fence by a slice of size 1.0 / numQuantiles,
        // but without accumulating error with a += every time
        quantiles.push_back(t);
        nextQuantile = static_cast<double>(quantiles.size()) / static_cast<double>(numQuantiles);

        // If the next quantile is 1.0 we're done: check this with the length of the vector to avoid any floating point
        // shenanigans
        if (quantiles.size() == static_cast<std::size_t>(numQuantiles)) {
          return quantiles;
        }
      }
      count++;
      t = tStart + count * timeStep;
    }

    // Update the prob of not coalescing, avoiding repeated *=
    pNotCoal *= std::pow(notCoalRate, count - 1);
  }
  return quantiles;
}

// unoptimized
std::vector<double> Transition::getTimeErlangQuantiles(int numQuantiles, const std::vector<double>& timeVector,
                                                       const std::vector<double>& sizeFromVector) {
  double slice = 1. / numQuantiles;
  double nextQuant = slice;
  double timeStep = 0.1;
  std::vector<double> quantiles;
  quantiles.push_back(0.);
  double normalizer = 0.;
  double pNotCoal = 1.;
  const double MAX_T = sizeFromVector.back() * 20; //  10 times the ancestral size
  for (unsigned i = 0; i < timeVector.size() - 1; i++) {
    double coalRate = timeStep / sizeFromVector[i];
    double notCoalRate = 1 - coalRate;
    // A floating-point counter: t accumulates rounding as it steps, and the quantiles depend on exactly those values
    for (double t = timeVector[i]; t < timeVector[i + 1] && t < MAX_T; t += timeStep) { // NOLINT(bugprone-float-loop-counter)
      pNotCoal *= notCoalRate;
      normalizer += t * coalRate * pNotCoal;
    }
  }
  pNotCoal = 1.;
  double normalizedCumulative = 0.;
  for (unsigned i = 0; i < timeVector.size() - 1; i++) {
    double coalRate = timeStep / sizeFromVector[i];
    double notCoalRate = 1 - coalRate;
    for (double t = timeVector[i]; t < timeVector[i + 1] && t < MAX_T; t += timeStep) { // NOLINT(bugprone-float-loop-counter)
      pNotCoal *= notCoalRate;
      normalizedCumulative += t * coalRate * pNotCoal / normalizer;
      if (normalizedCumulative >= nextQuant) {
        nextQuant += slice;
        quantiles.push_back(std::round(t * 1000.) / 1000.);
        if (nextQuant >= 1.0) return quantiles;
      }   
    }
  }
  return quantiles;
}

Transition::Transition(std::vector<double> timeVector, std::vector<double> sizeVector, std::vector<double> discretization, TransitionType type) :
  mTime(std::move(timeVector)), mSize(std::move(sizeVector)), mDiscretization(std::move(discretization)),
  mType(type) {
  // Logger.getLogger().setLevel(LOGLEVEL)i;
  mTimeVectorPlusInfinity = mTime;
  mTimeVectorPlusInfinity.push_back(std::numeric_limits<double>::infinity());
  mExpectedTimes = expectedIntervalTimesPiecewise();
  mStates = static_cast<unsigned int>(mDiscretization.size()) - 1;
  computeCoalescentVectors();
}

mat_dt Transition::identity(TransitionType type) {
  if (type == TransitionType::CSC) {
    return four_dt::Identity();
  } else {
    return three_dt::Identity();
  }
}
    
std::tuple<vec_dt, vec_dt, vec_dt, vec_dt> Transition::getLinearTimeDecodingQuantitiesAndMatrixGivenDistance(double rho) {
  auto [omegasAtBoundaries, omegasAtExpectedTimes] = getOmegas(rho, mType);
  vec_dt D(mStates);
  vec_dt B(mStates - 1);
  vec_dt U(mStates - 1);
  vec_dt RR(mStates - 1);
  D.setZero();
  B.setZero();
  U.setZero();
  RR.setZero();

  // others should be computed only for i > 0
  D[0] = (mType == TransitionType::CSC)
    ? omegasAtExpectedTimes(0, 0) + mProbCoalesceBetweenExpectedTimesAndUpperLimit[0] *
      (omegasAtExpectedTimes(0, 1) + omegasAtExpectedTimes(0, 2)) + omegasAtExpectedTimes(0, 3) - omegasAtBoundaries(0, 3)
    : omegasAtExpectedTimes(0, 0) + mProbCoalesceBetweenExpectedTimesAndUpperLimit[0] *
      omegasAtExpectedTimes(0, 1) + omegasAtExpectedTimes(0, 2) - omegasAtBoundaries(0, 2);

  // now compute all for each i
  for (unsigned i = 1; i < mStates; i++) {
    D[i] = ((mType == TransitionType::CSC)
      ? omegasAtExpectedTimes(i, 0) + mProbCoalesceBetweenExpectedTimesAndUpperLimit[i] *
        (omegasAtExpectedTimes(i, 1) + omegasAtExpectedTimes(i, 2)) + omegasAtExpectedTimes(i, 3) - omegasAtBoundaries(i, 3)
      : omegasAtExpectedTimes(i, 0) + mProbCoalesceBetweenExpectedTimesAndUpperLimit[i] *
        omegasAtExpectedTimes(i, 1) + omegasAtExpectedTimes(i, 2) - omegasAtBoundaries(i, 2));
    B[i - 1] = ((mType == TransitionType::CSC)
      ? omegasAtBoundaries(i, 3) - omegasAtBoundaries.row(i - 1)(0, 3)
      : omegasAtBoundaries(i, 2) - omegasAtBoundaries.row(i - 1)(0, 2));
  }
  // do U and RR up to states - 2
  for (unsigned i = 0; i < mStates - 2; i++) {
    double omegaSi = (mType == TransitionType::CSC)
      ? omegasAtExpectedTimes.row(i)(0, 1) + omegasAtExpectedTimes.row(i)(0, 2)
      : omegasAtExpectedTimes.row(i)(0, 1);
    double omegaSiplus1 = (mType == TransitionType::CSC)
      ? omegasAtExpectedTimes.row(i + 1)(0, 1) + omegasAtExpectedTimes.row(i + 1)(0, 2)
      : omegasAtExpectedTimes.row(i + 1)(0, 1);
    U[i] = omegaSi * (1 - mProbCoalesceBetweenExpectedTimesAndUpperLimit[i]) *
      (1 - mProbNotCoalesceBetweenTimeIntervals[i + 1]);
    // rho == 0 --> transition is identity, ratios are 0/0. Avoid NaN by setting to 1.
    RR[i] = ((rho == 0) ? 1. : omegaSi * mProbNotCoalesceBetweenExpectedTimes[i] / omegaSiplus1);
  }
  // do last for U
  double omegaSi = (mType == TransitionType::CSC)
    ? omegasAtExpectedTimes.row(mStates - 2)(0, 1) + omegasAtExpectedTimes.row(mStates - 2)(0, 2)
    : omegasAtExpectedTimes.row(mStates - 2)(0, 1);
  U[mStates - 2] = omegaSi * (1 - mProbCoalesceBetweenExpectedTimesAndUpperLimit[mStates - 2]) *
    (1 - mProbNotCoalesceBetweenTimeIntervals[mStates - 1]);

  // TODO: What goes in last element of RR
  return std::make_tuple(D, B, U, RR);
}

// can change this for other models (e.g. piecewise exponential)
mat_dt Transition::getExponentiatedTransitionMatrix(double N, double r, double time, TransitionType type) {
  three_dt mat3;
  double rho = 2 * r * time;
  double eta = 1 / N * time;
  switch (type) {
    case TransitionType::SMC: {
      mat3 << -rho,  rho,   0,
                 0, -eta, eta,
                 0,    0,   0;
      return mat3.exp();
    }
    case TransitionType::SMC1: {
      mat3 << -rho,    rho,   0,
               eta, -2*eta, eta,
                 0,      0,   0;
      return mat3.exp();
    }
    case TransitionType::CSC: {
      four_dt mat4;
      mat4 << -rho,                  rho,        0,   0,
               eta, -(2 * eta + rho / 2),  rho / 2, eta,
                 0,              4 * eta, -5 * eta, eta,
                 0,                    0,        0,   0;
      return mat4.exp();
     }
     default:
      throw std::runtime_error("Unknown transition matrix requested.");
    }
}

// getLinearTimeDecodingQuantitiesGivenTransition and transitionMatrix are unused: they build the full (quadratic)
// transition matrix that getLinearTimeDecodingQuantitiesAndMatrixGivenDistance avoids, and are kept as a reference.

// note: can compute these in linear time instead of building transition matrix (quadratic)
// cppcheck-suppress unusedPrivateFunction
std::tuple<vec_dt, vec_dt, vec_dt, vec_dt> Transition::getLinearTimeDecodingQuantitiesGivenTransition(mat_dt T) {
  vec_dt D;
  auto N = static_cast<unsigned int>(T.cols());
  vec_dt B(N - 1);
  vec_dt U(N - 1);
  vec_dt RR(N - 1);
  D = T.diagonal();
  for (unsigned i = 0; i < N - 1; i++) B[i] = T(i + 1, i); // below
  for (unsigned i = 0; i < N - 1; i++) U[i] = T(i, i + 1); // above
  for (unsigned i = 0; i < N - 2; i++) {
    // ratio of columns
    if (T(i, N - 1) == T(i + 1, N - 1))
      RR[i] = 1.; // avoids 0/0 for totally linked sites in which T = identity
    else
      RR[i] = T(i, N - 1) / T(i + 1, N - 1);
  }
  return std::make_tuple(D, B, U, RR);
}

// cppcheck-suppress unusedPrivateFunction
mat_dt Transition::transitionMatrix(double r) {
  std::vector<double> expIntervals = expectedIntervalTimesPiecewise();
  mat_dt matrix;
  int nExpIntervals = static_cast<int>(expIntervals.size());
  matrix.resize(nExpIntervals, nExpIntervals);
  for (unsigned i = 0; i < mDiscretization.size() - 1; i++) {
    double timeS = expIntervals[i];
    for (unsigned j = 0; j < mDiscretization.size() - 1; j++) {
      double fromTime = mDiscretization[j];
      double toTime = mDiscretization[j + 1];
      matrix(i, j) = getTransitionFromStoInterval(r, timeS, fromTime, toTime, mType);
    }
  }
  return matrix;
}

double Transition::getTransitionFromStoInterval(double r, double timeS, double fromTime, double toTime,
                                                TransitionType type) {
  return getCumulativeTransitionProbability(r, timeS, toTime, type) // toCum
         - getCumulativeTransitionProbability(r, timeS, fromTime, type); // fromCum
}

std::vector<double> Transition::expectedIntervalTimesPiecewise() {
  std::vector<double> expectedTimes;
  expectedTimes.reserve(mDiscretization.size() - 1);
  for (unsigned i = 0; i < mDiscretization.size() - 1; i++) {
    expectedTimes.push_back(
        expectedTimeFromStoT(mDiscretization[i], mDiscretization[i + 1]));
  }
  return expectedTimes;
}

double Transition::expectedTimeFromStoT(double timeS, double timeT) {
  // TODO: what happens when findIntervalForTime returns -1?
  unsigned indexFrom = findIntervalForTime(timeS);
  unsigned indexTo = findIntervalForTime(timeT);
  double expected = 0.;
  double rate = 0.;
  for (unsigned i = indexFrom; i < indexTo + 1; i++) {
    double time0 = std::max(timeS, mTimeVectorPlusInfinity[i]);
    double time1 = std::min(timeT, mTimeVectorPlusInfinity[i + 1]);
    double N = mSize[i];
    double T = time1 - time0;
    if (time0 == time1) {
      continue;
    }
    double expectedThisPiece = (time1 == std::numeric_limits<double>::infinity())
      ? std::exp((timeS - time0) / N) * (N - timeS + time0)
      : std::exp(timeS / N) * ((N - timeS + time0) / std::exp(time0 / N) - (N - timeS + time1) / std::exp(time1 / N));
    rate -= T / N;
    expected += expectedThisPiece;
  }
  // prob having coalesced = 1 - prob not having coalesced
  return expected / (1 - std::exp(rate)) + timeS;
}

double Transition::getCumulativeTransitionProbability(double r, double timeS, double timeT, TransitionType type) {
  mat_dt Omega;
  if (timeT < timeS) {
    Omega = computeTransitionPiecewiseUpToTimeT(r, timeT, type);
    return Omega(
        0,
        (type == TransitionType::CSC) ? 3 : 2
    );
  } else if (timeT == timeS) {
    Omega = computeTransitionPiecewiseUpToTimeT(r, timeS, type);
    return Omega(0, 0) + Omega(
        0,
        (type == TransitionType::CSC) ? 3 : 2
    );
  } else {
    Omega = computeTransitionPiecewiseUpToTimeT(r, timeS, type);
    double cumCoalFromStoT = cumulativeCoalesceFromStoT(timeS, timeT);
    if (type == TransitionType::CSC) {
      return Omega(0, 0) + cumCoalFromStoT * (Omega(0, 1) + Omega(0, 2)) + Omega(0, 3);
    } else {
      return Omega(0, 0) + cumCoalFromStoT * Omega(0, 1) + Omega(0, 2);
    }
  }
}

double Transition::cumulativeCoalesceFromStoT(double timeS, double timeT) {
    return 1 - getSizeInPiecewiseAtTimeT(timeT) * coalesceFromStoT(timeS, timeT);
}

double Transition::getSizeInPiecewiseAtTimeT(double timeT) {
    return mSize[findIntervalForTime(timeT)];
}

double Transition::coalesceFromStoT(double timeS, double timeT) {
  if (timeT == std::numeric_limits<double>::infinity()) return 0.;

  unsigned indexFrom = findIntervalForTime(timeS);
  unsigned indexTo = findIntervalForTime(timeT);
  double rate = 0;
  for (auto i = indexFrom; i <= indexTo; i++)
    rate += (std::max(timeS, mTime[i]) - std::min(
          timeT, mTime[i + 1])) / mSize[i];
  double Nt = getSizeInPiecewiseAtTimeT(timeT);
  return 1 / Nt * std::exp(rate);
}

mat_dt Transition::computeTransitionPiecewiseUpToTimeT(double r, double time, TransitionType type) {
  unsigned indexTo = findIntervalForTime(time);
  mat_dt matrix = identity(type);
  for (unsigned i = 0; i <= indexTo - 1; i++) {
    matrix *= getExponentiatedTransitionMatrix(mSize[i], r, mTime[i + 1] - mTime[i], type);
  }
  matrix *= getExponentiatedTransitionMatrix(mSize[indexTo], r, time - mTime[indexTo], type);
  return matrix;
}

unsigned int Transition::findIntervalForTime(double t) {
  if (t == std::numeric_limits<double>::infinity()) return static_cast<unsigned int>(mSize.size()) - 1;

  for(unsigned i = 0; i < mSize.size(); i++) {
    if (t >= mTime[i] && t < mTime[i + 1]) return i;
  }
  throw std::runtime_error("Could not find interval for time: " + std::to_string(t));
}

double Transition::notCoalesceFromStoT(double timeS, double timeT) {
  if (timeT == std::numeric_limits<double>::infinity()) return 0.;
  unsigned indexFrom = findIntervalForTime(timeS);
  unsigned indexTo = findIntervalForTime(timeT);
  double rate = 0;
  for (unsigned i = indexFrom; i <= indexTo; i++) {
    rate += (std::max(timeS, mTime[i]) - std::min(timeT, mTime[i + 1])) / mSize[i];
  }
  return std::exp(rate);
}

mat_dt Transition::computeTransitionPiecewiseFromTimeSToTimeT(double r, double timeS, double timeT, TransitionType type) {
  mat_dt matrix = identity(type);
  unsigned indexFrom = findIntervalForTime(timeS);
  unsigned indexTo = findIntervalForTime(timeT);
  for (unsigned i = indexFrom; i <= indexTo; i++) {
    matrix *= getExponentiatedTransitionMatrix(mSize[i], r, (std::min(timeT, mTime[i + 1]) -
          std::max(timeS, mTime[i])), type);
  }
  return matrix;
}

double Transition::cumulativeCoalesceFromStoTsmart(double timeS, double timeT) {
  return 1 - notCoalesceFromStoT(timeS, timeT);
}

std::pair<mat_dt, mat_dt> Transition::getOmegas(double r, TransitionType type) {
  int cols = (type == TransitionType::CSC) ? 4 : 3;
  mat_dt omegasAtBoundaries, omegasAtExpectedTimes, latestOmega, M;
  latestOmega = identity(type);
  omegasAtBoundaries.resize(mStates + 1, cols);
  omegasAtExpectedTimes.resize(mStates, cols);
  omegasAtBoundaries.row(0) = latestOmega.row(0);
  for (unsigned i = 0; i < mDiscretization.size() - 1; i++) {
    double intervalStartTime = mDiscretization[i];
    double intervalExpTime = mExpectedTimes[i];
    double intervalEndTime = mDiscretization[i + 1];
    M = computeTransitionPiecewiseFromTimeSToTimeT(r, intervalStartTime, intervalExpTime, type);
    latestOmega *= M;
    omegasAtExpectedTimes.row(i) = latestOmega.row(0);
    if (intervalEndTime == std::numeric_limits<double>::infinity())
      M = identity(type);
    else
      M = computeTransitionPiecewiseFromTimeSToTimeT(r, intervalExpTime, intervalEndTime, type);
    latestOmega *= M;
    omegasAtBoundaries.row(i + 1) = latestOmega.row(0);
  }
  return std::make_pair(omegasAtBoundaries, omegasAtExpectedTimes);
}

void Transition::computeCoalescentVectors() {
  for (unsigned i = 0; i < mExpectedTimes.size(); i++) {
    double timeFrom = mDiscretization.at(i);
    double timeTo = mDiscretization.at(i + 1);
    double expTimeFrom = mExpectedTimes[i];
    if (i < mExpectedTimes.size() - 1) {
      mProbNotCoalesceBetweenExpectedTimes.push_back(notCoalesceFromStoT(expTimeFrom, mExpectedTimes[i + 1]));
    }
    mProbNotCoalesceBetweenTimeIntervals.push_back(notCoalesceFromStoT(timeFrom, timeTo));
    mProbCoalesceBetweenExpectedTimesAndUpperLimit.push_back(
      cumulativeCoalesceFromStoTsmart(expTimeFrom, timeTo));
  }
  // do U and RR up to states - 2
  // Element 0 is never computed: zero it, as the original Java implementation did, rather than leave it uninitialised
  mColumnRatios = vec_dt::Zero(mStates - 1);
  // TODO: starting from 1, is this intended?
  for (unsigned i = 1; i < mStates - 1; i++) {
    double thisCR = mProbNotCoalesceBetweenTimeIntervals[i] *
      (1 - mProbNotCoalesceBetweenTimeIntervals[i + 1]) /
      (1 - mProbNotCoalesceBetweenTimeIntervals[i]);
    mColumnRatios(i) = std::isnan(thisCR) ? 1. : thisCR;
  }
}

std::vector<double> Transition::getCoalDist() {
  std::vector<double> coalDist;
  double lastCoal = 0.;
  for(unsigned i = 1; i < mDiscretization.size(); i++) {
    double coal = cumulativeCoalesceFromStoT(0., mDiscretization[i]);
    coalDist.push_back(coal - lastCoal);
    lastCoal = coal;
  }
  return coalDist;
}

} // namespace asmc
