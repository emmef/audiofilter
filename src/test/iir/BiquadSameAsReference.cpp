//
// Created by michel on 12/18/26.
//

#include <array>
#include <audiofilter/iir/Coefficients.h>
#include <biquad/biquad.h>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <cstdio>
#include <random>

typedef audiofilter::iir::Coefficients<bq_t, 2> coefficients;
typedef audiofilter::iir::History<bq_t, 2> history;
typedef biquad filter;

static constexpr double EPSILON = 1e-6;
static constexpr size_t INPUT_SIZE = 192000;
static std::array<bq_t, INPUT_SIZE> input;

static void copyCoefficients(const filter &source, coefficients &coefficients) {
  coefficients.setX(0, source.b0);
  coefficients.setX(1, source.b1);
  coefficients.setX(2, source.b2);
  coefficients.setY(1, source.a1);
  coefficients.setY(2, source.a2);
}

static void resetHistory(filter &filter) {
  filter.x1 = 0;
  filter.x2 = 0;
  filter.y1 = 0;
  filter.y2 = 0;
}

static bq_t nextRandom() {
  static std::minstd_rand0 generator;
  constexpr bq_t factor = 2.0 / RAND_MAX;
  return factor * generator() - 1.0;
}

static filter generateFilter() {
  filter f;
  eq_set_params(&f, 7367.0, -3.0, 1.0, 96000);
  return f;
}

static filter generateRandomFilter() {
  std::array<bq_t, 5> generated;
  generated.fill(0);
  size_t i = 0;
  do {
    auto t = nextRandom();
    if (std::fabs(t) >= 0.1 &&
        std::find(generated.begin(), generated.end(), t) == generated.end()) {
      generated[i] = t;
      i++;
    };
  } while (i < generated.size());

  bq_t absSum = 0.0;
  for (auto x : generated) {
    absSum += std::fabs(x);
  }
  absSum = 1.0 / absSum;

  filter f;
  f.a1 = absSum * generated[0];
  f.a2 = absSum * generated[1];
  f.b0 = absSum * generated[2];
  f.b1 = absSum * generated[3];
  f.b2 = absSum * generated[4];

  return f;
}

static const std::array<bq_t, INPUT_SIZE> &generateInput() {
  for (auto &x : input) {
    x = nextRandom();
  }
  return input;
}

static bool matchNumber(bq_t expected, bq_t actual, bq_t epsilon) {
  if (expected == actual) {
    return true;
  }
  const bq_t delta = std::fabs(expected - actual);
  return delta <= epsilon;
}

static ptrdiff_t
getFirstDifferentSamplePosition(filter &reference,
                                const std::array<bq_t, INPUT_SIZE> &input) {
  coefficients c;
  copyCoefficients(reference, c);
  history h;
  std::array<bq_t, INPUT_SIZE> expected_output;
  std::array<bq_t, INPUT_SIZE> actual_output;
  for (size_t i = 0; i < INPUT_SIZE; i++) {
    const auto &x = input[i];
    const bq_t expected = biquad_run(&reference, x);
    const bq_t actual = c.filter_single(h, x);
    expected_output[i] = expected;
    actual_output[i] = actual;
    if (!matchNumber(expected, actual, EPSILON)) {
      printf("Reference and actual calculations not the same\n");
      for (size_t j = 0; j <= i; j++) {
        printf("\t%-4zu  % 1.8e  % 1.8e  (%1.8e)\n", expected_output[j],
               actual_output[j], expected_output[j] - actual_output[j]);
      }
      return &x - input.begin();
    }
  }
  return -1;
}

static ptrdiff_t getFirstDifferentSamplePositionForNoise(filter &reference) {
  return getFirstDifferentSamplePosition(reference, generateInput());
}

static ptrdiff_t getFirstDifferentSamplePositionImpulse(filter &reference) {
  input.fill(0);
  input[0] = 1;
  return getFirstDifferentSamplePosition(reference, input);
}

TEST_CASE(
    "Biquad reference run equivalent to Coefficients implementation for noise",
    "[iir]") {
  auto filter = generateRandomFilter();

  REQUIRE(getFirstDifferentSamplePositionForNoise(filter) == -1);
}

TEST_CASE("Biquad reference run equivalent to Coefficients implementation for "
          "impulse",
          "[iir]") {
  auto filter = generateRandomFilter();

  REQUIRE(getFirstDifferentSamplePositionImpulse(filter) == -1);
}
