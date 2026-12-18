//
// Created by michel on 12/18/26.
//
#include "IirTestUtils.h"
#include <array>
#include <audiofilter/iir/Coefficients.h>
#include <biquad/biquad.h>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <cstdio>

typedef audiofilter::iir::Coefficients<bq_t, 2> coefficients;
typedef audiofilter::iir::History<bq_t, 2> history;
typedef audiofilter::test::InvokeCoefficients<bq_t, bq_t, 2> implementation;
typedef audiofilter::test::InvokeCoefficientsBiquad<bq_t, bq_t, 2>
    implementation_biquad;
typedef audiofilter::test::InvokeCoefficientsBiquadSet<bq_t, bq_t, 2>
    implementation_biquad_set;

typedef biquad filter;

static constexpr bq_t EPSILON = 1e-6;
static constexpr size_t INPUT_SIZE = 192000;

static void copyCoefficients(const filter &source, coefficients &coefficients) {
  coefficients.setX(0, source.b0);
  coefficients.setX(1, source.b1);
  coefficients.setX(2, source.b2);
  coefficients.setY(1, source.a1);
  coefficients.setY(2, source.a2);
}

static filter generateRandomFilter() {
  const auto generated = audiofilter::test::generateRandomCoefficients<bq_t, 2>();
  filter source;
  source.a1 = generated[0];
  source.a2 = generated[1];
  source.b0 = generated[2];
  source.b1 = generated[3];
  source.b2 = generated[4];
  source.x1 = 0;
  source.x2 = 0;
  source.y1 = 0;
  source.y2 = 0;

  return source;
}

template <class impl>
  requires(std::is_base_of_v<implementation, impl>)
static ptrdiff_t
getFirstDifferentSamplePosition(filter &reference,
                                const std::array<bq_t, INPUT_SIZE> &input) {
  impl instance;
  copyCoefficients(reference, instance.coefficients());
  std::array<bq_t, INPUT_SIZE> expected_output = {};
  std::array<bq_t, INPUT_SIZE> actual_output = {};
  history h; // this CANNOT be moved ot inner scope
  for (size_t i = 0; i < INPUT_SIZE; i++) {
    const auto &x = input[i];
    const bq_t expected = biquad_run(&reference, x);
    const bq_t actual = instance.single(h, x);
    expected_output[i] = expected;
    actual_output[i] = actual;
    if (!audiofilter::test::matchNumber(expected, actual, EPSILON)) {
      printf("Reference and actual calculations not the same: %zu  % 1.8e  % "
             "1.8e  (%1.8e)\n",
             i, expected_output[i], actual_output[i],
             expected_output[i] - actual_output[i]);
      return &x - input.begin();
    }
  }
  return -1;
}

template <class impl>
  requires(std::is_base_of_v<implementation, impl>)
static ptrdiff_t getFirstDifferentSamplePositionForNoise(filter &reference) {
  return getFirstDifferentSamplePosition<impl>(
      reference, audiofilter::test::generateRandomInput<bq_t, INPUT_SIZE>());
}

template <class impl>
  requires(std::is_base_of_v<implementation, impl>)
static ptrdiff_t getFirstDifferentSamplePositionImpulse(filter &reference) {
  return getFirstDifferentSamplePosition<impl>(
      reference, audiofilter::test::generatePulseInput<bq_t, INPUT_SIZE>());
}

TEST_CASE("Biquad ↔ Coefficients (filter_single): noise", "[iir]") {
  auto filter = generateRandomFilter();
  REQUIRE(getFirstDifferentSamplePositionForNoise<implementation>(filter) ==
          -1);
}

TEST_CASE("Biquad ↔ Coefficients (filter_single): impulse", "[iir]") {
  auto filter = generateRandomFilter();

  REQUIRE(getFirstDifferentSamplePositionImpulse<implementation>(filter) == -1);
}

TEST_CASE("Biquad ↔ Coefficients (biquad_single_set): noise", "[iir]") {
  auto filter = generateRandomFilter();

  REQUIRE(getFirstDifferentSamplePositionForNoise<implementation_biquad>(
              filter) == -1);
}

TEST_CASE("Biquad ↔ Coefficients (biquad_single_set): impulse", "[iir]") {
  auto filter = generateRandomFilter();

  REQUIRE(getFirstDifferentSamplePositionImpulse<implementation_biquad>(
              filter) == -1);
}

TEST_CASE("Biquad ↔ Coefficients (biquad_single): noise", "[iir]") {
  auto filter = generateRandomFilter();

  REQUIRE(getFirstDifferentSamplePositionForNoise<implementation_biquad_set>(
              filter) == -1);
}

TEST_CASE("Biquad ↔ Coefficients (biquad_single): impulse", "[iir]") {
  auto filter = generateRandomFilter();

  REQUIRE(getFirstDifferentSamplePositionImpulse<implementation_biquad_set>(
              filter) == -1);
}
