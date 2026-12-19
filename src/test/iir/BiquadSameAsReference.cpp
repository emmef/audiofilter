//
// Created by michel on 12/18/26.
//

/**
 * As we want to compare the calculations of the different implementations,
 * we disable the default behavior that base_coefficient falls back to the
 * BiQuad implementation which, duh, is the case in these tests.
 */
#define IIR_BIQUAD_FALLBACK_DISABLE

#include "IirTestUtils.h"
#include <array>
#include <audiofilter/iir/Coefficients.h>
#include <biquad/biquad.h>
#include <catch2/catch_test_macros.hpp>
#include <cstdio>

typedef audiofilter::iir::coefficients<bq_t, 2> coefficients;
typedef audiofilter::iir::history<bq_t, 2> history;
typedef audiofilter::test::invoke_coefficients<bq_t, bq_t, 2> implementation;
typedef audiofilter::test::invoke_coefficients_biquad<bq_t, bq_t>
    implementation_biquad;
typedef audiofilter::test::invoke_coefficients_biquad_in_place<bq_t, bq_t>
    implementation_biquad_set;

typedef biquad filter;

static constexpr bq_t EPSILON = 1e-6;
static constexpr size_t INPUT_SIZE = 192000;

static void copyCoefficients(const filter &source, coefficients &coefficients) {
  coefficients.set_x(0, source.b0);
  coefficients.set_x(1, source.b1);
  coefficients.set_x(2, source.b2);
  coefficients.set_y(1, source.a1);
  coefficients.set_y(2, source.a2);
}

static void copyCoefficients(const coefficients &coefficients, filter &source) {
  source.b0 = coefficients.get_x(0);
  source.b1 = coefficients.get_x(1);
  source.b2 = coefficients.get_x(2);
  source.a1 = coefficients.get_y(1);
  source.a2 = coefficients.get_y(2);
}

static filter generateRandomFilter() {
  filter source;
  copyCoefficients(audiofilter::test::get_random_coefficients<bq_t, 2>(), source);

  return source;
}

template <class impl>
  requires(std::is_base_of_v<implementation, impl>)
static ptrdiff_t
getFirstDifferentSamplePosition(filter &reference,
                                const std::array<bq_t, INPUT_SIZE> &input, const char * inputDescription) {
  impl instance;
  copyCoefficients(reference, instance.coefficients());
  std::array<bq_t, INPUT_SIZE> expected_output = {};
  std::array<bq_t, INPUT_SIZE> actual_output = {};
  history h; // this CANNOT be moved ot inner scope
  bq_t max_delta = 0;
  for (size_t i = 0; i < INPUT_SIZE; i++) {
    const auto &x = input[i];
    const bq_t expected = biquad_run(&reference, x);
    const bq_t actual = instance.single(h, x);
    expected_output[i] = expected;
    actual_output[i] = actual;
    if (!audiofilter::test::are_within_epsilon(expected, actual, EPSILON, max_delta)) {
      printf("Reference and actual calculations not the same: %zu  % 1.8e  % "
             "1.8e  (%1.8e)\n",
             i, expected_output[i], actual_output[i],
             expected_output[i] - actual_output[i]);
      return &x - input.begin();
    }
  }
  printf("Max delta (Biquad ↔ coefficients; samples=%zu of %s) for %s is %1.8e\n", INPUT_SIZE, inputDescription, instance.name(), max_delta);
  return -1;
}

template <class impl>
  requires(std::is_base_of_v<implementation, impl>)
static ptrdiff_t getFirstDifferentSamplePositionForNoise(filter &reference) {
  return getFirstDifferentSamplePosition<impl>(
      reference, audiofilter::test::get_random_input<bq_t, INPUT_SIZE>(), "noise");
}

template <class impl>
  requires(std::is_base_of_v<implementation, impl>)
static ptrdiff_t getFirstDifferentSamplePositionImpulse(filter &reference) {
  return getFirstDifferentSamplePosition<impl>(
      reference, audiofilter::test::get_impulse_input<bq_t, INPUT_SIZE>(), "impulse");
}

TEST_CASE("Biquad ↔ coefficients (filter_single): noise", "[iir]") {
  auto filter = generateRandomFilter();
  REQUIRE(getFirstDifferentSamplePositionForNoise<implementation>(filter) ==
          -1);
}

TEST_CASE("Biquad ↔ coefficients (filter_single): impulse", "[iir]") {
  auto filter = generateRandomFilter();

  REQUIRE(getFirstDifferentSamplePositionImpulse<implementation>(filter) == -1);
}

TEST_CASE("Biquad ↔ coefficients (biquad_single): noise", "[iir]") {
  auto filter = generateRandomFilter();

  REQUIRE(getFirstDifferentSamplePositionForNoise<implementation_biquad_set>(
              filter) == -1);
}

TEST_CASE("Biquad ↔ coefficients (biquad_single): impulse", "[iir]") {
  auto filter = generateRandomFilter();

  REQUIRE(getFirstDifferentSamplePositionImpulse<implementation_biquad_set>(
              filter) == -1);
}

TEST_CASE("Biquad ↔ coefficients (biquad_single_set): noise", "[iir]") {
  auto filter = generateRandomFilter();

  REQUIRE(getFirstDifferentSamplePositionForNoise<implementation_biquad>(
              filter) == -1);
}

TEST_CASE("Biquad ↔ coefficients (biquad_single_set): impulse", "[iir]") {
  auto filter = generateRandomFilter();

  REQUIRE(getFirstDifferentSamplePositionImpulse<implementation_biquad>(
              filter) == -1);
}
