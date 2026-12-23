/*
 * This file is part of AudioFilter (https://github.com/emmef/audiofilter).
 * Copyright (C) 2026 Michel Fleur <audiofilter@emmef.org>
 *
 * AudioFilter is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as
 * published by the Free Software Foundation, either version 3 of
 * the License, or (at your option) any later version.
 *
 * AudioFilter is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with AudioFilter. If not, see <https://www.gnu.org/licenses/>.
 */

/**
 * As we want to compare the calculations of the different implementations,
 * we disable the default behavior that base_coefficient falls back to the
 * BiQuad implementation which, duh, is the case in these tests.
 */
#define IIR_BIQUAD_FALLBACK_DISABLE

#include "IirTestUtils.h"
#include <array>
#include <audiofilter/iir/coefficients.h>
#include <biquad/biquad.h>
#include <catch2/catch_test_macros.hpp>
#include <cstdio>
#include <utils.h>

typedef audiofilter::iir::iir_filter<bq_t, 2> filter;
typedef audiofilter::iir::history<bq_t, 2> history;
typedef audiofilter::test::invoke_coefficients<bq_t, bq_t, 2> implementation;
typedef audiofilter::test::invoke_coefficients_biquad<bq_t, bq_t>
    implementation_biquad;
typedef audiofilter::test::invoke_coefficients_biquad_in_place<bq_t, bq_t>
    implementation_biquad_set;

typedef biquad bq_filter;

static constexpr bq_t EPSILON = 1e-6;
static constexpr size_t INPUT_SIZE = 128;

static void copyCoefficients(const bq_filter &source, filter &f) {
  f.set_x(0, source.b0);
  f.set_x(1, source.b1);
  f.set_x(2, source.b2);
  f.set_y(1, source.a1);
  f.set_y(2, source.a2);
}

static void copyCoefficients(const filter &filter, bq_filter &source) {
  source.b0 = filter.get_x(0);
  source.b1 = filter.get_x(1);
  source.b2 = filter.get_x(2);
  source.a1 = filter.get_y(1);
  source.a2 = filter.get_y(2);
}

static void zeroCoefficients(bq_filter &f) {
  f.x1 = 0;
  f.x2 = 0;
  f.y1 = 0;
  f.y2 = 0;
}

static bq_filter generateRandomFilter() {
  bq_filter source;
  copyCoefficients(audiofilter::test::get_random_coefficients<bq_t, 2>(),
                   source);

  return source;
}

template <class impl>
  requires(std::is_base_of_v<implementation, impl>)
static ptrdiff_t
getFirstDifferentSamplePosition(bq_filter &reference,
                                const std::array<bq_t, INPUT_SIZE> &input,
                                const char *inputDescription) {
  impl instance;
  copyCoefficients(reference, instance.filter());
  zeroCoefficients(reference);
  history h(0); // this CANNOT be moved ot inner scope
  for (size_t i = 0; i < INPUT_SIZE; i++) {
    const auto &x = input[i];
    const bq_t expected = biquad_run(&reference, x);
    const bq_t actual = instance.single(h, x);
    if (!audiofilter::test::are_within_absolute(expected, actual, EPSILON)) {
      printf("%s(%s): reference and actual calculations not the same: %zu  % "
             "1.8e  % "
             "1.8e  (%1.8e)\n",
             instance.name(), inputDescription, i, expected, actual,
             expected - actual);
      return &x - input.begin();
    }
  }
  return -1;
}

template <class impl>
  requires(std::is_base_of_v<implementation, impl>)
static ptrdiff_t getFirstDifferentSamplePositionForNoise(bq_filter &reference) {
  return getFirstDifferentSamplePosition<impl>(
      reference, audiofilter::test::get_random_input<bq_t, INPUT_SIZE>(),
      "noise");
}

template <class impl>
  requires(std::is_base_of_v<implementation, impl>)
static ptrdiff_t getFirstDifferentSamplePositionImpulse(bq_filter &reference) {
  return getFirstDifferentSamplePosition<impl>(
      reference, audiofilter::test::get_impulse_input<bq_t, INPUT_SIZE>(),
      "impulse");
}

TEST_CASE("Biquad ↔ filter (filter_single): noise", "[iir]") {
  auto f = generateRandomFilter();
  REQUIRE(getFirstDifferentSamplePositionForNoise<implementation>(f) == -1);
}

TEST_CASE("Biquad ↔ filter (filter_single): impulse", "[iir]") {
  auto f = generateRandomFilter();

  REQUIRE(getFirstDifferentSamplePositionImpulse<implementation>(f) == -1);
}

TEST_CASE("Biquad ↔ filter (biquad_single): noise", "[iir]") {
  auto f = generateRandomFilter();

  REQUIRE(getFirstDifferentSamplePositionForNoise<implementation_biquad_set>(
              f) == -1);
}

TEST_CASE("Biquad ↔ filter (biquad_single): impulse", "[iir]") {
  auto f = generateRandomFilter();

  REQUIRE(getFirstDifferentSamplePositionImpulse<implementation_biquad_set>(
              f) == -1);
}

TEST_CASE("Biquad ↔ filter (biquad_single_set): noise", "[iir]") {
  auto f = generateRandomFilter();

  REQUIRE(getFirstDifferentSamplePositionForNoise<implementation_biquad>(f) ==
          -1);
}

TEST_CASE("Biquad ↔ filter (biquad_single_set): impulse", "[iir]") {
  auto f = generateRandomFilter();

  REQUIRE(getFirstDifferentSamplePositionImpulse<implementation_biquad>(f) ==
          -1);
}
