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

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <iostream>
#include <utils.h>

static constexpr size_t sample_rate = 192000;
static constexpr double frequency = 10117;
static constexpr double relative_frequency =
    frequency / sample_rate;

using sinusoid_class = audiofilter::test::sinusoid_class;
template<sinusoid_class sinusoid_class>
using sinusoid = audiofilter::test::sinusoid<sinusoid_class>;


TEST_CASE("Test sinusoid properties", "[test-utils]") {
  constexpr double period = 1.0 /  relative_frequency;
  sinusoid<sinusoid_class::sinus> sinus(sample_rate, relative_frequency);
  REQUIRE(sinus.sample_rate == sample_rate);
  REQUIRE(sinus.relative_frequency == relative_frequency);
  REQUIRE(sinus.period_samples == period);
  if (!audiofilter::test::are_within_absolute(sinus.frequency, frequency, 1e-10)) {
    REQUIRE(sinus.frequency == frequency);
  }
  REQUIRE(sinus.time_step == 2.0 * M_PI / period);
}

TEST_CASE("Test sinus values", "[test-utils]") {
  sinusoid<sinusoid_class::sinus> sinus(sample_rate, relative_frequency);
  const auto count = static_cast<size_t>(sinus.period_samples + 0.5);
  sinus.reset();
  for (size_t t = 0; t < count; ++t ) {
    REQUIRE(sinus() == sin(t * sinus.time_step));
  }
  REQUIRE(sinus.t() == count);
}

TEST_CASE("Test cosinus values (cosinus)", "[test-utils]") {
  sinusoid<sinusoid_class::cosinus> sinus(sample_rate, relative_frequency);
  const auto count = static_cast<size_t>(sinus.period_samples + 0.5);
  sinus.reset();
  for (size_t t = 0; t < count; ++t ) {
    REQUIRE(sinus() == cos(t * sinus.time_step));
  }
  REQUIRE(sinus.t() == count);
}

TEST_CASE("Test sinus time step (cosinus)", "[test-utils]") {
  static constexpr size_t period_samples = 4;
  static constexpr size_t frequency_reciprocal = 4;
  static constexpr size_t sample_rate = frequency_reciprocal * period_samples;
  static constexpr double relative_frequency = 1.0 / frequency_reciprocal;

  sinusoid<sinusoid_class::sinus> sinus(sample_rate, relative_frequency);
  constexpr double epsilon = 1e-12;
  CHECK_THAT(sinus.t_value(0), Catch::Matchers::WithinAbs(0.0, epsilon));
  CHECK_THAT(sinus.t_value(1), Catch::Matchers::WithinAbs(1.0, epsilon));
  CHECK_THAT(sinus.t_value(2), Catch::Matchers::WithinAbs(0.0, epsilon));
  CHECK_THAT(sinus.t_value(3), Catch::Matchers::WithinAbs(-1.0, epsilon));
  CHECK_THAT(sinus.t_value(4), Catch::Matchers::WithinAbs(0.0, epsilon));
}

TEST_CASE("Test sinusoid amplitude within error", "[test-utils]") {
  sinusoid<sinusoid_class::cosinus> sinus(sample_rate, relative_frequency);

  const auto amplitude = sinus.measured_amplitude();
  REQUIRE(sinus.amplitude().matches(sinus.measured_amplitude().value));
}
