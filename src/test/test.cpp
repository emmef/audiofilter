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
  constexpr double period = 1.0 / relative_frequency;
  sinusoid<sinusoid_class::sinus> sinus(sample_rate, relative_frequency);
  REQUIRE(sinus.sample_rate == sample_rate);
  REQUIRE(sinus.relative_frequency == relative_frequency);
  REQUIRE(sinus.period_samples == period);
  if (!audiofilter::test::are_within_epsilon(sinus.frequency, frequency, 1e-10)) {
    REQUIRE(sinus.frequency == frequency);
  }
  REQUIRE(sinus.time_step == period * 2.0 * M_PI);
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

TEST_CASE("Test sinusoid amplitude within error", "[test-utils]") {
  sinusoid<sinusoid_class::cosinus> sinus(sample_rate, relative_frequency);

  const auto amplitude = sinus.measured_amplitude();
  std::cout << "The " << sinus << " measured amplitude " << amplitude << " is within " << sinus.amplitude() << std::endl;
  REQUIRE(sinus.amplitude().matches(amplitude));
}
