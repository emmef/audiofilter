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
static constexpr double frequency = 10000;
static constexpr double relative_frequency =
    frequency / sample_rate;

using sinusoid_class = audiofilter::test::sinusoid_class;
template<sinusoid_class sinusoid_class>
using sinusoid = audiofilter::test::sinusoid<sinusoid_class>;


TEST_CASE("Test sinusoid properties", "[test-utils]") {
  constexpr double period = 1.0 / relative_frequency;
  const sinusoid<sinusoid_class::sinus> sinus(sample_rate, relative_frequency);
  REQUIRE(sinus.sample_rate == sample_rate);
  REQUIRE(sinus.relative_frequency == relative_frequency);
  REQUIRE(sinus.period_samples == period);
  REQUIRE(sinus.frequency == frequency);
}
