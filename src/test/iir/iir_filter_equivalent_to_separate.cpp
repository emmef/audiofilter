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
#include "IirTestUtils.h"
#include <../../include/audiofilter/iir_filter.h>
#include <catch2/catch_test_macros.hpp>
#include <iostream>
#include <utils.h>

typedef double sample;
typedef double coefficient;
static constexpr size_t ORDER = 4;
static constexpr size_t TEST_SAMPLES = 128;

static audiofilter::iir_filter_with_history<coefficient, sample, ORDER> iir_filter;

TEST_CASE("", "[iir]") {
  audiofilter::history<sample, ORDER> history;
  history.zero();
  iir_filter.history_.zero();

  iir_filter.filter_ =
      audiofilter::test::get_random_coefficients<coefficient, ORDER>();

  for (auto &input =
           audiofilter::test::get_random_input<sample, TEST_SAMPLES>();
       const auto &x : input) {
    const auto expected = iir_filter.filter_.apply(history, x);

    if (const auto actual = iir_filter.apply(x); expected != actual) {
      std::cerr << "Comparing calculation of " << typeid(iir_filter).name()
                << " and " << typeid(decltype(iir_filter.filter_)).name()
                << ": mismatch at sample " << (&x - input.begin())
                << " expected " << expected << " != " << actual << " actual."
                << std::endl;
      REQUIRE(expected == actual);
      break;
    }
  }

}
