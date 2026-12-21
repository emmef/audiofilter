//
// Created by michel on 12/21/26.
//

#include "IirTestUtils.h"
#include <audiofilter/iir/coefficients.h>
#include <catch2/catch_test_macros.hpp>
#include <iostream>

typedef double sample;
typedef double coefficient;
static constexpr size_t ORDER = 4;
static constexpr size_t TEST_SAMPLES = 128;

static audiofilter::iir::iir_filter_with_history<coefficient, sample, ORDER> iir_filter;

TEST_CASE("", "[iir]") {
  audiofilter::iir::history<sample, ORDER> history;
  history.zero();
  iir_filter.history_.zero();

  iir_filter.filter_ =
      audiofilter::test::get_random_coefficients<coefficient, ORDER>();

  auto &input = audiofilter::test::get_random_input<sample, TEST_SAMPLES>();

  for (const auto &x : input) {
    const auto expected = iir_filter.filter_.apply(history, x);
    const auto actual = iir_filter.apply(x);

    if (expected != actual) {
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
