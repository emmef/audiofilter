//
// Created by michel on 12/26/26.
//
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <audiofilter/envelopes.h>
#include "utils.h"

TEST_CASE(
    "Correction factor for root_integrated_square step 0-1 response reaching (1 - 1/e)",
    "[envelopes]") {
  constexpr size_t samples = 10000;
  constexpr double aim = 1.0 - 1.0 / M_E;

  audiofilter::root_integrated_square<double> filter;
  filter.integrator.set_samples(samples);
  filter.integrator.zero();
  double y = 0;

  size_t count = 0;
  while (y < aim) {
    y = filter.envelope(1.0);
    count++;
  }
  CHECK_THAT(audiofilter::root_integrated_square_attack_factor,
             Catch::Matchers::WithinRel(static_cast<double>(count) / samples,
               1.0 / (samples - 1)));
}

TEST_CASE(
    "Correction factor for root_integrated_square step 1-0 response reaching 1/e",
    "[envelopes]") {
  constexpr size_t samples = 10000;
  constexpr double aim = 1.0 / M_E;
  audiofilter::root_integrated_square<double> filter;
  filter.integrator.set_samples(samples);
  filter.integrator.history_ = 1.0;
  double y = 1.0;

  size_t count = 0;
  while (y > aim) {
    y = filter.envelope(0.0);
    count++;
  }
  CHECK_THAT(audiofilter::root_integrated_square_release_factor,
             Catch::Matchers::WithinRel(static_cast<double>(count) / samples,
               1.0 / (samples - 1)));
}
