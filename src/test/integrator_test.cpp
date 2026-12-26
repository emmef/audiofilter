//
// Created by michel on 12/25/26.
//
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <audiofilter/integration.h>
#include "utils.h"

using integrator = audiofilter::integrator<double>;
using integrator_h1 = audiofilter::integrator_h1<double, double>;
using integrator_h2 = audiofilter::integrator_h2<double, double>;

TEST_CASE("Impulse response at 1/e after characteristic samples - integrator",
          "[integrators]") {
  constexpr size_t samples = 1000;
  const integrator filter(samples);
  double history = 1;
  double y = 0;
  for (size_t i = 0; i < samples; ++i) {
    y = filter.integrate_and_get(history, 0.0);
    REQUIRE(y == history);
  }

  CHECK_THAT(y, Catch::Matchers::WithinRel(1.0 / M_E, 1e-6));
  REQUIRE(y == history);
}

TEST_CASE(
    "Impulse response scales with 1/e after characteristic samples - integrator",
    "[integrators]") {
  constexpr size_t samples = 1000;
  const integrator filter(samples);
  double history = 1;
  double y = filter.integrate_and_get(history, 1.0);
  double y_start = y;
  for (size_t i = 0; i < samples; ++i) {
    y = filter.integrate_and_get(history, 0.0);
    REQUIRE(y == history);
  }
  const double relative = y / y_start;
  CHECK_THAT(relative, Catch::Matchers::WithinRel(1.0 / M_E, 1e-6));
  REQUIRE(y == history);
}

TEST_CASE("Output of integrator_h1 same as with external history",
          "[integrators]") {
  constexpr size_t samples = 1000;
  const integrator filter(samples);
  integrator_h1 h1(filter);
  double history = 0;
  for (size_t i = 0; i < samples; ++i) {
    const double input = audiofilter::test::next_random();
    const auto y_external_history = filter.integrate_and_get(history, input);
    const auto y_h1 = h1.integrate_and_get(input);
    REQUIRE(h1.history_ == history);
    REQUIRE(y_h1 == y_external_history);
  }

}

TEST_CASE("Output of integrator_h2 same as two histories", "[integrators]") {
  constexpr size_t samples = 1000;
  const integrator filter(samples);
  integrator_h2 h2(filter);
  h2.zero();
  double history1 = 0;
  double history2 = 0;
  for (size_t i = 0; i < samples; ++i) {
    const double input = audiofilter::test::next_random();
    history1 = filter.integrate_and_get(history1, input);
    history2 = filter.integrate_and_get(history2, history1);
    const auto h2_y = h2.integrate_and_get(input);

    REQUIRE(h2_y == history2);
  }
}

TEST_CASE("Scale of integrator is correct", "[integrators]") {
  constexpr size_t samples = 1000;
  constexpr double scale = 3.0;
  integrator_h1 filter_unscaled(samples);
  integrator_h1 filter_scaled(samples, scale);
  CHECK_THAT(filter_scaled.scale(), Catch::Matchers::WithinRel(scale, 1e-6));
  for (size_t i = 0; i < samples; ++i) {
    const double input = audiofilter::test::next_random();
    const auto y_unscaled = filter_unscaled.integrate_and_get(input);
    const auto y_scaled = filter_scaled.integrate_and_get(input);

    CHECK_THAT(y_scaled, Catch::Matchers::WithinRel(scale * y_unscaled, 1e-6));
  }

}

TEST_CASE("Scale of integrator_h2 is correct", "[integrators]") {
  constexpr size_t samples = 1000;
  constexpr double scale = 3.0;
  integrator_h2 filter_unscaled(samples);
  integrator_h2 filter_scaled(samples, scale);
  CHECK_THAT(filter_scaled.scale(), Catch::Matchers::WithinRel(scale, 1e-6));
  for (size_t i = 0; i < samples; ++i) {
    const double input = audiofilter::test::next_random();
    const auto y_unscaled = filter_unscaled.integrate_and_get(input);
    const auto y_scaled = filter_scaled.integrate_and_get(input);

    CHECK_THAT(y_scaled, Catch::Matchers::WithinRel(scale * y_unscaled, 1e-6));
  }

}

TEST_CASE("Scale of integrator is correct after new sample count",
          "[integrators]") {
  constexpr size_t samples = 1000;
  constexpr double scale = 3.0;

  integrator filter_scaled(samples, scale);
  CHECK_THAT(filter_scaled.scale(), Catch::Matchers::WithinRel(scale, 1e-6));

  filter_scaled.set_samples(3 * samples);
  CHECK_THAT(filter_scaled.scale(), Catch::Matchers::WithinRel(scale, 1e-6));

  constexpr double new_scale = 14.0;
  filter_scaled.set_samples_and_scale(samples, new_scale);
  CHECK_THAT(filter_scaled.scale(),
             Catch::Matchers::WithinRel(new_scale, 1e-6));
}

TEST_CASE("Correction factor for integrator_h2 step 0-1 response reaching (1 - 1/e)", "[integrators]") {
  constexpr size_t samples = 10000;
  constexpr double aim = 1.0 - 1.0 / M_E;

  integrator_h2 filter(samples);
  filter.zero();
  double y = 0;

  size_t count = 0;
  while (y < aim) {
    y = filter.integrate_and_get(1.0);
    count++;
  }
  CHECK_THAT(audiofilter::integrator_h2_samples_correction_factor,
             Catch::Matchers::WithinRel(static_cast<double>(count) / samples, 1.0 / (samples - 1)));
}

TEST_CASE("Correction factor for integrator_h2 step 1-0 response reaching 1/e", "[integrators]") {
  constexpr size_t samples = 10000;
  constexpr double aim = 1.0 / M_E;

  integrator_h2 filter(samples);
  filter.history1_ = 1.0;
  filter.history2_ = 1.0;

  double y = 1.0;
  size_t count = 0;
  while (y > aim) {
    y = filter.integrate_and_get(0.0);
    count++;
  }
  CHECK_THAT(audiofilter::integrator_h2_samples_correction_factor,
             Catch::Matchers::WithinRel(static_cast<double>(count) / samples, 1.0 / (samples - 1)));
}
