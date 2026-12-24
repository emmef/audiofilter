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
#include "audiofilter/iir/biquad.h"
#include <audiofilter/frequency.h>
#include <audiofilter/iir/butterworth.h>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <memory>
#include <utils.h>

using sinusoid_class = audiofilter::test::sinusoid_class;
using sinus = audiofilter::test::sinusoid<sinusoid_class::sinus>;
using measurement = audiofilter::test::measurement;

static constexpr double sample_rate = 192000;
static constexpr double default_center_frequency = 1000;
static constexpr double default_relative_frequency =
    default_center_frequency / sample_rate;

namespace {
struct one_sided_scenario {
  const double relative_center;
  sinus center_sinus;
  std::vector<sinus> signals;

  [[nodiscard]] virtual const char *type_name() const noexcept = 0;

  [[nodiscard]] virtual double
  get_expected_gain(double frequency) const noexcept = 0;

  [[nodiscard]] virtual audiofilter::filter_single<double> &
  reset_get_filter() noexcept = 0;

  measurement amplitude(sinus &generator,
                        audiofilter::filter_single<double> &filter) const {
    const auto filter_kick_in_samples =
        static_cast<size_t>(center_sinus.period_samples * 4);
    const size_t count = 4 * generator.get_amplitude_measurement_periods() +
                         filter_kick_in_samples;
    double max = 0.0;
    generator.reset();
    for (size_t i = 0; i < count; ++i) {
      const double x = generator();
      const double y = filter.apply(x);
      max = std::max(max, std::abs(y));
    }
    generator.reset();
    return measurement::relative(max, std::max(0.01, generator.relative_error));
  }

  explicit one_sided_scenario(
      const double center_frequency = default_relative_frequency)
      : relative_center(audiofilter::frequency::clamped_relative_frequency(
            center_frequency)),
        center_sinus(sample_rate, relative_center) {
    // generate sample generators and amplitude measurements
    for (int i = -8; i <= 8; ++i) {
      if (sinus signal(sample_rate, relative_center * pow(M_SQRT2, 0.5 * i));
          signal.relative_error < 0.1) {
        signals.push_back(signal);
      }
    }
  }

  bool test() {
    std::vector<measurement> expected_amplitudes;
    std::vector<measurement> actual_amplitudes;
    bool mismatches = false;
    for (auto &signal : signals) {
      auto gain_factor = get_expected_gain(signal.relative_frequency);
      auto expected_amplitude = signal.measured_amplitude() * gain_factor;
      auto &filter = reset_get_filter();
      const auto actual_amplitude = amplitude(signal, filter);
      expected_amplitudes.push_back(expected_amplitude);
      actual_amplitudes.push_back(actual_amplitude);
      mismatches |= !expected_amplitude.matches(actual_amplitude);
    }

    if (mismatches) {
      std::cerr << std::endl;
      for (size_t i = 0; i < signals.size(); i++) {
        const auto &signal = signals.at(i);
        const auto expected_amplitude = expected_amplitudes.at(i);
        const auto actual_amplitude = actual_amplitudes.at(i);
        const bool matches = expected_amplitude.matches(actual_amplitude);
        std::cerr << (matches ? "MATCH    " : "MISMATCH ") << " - fr/fc="
                  << signal.relative_frequency / center_sinus.relative_frequency
                  << "; gain=" << actual_amplitude
                  << "; expected=" << expected_amplitude << std::endl;
      }
    }
    return !mismatches;
  }

  virtual ~one_sided_scenario() = default;
};

struct low_pass_scenario : one_sided_scenario {
  audiofilter::iir::iir_filter_with_history<double, double, 2> filter;

  explicit low_pass_scenario(const double center_frequency)
      : one_sided_scenario(center_frequency) {
    audiofilter::iir::butterworth::low_pass(filter.filter_,
                                            center_sinus.relative_frequency);
  }

  [[nodiscard]] const char *type_name() const noexcept override {
    return "low pass (2nd order)";
  }

  [[nodiscard]] double
  get_expected_gain(double frequency) const noexcept override {
    return audiofilter::iir::butterworth::relative_low_pass_gain(
        filter.filter_.order(), frequency / relative_center);
  }

  audiofilter::filter_single<double> &reset_get_filter() noexcept override {
    filter.history_.zero();
    return filter;
  }

} low_pass_test_scenario(default_relative_frequency);

struct high_pass_scenario : one_sided_scenario {
  audiofilter::iir::iir_filter_with_history<double, double, 2> filter;
  explicit high_pass_scenario(const double center_frequency)
      : one_sided_scenario(center_frequency) {
    filter.filter_ = audiofilter::iir::biquad::high_pass(
                                             center_sinus.relative_frequency, 1.0, 1.0);
  }
  [[nodiscard]] const char *type_name() const noexcept override {
    return "low pass (2nd order)";
  }

  [[nodiscard]] double
  get_expected_gain(double frequency) const noexcept override {
    return audiofilter::iir::butterworth::relative_high_pass_gain(
        filter.filter_.order(), frequency / relative_center);
  }
  audiofilter::filter_single<double> &reset_get_filter() noexcept override {
    filter.history_.zero();
    return filter;
  }

} high_pass_test_scenario(default_relative_frequency);

} // namespace

// TEST_CASE("Butterworth low-pass fc characteristic", "[iir]") {
//   constexpr double relative_frequency = 0.125;
//   audiofilter::iir::iir_filter_with_history<double, double, 2> filter;
//   audiofilter::iir::butterworth::high_pass(filter.filter_,
//                                              audiofilter::frequency::warped_relative_frequency(relative_frequency));
//   filter.history_.zero();
//   const double N =  1.0 / relative_frequency;
//   const double step = 2.0 * M_PI / N;
//
//   double input_max = 0.0;
//   const size_t start = 10 * N;
//   const size_t end = start + 10*N;
//   for (size_t n = 0; n < start; n++) {
//     const double x = sin(static_cast<double>(n) * step);
//     input_max = std::max(input_max, std::abs(x));
//     filter.filter_.biquad(filter.history_, x);
//   }
//   double output_max = 0.0;
//   output_max = 0.0;
//   for (size_t n = start; n < end; n++) {
//     const double x = sin(static_cast<double>(n) * step);
//     input_max = std::max(input_max, std::abs(x));
//     const double y = filter.filter_.biquad(filter.history_, x);
//     output_max = std::max(output_max, std::abs(y));
//   }
//   const double gain = output_max / input_max;
//   CHECK_THAT(gain, Catch::Matchers::WithinRel(M_SQRT1_2, 1e-3));
// }
//
// TEST_CASE("Butterworth low-pass frequency characteristic", "[iir]") {
//   REQUIRE(low_pass_test_scenario.test());
// }
//
// TEST_CASE("Butterworth high-pass frequency characteristic", "[iir]") {
//   REQUIRE(high_pass_test_scenario.test());
// }
