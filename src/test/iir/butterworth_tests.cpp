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
#include <audiofilter/frequency.h>
#include <audiofilter/iir/butterworth.h>
#include <catch2/catch_test_macros.hpp>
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

  [[nodiscard]] virtual std::unique_ptr<audiofilter::filter_single<double>>
  get_filter(double relative_frequency) noexcept = 0;

  measurement amplitude(sinus &generator,
                        audiofilter::filter_single<double> &filter) const {
    const auto filter_kick_in_samples =
        static_cast<size_t>(center_sinus.period_samples * 4);
    const size_t count =
        generator.get_amplitude_measurement_periods() + filter_kick_in_samples;
    double max = 0.0;
    generator.reset();
    for (size_t i = 0; i < count; ++i) {
      const double x = generator();
      const double y = filter.apply(x);
      max = std::max(max, std::abs(y));
    }
    generator.reset();
    return measurement::relative(max, generator.relative_error);
  }

  explicit one_sided_scenario(
      const double center_frequency = default_relative_frequency)
      : relative_center(audiofilter::frequency::clamped_relative_frequency(
            center_frequency)),
        center_sinus(sample_rate, relative_center) {
    // generate sample generators and amplitude measurements
    for (int i = -8; i <= 8; ++i) {
      if (sinus signal(sample_rate, relative_center * pow(M_SQRT2, i));
          signal.relative_error < 0.1) {
        signals.push_back(signal);
      }
    }
  }

  void test() {
    std::vector<measurement> expected_amplitudes;
    std::vector<measurement> actual_amplitudes;
    for (auto &signal : signals) {
      auto filter = get_filter(signal.relative_frequency);
      auto gain_factor = get_expected_gain(signal.relative_frequency);
      auto expected_amplitude = signal.measured_amplitude() * gain_factor;
      const auto actual_amplitude = amplitude(signal, *filter);
      const bool matches = expected_amplitude.matches(actual_amplitude);
      if (!matches) {
        REQUIRE(expected_amplitude == actual_amplitude);
      }
    }
  }

  virtual ~one_sided_scenario() = default;
};

struct low_pass_scenario : one_sided_scenario {
  explicit low_pass_scenario(const double center_frequency)
      : one_sided_scenario(center_frequency) {}

  [[nodiscard]] const char *type_name() const noexcept override {
    return "low pass (2nd order)";
  }

  [[nodiscard]] double
  get_expected_gain(double frequency) const noexcept override {
    return audiofilter::iir::butterworth::relative_low_pass_gain(
        2, frequency / relative_center);
  }
  std::unique_ptr<audiofilter::filter_single<double>>
  get_filter(const double relative_frequency) noexcept override {
    auto filter =
        new audiofilter::iir::iir_filter_with_history<double, double, 2>;
    audiofilter::iir::butterworth::low_pass(filter->filter_,
                                            relative_frequency);
    filter->history_.zero();
    return std::unique_ptr<audiofilter::filter_single<double>>(filter);
  }
} low_pass_test_scenario(default_relative_frequency);

struct high_pass_scenario : one_sided_scenario {
  explicit high_pass_scenario(const double center_frequency)
      : one_sided_scenario(center_frequency) {}

  [[nodiscard]] const char *type_name() const noexcept override {
    return "low pass (2nd order)";
  }

  [[nodiscard]] double
  get_expected_gain(double frequency) const noexcept override {
    return audiofilter::iir::butterworth::relative_high_pass_gain(
        2, frequency / relative_center);
  }
  std::unique_ptr<audiofilter::filter_single<double>>
  get_filter(const double relative_frequency) noexcept override {
    auto filter =
        new audiofilter::iir::iir_filter_with_history<double, double, 2>;
    audiofilter::iir::butterworth::high_pass(filter->filter_,
                                            relative_frequency);
    filter->history_.zero();
    return std::unique_ptr<audiofilter::filter_single<double>>(filter);
  }
} high_pass_test_scenario(default_relative_frequency);

} // namespace

TEST_CASE("Butterworth low-pass frequency characteristic", "[iir]") {
  low_pass_test_scenario.test();
}

TEST_CASE("Butterworth high-pass frequency characteristic", "[iir]") {
  low_pass_test_scenario.test();
}
