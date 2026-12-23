#ifndef AUDIOFILTER_UTILS_H
#define AUDIOFILTER_UTILS_H
/*
 * utils.h
 *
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

#include <atomic>
#include <audiofilter/frequency.h>
#include <random>
#include <iostream>

namespace audiofilter::test {

static bool are_within_absolute(const long double expected,
                                const long double actual,
                                const long double epsilon) {
  if (expected == actual) {
    return true;
  }
  const long double delta = std::fabs(expected - actual);
  return delta <= epsilon;
}

static bool are_within_relative(const long double expected,
                                const long double actual,
                                const long double epsilon) {
  if (expected == actual) {
    return true;
  }
  const long double delta = std::fabs(expected - actual);

  return epsilon * std::abs(expected) > delta &&
         epsilon * std::abs(actual) > delta;
}

enum class sinusoid_class { sinus, cosinus };

struct measurement {
  const double value;
  const double min_value;
  const double max_value;

  measurement(const double value, const double min_value,
              const double max_value)
      : value(value), min_value(min_value), max_value(max_value) {}

  measurement(const double value, const double absolute_error)
      : value(value), min_value(value - absolute_error),
        max_value(value + absolute_error) {}

  static measurement relative(const double value, const double relative_error) {
    return {value, value * (1.0 - relative_error), (1.0 + relative_error)};
  }

  [[nodiscard]] bool matches(const measurement &other) const noexcept {
    return min_value <= other.max_value && max_value >= other.min_value;
  }

  [[nodiscard]] bool matches(const double other_value) const noexcept {
    return other_value >= min_value && other_value <= max_value;
  }

  measurement operator*(const double factor) const noexcept {
    return {value * factor, min_value * factor, max_value * factor};
  }

  bool operator==(const measurement &other) const noexcept {
    return value == other.value;
  }
};

static std::ostream &operator<<(std::ostream &os,
                                const measurement &measurement) {
  os << "measurement{" << measurement.value;
  const double diff_plus = measurement.max_value - measurement.value;
  const double diff_minus = measurement.value - measurement.max_value;
  if (are_within_relative(diff_minus, diff_plus, 1e-4)) {
    os << " +/- " << diff_plus;
  } else {
    os << " [" << measurement.min_value << " ~ " << measurement.max_value
       << "]";
  }
  os << "}";
  return os;
}

template <sinusoid_class C = sinusoid_class::sinus> struct sinusoid {
  const size_t sample_rate;
  const double relative_frequency;
  const double period_samples;
  const double time_step;
  const double relative_error;
  const double frequency;

  static size_t validated_rate(const size_t sample_rate) {
    return std::clamp(sample_rate, 2ZU,
                      std::numeric_limits<size_t>::max() / 10ZU);
  }

  static double get_sample_periods(const double relative_frequency) {
    return 1.0 / relative_frequency;
  }

  static double get_relative_error(const double period) {
    return 0.5 * pow(M_PI / period, 2.0);
  }

  sinusoid(const size_t sample_rate_, const double relative_frequency_)
      : sample_rate(validated_rate(sample_rate_)),
        relative_frequency(audiofilter::frequency::clamped_relative_frequency(
            relative_frequency_)),
        period_samples(get_sample_periods(relative_frequency_)),
        time_step(M_PI * 2.0 / period_samples),
        relative_error(get_relative_error(period_samples)),
        frequency(relative_frequency * static_cast<double>(sample_rate)) {}

  void reset() { t_ = 0; }

  [[nodiscard]] size_t t() const noexcept { return t_; }

  [[nodiscard]] double t_value(const size_t t) const noexcept {
    const double x = static_cast<double>(t) * time_step;
    if constexpr (C == sinusoid_class::sinus) {
      return sin(x);
    } else {
      return cos(x);
    }
  }
  double operator()() noexcept { return t_value(t_++); }

  template <size_t PartialAccuracy = 10>
  [[nodiscard]] measurement measured_amplitude() noexcept {
    if (measured_amplitude_ >= 0) {
      return measurement::relative(measured_amplitude_, relative_error);
    }
    sinusoid<C> generator = *this;
    double max_value = 0;
    reset();
    const size_t t_max = get_amplitude_measurement_periods<PartialAccuracy>();
    for (size_t t = 0; t < t_max; t++) {
      max_value = std::max(max_value, std::fabs(this->operator()()));
    }
    measured_amplitude_ = max_value;
    return measurement::relative(measured_amplitude_, relative_error);
  }

  template <size_t PartialAccuracy = 10>
  [[nodiscard]] size_t get_amplitude_measurement_periods() const noexcept {
    const auto whole_periods = static_cast<size_t>(period_samples);
    const auto rounded_periods_multiplied = whole_periods * PartialAccuracy;
    const auto multiplied_periods_rounded =
        static_cast<size_t>(period_samples * PartialAccuracy);
    size_t count = 1;
    size_t i = multiplied_periods_rounded;
    size_t j = rounded_periods_multiplied;
    while ((i - j) % PartialAccuracy != 0) {
      i += multiplied_periods_rounded;
      j += rounded_periods_multiplied;
      count++;
    }
    return count * (whole_periods + 1);
  }

  [[nodiscard]] measurement amplitude() const noexcept {
    return measurement::relative(1.0, relative_error);
  }

private:
  size_t t_ = 0;
  double measured_amplitude_ = -1.0;
};

static std::ostream &operator<<(std::ostream &os, const sinusoid_class &clazz) {
  os << (clazz == sinusoid_class::sinus ? "sinus" : "cosinus");
  return os;
}

static double next_random() {
  static std::random_device random_device;
  static auto min = std::random_device::min();
  static auto max = std::random_device::max();
  static auto mid = 0.5 * static_cast<double>(min + max);
  static auto multiplier = 1.0 / static_cast<double>(max - min);

  return multiplier * (static_cast<double>(random_device()) - mid);
}

template <sinusoid_class C>
static std::ostream &operator<<(std::ostream &os, const sinusoid<C> &source) {
  os << C << "(" << source.relative_frequency << " * " << source.sample_rate
     << ", f=" << source.frequency << ", T=" << source.period_samples
     << ", e=" << source.relative_error << ")";

  return os;
}

template <typename Sample, size_t INPUT_SIZE>
static const std::array<Sample, INPUT_SIZE> &get_random_input() {
  static std::atomic_flag flag = ATOMIC_FLAG_INIT;
  static std::array<Sample, INPUT_SIZE> input;
  constexpr Sample factor = 2.0f / static_cast<Sample>(RAND_MAX);

  if (!flag.test_and_set()) {
    for (auto &x : input) {
      x = factor *
          static_cast<Sample>(next_random());
    }
  }

  return input;
}

template <typename Sample, size_t INPUT_SIZE>
static const std::array<Sample, INPUT_SIZE> &get_impulse_input() {
  static std::atomic_flag flag = ATOMIC_FLAG_INIT;
  static std::array<Sample, INPUT_SIZE> input;

  if (!flag.test_and_set()) {
    input.fill(0);
    input[0] = 1;
  }

  return input;
}

} // namespace audiofilter::test

#endif // AUDIOFILTER_UTILS_H
