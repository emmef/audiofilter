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
#include "audiofilter/iir/biquad.h"
#include <audiofilter/iir/butterworth.h>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <memory>
#include <ranges>
#include <utils.h>

using sinusoid_class = audiofilter::test::sinusoid_class;
using sinus = audiofilter::test::sinusoid<sinusoid_class::sinus>;
using measurement = audiofilter::test::measurement;

static constexpr double sample_rate = 192000;
static constexpr double default_center_frequency = 1000;
static constexpr double default_relative_frequency =
    default_center_frequency / sample_rate;

enum class filter_type { BW_HP, BW_LP, BQ_HP, BQ_LP };

static const char *filter_type_name(const filter_type type) {
  switch (type) {
  case filter_type::BW_HP:
    return "butterworth high pass";
  case filter_type::BW_LP:
    return "butterworth low pass";
  case filter_type::BQ_HP:
    return "biquad high pass";
  case filter_type::BQ_LP:
    return "biquad low pass";
  }
  return "[unknown]";
}

template <size_t order>
static void configure(audiofilter::iir::iir_filter<double, order> &filter,
                      filter_type type) {
  switch (type) {
  case filter_type::BW_HP:
    audiofilter::iir::butterworth::high_pass(filter,
                                             default_relative_frequency);
    break;
  case filter_type::BW_LP:
    audiofilter::iir::butterworth::low_pass(filter, default_relative_frequency);
    break;
  }
  if constexpr (order == 2) {
    const double bandwidth = audiofilter::iir::biquad::butterworth_bandwidth(
        audiofilter::relative_frequency::of(default_center_frequency, sample_rate));
    switch (type) {
    case filter_type::BQ_HP: {
      audiofilter::iir::biquad::high_pass(filter,
          audiofilter::relative_frequency::of(default_center_frequency, sample_rate), bandwidth);
    } break;
    case filter_type::BQ_LP: {
      audiofilter::iir::biquad::low_pass(filter,
          audiofilter::relative_frequency::of(default_center_frequency, sample_rate), bandwidth);
    } break;
    }
  }
}

template <size_t order> static bool filter_measure(const filter_type type) {
  audiofilter::iir::iir_filter_with_history<double, double, order> filter;
  configure<order>(filter.filter_, type);
  bool success = true;
  for (int z = -6; z <= 6; ++z) {
    const double frequency = default_relative_frequency * pow(M_SQRT2, z);
    if (frequency > 0.5) {
      continue;
    }
    const double period = 1.0 / std::min(default_relative_frequency, frequency);
    sinus source(sample_rate, frequency);
    const size_t start = static_cast<size_t>(0.5 + period * 4);
    const size_t end = start * 2;
    filter.history_.zero();
    for (size_t t = 0; t < start; ++t) {
      const double x = source();
      filter.apply(x);
    }
    double gain = 0.0;
    for (size_t t = start; t < end; ++t) {
      const double x = source();
      const double y = fabs(filter.apply(x));
      gain = std::max(gain, y);
    }
    const double f_fc = frequency / default_relative_frequency;
    const double expected_gain =
        (type == filter_type::BQ_HP || type == filter_type::BW_HP)
            ? audiofilter::iir::butterworth::relative_high_pass_gain(order,
                                                                     f_fc)
            : audiofilter::iir::butterworth::relative_low_pass_gain(order,
                                                                    f_fc);
    measurement source_amplitude =
        source.measured_amplitude<>() * expected_gain;
    double relative_error = std::max(1e-2 * pow(1.1, z), source.relative_error);
    auto range = measurement::relative(source_amplitude.value, relative_error);
    const bool matches = range.matches(gain);
    const char *match_text = matches ? " within " : " not within ";
    success &= matches;
    if (!success) {
      println(std::cout,
              "{} order={} fc_r={:5.03} gain={:1.5e} is {} {:1.5e} ~ {:1.5e}",
              filter_type_name(type), order, f_fc, gain, match_text,
              range.value, (range.max_value - range.value));
      // std::cout << "order " << order << " " << filter_type_name(type)
      //           << " frequency " << std::setw(5) << std::setprecision(3) <<
      //           f_fc << " gain " << gain << match_text
      //           << range << std::endl;
    }
  }
  return success;
}

TEST_CASE("Butterworth low-pass fc characteristic", "[iir]") {
  constexpr double relative_frequency = 0.125;
  audiofilter::iir::iir_filter_with_history<double, double, 2> filter;
  audiofilter::iir::butterworth::high_pass(filter.filter_, relative_frequency);
  filter.history_.zero();
  const double N = 1.0 / relative_frequency;
  const double step = 2.0 * M_PI / N;

  sinus source(sample_rate, relative_frequency);
  double input_max = 0.0;
  const size_t start = 10 * N;
  const size_t end = start + 10 * N;
  for (size_t n = 0; n < start; n++) {
    const double x = source();
    input_max = std::max(input_max, std::abs(x));
    filter.filter_.biquad(filter.history_, x);
  }
  double output_max = 0.0;
  output_max = 0.0;
  for (size_t n = start; n < end; n++) {
    const double x = source();
    input_max = std::max(input_max, std::abs(x));
    const double y = filter.filter_.biquad(filter.history_, x);
    output_max = std::max(output_max, std::abs(y));
  }
  const double gain = output_max / input_max;
  CHECK_THAT(gain, Catch::Matchers::WithinRel(M_SQRT1_2, 1e-3));
}

TEST_CASE("Butterworth low-pass frequency characteristic", "[iir]") {
  REQUIRE(filter_measure<1>(filter_type::BW_LP));
  REQUIRE(filter_measure<2>(filter_type::BW_LP));
  REQUIRE(filter_measure<3>(filter_type::BW_LP));
  REQUIRE(filter_measure<4>(filter_type::BW_LP));
}

TEST_CASE("Butterworth high-pass frequency characteristic", "[iir]") {
  REQUIRE(filter_measure<1>(filter_type::BW_HP));
  REQUIRE(filter_measure<2>(filter_type::BW_HP));
  REQUIRE(filter_measure<3>(filter_type::BW_HP));
  REQUIRE(filter_measure<4>(filter_type::BW_HP));
}

TEST_CASE("Biquad low-pass frequency characteristic", "[iir]") {
  REQUIRE(filter_measure<2>(filter_type::BQ_LP));
}

TEST_CASE("Biquad high-pass frequency characteristic", "[iir]") {
  REQUIRE(filter_measure<2>(filter_type::BQ_HP));
}
