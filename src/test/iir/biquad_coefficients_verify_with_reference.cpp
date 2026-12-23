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

#include <audiofilter/iir/biquad.h>
#include <biquad/biquad.h>
#include <catch2/catch_template_test_macros.hpp>
#include <iostream>
#include <utils.h>

typedef audiofilter::iir::iir_filter<bq_t, 2> filter;
typedef biquad reference;
typedef audiofilter::iir::biquad biquad_calculator;

static constexpr float EPSILON = 5e-7;

static bool are_equal(const filter &actual, const biquad &expected) {
  return audiofilter::test::are_within_absolute(actual.get_x(0), expected.b0,
                                               EPSILON) &&
         audiofilter::test::are_within_absolute(actual.get_x(1), expected.b1,
                                               EPSILON) &&
         audiofilter::test::are_within_absolute(actual.get_x(2), expected.b2,
                                               EPSILON) &&
         audiofilter::test::are_within_absolute(actual.get_y(1), expected.a1,
                                               EPSILON) &&
         audiofilter::test::are_within_absolute(actual.get_y(2), expected.a2,
                                               EPSILON);
}

namespace {

struct test_scenario_base {

  [[nodiscard]] virtual std::string description() const {
    return "biquad coefficient reference test";
  }

  [[nodiscard]] bool check_valid(const filter &coefficients_,
                                 const reference &reference_) const {
    if (are_equal(coefficients_, reference_)) {
      return true;
    }
    auto &out = std::cerr;
    out << description() << ": mismatch in coefficients:" << std::endl;
    out << "\tX[0] REF=" << reference_.b0
        << " ACTUAL=" << coefficients_.get_x(0) << std::endl;
    out << "\tX[1] REF=" << reference_.b1
        << " ACTUAL=" << coefficients_.get_x(1) << std::endl;
    out << "\tX[2] REF=" << reference_.b2
        << " ACTUAL=" << coefficients_.get_x(2) << std::endl;
    out << "\tX[1] REF=" << reference_.a1
        << " ACTUAL=" << coefficients_.get_y(1) << std::endl;
    out << "\tX[2] REF=" << reference_.a2
        << " ACTUAL=" << coefficients_.get_y(2) << std::endl;
    return false;
  }

  bool perform_all() {
    static constexpr bq_t fs = 44100;
    static constexpr bq_t pi = 0.5 * fs;
    static constexpr bq_t start = 0.0008 * fs;
    static constexpr bq_t step = 2.0;
    bq_t fc = start;
    do {
      if (!perform_test(fc, fs)) {
        return false;
      }
      fc *= step;
    } while (fc < pi);
    return true;
  }

  virtual bool perform_test(bq_t fc, bq_t fs) = 0;

  virtual ~test_scenario_base() = default;
};

struct test_scenario_pass : public test_scenario_base {

  [[nodiscard]] std::string description() const final {
    std::string result;
    result.append(name()).append("(bandwidth)");
    return result;
  }

  [[nodiscard]] virtual std::string name() const = 0;
  virtual filter calculate(bq_t fc, bq_t fs, bq_t bandwidth) = 0;
  virtual biquad reference(bq_t fc, bq_t fs, bq_t bandwidth) = 0;

  bool perform_test(bq_t fc, bq_t fs) override {
    constexpr bq_t min_param = biquad_calculator::BANDWIDTH_MIN;
    constexpr bq_t max_param = biquad_calculator::BANDWIDTH_MAX;
    constexpr bq_t ratio = max_param / min_param;
    const bq_t ratio_sq = sqrt(ratio);
    const bq_t ratio_sq2 = sqrt(ratio_sq);
    std::array<bq_t, 3> parameters = {
        min_param * ratio_sq2, min_param * ratio_sq, max_param / ratio_sq2};

    for (const auto parameter : parameters) {
      filter coefficients_ = calculate(fc, fs, parameter);
      biquad reference_ = reference(fc, fs, parameter);

      if (!check_valid(coefficients_, reference_)) {
        return false;
      }
    }
    return true;
  }
};

struct test_scenario_low_pass : public test_scenario_pass {
  [[nodiscard]] std::string name() const final { return "low_pass"; }
  filter calculate(bq_t fc, bq_t fs, bq_t bandwidth) final {
    const auto coefficients_base =
        biquad_calculator::low_pass(fc, bandwidth, fs);
    return filter(coefficients_base);
  }
  biquad reference(bq_t fc, bq_t fs, bq_t bandwidth) final {
    biquad result;
    lp_set_params(&result, fc, bandwidth, fs);
    return result;
  }
} scenario_low_pass;

struct test_scenario_high_pass : public test_scenario_pass {
  std::string name() const final { return "high_pass"; }
  filter calculate(bq_t fc, bq_t fs, bq_t bandwidth) final {
    const auto coefficients_base =
        biquad_calculator::high_pass(fc, bandwidth, fs);
    return filter(coefficients_base);
  }
  biquad reference(bq_t fc, bq_t fs, bq_t bandwidth) final {
    biquad result;
    hp_set_params(&result, fc, bandwidth, fs);
    return result;
  }
} scenario_high_pass;

struct test_scenario_band_pass : public test_scenario_pass {
  std::string name() const final { return "band_pass"; }
  filter calculate(bq_t fc, bq_t fs, bq_t bandwidth) final {
    const auto coefficients_base =
        biquad_calculator::band_pass(fc, bandwidth, fs);
    return filter(coefficients_base);
  }
  biquad reference(bq_t fc, bq_t fs, bq_t bandwidth) final {
    biquad result;
    bp_set_params(&result, fc, bandwidth, fs);
    return result;
  }
} scenario_band_pass;

struct test_scenario_gain_plus_one : public test_scenario_base {

  std::string description() const final {
    std::string result;
    result.append(name()).append("(gain, ").append(parameter()).append(")");
    return result;
  }

  virtual std::string parameter() const = 0;
  virtual std::string name() const = 0;
  virtual bq_t parameter_min() = 0;
  virtual bq_t parameter_max() = 0;
  virtual filter calculate(bq_t fc, bq_t fs, bq_t gain, bq_t parameter) = 0;
  virtual biquad reference(bq_t fc, bq_t fs, bq_t gain, bq_t parameter) = 0;

  bool perform_test(bq_t fc, bq_t fs) override {
    const bq_t min_param = parameter_min();
    const bq_t max_param = parameter_max();
    const bq_t ratio = max_param / min_param;
    const bq_t ratio_sq = sqrt(ratio);
    const bq_t ratio_sq2 = sqrt(ratio_sq);
    std::array<bq_t, 3> parameters = {
        min_param * ratio_sq2, min_param * ratio_sq, max_param / ratio_sq2};
    std::array<bq_t, 3> gains = {0.25, 1.0, 2.0};

    for (const auto gain : gains) {
      for (const auto parameter : parameters) {
        filter coefficients_ = calculate(fc, fs, gain, parameter);
        biquad reference_ = reference(fc, fs, gain, parameter);
        if (!check_valid(coefficients_, reference_)) {
          std::cerr << "\t" << " fc=" << fc << "; fs=" << fs
                    << "; gain=" << gain << "; " << this->parameter() << "="
                    << parameter << std::endl;
          return false;
        }
      }
    }
    return true;
  }
};

struct test_scenario_parametric : public test_scenario_gain_plus_one {
  std::string parameter() const final { return "bandwidth"; }
  std::string name() const final { return "parametric"; }
  bq_t parameter_min() final { return biquad_calculator::BANDWIDTH_MIN; }
  bq_t parameter_max() final { return biquad_calculator::BANDWIDTH_MAX; }

  filter calculate(bq_t fc, bq_t fs, bq_t gain, bq_t bandwidth) override {
    const auto coefficients_base =
        biquad_calculator::parametric(fc, gain, bandwidth, fs);
    return filter(coefficients_base);
  }
  biquad reference(bq_t fc, bq_t fs, bq_t gain, bq_t bandwidth) {
    biquad result;
    eq_set_params(&result, fc, gain, bandwidth, fs);
    return result;
  }
} scenario_parametric;

struct test_scenario_shelve : public test_scenario_gain_plus_one {
  std::string parameter() const final { return "slope"; }
  bq_t parameter_min() final { return biquad_calculator::SLOPE_MIN; }
  bq_t parameter_max() final { return biquad_calculator::SLOPE_MAX; }
};

struct test_scenario_shelve_low : public test_scenario_shelve {
  std::string name() const override { return "low_shelve"; }

  filter calculate(bq_t fc, bq_t fs, bq_t gain, bq_t slope) override {
    const auto coefficients_base =
        biquad_calculator::low_shelve(fc, gain, slope, fs);
    return filter(coefficients_base);
  }
  biquad reference(bq_t fc, bq_t fs, bq_t gain, bq_t slope) {
    biquad result;
    ls_set_params(&result, fc, gain, slope, fs);
    return result;
  }
} scenario_shelve_low;

struct test_scenario_shelve_hi : public test_scenario_shelve {
  std::string name() const override { return "high_shelve"; }
  filter calculate(bq_t fc, bq_t fs, bq_t gain, bq_t slope) override {
    const auto coefficients_base =
        biquad_calculator::high_shelve(fc, gain, slope, fs);
    return filter(coefficients_base);
  }
  biquad reference(bq_t fc, bq_t fs, bq_t gain, bq_t slope) {
    biquad result;
    hs_set_params(&result, fc, gain, slope, fs);
    return result;
  }
} scenario_shelve_hi;

} // namespace

TEMPLATE_TEST_CASE("Testing filter versus reference implementation", "[iir]",
                   test_scenario_parametric, test_scenario_shelve_low,
                   test_scenario_shelve_hi, test_scenario_low_pass,
                   test_scenario_band_pass, test_scenario_high_pass) {
  static TestType instance;
  REQUIRE(instance.perform_all());
}
