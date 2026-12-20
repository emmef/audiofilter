//
// Created by michel on 12/19/26.
//

#include "IirTestUtils.h"

#include <audiofilter/iir/biquad.h>
#include <biquad/biquad.h>
#include <catch2/catch_template_test_macros.hpp>
#include <iostream>

typedef audiofilter::iir::coefficients<double, 2> coefficients;
typedef biquad reference;
typedef audiofilter::iir::biquad biquad_calculator;

static constexpr float EPSILON = 5e-7;

static bool are_equal(const coefficients &actual, const biquad &expected) {
  return audiofilter::test::are_within_epsilon(
             actual.get_x(0), expected.b0, EPSILON) &&
         audiofilter::test::are_within_epsilon(
             actual.get_x(1), expected.b1, EPSILON) &&
         audiofilter::test::are_within_epsilon(
             actual.get_x(2), expected.b2, EPSILON) &&
         audiofilter::test::are_within_epsilon(
             actual.get_y(1), expected.a1, EPSILON) &&
         audiofilter::test::are_within_epsilon(
             actual.get_y(2), expected.a2, EPSILON);
}

namespace {

struct test_scenario_base {

  [[nodiscard]] virtual std::string description() const {
    return "biquad coefficient reference test";
  }

  [[nodiscard]] bool check_valid(const coefficients &coefficients_, const reference &reference_) const {
    if (are_equal(coefficients_, reference_)) {
      return true;
    }
    auto &out = std::cerr;
    out << description() << ": mismatch in coefficients:" << std::endl;
    out << "\tX[0] REF=" << reference_.b0 << " ACTUAL=" << coefficients_.get_x(0) << std::endl;
    out << "\tX[1] REF=" << reference_.b1 << " ACTUAL=" << coefficients_.get_x(1) << std::endl;
    out << "\tX[2] REF=" << reference_.b2 << " ACTUAL=" << coefficients_.get_x(2) << std::endl;
    out << "\tX[1] REF=" << reference_.a1 << " ACTUAL=" << coefficients_.get_y(1) << std::endl;
    out << "\tX[2] REF=" << reference_.a2 << " ACTUAL=" << coefficients_.get_y(2) << std::endl;
    return false;
  }

  bool perform_all() {
    static constexpr double fs = 44100;
    static constexpr double pi = 0.5 * fs;
    static constexpr double start = 0.0008 * fs;
    static constexpr double step = 2.0;
    double fc = start;
    do {
      if (!perform_test(fc, fs)) {
        return false;
      }
      fc *= step;
    }
    while (fc < pi);
    return true;
  }

  virtual bool perform_test(double fc, double fs) = 0;

  virtual ~test_scenario_base() = default;
};

struct test_scenario_pass : public test_scenario_base {

  [[nodiscard]] std::string description() const final {
    std::string result;
    result.append(name()).append("(bandwidth)");
    return result;
  }

  [[nodiscard]] virtual std::string name() const = 0;
  virtual coefficients calculate(double fc, double fs, double bandwidth) = 0;
  virtual biquad reference(double fc, double fs, double bandwidth) = 0;

  bool perform_test(double fc, double fs) override {
    constexpr double min_param = biquad_calculator::BANDWIDTH_MIN;
    constexpr double max_param = biquad_calculator::BANDWIDTH_MAX;
    constexpr double ratio = max_param / min_param;
    const double ratio_sq = sqrt(ratio);
    const double ratio_sq2 = sqrt(ratio_sq);
    std::array<double, 3> parameters = {
        min_param * ratio_sq2, min_param * ratio_sq, max_param / ratio_sq2};

    for (const auto parameter : parameters) {
      coefficients coefficients_ = calculate(fc, fs, parameter);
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
  coefficients calculate(double fc, double fs, double bandwidth) final {
    return biquad_calculator::low_pass(fc, bandwidth, fs);
  }
  biquad reference(double fc, double fs, double bandwidth) final {
    biquad result;
    lp_set_params(&result, fc, bandwidth, fs);
    return result;
  }
} scenario_low_pass;

struct test_scenario_high_pass : public test_scenario_pass {
  std::string name() const final { return "high_pass"; }
  coefficients calculate(double fc, double fs, double bandwidth) final {
    return biquad_calculator::high_pass(fc, bandwidth, fs);
  }
  biquad reference(double fc, double fs, double bandwidth) final {
    biquad result;
    hp_set_params(&result, fc, bandwidth, fs);
    return result;
  }
} scenario_high_pass;

struct test_scenario_band_pass : public test_scenario_pass {
  std::string name() const final { return "band_pass"; }
  coefficients calculate(double fc, double fs, double bandwidth) final {
    return biquad_calculator::band_pass(fc, bandwidth, fs);
  }
  biquad reference(double fc, double fs, double bandwidth) final {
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
  virtual double parameter_min() = 0;
  virtual double parameter_max() = 0;
  virtual coefficients calculate(double fc, double fs, double gain,
                                 double parameter) = 0;
  virtual biquad reference(double fc, double fs, double gain,
                           double parameter) = 0;

  bool perform_test(double fc, double fs) override {
    const double min_param = parameter_min();
    const double max_param = parameter_max();
    const double ratio = max_param / min_param;
    const double ratio_sq = sqrt(ratio);
    const double ratio_sq2 = sqrt(ratio_sq);
    std::array<double, 3> parameters = {
        min_param * ratio_sq2, min_param * ratio_sq, max_param / ratio_sq2};
    std::array<double, 3> gains = {0.25, 1.0, 2.0};

    for (const auto gain : gains) {
      for (const auto parameter : parameters) {
        coefficients coefficients_ = calculate(fc, fs, gain, parameter);
        biquad reference_ = reference(fc, fs, gain, parameter);
        if (!check_valid(coefficients_, reference_)) {
          std::cerr << "\t" << " fc=" << fc << "; fs=" << fs << "; gain=" << gain << "; " << this->parameter() << "=" << parameter << std::endl;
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
  double parameter_min() final {
    return biquad_calculator::BANDWIDTH_MIN;
  }
  double parameter_max() final {
    return biquad_calculator::BANDWIDTH_MAX;
  }

  coefficients calculate(double fc, double fs, double gain,
                         double bandwidth) override {
    return biquad_calculator::parametric(fc, gain, bandwidth, fs);
  }
  biquad reference(double fc, double fs, double gain, double bandwidth) {
    biquad result;
    eq_set_params(&result, fc, gain, bandwidth, fs);
    return result;
  }
} scenario_parametric;

struct test_scenario_shelve : public test_scenario_gain_plus_one {
  std::string parameter() const final { return "slope"; }
  double parameter_min() final { return biquad_calculator::SLOPE_MIN; }
  double parameter_max() final { return biquad_calculator::SLOPE_MAX; }
};

struct test_scenario_shelve_low : public test_scenario_shelve {
  std::string name() const override { return "low_shelve"; }

  coefficients calculate(double fc, double fs, double gain,
                         double slope) override {
    return biquad_calculator::low_shelve(fc, gain, slope, fs);
  }
  biquad reference(double fc, double fs, double gain, double slope) {
    biquad result;
    ls_set_params(&result, fc, gain, slope, fs);
    return result;
  }
} scenario_shelve_low;

struct test_scenario_shelve_hi : public test_scenario_shelve {
  std::string name() const override { return "high_shelve"; }
  coefficients calculate(double fc, double fs, double gain,
                         double slope) override {
    return biquad_calculator::high_shelve(fc, gain, slope, fs);
  }
  biquad reference(double fc, double fs, double gain, double slope) {
    biquad result;
    hs_set_params(&result, fc, gain, slope, fs);
    return result;
  }
} scenario_shelve_hi;

} // namespace

TEMPLATE_TEST_CASE("Testing coefficients versus reference implementation",
                   "[iir]", test_scenario_parametric, test_scenario_shelve_low,
                   test_scenario_shelve_hi, test_scenario_low_pass,
                   test_scenario_band_pass, test_scenario_high_pass) {
  static TestType instance;
  REQUIRE(instance.perform_all());
}
