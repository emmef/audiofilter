//
// Created by michel on 12/20/26.
//

#include <audiofilter/iir/butterworth.h>
#include <audiofilter/iir/coefficients.h>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <iostream>
#include <vector>

static constexpr double sample_rate = 192000;
static constexpr double default_center_frequency = 1000;
static constexpr double default_relative_frequency =
    default_center_frequency / sample_rate;

class sinus {
  const size_t rate_;
  const double center_;
  const double period_;
  const double t_factor_;
  const double error_;
  size_t t_ = 0;

  static size_t rate(const double sample_rate) {
    return static_cast<size_t>(
        std::clamp(sample_rate, 0.0,
                   static_cast<double>(std::numeric_limits<size_t>::max())));
  }

  static double center(const double center_frequency, const size_t rate) {
    return audiofilter::iir::frequencies::clamped_frequency(
               center_frequency, static_cast<double>(rate)) /
           static_cast<double>(rate);
  }

  static double period(const double center_frequency, const size_t rate) {
    return center_frequency * static_cast<double>(rate);
  }

  static double error(const double period) {
    return 0.5 * pow(M_PI / period, 2.0);
  }

public:
  sinus(const double sample_rate, const double center_frequency)
      : rate_(rate(sample_rate)), center_(center(center_frequency, rate_)),
        period_(period(center_frequency, rate_)),
        t_factor_(M_PI * 2.0 * period_), error_(error(period_)) {}

  void reset() { t_ = 0; }

  size_t rate() const noexcept { return rate_; }
  double error() const noexcept { return error_; }
  double period() const noexcept { return period_; }
  double center() const noexcept { return center_; }
  double frequency() const noexcept {
    return center_ * static_cast<double>(rate_);
  }
  size_t t() const noexcept { return t_; }

  double value(size_t t) const noexcept {
    return sin(static_cast<double>(t) * t_factor_);
  }
  double operator()() noexcept { return value(t_++); }
};

struct measurement {
  const double value;
  const double min_value;
  const double max_value;

  measurement(const double value, const double min_value,
              const double max_value)
      : value(value), min_value(min_value), max_value(max_value) {}

  measurement(const double value, const double error)
      : value(value), min_value(value - error), max_value(value + error) {}

  bool matches(const measurement &other) const noexcept {
    return min_value <= other.max_value && max_value >= other.min_value;
  }

  bool matches(const double other_value) const noexcept {
    return other_value >= min_value && other_value <= max_value;
  }

  measurement operator*(const double factor) const noexcept {
    return measurement(value * factor, min_value * factor, max_value * factor);
  }
};

static std::ostream &operator<<(std::ostream &os,
                                const measurement &measurement) {
  os << "measurement{" << measurement.value << " [" << measurement.min_value
     << " ~ " << measurement.max_value << "]}";
  return os;
}

struct one_sided_scenario {
  const double center;
  sinus center_sinus;
  const measurement base_amplitude;
  std::vector<sinus> signals;
  std::vector<measurement> signal_amplitudes;

  virtual const char *type_name() const noexcept = 0;
  virtual double expected_gain(double frequency) const noexcept = 0;
  virtual audiofilter::filter_single<double> &get_filter(size_t) noexcept = 0;

  static measurement amplitude(sinus &generator,
                               audiofilter::filter_single<double> &filter =
                                   audiofilter::identity<double>()) {
    size_t count = generator.rate();
    double max = 0.0;
    generator.reset();
    for (size_t i = 0; i < count; ++i) {
      const double value = filter.apply(generator());
      max = std::max(max, std::abs(value));
    }
    generator.reset();
    return measurement(max, max * generator.error());
  }

  explicit one_sided_scenario(
      const double center_frequency = default_relative_frequency)
      : center(audiofilter::iir::frequencies::clamped_relative_frequency(
            center_frequency)),
        center_sinus(sample_rate, center),
        base_amplitude(amplitude(center_sinus)) {
    // generate sample generators and amplitude measurements
    for (int i = -8; i <= 8; ++i) {
      if (sinus signal(sample_rate, center * pow(M_SQRT2, i));
          signal.error() < 0.1) {
        signals.push_back(signal);
        signal_amplitudes.push_back(amplitude(signal));
      }
    }
  }

  bool test() {
    std::vector<measurement> expected_amplitudes;
    std::vector<measurement> actual_amplitudes;
    for (size_t i = 0; i < signals.size(); ++i) {
      auto &signal = signals.at(i);
      expected_amplitudes.push_back(signal_amplitudes.at(i) *
                                    expected_gain(signal.frequency() / center));

      actual_amplitudes.push_back(amplitude(signal, get_filter(i)));
    }
    bool errors = false;
    for (size_t i = 0; i < expected_amplitudes.size(); ++i) {
      const auto expected = expected_amplitudes.at(i);
      const auto actual = actual_amplitudes.at(i);
      if (!expected.matches(actual)) {
        std::cerr << type_name() << " center * "
                  << (signals.at(i).frequency() / center) << "expected "
                  << expected << " does not match actual " << actual
                  << std::endl;
        errors = true;
      } else {
        std::cout << type_name() << "center * "
                  << (signals.at(i).frequency() / center) << "expected "
                  << expected << " matches actual " << actual << std::endl;
      }
    }
    return errors;
  }

  virtual ~one_sided_scenario() = default;
};

struct low_pass_scenario : public one_sided_scenario {
  std::vector<audiofilter::filter_single<double> *> filters;
  explicit low_pass_scenario(const double center_frequency)
      : one_sided_scenario(center_frequency) {
    for (auto &signal : signals) {
      auto filter =
          new audiofilter::iir::iir_filter_with_history<double, double, 2>;
      audiofilter::iir::butterworth::low_pass(filter->filter_, signal.center());
      filter->history_.zero();
      filters.push_back(filter);
    }
  }

  const char *type_name() const noexcept override {
    return "low pass (2nd order)";
  }

  double expected_gain(double frequency) const noexcept override {
    return audiofilter::iir::butterworth::relative_low_pass_gain(2, frequency /
                                                                        center);
  }
  audiofilter::filter_single<double> &
  get_filter(size_t index) noexcept override {
    return *filters.at(index);
  }

  ~low_pass_scenario() {
    for (auto *filter : filters) {
      delete filter;
    }
  }
} static test_scenario(default_relative_frequency);

TEST_CASE("Test if we can create some low pass filters", "[iir]") {
  audiofilter::iir::iir_filter<double, 1> low_pass1;
  audiofilter::iir::butterworth::low_pass(low_pass1, 0.2);
  audiofilter::iir::iir_filter<double, 2> low_pass2;
  audiofilter::iir::butterworth::low_pass(low_pass2, 0.2);
  audiofilter::iir::iir_filter<double, 3> low_pass3;
  audiofilter::iir::butterworth::low_pass(low_pass3, 0.2);
  audiofilter::iir::iir_filter<double, 4> low_pass4;
  audiofilter::iir::butterworth::low_pass(low_pass4, 0.2);
}

TEST_CASE("Test if we can create some high pass filters", "[iir]") {
  audiofilter::iir::iir_filter<double, 1> high_pass1;
  audiofilter::iir::butterworth::high_pass(high_pass1, 0.2);
  audiofilter::iir::iir_filter<double, 2> high_pass2;
  audiofilter::iir::butterworth::high_pass(high_pass2, 0.2);
  audiofilter::iir::iir_filter<double, 3> high_pass3;
  audiofilter::iir::butterworth::high_pass(high_pass3, 0.2);
  audiofilter::iir::iir_filter<double, 4> high_pass4;
  audiofilter::iir::butterworth::high_pass(high_pass4, 0.2);
}

TEST_CASE("Test if we can create some band pass filters", "[iir]") {
  audiofilter::iir::iir_filter<double, 2> band_pass2;
  audiofilter::iir::butterworth::band_pass(band_pass2, 0.2, 0.3);
  audiofilter::iir::iir_filter<double, 4> band_pass4;
  audiofilter::iir::butterworth::band_pass(band_pass4, 0.2, 0.3);
  // audiofilter::iir::iir_filter<double, 6> band_pass6;
  // audiofilter::iir::butterworth::band_pass(band_pass6, 0.2, 0.3);
  // audiofilter::iir::iir_filter<double, 8> band_pass8;
  // audiofilter::iir::butterworth::band_pass(band_pass8, 0.2, 0.3);
}

TEST_CASE("Test if we can create some band stop filters", "[iir]") {
  audiofilter::iir::iir_filter<double, 2> band_stop2;
  audiofilter::iir::butterworth::band_stop(band_stop2, 0.2, 0.3);
  audiofilter::iir::iir_filter<double, 4> band_stop4;
  audiofilter::iir::butterworth::band_stop(band_stop4, 0.2, 0.3);
  // audiofilter::iir::iir_filter<double, 6> band_stop6;
  // audiofilter::iir::butterworth::band_stop(band_stop6, 0.2, 0.3);
  // audiofilter::iir::iir_filter<double, 8> band_stop8;
  // audiofilter::iir::butterworth::band_stop(band_stop8, 0.2, 0.3);
}

TEST_CASE("test low pass filter gain", "[iir]") {
  REQUIRE(test_scenario.test());
}
