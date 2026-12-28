#ifndef AUDIOFILTER_M_INTEGRATION_H
#define AUDIOFILTER_M_INTEGRATION_H
/**
 *
 * audiofilter/integration.h

 * This file is part of AudioFilter (https://github.com/emmef/audiofilter).
 *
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
#include <algorithm>
#include <cmath>
#include <array>
#include <vector>

namespace audiofilter {

struct integration {
  /**
   * The minimum accuracy in "one out of N" that must be met by generated
   * integration multipliers. Admitted, this is only relevant for very large
   * counts that will lead to history multipliers very close to one.
   */
#ifndef AUDIOFILTER_INTEGRATION_COUNT_ACCURACY_OVERRIDE
  static constexpr long double accuracy_minimum = 10;
#else
  static constexpr long double accuracy_minimum = std::clamp(
      static_cast<size_t>(AUDIOFILTER_INTEGRATION_COUNT_ACCURACY_OVERRIDE), 2lz,
      10000zl);
#endif

  template <typename SampleCount> static long double minimum_samples() {
    static const auto min =
        static_cast<long double>(-1.0) /
        log(static_cast<long double>(
                std::numeric_limits<SampleCount>::epsilon()) *
            accuracy_minimum);
    return min;
  }

  template <typename SampleCount> static long double maximum_samples() {
    static const auto max =
        static_cast<long double>(-1.0) /
        log(static_cast<long double>(-1.0) -
            static_cast<long double>(
                std::numeric_limits<SampleCount>::epsilon()) *
                accuracy_minimum);
    return max;
  }

  template <typename SampleCount>
  static long double history_multiplier(const SampleCount count) {
    const auto absolute = std::abs(static_cast<long double>(count));
    return absolute < minimum_samples<SampleCount>()
               ? static_cast<long double>(0.0)
               : exp(static_cast<long double>(-1.0) /
                     std::min(absolute, maximum_samples<SampleCount>()));
  }

  template <typename Coefficient>
  static Coefficient get_other_multiplier(const Coefficient this_multiplier) {
    return static_cast<Coefficient>(1.0) - this_multiplier;
  }

  template <typename Coefficient, typename Sample>
  static Sample
  get_integrated(const Sample history, const Coefficient &history_multiplier,
                 const Coefficient &input_multiplier, const Sample &input) {
    return input * input_multiplier + history * history_multiplier;
  }

  template <typename Coefficient, typename Sample>
  static void integrate(Sample &history, const Coefficient &history_multiplier,
                        const Coefficient &input_multiplier,
                        const Sample &input) {
    history = input * input_multiplier + history * history_multiplier;
  }

  template <typename Coefficient, typename Sample>
  static Sample
  integrate_and_get(Sample &history, const Coefficient &history_multiplier,
                    const Coefficient &input_multiplier, const Sample &input) {
    integrate(history, history_multiplier, input_multiplier, input);
    return history;
  }

  template <typename Coefficient, typename Sample>
  static void integrate2(Sample &history1, Sample &history2,
                         const Coefficient history_multiplier,
                         const Coefficient input_multiplier,
                         const Sample &input) {
    history1 = input * input_multiplier + history1 * history_multiplier;
    history2 = history1 * input_multiplier + history2 * history_multiplier;
  }

  template <typename Coefficient, typename Sample>
  static Sample integrate2_and_get(Sample &history1, Sample &history2,
                                   const Coefficient history_multiplier,
                                   const Coefficient input_multiplier,
                                   const Sample &input) {
    integrate2(history1, history2, history_multiplier, input_multiplier, input);
    return history2;
  }

  template <typename Coefficient, typename Scale>
  static Coefficient
  scale_input_multiplier(const Scale scale,
                         const Coefficient &history_multiplier) {
    static constexpr auto min_v =
        static_cast<long double>(std::numeric_limits<Coefficient>::min());
    static constexpr auto max_v =
        static_cast<long double>(std::numeric_limits<Coefficient>::max());
    const auto long_scale = static_cast<long double>(scale);

    const auto s =
        static_cast<Coefficient>(std::clamp(long_scale, min_v, max_v));

    return static_cast<Coefficient>(s *
                                    get_other_multiplier(history_multiplier));
  }
};

template <typename Coefficient>
  requires(std::is_floating_point_v<Coefficient>)
class integrator {
  Coefficient history_muliplier_;
  Coefficient input_muliplier_;

public:
  integrator() noexcept : history_muliplier_(0), input_muliplier_(1.0) {}

  template <typename C>
  explicit integrator(const integrator<C> &source) noexcept
    requires(integration::maximum_samples<Coefficient>() >=
             integration::maximum_samples<C>())
      : history_muliplier_(source.history_multiplier()),
        input_muliplier_(source.history_multiplier()) {}

  template <typename C>
  explicit integrator(const integrator<C> &&source) noexcept
    requires(integration::maximum_samples<Coefficient>() >=
             integration::maximum_samples<C>())
      : history_muliplier_(source.history_multiplier()),
        input_muliplier_(source.history_multiplier()) {}

  template <typename SampleCount>
  explicit integrator(const SampleCount samples) noexcept
      : history_muliplier_(
            static_cast<Coefficient>(integration::history_multiplier(samples))),
        input_muliplier_(
            integration::get_other_multiplier(history_muliplier_)) {}

  template <typename SampleCount, typename Scale>
  integrator(const SampleCount samples, const Scale scale) noexcept
      : integrator(samples) {
    set_scale(scale);
  }

  template <typename C>
  integrator &operator=(const integrator<C> &source) noexcept {
    input_muliplier_ = source.input_muliplier();
    history_muliplier_ = source.history_multiplier();
    return *this;
  }

  template <typename Scale> void set_scale(const Scale scale) noexcept {
    input_muliplier_ =
        integration::scale_input_multiplier(scale, history_muliplier_);
  }

  template <typename Sample> void set_samples(const Sample samples) noexcept {
    const auto s = scale();
    history_muliplier_ = integration::history_multiplier(samples);
    set_scale(s);
  }

  template <typename Sample, typename Scale>
  void
  set_samples_and_scale(const Sample samples,
                        const Scale scale = static_cast<Scale>(1.0)) noexcept {
    history_muliplier_ = integration::history_multiplier(samples);
    set_scale(scale);
  }

  template <typename Sample>
  Sample get_integrated(const Sample &history,
                        const Sample &input) const noexcept {
    return integration::get_integrated(history, history_muliplier_,
                                       input_muliplier_, input);
  }

  template <typename Sample>
  void integrate(Sample &history, const Sample &input) const noexcept {
    integration::integrate(history, history_muliplier_, input_muliplier_,
                           input);
  }

  template <typename Sample>
  Sample integrate_and_get(Sample &history,
                           const Sample &input) const noexcept {
    return integration::integrate_and_get(history, history_muliplier_,
                                          input_muliplier_, input);
  }

  template <typename Sample>
  void integrate2(Sample &history1, Sample &history2,
                  const Sample &input) const noexcept {
    integration::integrate2(history1, history2, history_muliplier_,
                            input_muliplier_, input);
  }

  template <typename Sample>
  Sample integrate2_and_get(Sample &history1, Sample &history2,
                            const Sample &input) const noexcept {
    return integration::integrate2_and_get(
        history1, history2, history_muliplier_, input_muliplier_, input);
  }

  [[nodiscard]] Coefficient scale() const noexcept {
    return input_muliplier_ /
           (static_cast<Coefficient>(1.0) - history_muliplier_);
  }

  [[nodiscard]] Coefficient history_multiplier() const noexcept {
    return history_muliplier_;
  }

  [[nodiscard]] Coefficient input_multiplier() const noexcept {
    return input_muliplier_;
  }

  [[nodiscard]] double samples() const noexcept {
    return static_cast<double>(static_cast<Coefficient>(-1.0) /
                               std::log(history_muliplier_));
  }
};

template <typename Coefficient, typename Sample>
struct integrator_h1 : integrator<Coefficient> {
  Sample history_ = 0;

  integrator_h1() noexcept = default;

  template <typename SampleCount, typename Scale>
  explicit integrator_h1(const SampleCount samples, const Scale scale) noexcept
      : integrator<Coefficient>(samples, scale) {}

  template <typename SampleCount>
  explicit integrator_h1(const SampleCount samples) noexcept
      : integrator<Coefficient>(samples) {}

  template <typename C>
  explicit integrator_h1(const integrator<C> &source) noexcept
      : integrator<Coefficient>(source) {}

  template <typename C>
  integrator_h1 &operator=(const integrator<C> &source) noexcept {
    integrator<Coefficient>::operator=(source);
    return *this;
  }

  void integrate(const Sample &input) noexcept {
    integrator<Coefficient>::integrate(history_, input);
  }

  Sample integrate_and_get(const Sample &input) noexcept {
    return integrator<Coefficient>::integrate_and_get(history_, input);
  }

  void zero() noexcept { history_ = 0; }

  void set(const Coefficient &value) noexcept { history_ = value; }
};

/**
 * A single integrator like integrator_h1 has an impulse response for the
 * step 0-1 function that reaches the value (1 - 1/e) after the configured
 * number of samples. A double integration takes a little longer ot get there
 * by this factor.
 */
static constexpr double integrator_h2_samples_correction_factor = 2.1462;

template <typename Coefficient, typename Sample>
struct integrator_h2 : integrator<Coefficient> {
  Sample history1_ = 0;
  Sample history2_ = 0;

  integrator_h2() noexcept = default;

  template <typename SampleCount, typename Scale>
  explicit integrator_h2(const SampleCount samples, const Scale scale) noexcept
      : integrator<Coefficient>(samples, sqrt(scale)) {}

  template <typename SampleCount>
  explicit integrator_h2(const SampleCount samples) noexcept
      : integrator<Coefficient>(samples) {}

  template <typename C>
  explicit integrator_h2(const integrator<C> &source) noexcept
      : integrator<Coefficient>(source) {}

  template <typename C>
  integrator_h2 &operator=(const integrator<C> &source) noexcept {
    integrator<Coefficient>::operator=(source);
    return *this;
  }

  template <typename Scale> void set_scale(const Scale scale) noexcept {
    integrator<Coefficient>::set_scale(sqrt(scale));
  }

  [[nodiscard]] Coefficient scale() const noexcept {
    auto scale = integrator<Coefficient>::scale();
    return scale * scale;
  }

  void integrate(const Sample &input) noexcept {
    integrator<Coefficient>::integrate2(history1_, history2_, input);
  }

  Sample integrate_and_get(const Sample &input) noexcept {
    return integrator<Coefficient>::integrate2_and_get(history1_, history2_,
                                                       input);
  }

  void zero() noexcept { set(0); }

  void set(const Coefficient value) noexcept { history1_ = history2_ = value; }
};

/**
 * For averaging windows, based on stored integral value sums, calculates
 * various properties.
 *
 * @tparam Sum the type of value used for averaging.
 */
template <typename Sum>
  requires(std::is_integral_v<Sum> && std::is_arithmetic_v<Sum> &&
           sizeof(Sum) >= sizeof(int))
struct average_window_type_base {

  /**
   * Headroom is the maximum (absolute) value for floating point input.
   *
   * Floating point samples are normally assumed to be normalized with 1.0 as
   * the maximum absolute value but intermediate calculations can exceed this.
   * Hence, the minimum value for headroom is 1.0.
   * A maximum is not defined, however, the headroom will affect the scaling
   * factor and thus accuracy for input.
   *
   * @param headroom_factor The maximum (absolute) value for floating point
   * input.
   * @return the value that is limited to be above 1.0anove
   */
  static constexpr double validated_headroom(const double headroom_factor) {
    return std::max(1.0, headroom_factor);
  }

  /**
   * Calculates the maximum (positive) that each sample in the averaging
   * window can have without causing a numeric overflow (and thus inaccurate
   * average.
   *
   * @param max_window_samples The maximum number of samples in the window.
   * @return The maximum value that all averaged samples can have at the
   * same time.
   */
  static Sum get_max_value_per_sample(size_t max_window_samples) {
    auto static constexpr max = std::numeric_limits<Sum>::max();
    if (max_window_samples >= static_cast<size_t>(max)) {
      return 0;
    }
    Sum samples = static_cast<Sum>(max_window_samples);
    return max / samples;
  }

  /**
   * For floating-point input, calculates with what factor input are multiplied
   * before converting them to a value of the Sum type.
   * @param max_window_samples The maximum number of samples in the window.
   * @param headroom_factor The maximum (absolute) value for floating point
   * input.
   * @return The scaling factor or 0 if the combination of samples and headroom
   * leave no room for scale.
   */
  static double get_scale(const size_t max_window_samples,
                          const double headroom_factor) {
    Sum max_value_per_sample = get_max_value_per_sample(max_window_samples);
    if (max_value_per_sample == 0) {
      return 0;
    }
    const auto factor = static_cast<double>(max_value_per_sample) /
                        validated_headroom(headroom_factor);
    return factor >= 1.0 ? factor : 0;
  }
};

template <size_t ReaderCount = 1>
  requires(ReaderCount > 0)
struct average_read_write {

  [[nodiscard]] static size_t
  get_size_for_samples(const size_t window_samples) noexcept {
    const size_t bit_ceiling = std::bit_ceil(window_samples);
    return bit_ceiling >= window_samples ? bit_ceiling : 0;
  }

  bool set_size(const size_t new_size) noexcept {
    const size_t calculated = get_size_for_samples(new_size);
    if (calculated != new_size) {
      return false;
    }
    const size_t new_mask = calculated - 1;
    if (new_mask != mask_) {
      read_.fill(0);
    }
    mask_ = new_mask;

    return true;
  }

  bool set_window(const size_t index, const size_t window_samples) noexcept {
    if (index < ReaderCount && valid_window_samples(window_samples)) {
      read_[index] = write_ + window_samples;
      return true;
    }
    return false;
  }

  [[nodiscard]] size_t get_window(const size_t index) const noexcept {
    return index < ReaderCount ? get_window_from_read_ptr(read_[index]) : 0;
  }

  [[nodiscard]] size_t size() const noexcept { return mask_ + 1; }
  [[nodiscard]] size_t mask() const noexcept { return mask_; }
  [[nodiscard]] size_t write() const noexcept { return write_; }

  void next() noexcept {
    next(write_);
    if constexpr (ReaderCount == 1) {
      next(read_[0]);
    } else {
      for (size_t i = 0; i < ReaderCount; ++i) {
        next(read_[i]);
      }
    }
  }

  [[nodiscard]] bool
  valid_window_samples(const size_t window_samples) const noexcept {
    return window_samples >= 1 && window_samples <= mask_;
  }

protected:
  size_t &read(const size_t index) noexcept { return read_[index]; }

  [[nodiscard]] const size_t &read(const size_t index) const noexcept {
    return read_[index];
  }

  void next(size_t &value) const noexcept {
    value++;
    value &= mask_;
  }

private:
  size_t mask_ = 0;
  size_t write_ = 0;
  std::array<size_t, ReaderCount> read_ = {0};

  [[nodiscard]] size_t
  get_window_from_read_ptr(const size_t rd) const noexcept {
    const auto v = rd > write_ ? rd : rd + mask_ + 1;
    return v - write_;
  }
};

template <typename Sum, typename Sample, size_t ReaderCount>
struct average_window : average_read_write<ReaderCount> {
  using properties = average_window_type_base<Sum>;

private:
  std::vector<Sample> samples_;
  std::array<Sample, ReaderCount> weight_;
};

} // namespace audiofilter

#endif // AUDIOFILTER_M_INTEGRATION_H
