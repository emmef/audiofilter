#ifndef AUDIOFILTER_AVERAGE_H
#define AUDIOFILTER_AVERAGE_H
/**
 *
 * audiofilter/average.h

 * This file is part of AudioFilter (https://github.com/emmef/audiofilter).
 *
 * This file defines pure moving averages that use integral numbers to prevent
 * fundamental imprecision when adding and subtracting floating point numbers.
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
#include <audiofilter/circular.h>
#include <cmath>
#include <type_traits>
#include <vector>

namespace audiofilter {

/**
 * Described whether a type is suitable to use as both a running-sum and the
 * history of samples for an average.
 */
template <typename Sum>
concept average_sum_type =
    std::is_integral_v<Sum> && std::is_arithmetic_v<Sum> &&
    !std::is_same_v<Sum, bool>;

/**
 * Calculates the maximum (positive) that each sample in the averaging
 * window can have without causing a numeric overflow, in turn causing an
 * inaccurate average.
 *
 * @param max_sample_count The maximum number of samples in the window.
 * @return The maximum value that all averaged samples can have at the
 * same time.
 */
template <typename Sum>
  requires average_sum_type<Sum>
static constexpr Sum average_max_sample_value(const size_t max_sample_count) {
  auto static constexpr max = std::numeric_limits<Sum>::max();
  if (max_sample_count >= static_cast<size_t>(max)) {
    return 0;
  }
  Sum samples = static_cast<Sum>(max_sample_count + 1);
  return max / samples;
}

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
 * input that must be larger than 1.
 * @return the value that is 1 or larger.
 */
template <typename Sum, typename Sample>
static constexpr Sample
average_validated_headroom(const Sample headroom_factor) {
  static constexpr auto sample_unit = static_cast<Sample>(1.0);
  static constexpr auto sample_max =
      static_cast<Sample>(std::numeric_limits<Sum>::max());
  return std::clamp(headroom_factor, sample_unit, sample_max);
}

/**
 * For floating-point input, calculates with what factor input are multiplied
 * before converting them to a value of the Sum type.
 * @param max_sample_count The maximum number of samples in the window.
 * @param headroom_factor The maximum (absolute) value for floating point
 * input.
 * @return The scaling factor or 0 if the combination of samples and headroom
 * leave no room for scale.
 */
template <typename Sum, typename Sample>
  requires average_sum_type<Sum>
static constexpr Sample average_get_scale(const size_t max_sample_count,
                                          const Sample headroom_factor) {
  static constexpr auto sample_unit = static_cast<Sample>(1.0);
  const auto max_value_sum = average_max_sample_value<Sum>(max_sample_count);
  if (max_value_sum == 0) {
    return 0;
  }
  const auto validated_headroom =
      average_validated_headroom<Sum, Sample>(headroom_factor);

  auto factor = static_cast<Sample>(max_value_sum) / validated_headroom;

  return factor >= sample_unit ? factor : 0;
}

enum class average_result { OK, ELEMENT_COUNT, HEADROOM, SCALE };

template <typename Sample, typename Sum, typename Size = size_t>
  requires(std::is_floating_point_v<Sample> && average_sum_type<Sum>)
struct moving_average_fp {
  static constexpr Size default_max_elements = 16;

  moving_average_fp() { set_elements_unsafe(default_max_elements, 1.0); }

  moving_average_fp(moving_average_fp &&average) noexcept = default;

  explicit moving_average_fp(const Size elements, const Sample headroom = 1.0) {
    auto const elem =
        is_valid_elements(elements) ? elements : default_max_elements;

    // TODO move this to average header
    auto const max_headroom =
        static_cast<Sample>(average_max_sample_value<Sum>(elem)) /
        static_cast<Sample>(elem);
    auto const used_headroom = average_validated_headroom<Sum, Sample>(
        std::min(max_headroom, headroom));
    set_elements_unsafe(elements, used_headroom);
  }

  [[nodiscard]] Size elements() const noexcept {
    return mask_.difference_for_get_then_set(rd_, wr_);
  }

  [[nodiscard]] size_t capacity() const noexcept { return samples_.capacity(); }

  [[nodiscard]] Sample headroom() const noexcept { return headroom_; }

  average_result set_elements(const Size _elements,
                              const Sample headroom = 0.0) {
    if (_elements == elements()) {
      return average_result::OK;
    }
    const auto try_headroom =
        headroom > 0 ? average_validated_headroom<Sum, Sample>(headroom)
                     : headroom_;

    if (auto check_result = check_parameters(_elements, try_headroom);
        check_result != average_result::OK) {
      return check_result;
    }
    set_elements_unsafe(_elements, try_headroom);
    return average_result::OK;
  }

  void zero() noexcept {
    std::fill(samples_.begin(), samples_.end(), 0);
    sum_ = 0;
  }

  Sum sum_value_for(Sample value) {
    return static_cast<Sum>(std::floor(in_factor * value));
  }
  void set_average(const Sample value) noexcept {
    auto const sample_value = sum_value_for(value);
    std::fill(samples_.begin(), samples_.end(), sample_value);
    sum_ = sample_value * elements();
  }

  [[nodiscard]] auto peek_average() const noexcept {
    return out_factor * static_cast<Sample>(sum_);
  }

  Sample get_and_set(const Sample &input) noexcept {
    const auto newest = sum_value_for(input);
    const auto oldest = samples_[rd_];
    samples_[wr_] = newest;
    mask_.set_next(wr_);
    mask_.set_next(rd_);

    sum_ += newest;
    sum_ -= oldest;
    return peek_average();
  }

  static bool is_valid_elements(Size elements) noexcept {
    return elements > 0 && circular_get_capacity(elements) != 0;
  }

  static bool is_valid_headroom(const double headroom) noexcept {
    return average_validated_headroom<Sum, Sample>(headroom) == headroom;
  }

  static average_result check_parameters(const Size elements,
                                         const double headroom) noexcept {
    if (!is_valid_elements(elements)) {
      return average_result::ELEMENT_COUNT;
    }
    if (!is_valid_headroom(headroom)) {
      return average_result::HEADROOM;
    }
    circular_mask<Size> new_mask(elements);
    const auto capacity = new_mask.elements();
    const auto try_headroom = average_validated_headroom<Sum, Sample>(headroom);
    const auto scale = average_get_scale<Sum>(elements, try_headroom);
    if (scale == 0) {
      return average_result::SCALE;
    }
    return average_result::OK;
  }

private:
  Sum sum_ = 0;
  Sample headroom_;
  Sample in_factor;
  Sample out_factor;
  Size wr_, rd_;

  circular_mask<Size> mask_;
  std::vector<Sum> samples_;

  void recalculate_factors() {
    const auto elem = elements();
    in_factor = average_get_scale<Sum>(elem, headroom_);
    out_factor =
        static_cast<Sample>(1.0) / in_factor / static_cast<double>(elem);
  }

  static Size valid_or_default_elements(const Size elements) {
    return is_valid_elements(elements) ? elements : static_cast<Size>(255);
  }

  void set_elements_unsafe(const Size elements, const Sample headroom) {
    circular_mask<Size> new_mask(elements);
    const auto capacity = new_mask.elements();
    if (capacity > samples_.size()) {
      samples_.resize(capacity);
    }
    headroom_ = headroom;
    mask_ = new_mask;
    wr_ = 0;
    mask_.set_read_for_difference(rd_, wr_, elements);
    recalculate_factors();

    zero();
  }
};
} // namespace audiofilter
#endif // AUDIOFILTER_AVERAGE_H
