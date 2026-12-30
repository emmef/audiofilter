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

enum class average_result { OK, ELEMENT_COUNT, VALUE, INPUT_DIVIDER };

template <typename Value, typename Size = size_t>
  requires(average_sum_type<Value> && circular_size_type<Size>)
struct moving_average_values {
  static constexpr auto value_max = std::numeric_limits<Value>::max();
  static constexpr auto value_unity = static_cast<Value>(1);
  static constexpr auto size_max = std::numeric_limits<Size>::max();
  static constexpr auto size_unity = static_cast<Size>(1);
  static constexpr auto size_is_bigger = sizeof(Size) >= sizeof(Value);
  static constexpr auto default_elements = static_cast<Size>(16);

  static constexpr Size clamped_elements(const Size elements) noexcept {
    return std::clamp(elements, size_unity, size_max);
  }

  static constexpr Value
  max_value_for_elements(const Size elements,
                         const Value scale = value_unity) noexcept {
    if constexpr (size_is_bigger) {
      return static_cast<Value>(
                 std::min(value_max / (clamped_elements(elements) + size_unity),
                          static_cast<Size>(value_max))) /
             std::max(scale, value_unity);
    } else {
      return value_max /
             (static_cast<Value>(clamped_elements(elements)) + value_unity) /
             std::max(scale, value_unity);
    }
  }

  moving_average_values()
      : mask_(default_elements), values_(mask_.elements()), max_value_(value_max / mask_.elements()),
        input_divider_(value_unity) {
    zero();
  }

  moving_average_values(moving_average_values &&source) noexcept = default;

  explicit moving_average_values(const Size elements,
                                 const Value input_divider = value_unity) {
    switch (check_elements(elements, input_divider)) {
    case average_result::ELEMENT_COUNT:
    case average_result::VALUE:
      unsafe_set_elements(default_elements,
                          std::clamp(input_divider, value_unity,
                                     max_value_for_elements(default_elements)),
                          true);
      break;
    case average_result::INPUT_DIVIDER:
      unsafe_set_elements(elements,
                          std::clamp(input_divider, value_unity,
                                     max_value_for_elements(elements)),
                          true);
    case average_result::OK:
      unsafe_set_elements(elements, input_divider, true);
    }
  }

  [[nodiscard]] const Value &operator[](const Size index) const noexcept {
    return values_[index];
  }

  [[nodiscard]] Value &operator[](const Size index) noexcept {
    return values_[index];
  }

  [[nodiscard]] Size max_elements() const noexcept { return mask_.elements(); }

  [[nodiscard]] Size elements() const noexcept { return elements_; }

  [[nodiscard]] const circular_mask<Size> &mask() const noexcept {
    return mask_;
  }

  [[nodiscard]] Value max_value() const noexcept { return max_value_; }

  [[nodiscard]] Value input_divider() const noexcept { return input_divider_; }

  average_result set_elements(const Size proposal,
                              const Value input_divider = value_unity) {
    if (const average_result result = check_elements(proposal, input_divider);
        result != average_result::OK) {
      return result;
    }
    unsafe_set_elements(proposal, input_divider);

    return average_result::OK;
  }

  [[nodiscard]] Size get_next(const Size &index) const noexcept {
    return mask_.get_next(index);
  }

  void set_next(Size &index) const noexcept { mask_.set_next(index); }

  template <std::forward_iterator Iterator>
    requires(std::same_as<std::iter_value_t<Iterator>, Size>)
  void set_next(Iterator first, Iterator last) const noexcept {
    return mask_.set_next(first, last);
  }

  void zero() noexcept { set_value(static_cast<Value>(0)); }

  void set_value(const Value value) {
    std::fill(values_.begin(), values_.end(), value);
  }

  void shrink_to_fit() { values_.shrink_to_fit(); }

protected:
  [[nodiscard]] average_result
  check_elements(const Size proposal,
                 const Value input_divider = value_unity) const noexcept {
    const auto clamped = clamped_elements(proposal);
    if (clamped != proposal || circular_get_capacity(clamped) < clamped) {
      return average_result::ELEMENT_COUNT;
    }
    const auto value = max_value_for_elements(clamped);
    if (value == 0) {
      return average_result::VALUE;
    }
    const auto scaled = value / std::max(input_divider, value_unity);
    return scaled > 0 ? average_result::OK
                              : average_result::INPUT_DIVIDER;
  }

private:
  circular_mask<Size> mask_;
  std::vector<Value> values_;
  Value max_value_;
  Value input_divider_;
  Size elements_;

  void unsafe_set_elements(const Size elements, const Value input_divider,
                           const bool do_zero) {
    mask_.set_elements(elements);
    values_.resize(mask_.elements());
    max_value_ = max_value_for_elements(elements); // scale omitted on purpose
    input_divider_ = std::max(input_divider, value_unity);
    elements_ = elements;
    if (do_zero) {
      zero();
    }
  }
};

template <typename Sample, typename Sum, typename Size = size_t>
  requires(std::is_floating_point_v<Sample> && average_sum_type<Sum>)
struct moving_average_fp : moving_average_values<Sum, Size> {

  using Super = moving_average_values<Sum, Size>;

  moving_average_fp() : Super() { recalculate_factors(); }

  moving_average_fp(moving_average_fp &&average) noexcept = default;

  explicit moving_average_fp(const Size elements,
                             const Sum headroom = Super::value_unity)
      : Super(elements, headroom) {
    recalculate_factors();
  }

  void zero() noexcept {
    Super::zero();
    sum_ = 0;
  }

  Sum sum_value_for(Sample value) {
    return static_cast<Sum>(std::floor(static_cast<Sample>(in_factor) * value));
  }

  void set_average(const Sample value) noexcept {

    const auto sample_value = sum_value_for(value);
    Super::set_value(sample_value);
    sum_ = static_cast<Sum>(static_cast<uintmax_t>(sample_value) *
                            static_cast<uintmax_t>(Super::max_elements()));
  }

  average_result set_elements(const Size elements) {
    if (const average_result r = Super::set_elements(elements);
        r != average_result::OK) {
      return r;
    }
    recalculate_factors();
    zero();
    return average_result::OK;
  }

  [[nodiscard]] auto peek_average() const noexcept {
    return out_factor * static_cast<Sample>(sum_);
  }

  Sample get_and_set(const Sample &input) noexcept {
    const auto newest = sum_value_for(input);
    const auto oldest = Super::operator[](rd_);
    Super::operator[](wr_) = newest;
    Super::mask().set_next(wr_);
    Super::mask().set_next(rd_);

    sum_ += newest;
    sum_ -= oldest;
    return peek_average();
  }

private:
  Sum sum_ = 0;
  Sample in_factor;
  Sample out_factor;
  Size wr_, rd_;

  void recalculate_factors() {
    const auto input_factor = static_cast<uintmax_t>(Super::max_value()) /
                              static_cast<uintmax_t>(Super::input_divider());
    in_factor = static_cast<Sample>(input_factor);
    out_factor = static_cast<Sample>(
        1.0 / static_cast<Sample>(input_factor * static_cast<uintmax_t>(
                                                     Super::max_elements())));
    wr_ = 0;
    rd_ = Super::mask().get_read_for_difference(wr_, Super::elements());
    sum_ = 0;
  }
};
} // namespace audiofilter
#endif // AUDIOFILTER_AVERAGE_H
