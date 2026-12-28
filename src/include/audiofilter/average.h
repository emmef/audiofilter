#ifndef AUDIOFILTER_AVERAGE_H
#define AUDIOFILTER_AVERAGE_H
/**
 *
 * audiofilter/average.h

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
#include <type_traits>

namespace audiofilter {

/**
 * Described whether a type is suitable to use as both a running-sum and the
 * history of samples for an average.
 */
template <typename Sum>
concept is_integral_average_sum =
    std::is_integral_v<Sum> && std::is_arithmetic_v<Sum> &&
    sizeof(Sum) >= sizeof(int);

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
  requires is_integral_average_sum<Sum>
static constexpr Sum
average_max_sample_value(const size_t max_sample_count) {
  auto static constexpr max = std::numeric_limits<Sum>::max();
  if (max_sample_count >= static_cast<size_t>(max)) {
    return 0;
  }
  Sum samples = static_cast<Sum>(max_sample_count);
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
static constexpr double average_validated_headroom(const double headroom_factor) {
  return std::max(1.0, headroom_factor);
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
template <typename Sum>
  requires is_integral_average_sum<Sum>
static constexpr double average_get_scale(const size_t max_sample_count,
                                  const double headroom_factor) {
  Sum max_value_per_sample = average_max_sample_value<Sum>(max_sample_count);
  if (max_value_per_sample == 0) {
    return 0;
  }
  const auto factor = static_cast<double>(max_value_per_sample) /
                      average_validated_headroom(headroom_factor);
  return factor >= 1.0 ? factor : 0;
}


} // namespace audiofilter
#endif // AUDIOFILTER_AVERAGE_H
