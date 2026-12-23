#ifndef AUDIOFILTER_M_FREQUENCY_H
#define AUDIOFILTER_M_FREQUENCY_H
/*
 * audiofilter/frequency.h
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

#include <algorithm>
#include <cmath>

namespace audiofilter {

struct frequency {
  static constexpr double FREQUENCY_MIN = 1e-12;
  static constexpr double FREQUENCY_MAX = 1e12;
  static constexpr double FREQUENCY_MAX_RATIO = 1e5;

  struct unsafe {
    static double angular_frequency(const double relative_frequency) {
      return M_PI * 2.0 * relative_frequency;
    }

    static double clamped_frequency(const double frequency,
                                    const double sample_frequency) noexcept {
      return std::clamp(std::fabs(frequency),
                        sample_frequency / FREQUENCY_MAX_RATIO,
                        sample_frequency / 2.0);
    }
  };

  static double
  clamped_sample_frequency(const double sample_frequency) noexcept {
    return std::clamp(std::fabs(sample_frequency), FREQUENCY_MIN,
                      FREQUENCY_MAX);
  }

  static double clamped_frequency(const double frequency,
                                  const double sample_frequency) noexcept {
    return unsafe::clamped_frequency(
        frequency, clamped_sample_frequency(sample_frequency));
  }

  static double clamped_relative_frequency(const double relative_frequency) {
    return std::clamp(std::fabs(relative_frequency), 1.0 / FREQUENCY_MAX_RATIO,
                      0.5);
  }

  static double relative_frequency(const double frequency,
                                   const double sample_frequency) {
    const double fs = clamped_sample_frequency(sample_frequency);
    return unsafe::clamped_frequency(frequency, fs) / fs;
  }

  static double angular_frequency(const double frequency,
                                  const double sample_frequency) noexcept {
    return unsafe::angular_frequency(
        relative_frequency(frequency, sample_frequency));
  }

  static double angular_from_relative(const double relative_frequency) noexcept {
    return unsafe::angular_frequency(
        clamped_relative_frequency(relative_frequency));
  }

  static double warped_relative_frequency(const double relative_analogue_frequency) noexcept {
    return atan(M_PI * relative_analogue_frequency) / M_PI;
  }
};

} // namespace audiofilter

#endif // AUDIOFILTER_M_FREQUENCY_H
