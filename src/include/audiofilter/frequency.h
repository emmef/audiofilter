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

struct sample_rate {
  static constexpr double MAX =
      1e-3 * static_cast<double>(std::numeric_limits<size_t>::max());
  static constexpr double MIN = 1.0 / MAX;

  static constexpr double clamp(const double rate) {
    return std::clamp(rate, MIN, MAX);
  }
};

struct relative_frequency {
  static constexpr double MAX_RATIO = 1e8;
  static constexpr double MIN = 1.0 / MAX_RATIO;
  static constexpr double MAX = 0.5;

  static constexpr double clamp(const double relative) {
    return std::clamp(relative, MIN, MAX);
  }

  static constexpr double of(const double frequency, const double rate) {
    return std::clamp(frequency / sample_rate::clamp(rate), MIN, MAX);
  }

  static double of_analogue(const double analogue_relative) {
    return atan(M_PI * std::max(analogue_relative, MIN)) / M_PI;
  }

  static constexpr double of_analogue(const double frequency, const double rate) {
    return atan(M_PI * std::max(frequency / sample_rate::clamp(rate), MIN)) / M_PI;
  }
};

struct angular_speed {

  static constexpr double clamp(const double relative) {
    return 2.0 * M_PI * relative_frequency::clamp(relative);
  }

  static constexpr double of(const double frequency, const double rate) {
    return 2.0 * M_PI * relative_frequency::of(frequency, rate);
  }

  static double of_analogue(const double analogue_relative) {
    return 2.0 * M_PI * relative_frequency::of_analogue(analogue_relative);
  }

  static constexpr double of_analogue(const double frequency, const double rate) {
    return 2.0 * M_PI *  relative_frequency::of_analogue(frequency, rate);
  }

};

} // namespace audiofilter

#endif // AUDIOFILTER_M_FREQUENCY_H
