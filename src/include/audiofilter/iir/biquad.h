#ifndef AUDIOFILTER_IIR_M_BIQUAD_H
#define AUDIOFILTER_IIR_M_BIQUAD_H
/*
 * audiofilter/iir/biquad.h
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

#include "biquad/biquad.h"

#include <algorithm>
#include <audiofilter/iir/coefficients.h>
#include <audiofilter/frequency.h>
#include <cmath>

namespace audiofilter::iir {

struct biquad {

  static constexpr double SLOPE_MIN = 0.0001;
  static constexpr double SLOPE_MAX = 1.0;
  static constexpr double BANDWIDTH_MIN = 0.0001;
  static constexpr double BANDWIDTH_MAX = 4.0;

  static iir_filter<double, 2> parametric(const double fc, const double gain,
                                            const double bandwidth,
                                            const double sample_frequency) {

    const double angular = frequency::angular_frequency(fc, sample_frequency);
    const double cw = cos(angular);
    const double sw = sin(angular);
    const double J = pow(10.0, gain * 0.025);
    const double g =
        sw * sinh(static_cast<double>(M_LN2 / 2.0) *
                  std::clamp(bandwidth, BANDWIDTH_MIN, BANDWIDTH_MAX) *
                  angular / sw);
    const double a0r = 1.0 / (1.0 + (g / J));

    iir_filter<double, 2> f;
    f.set_x(0, (1.0 + (g * J)) * a0r);
    f.set_x(1, (-2.0 * cw) * a0r);
    f.set_x(2, (1.0 - (g * J)) * a0r);
    f.set_y(1, -(f.get_x(1)));
    f.set_y(2, ((g / J) - 1.0) * a0r);
    return f;
  }

  static iir_filter<double, 2> low_shelve(const double fc, const double gain,
                                            const double slope,
                                            const double sample_frequency) {
    const double angular = frequency::angular_frequency(fc, sample_frequency);
    const double cw = cos(angular);
    const double sw = sin(angular);
    const double A = pow(10.0, gain * 0.025);
    const double b =
        sqrt(((1.0 + A * A) / std::clamp(slope, SLOPE_MIN, SLOPE_MAX)) -
             ((A - 1.0) * (A - 1.0)));
    const double apc = cw * (A + 1.0);
    const double amc = cw * (A - 1.0);
    const double bs = b * sw;
    const double a0r = 1.0 / (A + 1.0 + amc + bs);

    iir_filter<double, 2> f;
    f.set_x(0, a0r * A * (A + 1.0 - amc + bs));
    f.set_x(1, a0r * 2.0 * A * (A - 1.0 - apc));
    f.set_x(2, a0r * A * (A + 1.0 - amc - bs));
    f.set_y(1, a0r * 2.0 * (A - 1.0 + apc));
    f.set_y(2, a0r * (-A - 1.0 - amc + bs));

    return f;
  }

  static iir_filter<double, 2> high_shelve(const double fc, const double gain,
                                             const double slope,
                                             const double sample_frequency) {
    const double angular = frequency::angular_frequency(fc, sample_frequency);
    const double cw = cos(angular);
    const double sw = sin(angular);
    const double A = pow(10.0, gain * 0.025);
    const double b =
        sqrt(((1.0 + A * A) / std::clamp(slope, SLOPE_MIN, SLOPE_MAX)) -
             ((A - 1.0) * (A - 1.0)));
    const double apc = cw * (A + 1.0);
    const double amc = cw * (A - 1.0);
    const double bs = b * sw;
    const double a0r = 1.0 / (A + 1.0 - amc + bs);

    iir_filter<double, 2> f;
    f.set_x(0, a0r * A * (A + 1.0 + amc + bs));
    f.set_x(1, a0r * -2.0 * A * (A - 1.0 + apc));
    f.set_x(2, a0r * A * (A + 1.0 + amc - bs));
    f.set_y(1, a0r * -2.0 * (A - 1.0 - apc));
    f.set_y(2, a0r * (-A - 1.0 + amc + bs));
    return f;
  }

  static iir_filter<double, 2> low_pass(const double fc,
                                          const double bandwidth,
                                          const double sample_frequency) {
    const double angular = frequency::angular_frequency(fc, sample_frequency);
    const double sn = sin(angular);
    const double cs = cos(angular);
    const double alpha =
        sn *
        sinh(M_LN2 / 2.0 * std::clamp(bandwidth, BANDWIDTH_MIN, BANDWIDTH_MAX) *
             angular / sn);

    const double a0r = 1.0 / (1.0 + alpha);

    static iir_filter<double, 2> f;
    f.set_x(0, a0r * (1.0 - cs) * 0.5);
    f.set_x(1, a0r * (1.0 - cs));
    f.set_x(2, a0r * (1.0 - cs) * 0.5);
    f.set_y(1, a0r * (2.0 * cs));
    f.set_y(2, a0r * (alpha - 1.0));
    return f;
  }

  static iir_filter<double, 2> high_pass(const double fc,
                                           const double bandwidth,
                                           const double sample_frequency) {
    const double angular = frequency::angular_frequency(fc, sample_frequency);
    const double sn = sin(angular);
    const double cs = cos(angular);
    const double alpha =
        sn *
        sinh(M_LN2 / 2.0 * std::clamp(bandwidth, BANDWIDTH_MIN, BANDWIDTH_MAX) *
             angular / sn);

    const double a0r = 1.0 / (1.0 + alpha);

    iir_filter<double, 2> f;
    f.set_x(0, a0r * (1.0 + cs) * 0.5);
    f.set_x(1, a0r * -(1.0 + cs));
    f.set_x(2, a0r * (1.0 + cs) * 0.5);
    f.set_y(1, a0r * (2.0 * cs));
    f.set_y(2, a0r * (alpha - 1.0));
    return f;
  }

  static iir_filter<double, 2> band_pass(const double fc,
                                           const double bandwidth,
                                           const double sample_frequency) {
    const double angular = frequency::angular_frequency(fc, sample_frequency);
    const double sn = sin(angular);
    const double cs = cos(angular);
    const double alpha =
        sn *
        sinh(M_LN2 / 2.0 * std::clamp(bandwidth, BANDWIDTH_MIN, BANDWIDTH_MAX) *
             angular / sn);

    const double a0r = 1.0 / (1.0 + alpha);

    iir_filter<double, 2> f;
    f.set_x(0, a0r * alpha);
    f.set_x(1, 0.0);
    f.set_x(2, a0r * -alpha);
    f.set_y(1, a0r * (2.0 * cs));
    f.set_y(2, a0r * (alpha - 1.0));
    return f;
  }

  /**
   * Calculates the bandwidth/Q parameter so that the biquad filter emulates a
   * butterworth second order filter with high accuracy.
   * @param frequency The cutoff frequency
   * @param sample_rate The sample rate
   * @return The necessary bandwidth parameter.
   */
  static double butterworth_bandwidth(const double frequency,
                                      const double sample_rate) {
    static constexpr double fudgeFrequencyFactor = 0.311971724033356;
    static constexpr double fudgeLowCorrection = 1.209553281779139;

    const double angular = frequency::angular_frequency(frequency, sample_rate);

    const double c = angular / (2.0 * M_PI);
    const double x = fudgeFrequencyFactor / c;
    return fudgeLowCorrection * atan(x * x);
  }

  static iir_filter<double, 2>
  low_pass_butterworth2(const double fc, const double bandwidth,
                        const double sample_frequency) {
    return low_pass(fc, butterworth_bandwidth(fc, sample_frequency),
                    sample_frequency);
  }

  static iir_filter<double, 2>
  high_pass_butterworth2(const double fc, const double bandwidth,
                         const double sample_frequency) {
    return high_pass(fc, butterworth_bandwidth(fc, sample_frequency),
                     sample_frequency);
  }
};

} // namespace audiofilter::iir

#endif // AUDIOFILTER_IIR_M_BIQUAD_H
