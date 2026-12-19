#ifndef AUDIOFILTER_IIR_M_BIQUAD_H
#define AUDIOFILTER_IIR_M_BIQUAD_H
/*
 * audiofilter/iir/biquad.h
 *
 * Added by michel on 2026-12-17.
 * Copyright (C) 2026 Michel Fleur.
 *
 * Part of the AudioFilter library.
 * Source https://github.com/emmef/audiofilter
 * Email audiofilter@emmef.org
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *   http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */

#include "biquad/biquad.h"

#include <algorithm>
#include <audiofilter/iir/coefficients.h>
#include <cmath>

namespace audiofilter::iir {

struct biquad {

  static constexpr double FREQUENCY_MIN = 1e-12;
  static constexpr double FREQUENCY_MAX = 1e12;
  static constexpr double FREQUENCY_MAX_RATIO = 1e5;
  static constexpr double SLOPE_MIN = 0.0001;
  static constexpr double SLOPE_MAX = 1.0;
  static constexpr double BANDWIDTH_MIN = 0.0001;
  static constexpr double BANDWIDTH_MAX = 4.0;

  static double get_angular_frequency(const double frequency,
                                      const double sample_frequency) {
    const double fs =
        std::clamp(std::fabs(sample_frequency), FREQUENCY_MIN, FREQUENCY_MAX);
    double minimum_frequency = fs / FREQUENCY_MAX_RATIO;
    return 2.0 * M_PI *
           std::clamp(std::fabs(frequency), minimum_frequency, fs / 2.0) / fs;
  }

  static coefficients<double, 2> parametric(const double fc, const double gain,
                                            const double bandwidth,
                                            const double sample_frequency) {

    const double angular = get_angular_frequency(fc, sample_frequency);
    const double cw = cos(angular);
    const double sw = sin(angular);
    const double J = pow(10.0, gain * 0.025);
    const double g =
        sw * sinh(static_cast<double>(M_LN2 / 2.0) *
                  std::clamp(bandwidth, BANDWIDTH_MIN, BANDWIDTH_MAX) *
                  angular / sw);
    const double a0r = 1.0 / (1.0 + (g / J));

    coefficients<double, 2> f;
    f.set_x(0, (1.0 + (g * J)) * a0r);
    f.set_x(1, (-2.0 * cw) * a0r);
    f.set_x(2, (1.0 - (g * J)) * a0r);
    f.set_y(1, -(f.get_x(1)));
    f.set_y(2, ((g / J) - 1.0) * a0r);
    return f;
  }

  static coefficients<double, 2> low_shelve(const double fc, const double gain,
                                            const double slope,
                                            const double sample_frequency) {
    const double angular = get_angular_frequency(fc, sample_frequency);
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

    coefficients<double, 2> f;
    f.set_x(0, a0r * A * (A + 1.0 - amc + bs));
    f.set_x(1, a0r * 2.0 * A * (A - 1.0 - apc));
    f.set_x(2, a0r * A * (A + 1.0 - amc - bs));
    f.set_y(1, a0r * 2.0 * (A - 1.0 + apc));
    f.set_y(2, a0r * (-A - 1.0 - amc + bs));

    return f;
  }

  static coefficients<double, 2> high_shelve(const double fc, const double gain,
                                             const double slope,
                                             const double sample_frequency) {
    const double angular = get_angular_frequency(fc, sample_frequency);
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

    coefficients<double, 2> f;
    f.set_x(0, a0r * A * (A + 1.0 + amc + bs));
    f.set_x(1, a0r * -2.0 * A * (A - 1.0 + apc));
    f.set_x(2, a0r * A * (A + 1.0 + amc - bs));
    f.set_y(1, a0r * -2.0 * (A - 1.0 - apc));
    f.set_y(2, a0r * (-A - 1.0 + amc + bs));
    return f;
  }

  static coefficients<double, 2> low_pass(const double fc,
                                          const double bandwidth,
                                          const double sample_frequency) {
    const double angular = get_angular_frequency(fc, sample_frequency);
    const double sn = sin(angular);
    const double cs = cos(angular);
    const double alpha =
        sn *
        sinh(M_LN2 / 2.0 * std::clamp(bandwidth, BANDWIDTH_MIN, BANDWIDTH_MAX) *
             angular / sn);

    const double a0r = 1.0 / (1.0 + alpha);

    static coefficients<double, 2> f;
    f.set_x(0, a0r * (1.0 - cs) * 0.5);
    f.set_x(1, a0r * (1.0 - cs));
    f.set_x(2, a0r * (1.0 - cs) * 0.5);
    f.set_y(1, a0r * (2.0 * cs));
    f.set_y(2, a0r * (alpha - 1.0));
    return f;
  }

  static coefficients<double, 2> high_pass(const double fc,
                                           const double bandwidth,
                                           const double sample_frequency) {
    const double angular = get_angular_frequency(fc, sample_frequency);
    const double sn = sin(angular);
    const double cs = cos(angular);
    const double alpha =
        sn *
        sinh(M_LN2 / 2.0 * std::clamp(bandwidth, BANDWIDTH_MIN, BANDWIDTH_MAX) *
             angular / sn);

    const double a0r = 1.0 / (1.0 + alpha);

    coefficients<double, 2> f;
    f.set_x(0, a0r * (1.0 + cs) * 0.5);
    f.set_x(1, a0r * -(1.0 + cs));
    f.set_x(2, a0r * (1.0 + cs) * 0.5);
    f.set_y(1, a0r * (2.0 * cs));
    f.set_y(2, a0r * (alpha - 1.0));
    return f;
  }

  static coefficients<double, 2> band_pass(const double fc,
                                           const double bandwidth,
                                           const double sample_frequency) {
    const double angular = get_angular_frequency(fc, sample_frequency);
    const double sn = sin(angular);
    const double cs = cos(angular);
    const double alpha =
        sn *
        sinh(M_LN2 / 2.0 * std::clamp(bandwidth, BANDWIDTH_MIN, BANDWIDTH_MAX) *
             angular / sn);

    const double a0r = 1.0 / (1.0 + alpha);

    coefficients<double, 2> f;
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

    const double angular = get_angular_frequency(frequency, sample_rate);

    const double c = angular / (2.0 * M_PI);
    const double x = fudgeFrequencyFactor / c;
    return fudgeLowCorrection * atan(x * x);
  }

  static coefficients<double, 2>
  low_pass_butterworth2(const double fc, const double bandwidth,
                        const double sample_frequency) {
    return low_pass(fc, butterworth_bandwidth(fc, sample_frequency),
                    sample_frequency);
  }

  static coefficients<double, 2>
  high_pass_butterworth2(const double fc, const double bandwidth,
                         const double sample_frequency) {
    return high_pass(fc, butterworth_bandwidth(fc, sample_frequency),
                     sample_frequency);
  }
};

} // namespace audiofilter::iir

#endif // AUDIOFILTER_IIR_M_BIQUAD_H
