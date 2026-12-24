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
#include <audiofilter/frequency.h>
#include <audiofilter/iir/iir_filter.h>
#include <cmath>

namespace audiofilter::iir {

struct biquad {
  static constexpr double SLOPE_MIN = 0.0001;
  static constexpr double SLOPE_MAX = 1.0;
  static constexpr double BANDWIDTH_MIN = 0.0001;
  static constexpr double BANDWIDTH_MAX = 4.0;

  template <typename Coefficient, util::range_check check>
  static iir_filter_base<Coefficient, 2, check> &
  parametric(iir_filter_base<Coefficient, 2, check> &filter, const double fc,
             const double gain, const double bandwidth,
             const double sample_frequency) {
    return parametric(filter, relative_frequency::of(fc, sample_frequency),
                      gain, bandwidth);
  }

  template <typename Coefficient, util::range_check check>
  static iir_filter_base<Coefficient, 2, check> &
  parametric(iir_filter_base<Coefficient, 2, check> &filter,
             const double relative_frequency, const double gain,
             const double bandwidth) {

    const double angular = angular_speed::of(relative_frequency);
    const double cw = cos(angular);
    const double sw = sin(angular);
    const double J = pow(10.0, gain * 0.025);
    const double g =
        sw *
        sinh(M_LN2 / 2.0 * std::clamp(bandwidth, BANDWIDTH_MIN, BANDWIDTH_MAX) *
             angular / sw);
    const double a0r = 1.0 / (1.0 + g / J);

    filter.set_x(0, (1.0 + g * J) * a0r);
    filter.set_x(1, -2.0 * cw * a0r);
    filter.set_x(2, (1.0 - g * J) * a0r);
    filter.set_y(1, -filter.get_x(1));
    filter.set_y(2, (g / J - 1.0) * a0r);
    return filter;
  }

  template <typename Coefficient, util::range_check check>
  static iir_filter_base<Coefficient, 2, check> &
  low_shelve(iir_filter_base<Coefficient, 2, check> &f, const double fc,
             const double gain, const double slope,
             const double sample_frequency) {
    return low_shelve(f, relative_frequency::of(fc, sample_frequency), gain,
                      slope);
  }

  template <typename Coefficient, util::range_check check>
  static iir_filter_base<Coefficient, 2, check> &
  low_shelve(iir_filter_base<Coefficient, 2, check> &f, const double fc,
             const double gain, const double slope) {
    const double angular = angular_speed::of(fc);
    const double cw = cos(angular);
    const double sw = sin(angular);
    const double A = pow(10.0, gain * 0.025);
    const double b =
        sqrt((1.0 + A * A) / std::clamp(slope, SLOPE_MIN, SLOPE_MAX) -
             (A - 1.0) * (A - 1.0));
    const double apc = cw * (A + 1.0);
    const double amc = cw * (A - 1.0);
    const double bs = b * sw;
    const double a0r = 1.0 / (A + 1.0 + amc + bs);

    f.set_x(0, a0r * A * (A + 1.0 - amc + bs));
    f.set_x(1, a0r * 2.0 * A * (A - 1.0 - apc));
    f.set_x(2, a0r * A * (A + 1.0 - amc - bs));
    f.set_y(1, a0r * 2.0 * (A - 1.0 + apc));
    f.set_y(2, a0r * (-A - 1.0 - amc + bs));

    return f;
  }

  template <typename Coefficient, util::range_check check>
  static iir_filter_base<Coefficient, 2, check> &
  high_shelve(iir_filter_base<Coefficient, 2, check> &f, const double fc,
              const double gain, const double slope,
              const double sample_frequency) {
    return high_shelve(f, relative_frequency::of(fc, sample_frequency), gain,
                       slope);
  }

  template <typename Coefficient, util::range_check check>
  static iir_filter_base<Coefficient, 2, check> &
  high_shelve(iir_filter_base<Coefficient, 2, check> &f, const double fc,
              const double gain, const double slope) {
    const double angular = angular_speed::of(fc);
    const double cw = cos(angular);
    const double sw = sin(angular);
    const double A = pow(10.0, gain * 0.025);
    const double b =
        sqrt((1.0 + A * A) / std::clamp(slope, SLOPE_MIN, SLOPE_MAX) -
             (A - 1.0) * (A - 1.0));
    const double apc = cw * (A + 1.0);
    const double amc = cw * (A - 1.0);
    const double bs = b * sw;
    const double a0r = 1.0 / (A + 1.0 - amc + bs);

    f.set_x(0, a0r * A * (A + 1.0 + amc + bs));
    f.set_x(1, a0r * -2.0 * A * (A - 1.0 + apc));
    f.set_x(2, a0r * A * (A + 1.0 + amc - bs));
    f.set_y(1, a0r * -2.0 * (A - 1.0 - apc));
    f.set_y(2, a0r * (-A - 1.0 + amc + bs));
    return f;
  }

  template <typename Coefficient, util::range_check check>
  static iir_filter_base<Coefficient, 2, check> &
  low_pass(iir_filter_base<Coefficient, 2, check> &f, const double fc,
           const double bandwidth, const double sample_frequency) {
    return low_pass(f, relative_frequency::of(fc, sample_frequency), bandwidth);
  }

  template <typename Coefficient, util::range_check check>
  static iir_filter_base<Coefficient, 2, check> &
  low_pass(iir_filter_base<Coefficient, 2, check> &f, const double fc,
           const double bandwidth) {
    const double bw = std::clamp(bandwidth, BANDWIDTH_MIN, BANDWIDTH_MAX);
    const double omega = angular_speed::of(fc);
    const double sn = sin(omega);
    const double cs = cos(omega);
    const double alpha = sn * sinh(M_LN2 / 2.0 * bw * omega / sn);

    const double a0r = 1.0 / (1.0 + alpha);

    f.set_x(0, a0r * (1.0 - cs) * 0.5);
    f.set_x(1, a0r * (1.0 - cs));
    f.set_x(2, a0r * (1.0 - cs) * 0.5);
    f.set_y(1, a0r * (2.0 * cs));
    f.set_y(2, a0r * (alpha - 1.0));
    return f;
  }

  template <typename Coefficient, util::range_check check>
  static iir_filter_base<Coefficient, 2, check> &
  high_pass(iir_filter_base<Coefficient, 2, check> &f, const double fc,
            const double bandwidth, const double sample_frequency) {
    return high_pass(f, relative_frequency::of(fc, sample_frequency),
                     bandwidth);
  }

  template <typename Coefficient, util::range_check check>
  static iir_filter_base<Coefficient, 2, check> &
  high_pass(iir_filter_base<Coefficient, 2, check> &f, const double fc,
            const double bandwidth) {
    const double bw = std::clamp(bandwidth, BANDWIDTH_MIN, BANDWIDTH_MAX);
    const double omega = angular_speed::of(fc);
    const double sn = sin(omega);
    const double cs = cos(omega);
    const double alpha = sn * sinh(M_LN2 / 2.0 * bw * omega / sn);

    const double a0r = 1.0 / (1.0 + alpha);

    f.set_x(0, a0r * (1.0 + cs) * 0.5);
    f.set_x(1, a0r * -(1.0 + cs));
    f.set_x(2, a0r * (1.0 + cs) * 0.5);
    f.set_y(1, a0r * (2.0 * cs));
    f.set_y(2, a0r * (alpha - 1.0));
    return f;
  }

  template <typename Coefficient, util::range_check check>
  static iir_filter_base<Coefficient, 2, check> &
  band_pass(iir_filter_base<Coefficient, 2, check> &f, const double fc,
            const double bandwidth, const double sample_frequency) {
    return band_pass(f, relative_frequency::of(fc, sample_frequency),
                     bandwidth);
  }

  template <typename Coefficient, util::range_check check>
  static iir_filter_base<Coefficient, 2, check> &
  band_pass(iir_filter_base<Coefficient, 2, check> &f, const double fc,
            const double bandwidth) {
    const double angular = angular_speed::of(fc);
    const double sn = sin(angular);
    const double cs = cos(angular);
    const double alpha =
        sn *
        sinh(M_LN2 / 2.0 * std::clamp(bandwidth, BANDWIDTH_MIN, BANDWIDTH_MAX) *
             angular / sn);

    const double a0r = 1.0 / (1.0 + alpha);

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

    const double angular = angular_speed::of(frequency, sample_rate);

    const double c = angular / (2.0 * M_PI);
    const double x = fudgeFrequencyFactor / c;
    return fudgeLowCorrection * atan(x * x);
  }
};

} // namespace audiofilter::iir

#endif // AUDIOFILTER_IIR_M_BIQUAD_H
