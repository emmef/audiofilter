#ifndef AUDIOFILTER_IIR_M_BUTTERWORTH_H
#define AUDIOFILTER_IIR_M_BUTTERWORTH_H
/*
 * audiofilter/iir/butterworth.h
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

#include <assert.h>
#include <audiofilter/iir/iir_filter.h>
#include <cmath>
#include <complex>

namespace audiofilter::iir {

class butterworth {
  template <size_t order> struct low_pass_calculator;
  template <size_t order> struct high_pass_calculator;

public:
  template <size_t order, util::range_check check>
  static void low_pass(iir_filter_base<double, order, check> &filter,
                       const double frequency, const double scale = 1.0) {
    auto ccof = low_pass_fir_coefficients<order>();
    const double sf = scale * low_pass_unity_scale(order, frequency);

    for (int i = 0; i <= order; ++i) {
      filter.set_x(i, sf * ccof[i]);
    }

    auto dcof = recursive_coefficients<order>(frequency);

    for (int i = 1; i <= order; ++i) {
      filter.set_y(i, -dcof[i]);
    }
  }

  template <size_t order, util::range_check check>
  static void high_pass(iir_filter_base<double, order, check> &filter,
                        const double frequency, const double scale = 1.0) {
    auto ccof = high_pass_fir_coefficients<order>();
    const double sf = scale * high_pass_unity_scale(order, frequency);

    for (int i = 0; i <= order; ++i) {
      filter.set_x(i, sf * ccof[i]);
    }

    auto dcof = recursive_coefficients<order>(frequency);

    for (int i = 1; i <= order; ++i) {
      filter.set_y(i, -dcof[i]);
    }
  }

  static double relative_high_pass_gain(const size_t order,
                                        const double relative_to_fc) {
    const double alpha = pow(fabs(relative_to_fc), static_cast<double>(order));
    return alpha / sqrt(1.0 + alpha * alpha);
  }

  static double relative_low_pass_gain(const size_t order,
                                       const double relative_fc) {
    const double alpha2 = pow(fabs(relative_fc), static_cast<double>(order) * 2);
    return 1.0 / sqrt(1.0 + alpha2);
  }

private:
  /**
   * Multiplies a series of binomials together and returns the coefficients of
   * the resulting polynomial.
   *
   * The multiplication has the following form:
   *
   *     (x+p[0])*(x+p[1])*...*(x+p[n-1])
   *
   * The p[i] coefficients are assumed to be complex and are passed to the
   * function as a pointer to an array of doubles of length 2n.
   *
   * The resulting polynomial has the following form:
   *
   *     x^n + a[0]*x^n-1 + a[1]*x^n-2 + ... +a[n-2]*x + a[n-1]
   *
   * The a[i] coefficients can in general be complex but should in most cases
   * turn out to be real. The a[i] coefficients are returned by the function as
   * an array of doubles of length 2n.
   *
   * @tparam n The number of binomials to multiply
   * @param p Pointer to an array of doubles where p[2i] (i=0...n-1) is
          assumed to be the real part of the coefficient of the ith binomial
          and p[2i+1] is assumed to be the imaginary part. The overall size
          of the array is then 2n.
   * @return the resulting polynomial
   */
  template <size_t n>
  static std::array<double, 2 * n>
  binomial_mult(const std::array<double, 2 * n> p) {
    std::array<double, 2 * n> a = {0};

    for (int i = 0; i < n; ++i) {
      for (int j = i; j > 0; --j) {
        a[2 * j] +=
            p[2 * i] * a[2 * (j - 1)] - p[2 * i + 1] * a[2 * (j - 1) + 1];
        a[2 * j + 1] +=
            p[2 * i] * a[2 * (j - 1) + 1] + p[2 * i + 1] * a[2 * (j - 1)];
      }
      a[0] += p[2 * i];
      a[1] += p[2 * i + 1];
    }
    return a;
  }

  template <size_t n>
  static std::array<double, n * 2> recursive_coefficients(const double fcf) {
    std::array<double, n * 2> rcof = {0};

    const double theta = angular_speed::of(fcf);
    const double st = sin(theta);
    const double ct = cos(theta);

    for (int k = 0; k < n; ++k) {
      const double parg = M_PI * static_cast<double>(2 * k + 1) /
                          static_cast<double>(2 * n); // pole angle
      const double sparg = sin(parg);
      const double cparg = cos(parg);
      const double a = 1.0 + st * sparg;
      rcof[2 * k] = -ct / a;
      rcof[2 * k + 1] = -st * cparg / a;
    }

    auto dcof = binomial_mult<n>(rcof);

    dcof[1] = dcof[0];
    dcof[0] = 1.0;
    for (int k = 3; k <= n; ++k) {
      dcof[k] = dcof[2 * k - 2];
    }
    return dcof;
  }

  template <size_t n>
  static std::array<int, n + 1> low_pass_fir_coefficients() {
    std::array<int, n + 1> ccof = {0};

    ccof[0] = 1;
    ccof[1] = n;
    const int m = n / 2;
    for (int i = 2; i <= m; ++i) {
      ccof[i] = (n - i + 1) * ccof[i - 1] / i;
      ccof[n - i] = ccof[i];
    }
    ccof[n - 1] = n;
    ccof[n] = 1;

    return ccof;
  }

  template <size_t n>
  static std::array<int, n + 1> high_pass_fir_coefficients() {
    auto ccof = low_pass_fir_coefficients<n>();

    for (int i = 0; i <= n; ++i) {
      if (i % 2) {
        ccof[i] = -ccof[i];
      }
    }

    return ccof;
  }

  static double low_pass_unity_scale(const int n, const double fcf) {
    const double omega = angular_speed::of(fcf);
    double fomega = sin(omega);
    const double parg0 = M_PI / static_cast<double>(2 * n); // zeroth pole angle

    double sf = 1.0;
    for (int k = 0; k < n / 2; ++k) {
      sf *= 1.0 + fomega * sin(static_cast<double>(2 * k + 1) * parg0);
    }

    fomega = sin(omega / 2.0);

    if (n % 2) {
      sf *= fomega + cos(omega / 2.0);
    }
    sf = pow(fomega, n) / sf;

    return sf;
  }

  static double high_pass_unity_scale(const int n, const double fcf) {
    const double omega = angular_speed::of(fcf);
    double fomega = sin(omega);
    const double parg0 = M_PI / static_cast<double>(2 * n); // zeroth pole angle

    double sf = 1.0;
    for (int k = 0; k < n / 2; ++k) {
      sf *= 1.0 + fomega * sin(static_cast<double>(2 * k + 1) * parg0);
    }

    fomega = cos(omega / 2.0);

    if (n % 2) {
      sf *= fomega + sin(omega / 2.0);
    }
    sf = pow(fomega, n) / sf;

    return sf;
  }
};
} // namespace audiofilter::iir

#endif // AUDIOFILTER_IIR_M_BUTTERWORTH_H
