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
#include <audiofilter/iir/coefficients.h>
#include <cmath>
#include <complex>

namespace audiofilter::iir {

class butterworth {

  template <size_t order> struct low_pass_calculator;
  template <size_t order> struct high_pass_calculator;
  template <size_t order> struct band_pass_calculator;
  template <size_t order> struct band_stop_calculator;

public:
  template <size_t order, util::range_check check>
  static void low_pass(iir_filter_base<double, order, check> &filter,
                       const double frequency, const double scale = 1.0) {
    set_coefficients_one_sided<order, low_pass_calculator<order>>(
        filter, frequency, scale);
  }

  template <size_t order, util::range_check check>
  static void high_pass(iir_filter_base<double, order, check> &filter,
                        const double frequency, const double scale = 1.0) {
    set_coefficients_one_sided<order, high_pass_calculator<order>>(
        filter, frequency, scale);
  }

  template <size_t order, util::range_check check>
    requires(order % 2 == 0)
  static void band_pass(iir_filter_base<double, order, check> &filter, const double fcl,
                        const double fch, const double scale = 1.0) {
    static constexpr size_t corner_order = order / 2;
    set_coefficients_band<corner_order, band_pass_calculator<corner_order>>(
        filter, fcl, fch, scale);
  }

  template <size_t order, util::range_check check>
    requires(order % 2 == 0)
  static void band_stop(iir_filter_base<double, order, check> &filter, const double fcl,
                        const double fch, const double scale = 1.0) {
    static constexpr size_t corner_order = order / 2;
    set_coefficients_band<corner_order, band_stop_calculator<corner_order>>(
        filter, fcl, fch, scale);
  }

  static double relative_high_pass_gain(const size_t order,
                                        const double relative_to_fc) {
    double alpha = pow(fabs(relative_to_fc), order);
    return alpha / sqrt(1.0 + alpha * alpha);
  }

  static double relative_low_pass_gain(const size_t order,
                                       const double relative_fc) {
    double alpha2 = pow(fabs(relative_fc), order * 2);
    return 1.0 / sqrt(1.0 + alpha2);
  }

private:
  template <size_t order, class sub_class, util::range_check check>
  static void set_coefficients_one_sided(iir_filter_base<double, order, check> &filter,
                                         const double frequency,
                                         const double scale = 1.0) {
    std::array<double, 2 * order> y{};
    sub_class::y_coefficients(frequency, y);
    std::array<int, order + 1> x{};
    sub_class::x_coefficients(x);
    const double scaling = scale * sub_class::x_unity_scaling_factor(frequency) / M_SQRT2;
    for (size_t i = 0; i <= order; ++i) {
      filter.set_x(i, scaling * x[i]);
    }
    for (size_t i = 1; i <= order; ++i) {
      // Sign reversal, as the reference implementation subtracts previous
      // y-values while the IIR filters in this library uses addition.
      filter.set_y(i, -y[i]);
    }
  }

  template <size_t order, class sub_class, util::range_check check>
  static void set_coefficients_band(iir_filter_base<double, 2 * order, check> &filter,
                                    const double fcl, double fch,
                                    double scale = 1.0) {
    static constexpr size_t order_2 = 2 * order;
    std::array<double, order_2> y{};
    sub_class::y_coefficients(fcl, fch, y);
    std::array<int, order_2 + 1> x{};
    sub_class::x_coefficients(fcl, fch, x);
    const double scaling = scale * sub_class::x_unity_scaling_factor(fcl, fch);
    for (size_t i = 0; i <= order_2; ++i) {
      filter.set_x(i, scaling * x[i]);
    }
    for (size_t i = 1; i <= order_2; ++i) {
      filter.set_y(i, -y[i]);
    }
  }

  template <size_t order> struct low_pass_calculator {

    static void y_coefficients(const double fcf,
                               std::array<double, 2 * order> &dcof) {
      dcof.fill(0);
      std::array<double, 2 * order> rcof = {};

      const double theta = M_PI * fcf; // M_PI * fcf / 2.0 ???
      const double st = sin(theta);    // sine of theta
      const double ct = cos(theta);    // cosine of theta

      for (int k = 0; k < order; ++k) {
        const double parg = M_PI * static_cast<double>(2 * k + 1) /
                            static_cast<double>(2 * order); // pole angle
        const double sparg = sin(parg);    // sine of the pole angle
        const double cparg = cos(parg);    // cosine of the pole angle
        const double a = 1.0 + st * sparg; // workspace variable
        rcof[2 * k] = -ct / a;
        rcof[2 * k + 1] = -st * cparg / a;
      }

      polynomial<order>::binomial_multiplication(rcof, dcof);

      dcof[1] = dcof[0];
      dcof[0] = 1.0;
      for (int k = 3; k <= order; ++k)
        dcof[k] = dcof[2 * k - 2];
    }

    static void x_coefficients(std::array<int, order + 1> &ccof) {
      ccof.fill(0);
      ccof[0] = 1;
      ccof[1] = order;
      const int m = order / 2;
      for (int i = 2; i <= m; ++i) {
        ccof[i] = (order - i + 1) * ccof[i - 1] / i;
        ccof[order - i] = ccof[i];
      }
      ccof[order - 1] = order;
      ccof[order] = 1;
    }

    static double x_unity_scaling_factor(const double fcf) {
      const double omega = M_PI * fcf; // M_PI * fcf
      double fomega = sin(omega);      // function of omega
      const double parg0 =
          M_PI / static_cast<double>(2 * order); // zeroth pole angle

      double sf = 1.0;
      for (int k = 0; k < order / 2; ++k) {
        sf *= 1.0 + fomega * sin(static_cast<double>(2 * k + 1) * parg0);
      }

      fomega = sin(omega / 2.0);

      if (order % 2)
        sf *= fomega + cos(omega / 2.0);
      sf = pow(fomega, order) / sf;

      return sf;
    }
  };

  template <size_t order> struct high_pass_calculator {

    static void y_coefficients(double fcf,
                               std::array<double, 2 * order> &dcof) {
      low_pass_calculator<order>::y_coefficients(fcf, dcof);
    }

    static void x_coefficients(std::array<int, order + 1> &ccof) {
      low_pass_calculator<order>::x_coefficients(ccof);

      for (int i = 0; i <= order; ++i)
        if (i % 2)
          ccof[i] = -ccof[i];
    }

    static double x_unity_scaling_factor(const double fcf) {
      const double omega = M_PI * fcf; // M_PI * fcf
      double fomega = sin(omega);      // function of omega
      const double parg0 =
          M_PI / static_cast<double>(2 * order); // zeroth pole angle

      double sf = 1.0; // scaling factor
      for (int k = 0; k < order / 2; ++k)
        sf *= 1.0 + fomega * sin(static_cast<double>(2 * k + 1) * parg0);

      fomega = cos(omega / 2.0);

      if (order % 2)
        sf *= fomega + sin(omega / 2.0);
      sf = pow(fomega, order) / sf;

      return sf;
    }
  };

  template <size_t order> struct band_pass_calculator {

    static void y_coefficients(const double f1f, const double f2f,
                               std::array<double, 2 * order> &dcof) {
      const double theta = M_PI * (f2f - f1f) / 2.0; // M_PI * (f2f - f1f) / 2.0
      const double cp = cos(M_PI * (f2f + f1f) / 2.0); // cosine of phi
      const double st = sin(theta);
      const double ct = cos(theta);
      const double s2t = 2.0 * st * ct;       // sine of 2*theta
      const double c2t = 2.0 * ct * ct - 1.0; // cosine of 2*theta

      std::array<double, 2 * order> rcof{}; // z^-2 coefficients
      std::array<double, 2 * order> tcof{}; // z^-1 coefficients

      for (int k = 0; k < order; ++k) {
        const double parg = M_PI * static_cast<double>(2 * k + 1) /
                            static_cast<double>(2 * order);
        const double sparg = sin(parg);
        const double cparg = cos(parg);
        const double a = 1.0 + s2t * sparg;
        rcof[2 * k] = c2t / a;
        rcof[2 * k + 1] = s2t * cparg / a;
        tcof[2 * k] = -2.0 * cp * (ct + st * sparg) / a;
        tcof[2 * k + 1] = -2.0 * cp * st * cparg / a;
      }

      polynomial<order>::trinomial_mult(tcof, rcof, dcof);

      dcof[1] = dcof[0];
      dcof[0] = 1.0;
      for (int k = 3; k <= 2 * order; ++k)
        dcof[k] = dcof[2 * k - 2];
    }

    static void x_coefficients(const double, const double,
                               std::array<int, 2 * order + 1> &ccof) {
      std::array<int, order + 1> tcof{};
      high_pass_calculator<order>::x_coefficients(tcof);

      for (int i = 0; i < order; ++i) {
        ccof[2 * i] = tcof[i];
        ccof[2 * i + 1] = 0.0;
      }
      ccof[2 * order] = tcof[order];
    }

    static double x_unity_scaling_factor(const double f1f, const double f2f) {

      const double ctt =
          1.0 / tan(M_PI * (f2f - f1f) / 2.0); // cotangent of theta
      double sfr = 1.0; // real part of the scaling factor
      double sfi = 0.0; // imaginary part of the scaling factor

      for (int k = 0; k < order; ++k) {
        const double parg = M_PI * static_cast<double>(2 * k + 1) /
                            static_cast<double>(2 * order); // pole angle
        const double sparg = ctt + sin(parg);
        const double cparg = cos(parg);
        const double a = (sfr + sfi) * (sparg - cparg);
        const double b = sfr * sparg;
        const double c = -sfi * cparg;
        sfr = b - c;
        sfi = a - b - c;
      }

      return 1.0 / sfr;
    }
  };
  template <size_t order> struct band_stop_calculator {

    static void y_coefficients(const double f1f, const double f2f,
                               std::array<double, 2 * order> &dcof) {
      const double cp = cos(M_PI * (f2f + f1f) / 2.0); // cosine of phi
      const double theta = M_PI * (f2f - f1f) / 2.0;
      const double st = sin(theta);
      const double ct = cos(theta);
      const double s2t = 2.0 * st * ct;       // sine of 2*theta
      const double c2t = 2.0 * ct * ct - 1.0; // cosine 0f 2*theta

      std::array<double, 2 * order> rcof{};
      std::array<double, 2 * order> tcof{};

      for (int k = 0; k < order; ++k) {
        const double parg = M_PI * static_cast<double>(2 * k + 1) /
                            static_cast<double>(2 * order); // pole angle
        const double sparg = sin(parg);
        const double cparg = cos(parg);
        const double a = 1.0 + s2t * sparg;
        rcof[2 * k] = c2t / a;
        rcof[2 * k + 1] = -s2t * cparg / a;
        tcof[2 * k] = -2.0 * cp * (ct + st * sparg) / a;
        tcof[2 * k + 1] = 2.0 * cp * st * cparg / a;
      }

      polynomial<order>::trinomial_mult(tcof, rcof, dcof);

      dcof[1] = dcof[0];
      dcof[0] = 1.0;
      for (int k = 3; k <= 2 * order; ++k)
        dcof[k] = dcof[2 * k - 2];
    }

    static void x_coefficients(const double f1f, const double f2f,
                               std::array<int, 2 * order + 1> &ccof) {
      double alpha =
          -2.0 * cos(M_PI * (f2f + f1f) / 2.0) / cos(M_PI * (f2f - f1f) / 2.0);

      ccof[0] = 1.0;
      ccof[1] = alpha;
      ccof[2] = 1.0;

      for (int i = 1; i < order; ++i) {
        ccof[2 * i + 2] += ccof[2 * i];
        for (int j = 2 * i; j > 1; --j)
          ccof[j + 1] += alpha * ccof[j] + ccof[j - 1];

        ccof[2] += alpha * ccof[1] + 1.0;
        ccof[1] += alpha;
      }
    }

    static double x_unity_scaling_factor(const double f1f, const double f2f) {

      const double theta = M_PI * (f2f - f1f) / 2.0;
      const double tt = tan(theta);
      double sfr = 1.0; // real part of the scaling factor
      double sfi = 0.0; // imaginary part of the scaling factor

      for (int k = 0; k < order; ++k) {
        const double parg = M_PI * static_cast<double>(2 * k + 1) /
                            static_cast<double>(2 * order);
        const double sparg = tt + sin(parg);
        const double cparg = cos(parg);
        const double a = (sfr + sfi) * (sparg - cparg);
        const double b = sfr * sparg;
        const double c = -sfi * cparg;
        sfr = b - c;
        sfi = a - b - c;
      }

      return 1.0 / sfr;
    }
  };

  template <size_t n> struct polynomial {
    /**********************************************************************
      binomial_mult - multiplies a series of binomials together and returns
      the coefficients of the resulting polynomial.

      The multiplication has the following form:

      (x+p[0])*(x+p[1])*...*(x+p[n-1])

      The p[i] coefficients are assumed to be complex and are passed to the
      function as a pointer to an array of doubles of length 2n.

      The resulting polynomial has the following form:

      x^n + a[0]*x^n-1 + a[1]*x^n-2 + ... +a[n-2]*x + a[n-1]

      The a[i] coefficients can in general be complex but should in most
      cases turn out to be real. The a[i] coefficients are returned by the
      function as a pointer to an array of doubles of length 2n. Storage
      for the array is allocated by the function and should be freed by the
      calling program when no longer needed.

      Function arguments:

      n  -  The number of binomials to multiply
      p  -  Pointer to an array of doubles where p[2i] (i=0...n-1) is
            assumed to be the real part of the coefficient of the ith binomial
            and p[2i+1] is assumed to be the imaginary part. The overall size
            of the array is then 2n.
    */

    static void binomial_multiplication(const std::array<double, 2 * n> &p,
                                        std::array<double, 2 * n> &a) {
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
    }

    /**********************************************************************
      trinomial_mult - multiplies a series of trinomials together and
      returns the coefficients of the resulting polynomial.

      The multiplication has the following form:

      (x^2 + b[0]x + c[0])*(x^2 + b[1]x + c[1])*...*(x^2 + b[n-1]x +
      c[n-1])

      The b[i] and c[i] coefficients are assumed to be complex and are
      passed to the function as a pointers to arrays of doubles of length
      2n. The real part of the coefficients are stored in the even
      numbered elements of the array and the imaginary parts are stored
      in the odd numbered elements.

      The resulting polynomial has the following form:

      x^2n + a[0]*x^2n-1 + a[1]*x^2n-2 + ... +a[2n-2]*x + a[2n-1]

      The a[i] coefficients can in general be complex but should in most
      cases turn out to be real. The a[i] coefficients are returned by
      the function as a pointer to an array of doubles of length 4n. The
      real and imaginary parts are stored, respectively, in the even and
      odd elements of the array. Storage for the array is allocated by
      the function and should be freed by the calling program when no
      longer needed.

      Function arguments:

      n  -  The number of trinomials to multiply
      b  -  Pointer to an array of doubles of length 2n.
      c  -  Pointer to an array of doubles of length 2n.
    */

    static void trinomial_mult(const std::array<double, 2 * n> &b,
                               const std::array<double, 2 * n> &c,
                               std::array<double, 2 * n> &a) {
      a[2] = c[0];
      a[3] = c[1];
      a[0] = b[0];
      a[1] = b[1];

      for (int i = 1; i < n; ++i) {
        a[2 * (2 * i + 1)] += c[2 * i] * a[2 * (2 * i - 1)] -
                              c[2 * i + 1] * a[2 * (2 * i - 1) + 1];
        a[2 * (2 * i + 1) + 1] += c[2 * i] * a[2 * (2 * i - 1) + 1] +
                                  c[2 * i + 1] * a[2 * (2 * i - 1)];

        for (int j = 2 * i; j > 1; --j) {
          a[2 * j] +=
              b[2 * i] * a[2 * (j - 1)] - b[2 * i + 1] * a[2 * (j - 1) + 1] +
              c[2 * i] * a[2 * (j - 2)] - c[2 * i + 1] * a[2 * (j - 2) + 1];
          a[2 * j + 1] +=
              b[2 * i] * a[2 * (j - 1) + 1] + b[2 * i + 1] * a[2 * (j - 1)] +
              c[2 * i] * a[2 * (j - 2) + 1] + c[2 * i + 1] * a[2 * (j - 2)];
        }

        a[2] += b[2 * i] * a[0] - b[2 * i + 1] * a[1] + c[2 * i];
        a[3] += b[2 * i] * a[1] + b[2 * i + 1] * a[0] + c[2 * i + 1];
        a[0] += b[2 * i];
        a[1] += b[2 * i + 1];
      }
    }
  };
};

} // namespace audiofilter::iir

#endif // AUDIOFILTER_IIR_M_BUTTERWORTH_H
