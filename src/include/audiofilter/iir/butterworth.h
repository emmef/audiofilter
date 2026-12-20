#ifndef AUDIOFILTER_IIR_M_BUTTERWORTH_H
#define AUDIOFILTER_IIR_M_BUTTERWORTH_H
/*
 * audiofilter/iir/butterworth.h
 *
 * Added by michel on 2026-12-20.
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

#include <audiofilter/iir/coefficients.h>
#include <cstring>

namespace audiofilter::iir {

namespace {

struct single_order {

  template <size_t order, class sub_class>
  static void set_coefficients(filter<double, order> &filter,
                               const double frequency,
                               const double scale = 1.0) {
    std::array<double, 2 * order> y;
    sub_class::template y_coefficients<order>(frequency, y);
    std::array<int, order + 1> x;
    sub_class::template x_coefficients<order>(x);
    const double scaling =
        scale * sub_class::template x_unity_scaling_factor<order>(frequency);
    for (size_t i = 0; i <= order; ++i) {
      filter.set_x(i, scaling * x[i]);
    }
    for (size_t i = 1; i <= order; ++i) {
      filter.set_y(i, y[i]);
    }
  }
};

} // namespace

struct butterworth {

  struct low_pass {
    template <size_t order>
    static void set_coefficients(filter<double, order> &filter,
                                 const double frequency,
                                 const double scale = 1.0) {
      single_order::set_coefficients<order, low_pass>(filter, frequency, scale);
    }

    template <size_t order>
    static void y_coefficients(double fcf,
                               std::array<double, 2 * order> &dcof) {
      int k;        // loop variables
      double theta; // M_PI * fcf / 2.0
      double st;    // sine of theta
      double ct;    // cosine of theta
      double parg;  // pole angle
      double sparg; // sine of the pole angle
      double cparg; // cosine of the pole angle
      double a;     // workspace variable

      std::array<double, 2 * order> rcof = {0};

      theta = M_PI * fcf;
      st = sin(theta);
      ct = cos(theta);

      for (k = 0; k < order; ++k) {
        parg = M_PI * (double)(2 * k + 1) / (double)(2 * order);
        sparg = sin(parg);
        cparg = cos(parg);
        a = 1.0 + st * sparg;
        rcof[2 * k] = -ct / a;
        rcof[2 * k + 1] = -st * cparg / a;
      }

      polynomial::binomial_multiplication<order>(rcof, dcof);

      dcof[1] = dcof[0];
      dcof[0] = 1.0;
      for (k = 3; k <= order; ++k)
        dcof[k] = dcof[2 * k - 2];
    }

    template <size_t order>
    static void x_coefficients(std::array<int, order + 1> &ccof) {
      int m;
      int i;

      ccof[0] = 1;
      ccof[1] = order;
      m = order / 2;
      for (i = 2; i <= m; ++i) {
        ccof[i] = (order - i + 1) * ccof[i - 1] / i;
        ccof[order - i] = ccof[i];
      }
      ccof[order - 1] = order;
      ccof[order] = 1;
    }

    template <size_t order> static double x_unity_scaling_factor(double fcf) {
      int m, k;      // loop variables
      double omega;  // M_PI * fcf
      double fomega; // function of omega
      double parg0;  // zeroth pole angle
      double sf;     // scaling factor

      omega = M_PI * fcf;
      fomega = sin(omega);
      parg0 = M_PI / (double)(2 * order);

      m = order / 2;
      sf = 1.0;
      for (k = 0; k < order / 2; ++k)
        sf *= 1.0 + fomega * sin((double)(2 * k + 1) * parg0);

      fomega = sin(omega / 2.0);

      if (order % 2)
        sf *= fomega + cos(omega / 2.0);
      sf = pow(fomega, order) / sf;

      return (sf);
    }
  };

  struct high_pass {
    template <size_t order>
    static void set_coefficients(filter<double, order> &filter,
                                 const double frequency,
                                 const double scale = 1.0) {
      single_order::set_coefficients<order, high_pass>(filter, frequency, scale);
    }

    template <size_t order>
    static void y_coefficients(double fcf,
                               std::array<double, 2 * order> &dcof) {
      low_pass::y_coefficients<order>(fcf, dcof);
    }

    template <size_t order>
    static void x_coefficients(std::array<int, order + 1> &ccof) {
      int i;

      low_pass::x_coefficients<order>(ccof);

      for (i = 0; i <= order; ++i)
        if (i % 2)
          ccof[i] = -ccof[i];
    }

    template <size_t order> static double x_unity_scaling_factor(double fcf) {
      int m, k;      // loop variables
      double omega;  // M_PI * fcf
      double fomega; // function of omega
      double parg0;  // zeroth pole angle
      double sf;     // scaling factor

      omega = M_PI * fcf;
      fomega = sin(omega);
      parg0 = M_PI / (double)(2 * order);

      m = order / 2;
      sf = 1.0;
      for (k = 0; k < order / 2; ++k)
        sf *= 1.0 + fomega * sin((double)(2 * k + 1) * parg0);

      fomega = cos(omega / 2.0);

      if (order % 2)
        sf *= fomega + sin(omega / 2.0);
      sf = pow(fomega, order) / sf;

      return (sf);
    }
  };
  //
  //   struct band_pass {
  //     static double *y_coefficients_band_pass(int order, double f1f, double
  //     f2f) {
  //       int k;        // loop variables
  //       double theta; // M_PI * (f2f - f1f) / 2.0
  //       double cp;    // cosine of phi
  //       double st;    // sine of theta
  //       double ct;    // cosine of theta
  //       double s2t;   // sine of 2*theta
  //       double c2t;   // cosine 0f 2*theta
  //       double *rcof; // z^-2 coefficients
  //       double *tcof; // z^-1 coefficients
  //       double *dcof; // dk coefficients
  //       double parg;  // pole angle
  //       double sparg; // sine of pole angle
  //       double cparg; // cosine of pole angle
  //       double a;     // workspace variables
  //
  //       cp = cos(M_PI * (f2f + f1f) / 2.0);
  //       theta = M_PI * (f2f - f1f) / 2.0;
  //       st = sin(theta);
  //       ct = cos(theta);
  //       s2t = 2.0 * st * ct;       // sine of 2*theta
  //       c2t = 2.0 * ct * ct - 1.0; // cosine of 2*theta
  //
  //       rcof = (double *)calloc(2 * order, sizeof(double));
  //       tcof = (double *)calloc(2 * order, sizeof(double));
  //
  //       for (k = 0; k < order; ++k) {
  //         parg = M_PI * (double)(2 * k + 1) / (double)(2 * order);
  //         sparg = sin(parg);
  //         cparg = cos(parg);
  //         a = 1.0 + s2t * sparg;
  //         rcof[2 * k] = c2t / a;
  //         rcof[2 * k + 1] = s2t * cparg / a;
  //         tcof[2 * k] = -2.0 * cp * (ct + st * sparg) / a;
  //         tcof[2 * k + 1] = -2.0 * cp * st * cparg / a;
  //       }
  //
  //       dcof = polynomial::trinomial_mult(order, tcof, rcof);
  //       free(tcof);
  //       free(rcof);
  //
  //       dcof[1] = dcof[0];
  //       dcof[0] = 1.0;
  //       for (k = 3; k <= 2 * order; ++k)
  //         dcof[k] = dcof[2 * k - 2];
  //       return (dcof);
  //     }
  //
  //     static int *x_coefficients_band_pass(int order) {
  //       int *tcof;
  //       int *ccof;
  //       int i;
  //
  //       ccof = (int *)calloc(2 * order + 1, sizeof(int));
  //       if (ccof == NULL)
  //         return (NULL);
  //
  //       tcof = high_pass::x_coefficients_high_pass(order);
  //       if (tcof == NULL)
  //         return (NULL);
  //
  //       for (i = 0; i < order; ++i) {
  //         ccof[2 * i] = tcof[i];
  //         ccof[2 * i + 1] = 0.0;
  //       }
  //       ccof[2 * order] = tcof[order];
  //
  //       free(tcof);
  //       return (ccof);
  //     }
  //
  //     static double x_scaling_factor_band_pass(int order, double f1f,
  //                                              double f2f) {
  //       int k;           // loop variables
  //       double ctt;      // cotangent of theta
  //       double sfr, sfi; // real and imaginary parts of the scaling factor
  //       double parg;     // pole angle
  //       double sparg;    // sine of pole angle
  //       double cparg;    // cosine of pole angle
  //       double a, b, c;  // workspace variables
  //
  //       ctt = 1.0 / tan(M_PI * (f2f - f1f) / 2.0);
  //       sfr = 1.0;
  //       sfi = 0.0;
  //
  //       for (k = 0; k < order; ++k) {
  //         parg = M_PI * (double)(2 * k + 1) / (double)(2 * order);
  //         sparg = ctt + sin(parg);
  //         cparg = cos(parg);
  //         a = (sfr + sfi) * (sparg - cparg);
  //         b = sfr * sparg;
  //         c = -sfi * cparg;
  //         sfr = b - c;
  //         sfi = a - b - c;
  //       }
  //
  //       return (1.0 / sfr);
  //     }
  //   };
  //
  //   struct band_stop {
  //
  //     /**********************************************************************
  //       y_coefficients_band_stop - calculates the y coefficients for a
  //       butterworth bandstop filter. The coefficients are returned as an
  //       array of doubles.
  //
  //     */
  //
  //     static double *y_coefficients_band_stop(int order, double f1f, double
  //     f2f) {
  //       int k;        // loop variables
  //       double theta; // M_PI * (f2f - f1f) / 2.0
  //       double cp;    // cosine of phi
  //       double st;    // sine of theta
  //       double ct;    // cosine of theta
  //       double s2t;   // sine of 2*theta
  //       double c2t;   // cosine 0f 2*theta
  //       double *rcof; // z^-2 coefficients
  //       double *tcof; // z^-1 coefficients
  //       double *dcof; // dk coefficients
  //       double parg;  // pole angle
  //       double sparg; // sine of pole angle
  //       double cparg; // cosine of pole angle
  //       double a;     // workspace variables
  //
  //       cp = cos(M_PI * (f2f + f1f) / 2.0);
  //       theta = M_PI * (f2f - f1f) / 2.0;
  //       st = sin(theta);
  //       ct = cos(theta);
  //       s2t = 2.0 * st * ct;       // sine of 2*theta
  //       c2t = 2.0 * ct * ct - 1.0; // cosine 0f 2*theta
  //
  //       rcof = (double *)calloc(2 * order, sizeof(double));
  //       tcof = (double *)calloc(2 * order, sizeof(double));
  //
  //       for (k = 0; k < order; ++k) {
  //         parg = M_PI * (double)(2 * k + 1) / (double)(2 * order);
  //         sparg = sin(parg);
  //         cparg = cos(parg);
  //         a = 1.0 + s2t * sparg;
  //         rcof[2 * k] = c2t / a;
  //         rcof[2 * k + 1] = -s2t * cparg / a;
  //         tcof[2 * k] = -2.0 * cp * (ct + st * sparg) / a;
  //         tcof[2 * k + 1] = 2.0 * cp * st * cparg / a;
  //       }
  //
  //       dcof = polynomial::trinomial_mult(order, tcof, rcof);
  //       free(tcof);
  //       free(rcof);
  //
  //       dcof[1] = dcof[0];
  //       dcof[0] = 1.0;
  //       for (k = 3; k <= 2 * order; ++k)
  //         dcof[k] = dcof[2 * k - 2];
  //       return (dcof);
  //     }
  //
  //     /**********************************************************************
  //       x_coefficients_band_stop - calculates the x coefficients for a
  //       butterworth bandstop filter. The coefficients are returned as an
  //       array of integers.
  //
  //     */
  //
  //     static double *x_coefficients_band_stop(int order, double f1f, double
  //     f2f) {
  //       double alpha;
  //       double *ccof;
  //       int i, j;
  //
  //       alpha =
  //           -2.0 * cos(M_PI * (f2f + f1f) / 2.0) / cos(M_PI * (f2f - f1f)
  //           / 2.0);
  //
  //       ccof = (double *)calloc(2 * order + 1, sizeof(double));
  //
  //       ccof[0] = 1.0;
  //
  //       ccof[2] = 1.0;
  //       ccof[1] = alpha;
  //
  //       for (i = 1; i < order; ++i) {
  //         ccof[2 * i + 2] += ccof[2 * i];
  //         for (j = 2 * i; j > 1; --j)
  //           ccof[j + 1] += alpha * ccof[j] + ccof[j - 1];
  //
  //         ccof[2] += alpha * ccof[1] + 1.0;
  //         ccof[1] += alpha;
  //       }
  //
  //       return (ccof);
  //     }
  //
  //     /**********************************************************************
  //       x_scaling_factor_band_stop - calculates the scaling factor for a
  //       butterworth bandstop filter. The scaling factor is what the x
  //       coefficients must be multiplied by so that the filter response has a
  //       maximum value of 1.
  //
  //     */
  //
  //     static double x_scaling_factor_band_stop(int order, double f1f,
  //                                              double f2f) {
  //       int k;           // loop variables
  //       double tt;       // tangent of theta
  //       double sfr, sfi; // real and imaginary parts of the scaling factor
  //       double parg;     // pole angle
  //       double sparg;    // sine of pole angle
  //       double cparg;    // cosine of pole angle
  //       double a, b, c;  // workspace variables
  //
  //       tt = tan(M_PI * (f2f - f1f) / 2.0);
  //       sfr = 1.0;
  //       sfi = 0.0;
  //
  //       for (k = 0; k < order; ++k) {
  //         parg = M_PI * (double)(2 * k + 1) / (double)(2 * order);
  //         sparg = tt + sin(parg);
  //         cparg = cos(parg);
  //         a = (sfr + sfi) * (sparg - cparg);
  //         b = sfr * sparg;
  //         c = -sfi * cparg;
  //         sfr = b - c;
  //         sfi = a - b - c;
  //       }
  //
  //       return (1.0 / sfr);
  //     }
  //   };

private:
  struct polynomial {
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

    template <size_t n>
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

    //     /**********************************************************************
    //       trinomial_mult - multiplies a series of trinomials together and
    //       returns the coefficients of the resulting polynomial.
    //
    //       The multiplication has the following form:
    //
    //       (x^2 + b[0]x + c[0])*(x^2 + b[1]x + c[1])*...*(x^2 + b[n-1]x +
    //       c[n-1])
    //
    //       The b[i] and c[i] coefficients are assumed to be complex and are
    //       passed to the function as a pointers to arrays of doubles of length
    //       2n. The real part of the coefficients are stored in the even
    //       numbered elements of the array and the imaginary parts are stored
    //       in the odd numbered elements.
    //
    //       The resulting polynomial has the following form:
    //
    //       x^2n + a[0]*x^2n-1 + a[1]*x^2n-2 + ... +a[2n-2]*x + a[2n-1]
    //
    //       The a[i] coefficients can in general be complex but should in most
    //       cases turn out to be real. The a[i] coefficients are returned by
    //       the function as a pointer to an array of doubles of length 4n. The
    //       real and imaginary parts are stored, respectively, in the even and
    //       odd elements of the array. Storage for the array is allocated by
    //       the function and should be freed by the calling program when no
    //       longer needed.
    //
    //       Function arguments:
    //
    //       n  -  The number of trinomials to multiply
    //       b  -  Pointer to an array of doubles of length 2n.
    //       c  -  Pointer to an array of doubles of length 2n.
    //     */
    //
    //     static double *trinomial_mult(int n, double *b, double *c) {
    //       double *a;
    //
    //       a = (double *)calloc(4 * n, sizeof(double));
    //       if (a == NULL)
    //         return (NULL);
    //
    //       a[2] = c[0];
    //       a[3] = c[1];
    //       a[0] = b[0];
    //       a[1] = b[1];
    //
    //       for (int i = 1; i < n; ++i) {
    //         a[2 * (2 * i + 1)] += c[2 * i] * a[2 * (2 * i - 1)] -
    //                               c[2 * i + 1] * a[2 * (2 * i - 1) + 1];
    //         a[2 * (2 * i + 1) + 1] += c[2 * i] * a[2 * (2 * i - 1) + 1] +
    //                                   c[2 * i + 1] * a[2 * (2 * i - 1)];
    //
    //         for (int j = 2 * i; j > 1; --j) {
    //           a[2 * j] +=
    //               b[2 * i] * a[2 * (j - 1)] - b[2 * i + 1] * a[2 * (j - 1) +
    //               1] + c[2 * i] * a[2 * (j - 2)] - c[2 * i + 1] * a[2 * (j -
    //               2) + 1];
    //           a[2 * j + 1] +=
    //               b[2 * i] * a[2 * (j - 1) + 1] + b[2 * i + 1] * a[2 * (j -
    //               1)] + c[2 * i] * a[2 * (j - 2) + 1] + c[2 * i + 1] * a[2 *
    //               (j - 2)];
    //         }
    //
    //         a[2] += b[2 * i] * a[0] - b[2 * i + 1] * a[1] + c[2 * i];
    //         a[3] += b[2 * i] * a[1] + b[2 * i + 1] * a[0] + c[2 * i + 1];
    //         a[0] += b[2 * i];
    //         a[1] += b[2 * i + 1];
    //       }
    //
    //       return (a);
    //     }
  };
};

} // namespace audiofilter::iir

#endif // AUDIOFILTER_IIR_M_BUTTERWORTH_H
