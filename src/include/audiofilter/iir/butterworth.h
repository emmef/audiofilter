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

public:
  template <size_t order, util::range_check check>
  static void low_pass(iir_filter_base<double, order, check> &filter,
                       const double frequency, const double scale = 1.0) {
    int* ccof = ccof_bwlp(order);
    const double sf = scale * sf_bwlp(order, frequency);

    for (int i = 0; i <= order; ++i)
      filter.set_x(i, sf * ccof[i]);

    double* dcof = dcof_bwlp(order, frequency);

    for (int i = 1; i <= order; ++i)
      filter.set_y(i, -dcof[i]);

    free(ccof);
    free(dcof);
  }

  template <size_t order, util::range_check check>
  static void high_pass(iir_filter_base<double, order, check> &filter,
                        const double frequency, const double scale = 1.0) {
    int* ccof = ccof_bwhp(order);
    const double sf = scale * sf_bwhp(order, frequency);

    for (int i = 0; i <= order; ++i)
      filter.set_x(i, sf * ccof[i]);

    double* dcof = dcof_bwhp(order, frequency);

    for (int i = 1; i <= order; ++i)
      filter.set_y(i, -dcof[i]);

    free(ccof);
    free(dcof);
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
  static double *binomial_mult( int n, double *p )
  {
    int i, j;
    double *a;

    a = (double *)calloc( 2 * n, sizeof(double) );
    if( a == NULL ) return( NULL );

    for( i = 0; i < n; ++i )
    {
      for( j = i; j > 0; --j )
      {
        a[2*j] += p[2*i] * a[2*(j-1)] - p[2*i+1] * a[2*(j-1)+1];
        a[2*j+1] += p[2*i] * a[2*(j-1)+1] + p[2*i+1] * a[2*(j-1)];
      }
      a[0] += p[2*i];
      a[1] += p[2*i+1];
    }
    return( a );
  }

  static double *dcof_bwlp( int n, double fcf )
  {
    int k;            // loop variables
    double theta;     // M_PI * fcf / 2.0
    double st;        // sine of theta
    double ct;        // cosine of theta
    double parg;      // pole angle
    double sparg;     // sine of the pole angle
    double cparg;     // cosine of the pole angle
    double a;         // workspace variable
    double *rcof;     // binomial coefficients
    double *dcof;     // dk coefficients

    rcof = (double *)calloc( 2 * n, sizeof(double) );
    if( rcof == NULL ) return( NULL );

    theta = 2.0 * M_PI * fcf;
    st = sin(theta);
    ct = cos(theta);

    for( k = 0; k < n; ++k )
    {
      parg = M_PI * (double)(2*k+1)/(double)(2*n);
      sparg = sin(parg);
      cparg = cos(parg);
      a = 1.0 + st*sparg;
      rcof[2*k] = -ct/a;
      rcof[2*k+1] = -st*cparg/a;
    }

    dcof = binomial_mult( n, rcof );
    free( rcof );

    dcof[1] = dcof[0];
    dcof[0] = 1.0;
    for( k = 3; k <= n; ++k )
      dcof[k] = dcof[2*k-2];
    return( dcof );
  }

  /**********************************************************************
    dcof_bwhp - calculates the d coefficients for a butterworth highpass
    filter. The coefficients are returned as an array of doubles.

  */

  static double *dcof_bwhp( int n, double fcf )
  {
    return( dcof_bwlp( n, fcf ) );
  }

  static int *ccof_bwlp( int n )
  {
    int *ccof;
    int m;
    int i;

    ccof = (int *)calloc( n+1, sizeof(int) );
    if( ccof == NULL ) return( NULL );

    ccof[0] = 1;
    ccof[1] = n;
    m = n/2;
    for( i=2; i <= m; ++i)
    {
      ccof[i] = (n-i+1)*ccof[i-1]/i;
      ccof[n-i]= ccof[i];
    }
    ccof[n-1] = n;
    ccof[n] = 1;

    return( ccof );
  }

  /**********************************************************************
    ccof_bwhp - calculates the c coefficients for a butterworth highpass
    filter. The coefficients are returned as an array of integers.

  */

  static int *ccof_bwhp( int n )
  {
    int *ccof;
    int i;

    ccof = ccof_bwlp( n );
    if( ccof == NULL ) return( NULL );

    for( i = 0; i <= n; ++i)
      if( i % 2 ) ccof[i] = -ccof[i];

    return( ccof );
  }

  static double sf_bwlp( int n, double fcf )
  {
    int m, k;         // loop variables
    double omega;     // M_PI * fcf
    double fomega;    // function of omega
    double parg0;     // zeroth pole angle
    double sf;        // scaling factor

    omega = 2.0 * M_PI * fcf;
    fomega = sin(omega);
    parg0 = M_PI / (double)(2*n);

    m = n / 2;
    sf = 1.0;
    for( k = 0; k < n/2; ++k )
      sf *= 1.0 + fomega * sin((double)(2*k+1)*parg0);

    fomega = sin(omega / 2.0);

    if( n % 2 ) sf *= fomega + cos(omega / 2.0);
    sf = pow( fomega, n ) / sf;

    return(sf);
  }

  /**********************************************************************
    sf_bwhp - calculates the scaling factor for a butterworth highpass filter.
    The scaling factor is what the c coefficients must be multiplied by so
    that the filter response has a maximum value of 1.

  */

  static double sf_bwhp( int n, double fcf )
  {
    int m, k;         // loop variables
    double omega;     // M_PI * fcf
    double fomega;    // function of omega
    double parg0;     // zeroth pole angle
    double sf;        // scaling factor

    omega = 2.0 * M_PI * fcf;
    fomega = sin(omega);
    parg0 = M_PI / (double)(2*n);

    m = n / 2;
    sf = 1.0;
    for( k = 0; k < n/2; ++k )
      sf *= 1.0 + fomega * sin((double)(2*k+1)*parg0);

    fomega = cos(omega / 2.0);

    if( n % 2 ) sf *= fomega + sin(omega / 2.0);
    sf = pow( fomega, n ) / sf;

    return(sf);
  }

};
} // namespace audiofilter::iir

#endif // AUDIOFILTER_IIR_M_BUTTERWORTH_H
