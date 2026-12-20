//
// Created by michel on 12/20/26.
//
#include <audiofilter/iir/butterworth.h>

static void bla() {
  audiofilter::iir::filter<double, 2> high_pass;
  audiofilter::iir::filter<double, 2> low_pass;

  audiofilter::iir::butterworth::high_pass::set_coefficients(high_pass, 0.2);
  audiofilter::iir::butterworth::low_pass::set_coefficients(low_pass, 0.2);
}
