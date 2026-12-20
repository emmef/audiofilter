//
// Created by michel on 12/20/26.
//
#include <audiofilter/iir/butterworth.h>

static void bla() {
  audiofilter::iir::filter<double, 2> filter;
  audiofilter::iir::butterworth::setLowPassCoefficients(filter, 0.1, 1.0);
}
