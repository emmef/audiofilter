//
// Created by michel on 12/20/26.
//
#include <audiofilter/iir/butterworth.h>

static void bla() {
  audiofilter::iir::iir_filter<double, 2> high_pass;
  audiofilter::iir::iir_filter<double, 2> low_pass;
  audiofilter::iir::iir_filter<double, 4> band_pass;
  audiofilter::iir::iir_filter<double, 4> band_stop;

  audiofilter::iir::butterworth::high_pass(high_pass, 0.2);
  audiofilter::iir::butterworth::low_pass(low_pass, 0.2);
  audiofilter::iir::butterworth::band_pass(band_pass, 0.2, 0.3);
  audiofilter::iir::butterworth::band_stop(band_stop, 0.2, 0.3);
}
