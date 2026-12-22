/*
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
#include <audiofilter/iir/butterworth.h>
#include <utils.h>

using sinusoid_class = audiofilter::test::sinusoid_class;
template<sinusoid_class sinusoid_class>
using sinusoid = audiofilter::test::sinusoid<sinusoid_class>;

static constexpr double sample_rate = 192000;
static constexpr double default_center_frequency = 1000;
static constexpr double default_relative_frequency =
    default_center_frequency / sample_rate;

static void bla() {
  sinusoid<sinusoid_class::sinus> generator(sample_rate, default_relative_frequency);

  audiofilter::iir::iir_filter<double, 2> high_pass;
  audiofilter::iir::iir_filter<double, 2> low_pass;
  audiofilter::iir::iir_filter<double, 4> band_pass;
  audiofilter::iir::iir_filter<double, 4> band_stop;

  audiofilter::iir::butterworth::high_pass(high_pass, 0.2);
  audiofilter::iir::butterworth::low_pass(low_pass, 0.2);
  audiofilter::iir::butterworth::band_pass(band_pass, 0.2, 0.3);
  audiofilter::iir::butterworth::band_stop(band_stop, 0.2, 0.3);
}
