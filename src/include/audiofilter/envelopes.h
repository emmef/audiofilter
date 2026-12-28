#ifndef AUDIOFILTER_ENVELOPES_H
#define AUDIOFILTER_ENVELOPES_H
/**
 *
 * audiofilter/integration.h

 * This file is part of AudioFilter (https://github.com/emmef/audiofilter).
 *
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

#include <audiofilter/integration.h>

namespace audiofilter {
template <typename Sample> struct peak_hold {
  size_t hold_samples;
  Sample peak;
  size_t countdown;

  peak_hold() : hold_samples(0), peak(0), countdown(0) {}

  explicit peak_hold(const size_t samples)
      : hold_samples(samples), peak(0), countdown(0) {}

  Sample envelope(const Sample &input) noexcept {
    if (input > peak) {
      peak = input;
      countdown = hold_samples;
      return input;
    }
    if (countdown > 0) {
      countdown--;
      return peak;
    }
    return (peak = input);
  }
};

template <typename Coefficient, typename Sample = Coefficient>
struct follow_smooth_release {
  integrator_h2<Coefficient, Sample> integrator;

  follow_smooth_release() : integrator() {}

  Sample envelope(const Sample &sample) {
    if (sample > integrator.history1_) {
      integrator.history2_ = integrator.history1_ = sample;
      return integrator.history1_;
    }
    return integrator.integrate_and_get(sample);
  }
};

template <typename Coefficient, typename Sample = Coefficient>
struct smooth_with_hold {
  peak_hold<Sample> peak;
  integrator_h2<Coefficient, Sample> integrator;

  Sample envelope(const Sample &sample) {
    return integrator.integrate_and_get(peak.envelope(sample));
  }
};

/**
 * The root_integrated_square envelope reaches (1 - 1/e) quicker as the response
 * to 0-1 function than a linear integrator by this factor.
 */
static constexpr double root_integrated_square_attack_factor = 0.5102;

/**
 * The root_integrated_square envelope reaches 1/e slower as the response
 * to 1-0 step function than a linear integrator by this factor.
 */
static constexpr double root_integrated_square_release_factor = 2.0;

/**
 * Squares samples, and returns the square root for the integrated samples.
 *
 * Note that this will effectively half the attack integration time and double
 * the release integration time.
 *
 * @tparam Coefficient
 * @tparam Sample
 */
template <typename Coefficient, typename Sample = Coefficient>
struct root_integrated_square {
  root_integrated_square() : integrator() {}

  explicit root_integrated_square(const double sample_count)
      : integrator(sample_count) {}

  root_integrated_square(const double sample_count, const double scale)
      : integrator(sample_count, scale) {}

  integrator_h1<Coefficient, Sample> integrator;

  Sample squared_envelope_squared(const Sample &squared) {
    return integrator.integrate_and_get(squared);
  }

  Sample squared_envelope(const Sample &sample) {
    return squared_envelope_squared(sample * sample);
  }

  Sample envelope(const Sample &sample) {
    return sqrt(squared_envelope(sample));
  }
};

/**
 * Returns the square root of the maximum value of several integrations of the s
 *
 * Note that this will effectively half the attack integration time and double
 * the release integration time.
 *
 * @tparam N
 * @tparam Coefficient
 * @tparam Sample
 */
template <unsigned N, typename Coefficient, typename Sample = Coefficient>
  requires(N > 1)
struct root_integrated_multiple_square {
  std::array<integrator_h1<Coefficient, Sample>, N> integrator;

  Sample squared_envelope_squared(const Sample &squared_sample) {
    Coefficient max = integrator[0].integrate_and_get(squared_sample);
    for (unsigned i = 1; i < N; i++) {
      max = std::max(max, integrator[i].integrate_and_get(squared_sample));
    }
    return max;
  }

  Sample envelope_squared(const Sample &sample) {
    return squared_envelope_squared(sample * sample);
  }

  Sample envelope(const Sample &sample) {
    return sqrt(envelope_squared(sample));
  }
};


} // namespace audiofilter
#endif // AUDIOFILTER_ENVELOPES_H
